import os
import random

import pysam
import pytest

from nano_pcr.core.bwa_search import allowed_mismatches, site_strength
from nano_pcr.core.dimer import KmerProfile, PoolBurden, pool_loss_direct
from nano_pcr.core.seq import (
    gc_fraction,
    longest_dinucleotide_repeat,
    longest_homopolymer,
    reverse_complement,
)
from nano_pcr.core.variants import parse_frequency
from nano_pcr.dna.config import Settings
from nano_pcr.dna.genome import Genome
from nano_pcr.dna.outputs import write_outputs
from nano_pcr.dna.pipeline import run_design
from nano_pcr.dna.targets import PHASES, Target, plan, plan_units, read_targets, unneeded_inserts


def make_settings(synthetic, tmp_path, **changes):
    settings = Settings(targets=synthetic["targets"], genome=synthetic["fasta"],
                        output_directory=str(tmp_path / "out"), prefix="test", restarts=1,
                        iterations_per_amplicon=150, threads=1)
    for key, value in changes.items():
        setattr(settings, key, value)
    return settings


def test_sequence_helpers():
    assert reverse_complement("AACGTn") == "nACGTT"
    assert gc_fraction("GGCCAT") == pytest.approx(4 / 6)
    assert longest_homopolymer("ACGGGGTA") == 4
    assert longest_dinucleotide_repeat("TTACACACACGG") == 4


def test_frequency_parsing():
    assert parse_frequency("AC=3;AF=0.02,0.3;AF_sas=0.5", ["AF"]) == pytest.approx(0.3)
    assert parse_frequency("AC=3;AF=0.02;AF_sas=0.5", ["AF", "AF_sas"]) == pytest.approx(0.5)
    assert parse_frequency("CAF=0.9,0.1;COMMON=1", ["CAF"]) == pytest.approx(0.1)
    assert parse_frequency("FREQ=1000Genomes:0.8,0.2|TOPMED:0.75,0.25", ["FREQ"]) == pytest.approx(0.25)
    assert parse_frequency("DP=10", ["AF"]) == 0.0


def test_site_strength_orders_sites_sensibly():
    assert site_strength([], 20) == 1.0
    assert site_strength([10], 20) == pytest.approx(0.30, abs=0.01)
    assert site_strength([10], 20) > site_strength([1], 20)
    assert site_strength([10, 12], 20) > site_strength([10, 12, 15], 20)
    assert site_strength([0, 1, 2], 20) < 0.01
    # The same number of mismatches matters less in a long primer than in a short one.
    assert site_strength([10, 12], 28) > site_strength([10, 12], 18)
    settings = Settings(targets="unused", genome="unused")
    assert [allowed_mismatches(length, settings) for length in (16, 19, 20, 26, 30)] == [2, 2, 3, 3, 3]


def test_running_dimer_burden_matches_direct_calculation():
    rng = random.Random(5)
    oligos = ["".join(rng.choice("ACGT") for _ in range(rng.randint(18, 28))) for _ in range(12)]
    oligos.append(reverse_complement(oligos[0]))   # a perfect dimer partner
    profiles = [KmerProfile(seq, 4, 8) for seq in oligos]
    pool = PoolBurden()
    for profile in profiles:
        pool.add(profile)
    assert pool.loss == pytest.approx(pool_loss_direct(oligos, 4, 8), rel=1e-9)
    for index in (3, 7, 12):
        pool.remove(profiles[index])
    remaining = [seq for i, seq in enumerate(oligos) if i not in (3, 7, 12)]
    assert pool.loss == pytest.approx(pool_loss_direct(remaining, 4, 8), rel=1e-9)
    # A complementary 3' end is far worse than an unrelated oligonucleotide.
    clean = pool_loss_direct(["ACGTTGCAACGTTAGCATCG", "TTGACCATGACCATTGACAG"], 4, 8)
    dimer = pool_loss_direct(["ACGTTGCAACGTTAGCATCG", "TTGACCATGACCCGATGCTA"], 4, 8)
    assert dimer > 5 * clean


def test_planning_rules(synthetic, tmp_path):
    settings = make_settings(synthetic, tmp_path)
    genome = Genome(synthetic["fasta"])
    targets = read_targets(synthetic["targets"], genome, settings)
    units = plan_units(targets, genome, settings)
    by_name = {}
    for unit in units:
        by_name.setdefault(unit.name.rsplit("_", 1)[0], []).append(unit)
    assert len(by_name["GENE1"]) == 1
    assert len(by_name["GENE2"]) >= 3 and all(u.tiled for u in by_name["GENE2"])
    assert len(by_name["GENE3"]) == 1 and len(by_name["GENE3"][0].targets) == 2
    for unit in units:
        assert unit.left_hi == unit.core_start - 1 and unit.right_lo == unit.core_end + 1
        assert unit.left_lo <= unit.left_hi and unit.right_lo <= unit.right_hi
    # Every target base (plus margin) lies in the core of some unit.
    for target in targets:
        cores = sorted((u.core_start, u.core_end) for u in units if u.chrom == target.chrom)
        position = target.start - settings.primer_margin
        for start, end in cores:
            if start <= position <= end:
                position = end + 1
        assert position > target.end + settings.primer_margin
    # Tiles alternate between pools, and tiles sharing a pool cannot overlap.
    tiles = sorted(by_name["GENE2"], key=lambda u: u.chain_position)
    for first, second in zip(tiles, tiles[1:]):
        assert first.base_pool != second.base_pool
    for first, second in zip(tiles, tiles[2:]):
        assert first.right_hi < second.left_lo


def check_design(result, synthetic, settings):
    genome = result.genome
    optimiser = result.optimiser
    assert result.designed, "nothing designed"
    seen_pools = {}
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        forward, reverse = result.candidates[pair.forward], result.candidates[pair.reverse]
        # Primers are exactly the genome sequence at the stated coordinates.
        assert forward.seq == genome.fetch(unit.chrom, forward.start, forward.end).upper()
        assert reverse.seq == reverse_complement(genome.fetch(unit.chrom, reverse.start, reverse.end)).upper()
        # The core lies strictly between the primers and the primers lie in their zones.
        assert unit.left_lo <= forward.start and forward.end < unit.core_start
        assert unit.core_end < reverse.start and reverse.end <= unit.right_hi
        size = reverse.end - forward.start + 1
        assert size == pair.size
        if not pair.size_relaxed:
            assert settings.amplicon_min <= size <= settings.amplicon_max
        seen_pools.setdefault(optimiser.pool_key(position), []).append((unit.chrom, forward.start, reverse.end))
    # No two amplicons in the same pool overlap.
    for members in seen_pools.values():
        members.sort()
        for (chrom_a, _start_a, end_a), (chrom_b, start_b, _end_b) in zip(members, members[1:]):
            assert chrom_a != chrom_b or end_a < start_b
    # No primer is used by two amplicons.
    used = []
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        for cid in (pair.forward, pair.reverse):
            candidate = result.candidates[cid]
            used.append((candidate.chrom, candidate.side, candidate.start, candidate.end))
    assert len(used) == len(set(used))
    assert optimiser.shared == 0
    # Every amplicon holds at least one target base between its primers, and none could be left out.
    inserts = []
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        inserts.append((unit.chrom, result.candidates[pair.forward].end + 1, result.candidates[pair.reverse].start - 1))
    for chrom, start, end in inserts:
        assert any(t.chrom == chrom and t.start <= end and t.end >= start for t in result.targets)
    if settings.remove_redundant:
        groups = [unit.group for unit in optimiser.units]
        assert unneeded_inserts(result.targets, inserts, settings.primer_margin, groups=groups) == []
    if not result.failed:
        for target in result.targets:
            assert depth_of(result, target) >= target.fold, target.name
        import subprocess
        import sys
        import tempfile

        repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        verifier = os.path.join(repo_root, "tools", "verify_dna_design.py")
        with tempfile.TemporaryDirectory() as verify_dir:
            saved_dir, saved_prefix = settings.output_directory, settings.prefix
            try:
                settings.output_directory = verify_dir
                settings.prefix = "verify_check"
                write_outputs(result)
            finally:
                settings.output_directory, settings.prefix = saved_dir, saved_prefix
            check_run = subprocess.run(
                [sys.executable, verifier, os.path.join(verify_dir, "verify_check"), settings.targets, genome.path],
                capture_output=True,
                text=True,
            )
            assert check_run.returncode == 0, check_run.stdout + check_run.stderr


def test_end_to_end_without_genome_search(synthetic, tmp_path):
    settings = make_settings(synthetic, tmp_path)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    assert result.solution.dimer <= result.start.dimer + 1e-6
    paths = write_outputs(result)
    for path in paths.values():
        assert os.path.exists(path)
    coverage = open(paths["coverage"]).read().strip().split("\n")[1:]
    assert all(line.split("\t")[6] == "100.0" for line in coverage), coverage
    # The lower-case stretch is avoided by strict primers.
    for position, unit in enumerate(result.optimiser.units):
        pair = result.pairs[unit.index][result.optimiser.choice[position]]
        for cid in (pair.forward, pair.reverse):
            candidate = result.candidates[cid]
            if candidate.tier == 0:
                assert candidate.lowercase == 0.0
    # The result is reproducible.
    again = run_design(make_settings(synthetic, tmp_path))
    assert again.solution.choice == result.solution.choice


def test_variants_are_avoided(synthetic, tmp_path):
    # Put a common variant every 7 bases to the left of GENE1 and check that strict primers avoid them.
    plain = tmp_path / "variants.vcf"
    positions = list(range(4400, 4990, 7))
    with open(plain, "w") as handle:
        handle.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for position in positions:
            reference = synthetic["chr_a"][position - 1].upper()
            alternative = "A" if reference != "A" else "C"
            handle.write(f"chrA\t{position}\t.\t{reference}\t{alternative}\t.\tPASS\tAF=0.2\n")
        handle.write("chrA\t5100\t.\tA\tC\t.\tPASS\tAF=0.0001\n")   # rare, must be ignored
    compressed = str(plain) + ".gz"
    pysam.tabix_compress(str(plain), compressed, force=True)
    pysam.tabix_index(compressed, preset="vcf", force=True)
    settings = make_settings(synthetic, tmp_path, variants=compressed)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    common = set(positions)
    for position, unit in enumerate(result.optimiser.units):
        pair = result.pairs[unit.index][result.optimiser.choice[position]]
        for cid in (pair.forward, pair.reverse):
            candidate = result.candidates[cid]
            overlapping = common & set(range(candidate.start, candidate.end + 1))
            if candidate.tier == 0:
                assert not overlapping
            if overlapping:
                assert candidate.max_variant_frequency == pytest.approx(0.2)


def test_genome_search_finds_the_duplicate(synthetic, tmp_path):
    pybwa = pytest.importorskip("pybwa")
    folder = tmp_path / "index"
    folder.mkdir()
    fasta = str(folder / "genome.fa")
    with open(synthetic["fasta"]) as source, open(fasta, "w") as copy:
        copy.write(source.read())
    pysam.faidx(fasta)
    pybwa.BwaIndex.index(fasta=fasta)
    settings = make_settings(synthetic, tmp_path, genome=fasta, bwa_index=fasta)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert result.specificity_checked
    # Candidates lying wholly inside the duplicated segment bind twice.
    inside = [c for c in result.candidates.values()
              if c.chrom == "chrA" and c.start > 20001 and c.end < 20400]
    assert all(c.offtarget_load >= 1.0 for c in inside)
    # The chosen primers for the target inside the duplicate lie outside it where possible.
    for position, unit in enumerate(result.optimiser.units):
        if unit.name.startswith("GENE4"):
            pair = result.pairs[unit.index][result.optimiser.choice[position]]
            for cid in (pair.forward, pair.reverse):
                assert result.candidates[cid].offtarget_load < 1.0


def random_dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def test_optimiser_running_totals_match_recalculation(synthetic, tmp_path):
    settings = make_settings(synthetic, tmp_path, polish_rounds=0)
    optimiser = run_design(settings).optimiser
    rng = random.Random(3)
    for _ in range(300):
        if rng.random() < 0.2:
            chain = rng.choice(optimiser.chain_ids)
            optimiser.set_shift(chain, (optimiser.shift[chain] + 1) % optimiser.n_pools)
        else:
            position = rng.choice(optimiser.movable)
            unit = optimiser.units[position]
            optimiser.set_pair(position, rng.randrange(len(optimiser.pairs[unit.index])))
    running = (optimiser.cost(), optimiser.dimer(), optimiser.penalty, optimiser.product, optimiser.shared)
    counts = dict(optimiser.counts)
    optimiser.reset(list(optimiser.choice), dict(optimiser.shift))
    fresh = (optimiser.cost(), optimiser.dimer(), optimiser.penalty, optimiser.product, optimiser.shared)
    assert running == pytest.approx(fresh, rel=1e-9, abs=1e-6)
    assert counts == optimiser.counts


def test_close_targets_form_a_chain_in_alternating_pools(synthetic, tmp_path):
    bed = tmp_path / "close.bed"
    bed.write_text("chrA\t12000\t12100\tGENEA|exon1\n"
                   "chrA\t12400\t12500\tGENEA|exon2\n"
                   "chrA\t12800\t12900\tGENEA|exon3\n"
                   "chrA\t25000\t25100\tGENEB|far_away\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed))
    genome = Genome(synthetic["fasta"])
    first, second, third, far = plan_units(read_targets(str(bed), genome, settings), genome, settings)
    assert first.chain == second.chain == third.chain != far.chain
    assert [unit.base_pool for unit in (first, second, third)] == [0, 1, 0]
    assert far.chain_length == 1 and third.chain_length == 3
    # Neighbours lie in different pools, so their primers may reach past the midpoint between them.
    midpoint = (first.core_end + second.core_start) // 2
    assert first.right_hi > midpoint > second.left_lo
    # Amplicons that share a pool cannot overlap.
    assert first.right_hi < third.left_lo
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed


def test_three_prime_interactions_agree_across_processes(monkeypatch):
    import primer3

    from nano_pcr.core import thermo as thermo_module

    settings = Settings(targets="unused", genome="unused")
    rng = random.Random(9)
    oligos = [random_dna(rng, rng.randint(18, 26)) for _ in range(14)]
    oligos.append(reverse_complement(oligos[0][-10:]) + "ACGTTGCA")   # pairs with the 3' end of the first one
    pairs = [(a, b) for a in oligos for b in oligos]
    monkeypatch.setattr(thermo_module, "PARALLEL_MINIMUM", 10)
    shared = thermo_module.Thermo(settings)
    many = shared.end_stability_many(pairs, processes=2)
    alone = thermo_module.Thermo(settings)
    for (first, second), (dg, tm) in zip(pairs, many):
        assert (dg, tm) == pytest.approx(alone.end_stability(first, second))
        direct = primer3.calc_end_stability(first, second, **alone.conditions)
        assert dg == pytest.approx(direct.dg / 1000.0 if direct.structure_found else 0.0)
    strongest = min(dg for dg, _tm in many)
    assert shared.end_stability(oligos[0], oligos[-1])[0] == pytest.approx(strongest)
    assert strongest < -8.0


def test_polishing_removes_strong_interactions(synthetic, tmp_path):
    from nano_pcr.core.thermo import Thermo
    from nano_pcr.dna.polish import interactions, polish

    settings = make_settings(synthetic, tmp_path, polish_rounds=0)
    result = run_design(settings)
    thermo = Thermo(settings)
    everything = interactions(result.optimiser, thermo, 0.0)
    # A threshold that marks the five strongest interactions of this small panel as strong.
    threshold = everything[4].dg
    settings.flag_dimer_dg = threshold
    settings.polish_rounds = 3
    before = len(interactions(result.optimiser, thermo, threshold))
    changed = polish(result.optimiser, thermo, settings)
    after = len(interactions(result.optimiser, thermo, threshold))
    assert changed >= 1
    assert after <= before - changed
    check_design(result, synthetic, settings)


def test_unique_sequence_beyond_a_repeat_is_used(tmp_path, caplog):
    pybwa = pytest.importorskip("pybwa")
    rng = random.Random(23)
    chrom = list(random_dna(rng, 30000))
    repeat = random_dna(rng, 430)
    # The repeat lies directly to the right of the target and in eight other places.
    for start in (5080, 9000, 11000, 13000, 15000, 17000, 19000, 21000, 23000):
        chrom[start:start + 430] = repeat
    fasta = str(tmp_path / "repeat.fa")
    with open(fasta, "w") as handle:
        handle.write(">chrR\n")
        sequence = "".join(chrom)
        for i in range(0, len(sequence), 60):
            handle.write(sequence[i:i + 60] + "\n")
    pysam.faidx(fasta)
    pybwa.BwaIndex.index(fasta=fasta)
    bed = tmp_path / "repeat.bed"
    bed.write_text("chrR\t5000\t5060\tGENER|beside_repeat\n")
    settings = Settings(targets=str(bed), genome=fasta, bwa_index=fasta, output_directory=str(tmp_path / "out"),
                        prefix="repeat", restarts=1, iterations_per_amplicon=150, threads=1,
                        candidates_per_side=10)
    with caplog.at_level("INFO", logger="nano_pcr"):
        result = run_design(settings)
    assert "further candidates" in caplog.text
    assert not result.failed
    unit = result.optimiser.units[0]
    pair = result.pairs[unit.index][result.optimiser.choice[0]]
    reverse = result.candidates[pair.reverse]
    # The reverse primer lies in the unique sequence beyond the repeat (bases 5081 to 5510) and binds once.
    assert reverse.start > 5490
    assert not reverse.too_many_hits and reverse.offtarget_load < 0.5
    assert "binds elsewhere in the genome" not in reverse.notes


def test_command_line(synthetic, tmp_path):
    import subprocess
    import sys

    command = [sys.executable, "-m", "nano_pcr", "dna"]
    example = subprocess.run(command + ["example-settings"], capture_output=True, text=True)
    assert example.returncode == 0
    settings_file = tmp_path / "panel.ini"
    settings_file.write_text(example.stdout)
    out = tmp_path / "cli_out"
    run = subprocess.run(command + ["design", str(settings_file), "--targets", synthetic["targets"],
                                    "--genome", synthetic["fasta"], "--out", str(out), "--threads", "1"],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert "design report" in run.stdout
    for name in ("panel.primers.tsv", "panel.amplicons.tsv", "panel.order.tsv", "panel.report.txt"):
        assert (out / name).exists(), name
    # A misspelt setting is reported, not ignored.
    settings_file.write_text(example.stdout.replace("amplicon_size = 600", "amplicon_sise = 600"))
    wrong = subprocess.run(command + ["design", str(settings_file), "--targets", synthetic["targets"],
                                      "--genome", synthetic["fasta"], "--out", str(out)],
                           capture_output=True, text=True)
    assert wrong.returncode != 0 and "amplicon_sise" in wrong.stderr


def test_crowded_amplicon_is_replaced_by_two(tmp_path):
    # A 500-base target whose left flank is pure G and C: one amplicon would leave its forward primer
    # only that flank to lie in, so the region must be covered by two amplicons with more room.
    rng = random.Random(41)
    chrom = list(random_dna(rng, 20000))
    for i in range(4840, 4985):
        chrom[i] = rng.choice("GC")
    fasta = str(tmp_path / "crowded.fa")
    with open(fasta, "w") as handle:
        handle.write(">chrC\n")
        sequence = "".join(chrom)
        for i in range(0, len(sequence), 60):
            handle.write(sequence[i:i + 60] + "\n")
    pysam.faidx(fasta)
    bed = tmp_path / "crowded.bed"
    bed.write_text("chrC\t5000\t5500\tGENEC|long_exon\n")
    settings = Settings(targets=str(bed), genome=fasta, output_directory=str(tmp_path / "out"), prefix="crowded",
                        restarts=1, iterations_per_amplicon=150, threads=1)
    genome = Genome(fasta)
    first_plan = plan_units(read_targets(str(bed), genome, settings), genome, settings)
    assert len(first_plan) == 1 and first_plan[0].left_hi - first_plan[0].left_lo + 1 < 150
    result = run_design(settings)
    assert not result.failed
    assert len(result.designed) == 2
    assert any("one amplicon more" in note for note in result.notes)
    check_design(result, None, settings)
    optimiser = result.optimiser
    assert optimiser.pool_key(0) != optimiser.pool_key(1)
    first = result.pairs[optimiser.units[0].index][optimiser.choice[0]]
    assert result.candidates[first.forward].start < 4841   # the forward primer lies beyond the G and C stretch


def test_existing_primers_are_kept_in_the_dimer_calculation(synthetic, tmp_path):
    from nano_pcr.dna.polish import pool_members

    fixed = tmp_path / "fixed.tsv"
    fixed.write_text("name\tsequence\tpool\n"
                     "OLD_1_F\tACGTTGCAACGTTAGCATCG\t1\n"
                     "OLD_2_F\tTTGACCATGACCATTGACAG\n")
    settings = make_settings(synthetic, tmp_path, fixed_primers=str(fixed))
    result = run_design(settings)
    check_design(result, synthetic, settings)
    members = pool_members(result.optimiser)
    labels = {result.optimiser.pool_label(key): {member.name for member in items} for key, items in members.items()}
    assert "OLD_1_F" in labels["1"] and "OLD_1_F" not in labels["2"]   # a named pool is respected
    assert "OLD_2_F" in labels["1"] and "OLD_2_F" in labels["2"]       # no pool given: present in every pool
    without = run_design(make_settings(synthetic, tmp_path))
    assert result.solution.dimer > without.solution.dimer               # the kept primers add to the burden


def test_olivar_form_of_the_dimer_score_reproduces_olivar():
    # The expected numbers were produced by the function PrimerSetBadnessFast of Olivar 1.3.3 itself.
    from nano_pcr.core.dimer import OlivarBurden, OlivarProfile, olivar_loss_direct

    forward = ["TCAGACAGTCTCGCTACTATGGC", "AAGGTGAAGCTCTGAGACTCACAT", "TGTCTATGAAGTGTTGTGGTTCCTTAAC",
               "AGTTACTCCACTGCTCTAATCCCC", "CCCTCTCACGAAACTCTGAAATACAC", "TCCACGTTGCGCTGCTTG"]
    reverse = ["GAGGCCGATATTAATCCGGTGTTTT", "GGCGCAATTTCACAGAAAACTCATT", "ATTGTTAACTATCATCAGGAGGTGGGA",
               "CAATCCTAATGGGTATGTGGTAGCATC", "GCGTCGATGGAGGAGTTTGTAAAT", "CGGCGGCGACTTTGACTAC"]
    cases = [(forward + reverse, 10.546020074696544),
             (["ACGTTGCAACGTTAGCATCG", "TTGACCATGACCCGATGCTA"], 18945.267928031564),
             (["GGGGCCCCGGGGCCCCAATT"], 24045.363310004333)]
    for oligos, expected in cases:
        assert olivar_loss_direct(oligos) == pytest.approx(expected, rel=1e-12)
        pool = OlivarBurden()
        profiles = [OlivarProfile(seq) for seq in oligos]
        for profile in profiles:
            pool.add(profile)
        assert pool.loss == pytest.approx(expected, rel=1e-9)
        pool.remove(profiles[0])
        pool.add(profiles[0])
        assert pool.loss == pytest.approx(expected, rel=1e-9)
    # Bases that differ from molecule to molecule (here V and N) take no part in the score.
    plain = OlivarBurden()
    plain.add(OlivarProfile("ACGTTGCAACGTTAGCATCG"))
    tagged = OlivarBurden()
    tagged.add(OlivarProfile("VVVVNNNNACGTTGCAACGTTAGCATCG"))
    assert tagged.loss <= plain.loss + 1e-9


@pytest.mark.parametrize("form", ["olivar", "formula"])
def test_both_forms_of_the_dimer_score_design_a_panel(synthetic, tmp_path, form):
    settings = make_settings(synthetic, tmp_path, dimer_score=form)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    assert result.solution.dimer <= result.start.dimer + 1e-6


def depth_of(result, target):
    """Smallest number of inserts of the target's group that cover any base of a target."""
    optimiser = result.optimiser
    inserts = []
    for position, unit in enumerate(optimiser.units):
        pair = result.pairs[unit.index][optimiser.choice[position]]
        if unit.chrom == target.chrom and unit.group == target.group:
            inserts.append((result.candidates[pair.forward].end + 1, result.candidates[pair.reverse].start - 1))
    return min(sum(1 for start, end in inserts if start <= base <= end) for base in range(target.start, target.end + 1))


def test_increased_tiling_gives_several_amplicons_per_base(synthetic, tmp_path):
    bed = tmp_path / "tiling.bed"
    bed.write_text("chrA\t5000\t5020\tGENE1|hotspot|tiling=2\n"       # a tag in the name
                   "chrA\t9000\t10500\tGENE2|long_exon\n"             # raised to 3-fold by a rule
                   "chrA\t25000\t25100\tGENE7|ordinary\n"
                   "chrB\t20000\t20060\tGENE6|hotspot\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed))
    settings.tiling_rules = {"GENE2*": 3}
    genome = Genome(synthetic["fasta"])
    targets = read_targets(str(bed), genome, settings)
    assert [t.fold for t in targets] == [2, 3, 1, 1]
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    # Overlapping amplicons cannot share a pool, so more than two pools are needed, and the report says so.
    assert settings.pools >= 4
    assert any("pools" in note for note in result.notes)
    for target in result.targets:
        assert depth_of(result, target) >= target.fold, target.name
    # No primer is used by two amplicons.
    used = []
    for position, unit in enumerate(result.optimiser.units):
        pair = result.pairs[unit.index][result.optimiser.choice[position]]
        for cid in (pair.forward, pair.reverse):
            candidate = result.candidates[cid]
            used.append((candidate.chrom, candidate.start, candidate.end, candidate.side))
    assert len(used) == len(set(used))
    paths = write_outputs(result)
    lines = [line.split("\t") for line in open(paths["coverage"]).read().strip().split("\n")]
    header, rows = lines[0], lines[1:]
    asked, lowest = header.index("tiling_asked"), header.index("lowest_tiling_reached")
    assert all(int(row[lowest]) >= int(row[asked]) for row in rows)
    assert "Increased tiling" in open(paths["report"]).read()


@pytest.mark.parametrize("size", [500, 2000, 5000])
def test_amplicon_sizes_from_500_to_5000(synthetic, tmp_path, size):
    bed = tmp_path / "sizes.bed"
    bed.write_text("chrA\t8000\t8020\tGENE1|hotspot\n"
                   "chrA\t9200\t9300\tGENE1|second_hotspot\n"         # 1,200 bases further on
                   "chrA\t20150\t20250\tGENE4|other\n"
                   "chrB\t12000\t19000\tGENE8|long_region\n")         # 7,000 bases: tiled at every size
    settings = make_settings(synthetic, tmp_path, targets=str(bed), amplicon_size=size)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    sizes = [result.pairs[u.index][result.optimiser.choice[p]].size for p, u in enumerate(result.optimiser.units)]
    assert all(settings.amplicon_min <= value <= settings.amplicon_max for value in sizes)
    for target in result.targets:
        assert depth_of(result, target) >= 1, target.name
    gene1 = [u for u in result.optimiser.units if u.name.startswith("GENE1")]
    # Two hotspots 1,200 bases apart share one amplicon once the amplicons are long enough to hold both.
    assert len(gene1) == (2 if size == 500 else 1)


def test_identifier_tags_are_added_to_every_primer(synthetic, tmp_path):
    from nano_pcr.core.oligo import (
        DEFAULT_UMI_PATTERN,
        DEFAULT_UMI_TAIL_FORWARD,
        DEFAULT_UMI_TAIL_REVERSE,
    )
    from nano_pcr.dna.polish import TAIL, pool_members

    settings = make_settings(synthetic, tmp_path, umi=True)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    assert any("universal tails" in note for note in result.notes)
    paths = write_outputs(result)
    rows = [line.split("\t") for line in open(paths["primers"]).read().strip().split("\n")]
    header, rows = rows[0], rows[1:]
    specific, ordered, direction = header.index("sequence"), header.index("sequence_to_order"), header.index("direction")
    for row in rows:
        tail = DEFAULT_UMI_TAIL_FORWARD if row[direction] == "forward" else DEFAULT_UMI_TAIL_REVERSE
        assert row[ordered] == tail + DEFAULT_UMI_PATTERN + row[specific]
    # The fixed part of each tail is examined against every 3' end.
    members = pool_members(result.optimiser)
    for items in members.values():
        tails = [member for member in items if member.cid == TAIL]
        assert {member.target for member in tails} == {DEFAULT_UMI_TAIL_FORWARD + "TTT", DEFAULT_UMI_TAIL_REVERSE + "TTT"}
        assert all(member.query.startswith("TTT") for member in items if member.cid >= 0)
    assert all(candidate.tail_dg > settings.flag_dimer_dg - 1.0 for candidate in result.candidates.values())
    assert "unique molecular identifier" in open(paths["report"]).read()


def test_command_line_takes_the_four_inputs(synthetic, tmp_path):
    import subprocess
    import sys

    out = tmp_path / "four_inputs"
    run = subprocess.run([sys.executable, "-m", "nano_pcr", "dna", "design", "--targets", synthetic["targets"],
                          "--genome", synthetic["fasta"], "--amplicon-size", "1000", "--umi", "yes",
                          "--tiling", "GENE1*=2", "--out", str(out), "--prefix", "four", "--threads", "1"],
                         capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    report = (out / "four.report.txt").read_text()
    assert "requested 900 to 1100" in report
    assert "Increased tiling (2-fold)" in report
    assert "unique molecular identifier" in report
    wrong = subprocess.run([sys.executable, "-m", "nano_pcr", "dna", "design", "--targets", synthetic["targets"],
                            "--genome", synthetic["fasta"], "--amplicon-size", "50000", "--out", str(out)],
                           capture_output=True, text=True)
    assert wrong.returncode != 0 and "amplicon_size" in wrong.stderr


def test_neighbouring_amplicons_do_not_share_a_primer(synthetic, tmp_path):
    # Two targets too far apart for one amplicon of 2,000 bases, but close enough for both amplicons
    # to be offered the same primers between and around them.
    bed = tmp_path / "neighbours.bed"
    bed.write_text("chrA\t12000\t12020\tGENEA|first\nchrA\t13760\t13780\tGENEA|second\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed), amplicon_size=2000, remove_redundant=False)
    result = run_design(settings)
    assert len(result.designed) == 2
    assert result.optimiser.twin, "the two amplicons should have been offered some of the same primers"
    check_design(result, synthetic, settings)


def test_rule_for_amplicons_that_are_not_needed():
    one_fold = [Target("chrA", 1000, 1100, "T1")]
    # The second insert holds only the last bases of the target, which lie well inside the first: not needed.
    assert unneeded_inserts(one_fold, [("chrA", 900, 1300), ("chrA", 1090, 1500)], 15) == [1]
    # Here those bases lie closer than the margin to the end of the first insert, so the second is needed.
    assert unneeded_inserts(one_fold, [("chrA", 900, 1105), ("chrA", 1090, 1500)], 15) == []
    # An insert without any target base is never needed. One that alone holds a target always is.
    assert unneeded_inserts(one_fold, [("chrA", 900, 1300), ("chrA", 2000, 2500)], 15) == [1]
    assert unneeded_inserts(one_fold, [("chrA", 900, 1300)], 15) == []
    # 2-fold tiling and three inserts that all hold the target: exactly one can go, the one with the worst primers.
    two_fold = [Target("chrA", 1000, 1100, "T2", fold=2)]
    three = [("chrA", 800, 1400), ("chrA", 700, 1300), ("chrA", 900, 1500)]
    assert unneeded_inserts(two_fold, three, 15, penalties=[1.0, 5.0, 2.0]) == [1]
    assert unneeded_inserts(two_fold, three[:2], 15) == []
    # Groups are separate sets of tubes: an amplicon in one group cannot stand in for one in another.
    grouped = [Target("chrA", 1000, 1100, "T3", group="special")]
    both = [("chrA", 900, 1300), ("chrA", 950, 1350)]
    assert unneeded_inserts(grouped, both, 15, groups=["special", "special"]) == [0]
    assert unneeded_inserts(grouped, both, 15, groups=["main", "special"]) == [0]   # holds no target of its own group
    assert unneeded_inserts(grouped + [Target("chrA", 1000, 1100, "T4")], both, 15, groups=["main", "special"]) == []


def test_amplicon_that_is_not_needed_is_left_out(synthetic, tmp_path):
    # The first target lies near the start of the chromosome, so its amplicon of about 2,000 bases has to
    # reach across the second target as well. The two targets are too far apart to be planned as one
    # amplicon, so two are planned, and one of them turns out not to be needed.
    bed = tmp_path / "reach.bed"
    bed.write_text("chrA\t200\t220\tGENEA|first\nchrA\t1740\t1760\tGENEA|second\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed), amplicon_size=2000, size_tolerance=0.02)
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert not result.failed
    assert len(result.units) == 2 and len(result.designed) == 1 and len(result.left_out) == 1
    for target in result.targets:
        assert depth_of(result, target) >= 1, target.name
    assert result.solution.dimer <= result.start.dimer + 1e-6
    paths = write_outputs(result)
    report = open(paths["report"]).read()
    assert "Amplicons designed: 1 of 2 planned" in report and "left out" in report
    assert len(open(paths["primers"]).read().strip().split("\n")) == 3      # header and two primers
    # With the setting switched off both amplicons are kept.
    settings = make_settings(synthetic, tmp_path, targets=str(bed), amplicon_size=2000, size_tolerance=0.02,
                             remove_redundant=False)
    result = run_design(settings)
    assert len(result.designed) == 2 and not result.left_out


def test_plan_and_number_of_pools_are_those_of_the_placement_that_is_kept(synthetic, tmp_path, monkeypatch):
    # Several placements of a densely tiled region are planned on trial, and they can need different
    # numbers of pools. The design must go on with the plan that is kept and with its number of pools,
    # not with whatever the last trial left behind.
    import nano_pcr.dna.pipeline as pipeline

    calls = []
    real_plan = pipeline.plan

    def recording_plan(*args, **kwargs):
        units, pools = real_plan(*args, **kwargs)
        calls.append((units, pools))
        return units, pools

    monkeypatch.setattr(pipeline, "plan", recording_plan)
    bed = tmp_path / "kept.bed"
    # A target of 180 bases at 2-fold tiling: two amplicons in two pools in the first placement, but three
    # amplicons in three pools when the row is moved by three quarters of a step, which is the last trial.
    bed.write_text("chrA\t5000\t5180\tGENE1|exon|tiling=2\n"
                   "chrA\t25000\t25100\tGENE7|ordinary\n"
                   "chrB\t20000\t20060\tGENE6|hotspot\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed))
    result = run_design(settings)
    check_design(result, synthetic, settings)
    assert len(calls) == 2 + PHASES, "first plan, one trial for each placement, and the plan that is kept"
    assert calls[-2][1] == 3, "this test needs a last trial that asks for more pools than the plan that is kept"
    assert result.units is calls[-1][0]
    assert settings.pools == calls[-1][1] == result.optimiser.n_pools == 2
    assert not any("pools" in note for note in result.notes)


def test_moved_rows_of_dense_tiling_have_no_idle_amplicon(synthetic, tmp_path):
    # A densely tiled region is tried in several placements. Moving the row of amplicons must not leave
    # one at the end that holds no target base, and every target base must stay in enough cores.
    bed = tmp_path / "moved.bed"
    bed.write_text("chrA\t9000\t9057\tGENE1|short|tiling=2\n"
                   "chrB\t12000\t13107\tGENE2|long|tiling=2\n"
                   "chrA\t25000\t25368\tGENE3|middle|tiling=3\n")
    settings = make_settings(synthetic, tmp_path, targets=str(bed))
    genome = Genome(synthetic["fasta"])
    targets = read_targets(str(bed), genome, settings)
    counts = {}
    for phase in range(PHASES):
        placements = {(t.group, t.chrom, t.start, t.end): phase for t in targets}
        units, _pools = plan(targets, genome, settings, phases=placements)
        for unit in units:
            assert any(t.chrom == unit.chrom and unit.core_start <= t.end and unit.core_end >= t.start
                       for t in targets), (phase, unit.name)
        for target in targets:
            for base in range(target.start, target.end + 1):
                depth = sum(1 for u in units if u.chrom == target.chrom and u.core_start <= base <= u.core_end)
                assert depth >= target.fold, (phase, target.name, base)
            counts[(target.name, phase)] = sum(1 for u in units if target.name in u.targets)
    # A short target needs two amplicons in the first placement, and no more when the row is moved by one
    # or by three quarters of a step; moved by half a step it lies across three.
    short = [counts[("GENE1|short|tiling=2", phase)] for phase in range(PHASES)]
    assert short[0] == 2 and short[1] == 2 and short[3] == 2 and short[2] == 3
    assert all(counts[(t.name, phase)] <= counts[(t.name, 0)] + 1 for t in targets for phase in range(PHASES))
