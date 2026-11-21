"""Independent check of a nano_pcr genomic DNA design.

This script uses none of the nano_pcr code. It reads the output tables, the target
file and the genome, and checks by plain text comparison that:
  1. every primer is the genome sequence at its stated position,
  2. every unmarked primer occurs once in the primary genome (when genome specificity was enabled),
  3. amplicon positions and sizes agree with the primer positions,
  4. no two amplicons in one pool overlap, and no primer is used by two amplicons,
  5. every target base lies between the primers of at least one amplicon of its group, and of as
     many amplicons as the tiling asked for,
  6. the sequence to order ends in the target-specific primer, and what precedes it (a tail,
     a unique molecular identifier) is the same for every primer of one direction,
  7. every amplicon holds at least one target base of its group between its primers.

It also lists amplicons that could be left out without any target base falling below the tiling
asked for. This is information, not a fault: nano_pcr leaves an amplicon out only if the other
amplicons hold its target bases at least `primer_margin` bases from their primers, and never lets
an amplicon of one group of pools stand in for one of another.

Usage: python3 tools/verify_dna_design.py <output prefix> <targets.bed> <genome.fa>

The output prefix is the output folder plus the prefix of the run, for example panel_output/panel.
The search for exact occurrences is much faster with the package pyahocorasick installed
(python3 -m pip install pyahocorasick); without it, each primer is searched for separately.
"""
import configparser
import csv
import fnmatch
import os
import sys
import time
from collections import defaultdict

import pysam

try:
    import ahocorasick  # the package pyahocorasick: searches for all primers in one pass
except ImportError:
    ahocorasick = None

if len(sys.argv) != 4:
    sys.exit(__doc__)
prefix, targets_path, fasta_path = sys.argv[1:4]
complement = str.maketrans("ACGTRYMKWSBDHVNacgtrymkwsbdhvn", "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn")


def reverse_complement(sequence):
    return sequence.translate(complement)[::-1]


# Optional run settings written next to the output tables.
specificity_used = True
ignore_path = ""
group_patterns = {}
settings_path = prefix + ".settings.txt"
if os.path.exists(settings_path):
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str
    with open(settings_path) as handle:
        parser.read_file(handle)
    if parser.has_section("specificity"):
        specificity_used = bool(parser.get("specificity", "bwa_index", fallback="").strip())
    if parser.has_section("input"):
        ignore_path = parser.get("input", "ignore_regions", fallback="").strip()
    if parser.has_section("groups"):
        for grp, text in parser.items("groups"):
            group_patterns[grp] = [p.strip() for p in text.split(",") if p.strip()]


def group_of_target(name):
    for grp, patterns in group_patterns.items():
        if any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns):
            return grp
    return "main"


def group_of_pool(pool_label):
    grp, sep, number = pool_label.rpartition("_")
    return grp if sep and number.isdigit() else "main"


with open(prefix + ".primers.tsv") as handle:
    primers = list(csv.DictReader(handle, delimiter="\t"))
with open(prefix + ".amplicons.tsv") as handle:
    amplicons = list(csv.DictReader(handle, delimiter="\t"))
fasta = pysam.FastaFile(fasta_path)
ref_set = set(fasta.references)
problems = []


def resolve_chrom(name):
    if name in ref_set:
        return name
    alt = name[3:] if name.startswith("chr") else "chr" + name
    return alt if alt in ref_set else name


ignored_spans = defaultdict(list)
if ignore_path and os.path.exists(ignore_path):
    with open(ignore_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split()
            chrom = resolve_chrom(parts[0])
            if chrom in ref_set:
                ignored_spans[chrom].append((int(parts[1]), int(parts[2])))

# 1. Primer sequence against the genome.
for row in primers:
    genomic = fasta.fetch(row["chrom"], int(row["start"]) - 1, int(row["end"])).upper()
    expected = genomic if row["strand"] == "+" else reverse_complement(genomic)
    if expected != row["sequence"]:
        problems.append(f"{row['primer']}: sequence differs from the genome at {row['chrom']}:{row['start']}-{row['end']}")

# 2. Exact occurrences in the primary genome (excluding _alt/_fix contigs and declared exclusion intervals).
marked_elsewhere = {
    row["amplicon"] for row in amplicons if "binds elsewhere in the genome" in row.get("notes", "")
}
designed_contigs = {row["chrom"] for row in primers}
names_of = defaultdict(set)
for row in primers:
    names_of[row["sequence"]].add(row["primer"])
    names_of[reverse_complement(row["sequence"])].add(row["primer"])
automaton = None
if ahocorasick is not None:
    automaton = ahocorasick.Automaton()
    for pattern, names in names_of.items():
        automaton.add_word(pattern, tuple(sorted(names)))
    automaton.make_automaton()
else:
    print("The package pyahocorasick is not installed, so each primer is searched for separately. "
          "This is slow for large panels.", file=sys.stderr)
counts = defaultdict(int)
started = time.time()
bases = 0
for chrom in fasta.references:
    if chrom.endswith(("_alt", "_fix")) and chrom not in designed_contigs:
        continue
    seq_chars = list(fasta.fetch(chrom).upper())
    for mask_lo, mask_hi in ignored_spans.get(chrom, ()):
        lo_idx = max(0, mask_lo)
        hi_idx = min(len(seq_chars), mask_hi)
        if hi_idx > lo_idx:
            seq_chars[lo_idx:hi_idx] = ["N"] * (hi_idx - lo_idx)
    sequence = "".join(seq_chars)
    del seq_chars
    bases += len(sequence)
    if automaton is not None:
        for _end, names in automaton.iter(sequence):
            for name in names:
                counts[name] += 1
    else:
        for pattern, names in names_of.items():
            found = sequence.count(pattern)
            for name in names:
                counts[name] += found
    del sequence
palindromes = sum(1 for row in primers if row["sequence"] == reverse_complement(row["sequence"]))
distribution = defaultdict(int)
for row in primers:
    distribution[counts[row["primer"]]] += 1
    if specificity_used and counts[row["primer"]] != 1 and row["amplicon"] not in marked_elsewhere:
        problems.append(f"{row['primer']}: occurs {counts[row['primer']]} times in the genome")

# 3. Amplicons against primers.
by_amplicon = defaultdict(dict)
for row in primers:
    by_amplicon[row["amplicon"]][row["direction"]] = row
for row in amplicons:
    pair = by_amplicon[row["amplicon"]]
    if len(pair) != 2:
        problems.append(f"{row['amplicon']}: expected two primers, found {len(pair)}")
        continue
    forward = [p for p in pair.values() if p["strand"] == "+"][0]
    reverse = [p for p in pair.values() if p["strand"] == "-"][0]
    start, end, size = int(row["start"]), int(row["end"]), int(row["size"])
    if int(forward["start"]) != start or int(reverse["end"]) != end or size != end - start + 1:
        problems.append(f"{row['amplicon']}: amplicon position does not agree with its primers")
    if int(row["insert_start"]) != int(forward["end"]) + 1 or int(row["insert_end"]) != int(reverse["start"]) - 1:
        problems.append(f"{row['amplicon']}: insert position does not agree with its primers")
    if forward["pool"] != row["pool"] or reverse["pool"] != row["pool"]:
        problems.append(f"{row['amplicon']}: primers and amplicon are in different pools")

# 4. Overlaps within a pool.
by_pool = defaultdict(list)
for row in amplicons:
    by_pool[(row["pool"], row["chrom"])].append((int(row["start"]), int(row["end"]), row["amplicon"]))
closest = None
for (pool, _chrom), members in by_pool.items():
    members.sort()
    for (_start_a, end_a, name_a), (start_b, _end_b, name_b) in zip(members, members[1:]):
        gap = start_b - end_a - 1
        if closest is None or gap < closest[0]:
            closest = (gap, name_a, name_b, pool)
        if gap < 0:
            problems.append(f"pool {pool}: {name_a} and {name_b} overlap by {-gap} bases")

shared = defaultdict(list)
for row in primers:
    shared[(row["chrom"], row["start"], row["end"], row["strand"])].append(row["primer"])
shared_primers = [names for names in shared.values() if len(names) > 1]
for names in shared_primers:
    problems.append("the same primer is used by " + " and ".join(names))

# 5. Coverage of targets by inserts of the same group, and how many amplicons cover each base.
inserts = defaultdict(list)
for row in amplicons:
    inserts[(group_of_pool(row["pool"]), row["chrom"])].append((int(row["insert_start"]), int(row["insert_end"])))
asked = {}
if os.path.exists(prefix + ".coverage.tsv"):       # the tiling asked for each target, as the design understood it
    with open(prefix + ".coverage.tsv") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            asked[(row["target"], row["chrom"], int(row["start"]), int(row["end"]))] = int(row.get("tiling_asked") or 1)
target_count = target_bases = uncovered_bases = 0
depth_counts = defaultdict(int)
wanted_at = {}                                      # (group, chromosome, position) -> tiling asked for that target base
with open(targets_path) as handle:
    for line in handle:
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        parts = line.rstrip("\r\n").split("\t") if "\t" in line else line.split()
        chrom = resolve_chrom(parts[0])
        start, end = int(parts[1]) + 1, int(parts[2])
        name = parts[3].strip() if len(parts) > 3 and parts[3].strip() not in ("", ".") else f"{chrom}:{start}-{end}"
        grp = group_of_target(name)
        target_count += 1
        target_bases += end - start + 1
        covering = [(s, e) for s, e in inserts.get((grp, chrom), []) if s <= end and e >= start]
        lowest = None
        for position in range(start, end + 1):
            depth = sum(1 for s, e in covering if s <= position <= e)
            lowest = depth if lowest is None else min(lowest, depth)
            if depth == 0:
                uncovered_bases += 1
        depth_counts[lowest] += 1
        wanted = asked.get((name, chrom, start, end), 1)
        if lowest < wanted:
            problems.append(f"target {name}: some bases lie in only {lowest} amplicons, {wanted} asked")
        for position in range(start, end + 1):
            wanted_at[(grp, chrom, position)] = max(wanted, wanted_at.get((grp, chrom, position), 0))

# 6. Tails and identifiers.
heads = defaultdict(set)
for row in primers:
    if not row["sequence_to_order"].endswith(row["sequence"]):
        problems.append(f"{row['primer']}: the sequence to order does not end in the primer")
    heads[row["direction"]].add(row["sequence_to_order"][:len(row["sequence_to_order"]) - len(row["sequence"])])
for direction, found in heads.items():
    if len(found) > 1:
        problems.append(f"{direction} primers carry {len(found)} different tails")

# 7. Amplicons without a target base of their own group, and amplicons that could be left out.
held = {}
depth_at = defaultdict(int)
for row in amplicons:
    grp = group_of_pool(row["pool"])
    keys = [(grp, row["chrom"], position) for position in range(int(row["insert_start"]), int(row["insert_end"]) + 1)
            if (grp, row["chrom"], position) in wanted_at]
    held[row["amplicon"]] = keys
    for key in keys:
        depth_at[key] += 1
idle = sorted(name for name, keys in held.items() if not keys)
for name in idle:
    problems.append(f"{name}: no target base lies between its primers")
could_go = []
for name in sorted(held, key=lambda item: (len(held[item]), item)):   # those holding the fewest target bases first
    if held[name] and all(depth_at[key] - 1 >= wanted_at[key] for key in held[name]):
        could_go.append(name)
        for key in held[name]:
            depth_at[key] -= 1

sizes = sorted(int(row["size"]) for row in amplicons)
lengths = sorted(int(row["length"]) for row in primers)
print(f"Primers: {len(primers)}; amplicons: {len(amplicons)}; pools: {sorted({row['pool'] for row in amplicons})}")
print(f"Primer length {lengths[0]} to {lengths[-1]} bases; amplicon size {sizes[0]} to {sizes[-1]} bases")
print(f"Genome searched: {bases:,} bases in {len(fasta.references)} sequences, both strands, "
      f"{time.time() - started:.0f} seconds")
print("Exact occurrences per primer: "
      + ", ".join(f"{count} occurrence(s): {number} primers" for count, number in sorted(distribution.items())))
print(f"Palindromic primers: {palindromes}")
print(f"Smallest gap between two amplicons of one pool: {closest[0]} bases ({closest[1]} and {closest[2]}, pool {closest[3]})"
      if closest else "No two amplicons share a pool and a chromosome")
print(f"Targets: {target_count} intervals, {target_bases} bases; bases not between primers of any amplicon: {uncovered_bases}")
print("Smallest number of amplicons covering any base of a target: "
      + ", ".join(f"{depth}: {number} targets" for depth, number in sorted(depth_counts.items())))
print(f"Primers used by more than one amplicon: {len(shared_primers)}")
print(f"Amplicons without a target base between their primers: {len(idle)}")
print("Amplicons that could be left out without any target base falling below the tiling asked for: "
      + (", ".join(could_go) if could_go else "none"))
for direction in sorted(heads):
    for head in sorted(heads[direction]):
        print(f"In front of every {direction} primer: {head if head else 'nothing'}")
print(f"Problems found: {len(problems)}")
for problem in problems[:40]:
    print("  " + problem)
sys.exit(1 if problems else 0)
