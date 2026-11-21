# Changelog

All notable changes to `nano_pcr` are documented in this file.
Versioning follows [Semantic Versioning](https://semver.org/): versions `0.y.z` denote pre-production releases prior to wet-lab validation; `1.0.0` is reserved for the bench-validated clinical production release.

## [0.2.1] - 2026-11-21

### Fixed
- **Intronic variant-flank blind spot (`A1`):** `fetch-variants` now records exact fetched genomic intervals (`##nano_pcr_region=`), and `dna design` checks every primer zone—including intronic gaps between merged targets—against fetched target flanks before declaring variant coverage complete.
- **5'-tail unimolecular snap-back hairpins & `tail_dg` consistency (`A2`):** `oligo.junction()` retains the full contiguous plain-`ACGT` suffix of adapter tails, `PrimerEvaluator` checks `hairpin_tm` on `examined(side, seq, settings)` in addition to untailed `seq`, and `free_energy_against_tails` in `primers.tsv` uses `examined(...)` so it agrees identically with `interactions.tsv`.
- **Single-primer inverted-repeat & multi-locus off-target products (`A3`):** `find_products` and `write_outputs` now record and report all unintended PCR product loci per primer pair, including single-primer inverted-repeat amplicons (`primer_a == primer_b`).
- **Group-isolated target coverage (`A4`):** `covered_bases`, `tiling_reached`, and `tools/verify_dna_design.py` now key coverage strictly by `(group, chrom)` so failed targets in a `[groups]` subpanel are never masked by another group.
- **Shared and overlapping primers across amplicons (`A5`):** `Optimiser` ties together cross-amplicon candidates sharing identical sequence or overlapping 3' windows (`three_prime_window`), `polish` refuses replacements that introduce shared primers, and any unavoidable shared/overlapping primer is flagged in `amplicons.tsv` and `report.txt`.
- **Pair melting-temperature relaxation notes (`A6`):** `Pair.tm_relaxed` marks amplicons whose forward/reverse $\Delta T_m$ exceeded `max_pair_tm_difference` in `amplicons.tsv` and `report.txt`.
- **Planner convergence & subtelomeric dense tiling (`A7`):** `extra_joins` now keys region merges by genomic coordinate boundary rather than list rank, `_dense_cores` shifts subtelomeric rows within their coverage-preserving range to keep primer room inside chromosome ends, and `joins` are requested only when neighbour crowding (not chromosome-end clamping) caused the room shortage.
- **Empty intronic tiles with `remove_redundant = no` (`A8`):** Multi-tile regions keep only tiles containing at least one target base while preserving outer `primer_margin` spans.
- **Spanning deletions in `fetch-variants` (`A9`):** Deduplicates and enforces monotonic coordinate order when multi-base deletions span adjacent target flanks, and catches `OSError` cleanly in the CLI.
- **IUPAC `reverse_complement` and UMI dimer recalculation (`A10`):** Full IUPAC complement table in `core/seq.py`, and mixed-base k-mer filtering in `pair_score` and `olivar_pair_score` so direct SADDLE/Olivar recalculation matches `PoolBurden`/`OlivarBurden` on UMI oligos.

### Added / Changed
- **GRCh38 ALT/FIX and `chrY` `PAR1`/`PAR2` specificity handling (`B1`):** Automatically ignores `_alt` and `_fix` haplotype contigs in BWA specificity and `verify_dna_design.py`, and adds `chrY` `PAR1`/`PAR2` to `GRCh38_GRC_exclusions.bed` (protecting pseudoautosomal haematology genes such as *CRLF2*, *P2RY8*, *IL3RA*, and *CSF2RA*).
- **VCF `FILTER` and split multi-allelic variants (`B3`):** Added `pass_variants_only = yes` (ignoring `AS_VQSR` / non-`PASS` artefacts by default) and summed split alternate-allele frequencies at identical intervals in `VariantLookup.fetch`.
- **Crowded-region splitting at `pools = 1` & pipeline order (`B4`, `B5`):** Enabled `more_tiles` splitting even when `pools = 1`, moved `remove_redundant` ahead of `polish` so kept primers are not replaced to dodge discarded units, and formatted `interactions.tsv` free energies with unrounded two-decimal truncation (`cut_two_decimals`).
- **G-quadruplex & 3'-terminal variant safeguards (`B6`):** Rejected intramolecular G-quadruplex primers (`G3+N1-7...`) in Tier 0 (penalised and noted in Tiers 1–2) and penalised/noted 3'-terminal 2-bp variants in Tier 2.
- **Verifier integration & regression suite (`B7`):** Integrated `tools/verify_dna_design.py` and per-target `depth_of` checks into `tests/test_dna.py`, and added `tests/test_core.py` and `tests/test_dna_regressions.py`.

### Clinical / Panel Impact
- Closes silent failure modes in multi-kilobase intronic primer variant checking, tailed primer hairpins, inverted-repeat off-target products, `[groups]` subpanel reporting, GC-rich (*CEBPA*) G-quadruplexes, and GRCh38 PAR1 (*CRLF2*/*P2RY8*) / ALT-contig specificity.

## [0.2.0] - 2026-11-21

### Added
- Initial repository structure for `nano_pcr` (`src/nano_pcr/{core,dna,rna}`), migrating `panelprimer` 0.2.0 into the genomic DNA module (`nano-pcr dna`) and extracting shared sequence, oligonucleotide, thermodynamic, dimer-scoring, variant, and BWA search utilities into `nano_pcr.core`.
- Command-line entry points `nano-pcr` and `nano_pcr` (`dna design`, `dna fetch-variants`, `dna example-settings`, `dna verify`).
- GitHub Actions continuous integration across Python 3.10, 3.11, 3.12, and 3.13 (`ruff` + `pytest`).
- `GPL-3.0-or-later` `LICENSE` and `NOTICE` documenting runtime library licences and the SADDLE patent disclosure.

### Clinical / Panel Impact
- Pure structural port of `panelprimer` 0.2.0: produces identical primer choices and output tables for existing DNA inputs.
