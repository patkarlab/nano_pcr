# Changelog

All notable changes to `nano_pcr` are documented in this file.
Versioning follows [Semantic Versioning](https://semver.org/): versions `0.y.z` denote pre-production releases prior to wet-lab validation; `1.0.0` is reserved for the bench-validated clinical production release.

## [0.2.7] - 2026-12-11

### Added
- **Pool-isolated 96-well plate CSV & native Excel (`.xlsx`) order generator (`nano-pcr plate-order` & `tools/make_plate_order.py`, `src/nano_pcr/core/plates.py`):**
  - Splits any DNA `<prefix>.order.tsv`, RNA `<prefix>.order.tsv`, or unified `<prefix>.combined_order.tsv` into strict pool-isolated 96-well vendor upload CSVs (`Well Position,Name,Sequence,Scale,Purification`, keeping `_F` and `_R` pairs side-by-side without ever splitting an amplicon pair across plates) plus a zero-dependency multi-tab `.xlsx` Excel workbook (`Summary_&_Pooling` molar recipe, per-plate tabs, and visual `8 x 12` `Plate_Maps`).

### Clinical / Panel Impact
- Eliminates manual plate-layout formatting and cross-pool multichannel pipetting errors when ordering 96-well synthesis plates (e.g., splitting the 252-primer `heme_dna29` design into `Pool1_Plate1` [96], `Pool1_Plate2` [34], `Pool2_Plate1` [96], and `Pool2_Plate2` [26]).

## [0.2.6] - 2026-12-11

### Added / Changed
- **Initial 29-gene DNA-only bench-testing configuration (`examples/dna_initial_29genes/`):**
  - Added `dna_29genes_targets.bed` (`237` GRCh38 RefSeq MANE Select coding/splice intervals) and `dna_29genes_settings.ini` (`mode = dna`, `amplicon_size = 3000`, `umi = no`, untailed for ONT Native Barcoding Kit V14 `SQK-NBD114.24`) covering all 20 `2027 ELN-IC` + `2027 ELN-LI` DNA genes (*NPM1*, *FLT3*, *CEBPA*, *DDX41*, *UBTF*, *IDH1*, *IDH2*, *NRAS*, *KRAS*, *PTPN11*, *TP53*, *RUNX1*, *ASXL1*, *BCOR*, *EZH2*, *SF3B1*, *SRSF2*, *STAG2*, *U2AF1*, *ZRSR2*) plus 9 core AML/MDS/MPN/T-ALL genes (*KIT*, *WT1*, *TET2*, *DNMT3A*, *PHF6*, *CALR*, *CSF3R*, *MPL*, *JAK2*).
  - Plans into **`127` amplicons (`254` untailed primers) across `2` DNA pools (`DNA_1` + `DNA_2`)** at `3,000 bp` (verified in CI by `tests/test_rna_catalog.py`), and pre-populates `select_dna` in `examples/poc_combined/poc_settings.ini` with the same 29 genes for subsequent combined DNA+RNA runs.

### Clinical / Panel Impact
- Provides a ready-to-order `254`-primer initial genomic DNA wet-lab panel covering complete `2027 ELN` intensive and less-intensive AML risk stratification alongside canonical MPN (*JAK2*, *CALR*, *MPL*, *CSF3R*) and myeloid drivers (*DNMT3A*, *TET2*, *KIT*, *WT1*, *PHF6*).

## [0.2.5] - 2026-11-23

### Added / Changed
- **Bundled 51-Gene Focused DNA Panel (`src/nano_pcr/dna/data/`, `examples/poc_combined/dna_poc_targets.bed`):**
  - Integrated all **51 genes** from `Focussed_DNA_Panel.xlsx` onto official NCBI RefSeq MANE Select GRCh38 (`hg38`) exon/CDS/splice coordinates (`467` intervals, `105.7 kb`), planning into **`260` amplicons across `2` alternating DNA pools (`DNA_1` + `DNA_2`) at `3,000 bp`** (`467` at `600 bp`, `387` at `1,000 bp`, `303` at `2,000 bp`, `206` at `5,000 bp`).
  - Resolved four RefSeq exon-numbering / hotspot edge cases during audit: included *ZEB2* RefSeq exon 10 (`H1038R` codon on `NM_014795.4`) alongside exon 8; included *NRAS* exon 3 (`Q61`) alongside exons 2 & 4 at zero extra amplicons; spanned *NT5C2* exons 9-11 & 13-16 (`R238`, `R291`, `K359`, `R367`, `D407`) across 18- and 19-exon RefSeq isoforms; extended *CSF1R* through exon 21 (`+3` amplicons) to capture the kinase activation loop and C-terminal `Y969`; and included full *NOTCH1* exon 34 `3'UTR` (`c.*371A>G` / `c.*378G>A`) and *NPM1* `150 bp` intron 10 splice-acceptor region.
- **Built-in DNA gene subsetting (`--select-dna` / `[selection] select_dna`) & `list-dna-genes` CLI:**
  - Added `--select-dna` (comma-separated gene symbols, wildcards, or `@file`) to both `nano-pcr design` and `nano-pcr dna design`, plus `nano-pcr list-dna-genes`, allowing bench Proof-of-Concept subsets to be ordered directly from the 51-gene catalog without manually editing BED files.

### Clinical / Panel Impact
- Aligns the repository's genomic DNA catalog 1:1 with the laboratory's 51-gene myeloid/HMMS/VEXAS/CHIP/B-ALL/T-ALL Focused DNA Panel while supporting instant Proof-of-Concept gene subsetting in the unified pipeline.

## [0.2.4] - 2026-11-22

### Changed / Added
- **Long-amplicon (`3,000 bp`) DNA defaults for unified Nanopore panels:** Updated `examples/poc_combined/poc_settings.ini` and `nano-pcr example-settings` (`src/nano_pcr/unified.py`) to default DNA `[amplicon] amplicon_size = 3000` (`2,700-3,300 bp`) alongside `500 bp` (`300-700 bp`) RNA fusion amplicons, with guidance on `fetch-variants --amplicon-size 3000`, `~6:1` DNA:RNA mass pooling per Nanopore barcode, and optional `[groups]` separation for ultra-GC-rich *CEBPA*.
- **Expanded 28-gene pan-haematology Proof-of-Concept DNA BED (`examples/poc_combined/dna_poc_targets.bed`):** Verified GRCh38 coordinates across **AML, MDS, MPN, MDS/MPN, and ALL** (*CSF3R*, *MPL*, *NRAS*, *DNMT3A*, *ZEB2*, *SF3B1*, *IDH1*, *KIT*, *NPM1*, *IKZF1*, *JAK2*, *PAX5*, *ABL1*, *NOTCH1*, *CBL*, *KRAS*, *PTPN11*, *FLT3*, *IDH2*, *TP53*, *UBTF* exons 9-14, *SRSF2*, *SETBP1*, *CALR*, *CEBPA* full CDS, *ASXL1*, *RUNX1*, *U2AF1*) designed to fit in **`1` single DNA PCR pool (`DNA_1`, `40` non-overlapping `3 kb` amplicons)**, verified by automated CI test (`tests/test_rna_catalog.py`).

### Clinical / Panel Impact
- Covers multi-exon clinical domains (*CEBPA* full coding sequence for single-read biallelic cis/trans phasing, *UBTF* exons 9-14 including extended and exon-9 TDs, *TP53* exons 5-9 DBD, *SF3B1* exons 14-16, *ASXL1* exon 13, *CSF3R* exons 14-17, *NOTCH1* HD & PEST) inside 1 amplicon each with zero intra-target primer blind spots and 1-tube DNA workflow.

## [0.2.3] - 2026-11-21

### Added
- **Curated haematological malignancy fusion & PTD catalog (`src/nano_pcr/rna/data/`):**
  - `transcripts.tsv`: 148 pinned GRCh38 RefSeq/MANE Select transcripts with chromosome, strand, and paralog-family annotations, harmonised with `RNA_Seq_panel_v2`.
  - `fusions.tsv`: 376 expanded splice/exonic/PTD junctions across 151 gene pairs spanning WHO-HAEM5, ICC 2022, Meyer et al. 2023 (*KMT2A* recombinome), *NARASIMHA* (*Blood Cancer J.* 2020; including *KMT2A::MTMR2*, *KMT2A::USP2*, *TCF3::ONECUT3*, *ETV6::DNM2*, *PAG1::PDGFRA*), Ph-like ALL, MLN-eo (*FIP1L1::PDGFRA* intra-exonic zone), *KMT2A*-PTD (`e8-11::e2/e3`), and **B-ALL *PAX5*-PTD / *PAX5* intragenic amplification (`e5::e2`, `e7::e2`)**, tagged by `panel_group` (`myeloid`, `lymphoid`, `both`), `clinical_tier`, and `poc` preset.
  - `controls.tsv`: pseudogene-free intron-spanning (`> 3,000 bp`) endogenous adequacy controls (*GUSB* moderate expression and *TBP* low-abundance sentinel).
  - `unverified_partners.tsv` & `unsupported_mechanisms.tsv`: transparent quarantine/audit tables for karyotype/FISH-only singletons and enhancer-hijacking / single-exon ITD targets (*IGH::CRLF2*, *IGH::DUX4*, *inv(3)* *GATA2::MECOM*, *FLT3*-ITD, *UBTF*-TD).
- **Turnkey Proof-of-Concept example & catalog CI tests:**
  - `examples/poc_combined/` (`poc_settings.ini` + `dna_poc_targets.bed`) demonstrating a `1 DNA + 1 RNA` Proof-of-Concept run with `--select`.
  - `tests/test_rna_catalog.py` verifying catalog cross-references, presets, PTD divergence rules, and bundled package-data loading on every push.

### Clinical / Panel Impact
- Ready-to-run Proof-of-Concept and lineage-modular (*AML* / *ALL* / *pan-haeme*) RNA + DNA panel design out of the box once pointed at a local `hg38.fa` and RefSeq GFF3 annotation.

## [0.2.2] - 2026-11-21

### Added
- **RNA fusion-transcript & PTD primer design engine (`nano_pcr.rna`):**
  - Spliced RefSeq/GENCODE GFF3 & GTF parser (`rna/transcripts.py`) with `-` strand orientation handling, `chrY` PAR1/PAR2 duplicate exclusion, exon-junction genomic block liftover, variant projection across spliced exons, and CDS codon-phase verification (`validate-fusions`).
  - Decoupled 1D interval-stabbing anchor planner (`rna/model.py`) supporting `canonical_exon_exon` multi-partner hubs, `exonic_breakpoint_zone` with cryptic pseudoexon tolerance (e.g. *FIP1L1::PDGFRA*), `itd_ptd` partial tandem duplications (*KMT2A*-PTD, *PAX5*-PTD) constrained to stay divergent on linear wild-type mRNA, asymmetric partner offset shifting for short 5'/3' exons (*P2RY8::CRLF2*), and intron-spanning endogenous housekeeping controls (`>= 3,000 bp` genomic intron).
  - Proof-of-Concept subset selection (`--select` / `select_fusions` supporting fusion IDs, `GENE5::GENE3`, `PAX5-PTD`, `KMT2A-PTD`, wildcards, and `@file` lists, plus `--panel pan|myeloid|lymphoid|poc`).
  - Dual spliced-transcriptome + genome BWA specificity search (`rna/specificity.py`), declared paralog sharing (`allow_declared` vs `strict_unique` with internal insert divergence verification), and automatic Hard Wild-Type Exclusion Conflict Graph.
  - Single-tube-first pool colouring + multi-restart simulated annealing (`rna/optimize.py`) and hub-aware 3' thermodynamic polishing (`rna/polish.py`).
  - Wet-lab primer qualification & RT outputs (`rna/qc.py`, `rna/outputs.py`): T7-IVT non-human-stuffer synthetic positive-control minigenes (`qc_constructs.fa`), wild-type adjacent-exon cognate mates (`validation_mates.tsv`), untailed/outer GSP-RT primer tables (`rt_primers.tsv`), `junctions.tsv`, `uncovered_junctions.tsv`, `controls.tsv`, and `expected_products.fa`.
- **Unified single-command pipeline (`nano-pcr design --mode dna|rna|both`, `src/nano_pcr/unified.py`):**
  - Built-in `dna`, `rna`, and combined `both` modes in one unified CLI and `settings.ini` (`1 DNA + 1 RNA` pool default, optional `--umi yes|no` defaulting to `no`, unified `<prefix>.combined_order.tsv`, `<prefix>.combined_expected_products.fa`, and `<prefix>.combined_report.txt`).
- **Independent RNA verifier & test suites:** Zero-shared-code `tools/verify_rna_design.py` checking 10 clinical and mathematical invariants, plus `tests/test_rna.py` and `tests/test_unified.py`.

### Clinical / Panel Impact
- Enables 1-tube (or conflict-split 2-tube) Nanopore multiplex cDNA fusion and PTD (*PAX5*-PTD, *KMT2A*-PTD) panel design alongside genomic DNA panels in a single unified pipeline, with Proof-of-Concept subset ordering and carryover-safe synthetic primer verification constructs.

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
