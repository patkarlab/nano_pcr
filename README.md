# nano_pcr

`nano_pcr` is a unified multiplex polymerase chain reaction primer design pipeline for clinical genomic DNA and complementary-DNA (RNA fusion & partial tandem duplication) amplicon sequencing on Oxford Nanopore instruments. It is organised into shared core utilities (`nano_pcr.core`), a genomic DNA module (`nano_pcr.dna`, formerly `panelprimer`), an RNA fusion-transcript & PTD module (`nano_pcr.rna`), and a single top-level unified pipeline (`nano-pcr design --mode dna|rna|both`).

For genomic DNA panels (`--mode dna`), you give it a BED file of targets and a reference genome. For RNA fusion and partial tandem duplication panels (`--mode rna`), it uses a bundled curated haematological malignancy catalog (`fusions.tsv`, `transcripts.tsv`, `controls.tsv` — or a Proof-of-Concept subset selected with `--select`) together with a RefSeq/GENCODE GFF3/GTF annotation and genome FASTA. In unified mode (`--mode both`), a single run designs `1 DNA pool + 1 RNA pool` (adding a second pool only when overlapping DNA tiles or wild-type transcript conflicts require it) and writes a combined oligo order sheet (`<prefix>.combined_order.tsv`), reference FASTA, and report.

It is built on published software for multiplex primer design: the pool-level optimisation of SADDLE as implemented in Olivar, the tiling in alternating pools of primalscheme and Olivar, and the genome-wide specificity and variant checks of NGS-PrimerPlex and MPD. The file `DESIGN_BASIS.md` says for each part of the tool which published tool it follows and what was added.

This is version 0.2.7 (`0.y.z` pre-production series; `1.0.0` is reserved for bench-validated clinical production). Every DNA and RNA design can be checked with independent scripts (`tools/verify_dna_design.py` and `tools/verify_rna_design.py`) that share zero code with `nano_pcr`.

## Unified pipeline (`DNA`, `RNA`, or `both` in one command)

Design the **initial 29-gene clinical DNA panel** (`2027 ELN-IC` + `2027 ELN-LI` + AML/MDS/MPN: `126–127` amplicons / `252–254` untailed primers in `2` DNA pools at `3,000 bp` for ONT Native Barcoding Kit V14 `SQK-NBD114.24`), verify, and export vendor-ready 96-well plate CSV/Excel sheets:

    nano-pcr dna fetch-variants --targets examples/dna_initial_29genes/dna_29genes_targets.bed --amplicon-size 3000 --out examples/dna_initial_29genes/dna_29genes_variants.vcf.gz
    nano-pcr design examples/dna_initial_29genes/dna_29genes_settings.ini --genome /path/to/hg38.fa --bwa-index /path/to/hg38.fa --variants examples/dna_initial_29genes/dna_29genes_variants.vcf.gz
    nano-pcr dna verify examples/dna_initial_29genes/dna_29genes_output/heme_dna29 examples/dna_initial_29genes/dna_29genes_targets.bed /path/to/hg38.fa
    nano-pcr plate-order examples/dna_initial_29genes/dna_29genes_output/heme_dna29.order.tsv

Design a combined DNA + RNA panel (`examples/poc_combined/poc_settings.ini`, pre-configured with the 29 DNA genes via `select_dna` plus your chosen RNA fusions & PTDs at `500 bp`):

    nano-pcr design examples/poc_combined/poc_settings.ini --genome /path/to/hg38.fa --gff3 /path/to/GRCh38_latest_genomic.gff.gz --bwa-index /path/to/hg38.fa

Design a smaller Proof-of-Concept subset from both bundled catalogs without editing any BED or TSV files:

    nano-pcr design --mode both --select-dna "NPM1,FLT3,CEBPA,TP53,UBTF,ASXL1,JAK2,CALR,PAX5,NT5C2" --select "BCR::ABL1,KMT2A::AFF1,FIP1L1::PDGFRA,PAX5-PTD,KMT2A-PTD" --gff3 /path/to/GRCh38_latest_genomic.gff.gz --genome /path/to/hg38.fa --bwa-index /path/to/hg38.fa --out poc_combined

Browse or validate the bundled curated DNA (`51` genes, `467` GRCh38 exon/splice intervals) and RNA (`148` transcripts, `151` fusion/PTD pairs) catalogs:

    nano-pcr list-dna-genes
    nano-pcr list-fusions --panel poc
    nano-pcr validate-fusions --gff3 /path/to/GRCh38_latest_genomic.gff.gz --genome /path/to/hg38.fa
    nano-pcr rna verify poc_rna/rna_panel /path/to/GRCh38_latest_genomic.gff.gz /path/to/hg38.fa

RNA outputs include `<prefix>.primers.tsv`, `<prefix>.order.tsv`, `<prefix>.junctions.tsv` (primary `300-700 bp` and stepped `150-1200 bp` products), `<prefix>.uncovered_junctions.tsv`, `<prefix>.expected_products.fa`, `<prefix>.controls.tsv` (intron-spanning *GUSB* and *TBP* controls), `<prefix>.rt_primers.tsv` (untailed 3' reverse primers for optional gene-specific RT), `<prefix>.qc_constructs.fa` (concatenated T7-IVT synthetic minigenes with a non-human stuffer to verify 100% of primers at the bench with zero patient carryover risk), and `<prefix>.validation_mates.tsv` (wild-type cognate primers for UHRR/normal-marrow qualification).

## The four inputs (`nano-pcr dna` / `--mode dna`)

A BED file of targets: chromosome, start, end and, optionally, a name in the fourth column.

An amplicon size, anywhere from 500 to 5,000 bases. Every amplicon is held within ten percent of it.

Unique molecular identifiers, yes or no. With yes, every primer is ordered with a universal tail and an identifier in front of its target-specific part.

Increased tiling for chosen regions. Ordinary tiling is 1-fold: every target base lies in at least one amplicon. With 2-fold tiling every base of the region lies in two different amplicons with different primers, with 3-fold in three, and so on.

All four can be given on the command line:

    nano-pcr dna design --targets panel.bed --genome hg38.fa --bwa-index hg38.fa --variants panel_variants.vcf.gz --amplicon-size 1000 --umi yes --tiling 'FLT3*=3' --tiling 'TP53*=2' --out my_panel

or in a settings file, which also holds every other option:

    nano-pcr dna example-settings > settings.ini
    nano-pcr dna design settings.ini

Anything given on the command line overrides the settings file.

## What you need

Python 3.10 or later, and three Python packages: primer3-py, pysam and pybwa.

A reference genome in FASTA format with its index (the .fai file).

Recommended: a BWA index of the same genome, for the genome-wide specificity check. This is the index made by `bwa index` (files ending in .amb, .ann, .bwt, .pac and .sa). The index made by bwa-mem2 has a different format and cannot be used. The search holds the index in memory, which takes about 5.6 gigabytes for the human genome, so the machine needs 8 gigabytes or more.

Recommended: a file of population variant frequencies, so that primers are kept off common variants.

## Installing

On a machine with internet access:

    python3 -m pip install .

On a server without internet access, download the dependency wheels on any machine that has internet access. This works from a Mac for a Linux server. Give the Python version of the server (find it with `python3 --version` on the server):

    python3 -m pip download --only-binary=:all: --platform manylinux2014_x86_64 --platform manylinux_2_28_x86_64 --python-version 3.11 --implementation cp -d wheels setuptools wheel primer3-py pysam pybwa

Copy the `wheels` folder and the `nano_pcr` repository to the server and install:

    python3 -m pip install --no-build-isolation --no-index --find-links wheels .
    nano-pcr --version

## Reference data

Genome. Any FASTA file with a .fai index. If the index is missing, create it once with `samtools faidx genome.fa`. If the file marks repeats in lower case, strict primers avoid them.

BWA index. If you already align short reads with BWA, point the tool at that index. Otherwise build it once with `bwa index genome.fa`, which takes about an hour for the human genome. The Python bindings also need a sequence dictionary next to the index. `nano_pcr` writes it on the first run if it is missing, which needs write permission in that folder once. If the folder is read-only, the error message gives the `samtools dict` command to run instead. The first run after the machine has started is slower, because the index has to be read from disk.

Variant frequencies. The public gnomAD files are hundreds of gigabytes, far too large to copy to a server. The command below reads only the regions around your targets and writes a small file. Run it on a machine with internet access, then copy the two files it writes (the .vcf.gz file and its .tbi index) to the server:

    nano-pcr dna fetch-variants --targets targets.bed --out panel_variants.vcf.gz

For 400 targets this takes about a minute and gives a file of about 350 kilobytes. It reads gnomAD version 4.1 genomes on hg38 and keeps three fields: AF (all samples), AF_grpmax (the highest frequency in any ancestry group) and AF_sas (South Asian). For amplicons longer than about 1,500 bases, pass `--amplicon-size` or raise `--flank` so that the file reaches as far as the primers can lie. Any other variant file that is compressed with bgzip and indexed with tabix also works; name its frequency fields in the settings.

Problem regions of hg38. The Genome Reference Consortium lists regions of hg38 that are contamination or false duplications (such as the false copy of U2AF1 on chromosome 21p), and primary UCSC hg38 FASTAs also carry unmasked copies of the X-chromosome pseudoautosomal regions (`PAR1` and `PAR2`) on chromosome Y. `nano_pcr` ignores alternate/fix haplotype contigs (`_alt`, `_fix`) automatically and, on hg38, ignores the regions in `src/nano_pcr/core/resources/GRCh38_GRC_exclusions.bed` (including `chrY` `PAR1`/`PAR2`). A file of your own given as `ignore_regions` replaces that BED list.

## Targets

The target file is in BED format. The part of the name before the first vertical bar, colon or space is used to name the amplicons, so a name such as `FLT3|exons14-15` gives amplicons called FLT3_1, FLT3_2 and so on, numbered along the chromosome.

Targets that fit into one amplicon together are covered by one amplicon, with primers kept at least `primer_margin` bases (15 by default) outside the target. A target too long for one amplicon is covered by overlapping amplicons: the outer primers at the two ends of the region stay at least `primer_margin` bases outside the target, while internal primers of individual tiles lie inside the target and are covered by the inserts of neighbouring tiles. Longer amplicons therefore need fewer primers: the plan for the 51-gene test panel has 417 amplicons at 600 bases, 356 at 1,000, 283 at 2,000 and 202 at 5,000.

## Amplicon size

`--amplicon-size`, or `amplicon_size` in the settings, sets the wanted size from 500 to 5,000 bases, and `size_tolerance` the allowed deviation (0.10 by default, which gives 540 to 660 for 600). The size counts the genomic sequence from the first base of one primer to the last base of the other; tails and identifiers add to the length of the product.

Long amplicons place their primers in introns, where repeats are common, so the room in which primers are sought grows with the amplicon size. For amplicons of several kilobases the melting temperature window of the primers should be set to suit the long-range polymerase in use (`tm_min`, `tm_opt`, `tm_max`).

## Increased tiling

Give a fold for all targets with `--tiling 2`, or for chosen targets by name pattern with `--tiling 'FLT3*=3'` (the star stands for anything). In a settings file the same goes into a `[tiling]` section. A single target can also carry the tag `tiling=3` in its name in the BED file, for example `FLT3|exons14-15|tiling=3`.

Amplicons that overlap cannot share a tube, because the inner primers of two overlapping amplicons make a short product that takes over the reaction. Increased tiling therefore needs more pools. Starting from `pools` in the settings, the planner raises the pool count until overlapping amplicons in every chain have room for their primers without sharing a pool, and reports the number used; because chains are assigned greedily, complex multi-fold tilings may occasionally use one pool more than the theoretical minimum.

The amplicons that cover one base are shifted against each other by about the amplicon length divided by the fold, and primers whose 3' ends overlap across amplicons are avoided, so a single variant under one primer cannot remove all the amplicons that cover a base.

## Unique molecular identifiers

With `--umi yes`, or `umi = yes` in the settings, every primer is ordered as universal tail, then identifier, then target-specific part. The defaults are those of the Oxford Nanopore pipeline pipeline-umi-amplicon: forward tail GTATCGTGTAGAGACTGCGTAGG, reverse tail AGTGATCGAGTCAGTGCGAGTG, and the identifier TTTVVVVTTVVVVTTVVVVTTVVVVTTT on both primers, in which V stands for A, C or G. Change them with `tail_forward`, `tail_reverse`, `umi_forward` and `umi_reverse`.

The fixed parts of the tail and identifier take part in all dimer calculations. The positions that differ from molecule to molecule are left out. A candidate primer whose 3' end pairs with a universal tail is rejected, because every primer of one direction carries that tail.

Tails without identifiers (for example the tails of barcoding primers) are added with `tail_forward` and `tail_reverse` alone.

## What comes out

All files are written to the output folder with the chosen prefix.

`report.txt` is the summary to read first: how many amplicons were designed, the number of pools, coverage of the targets, the tiling reached, the effect of the optimisation, and the items to look at before ordering.

`primers.tsv` has one line per primer with its pool, target-specific sequence, the complete sequence to order, melting temperature, position, the highest variant frequency under it, its near-perfect binding sites elsewhere in the genome, and the free energy of its 3' end against the tails. The column `tier` records the limits under which the primer was designed: 0 for the strict limits in the settings, 1 and 2 for the two relaxed sets.

`order.tsv` has the name, the sequence to order and the pool of each primer.

`amplicons.tsv` has one line per amplicon with its pool, position, size, base composition, the tiling asked for its region, the targets it covers and any notes.

`primer.bed`, `amplicon.bed` and `insert.bed` are coordinate files for genome browsers and for primer trimming during analysis. The insert is the amplicon without its primers.

`coverage.tsv` lists, for every target, how many of its bases lie between the primers of at least one amplicon, any stretch that does not, the tiling asked for, and the smallest number of amplicons that cover any of its bases.

`failed.tsv` lists amplicons that could not be designed, with the reason.

`interactions.tsv` lists the strongest interactions that pair the 3' end of one primer with another primer of the same pool, or with a tail, by nearest-neighbour thermodynamics.

`products.tsv` lists unintended products that primers sharing a pool could form: off-target products elsewhere in the genome, and longer products between neighbouring amplicons.

`settings.txt` and `log` record the settings used and the progress of the run.

## Checking a design independently

The script `tools/verify_dna_design.py` (also runnable via `nano-pcr dna verify`) uses none of the `nano_pcr` code. It reads the output tables, the target file and the genome, and checks by plain text comparison that every primer is the genome sequence at its stated position, that every primer occurs exactly once in the whole genome, that no two amplicons of one pool overlap, that no primer is used twice, that every target base lies in as many amplicons as were asked for, that every amplicon holds at least one target base, and that the tails are the same on every primer:

    nano-pcr dna verify my_panel/panel targets.bed genome.fa

With the package pyahocorasick installed it takes one to two minutes for the human genome, whatever the size of the panel. Without it each primer is searched for separately, which is practical only for small panels.

Before ordering, it is also worth passing a sample of primer pairs through an in-silico polymerase chain reaction service such as the one in the UCSC Genome Browser, which uses a different search method again.

## A worked example

The folder `examples/dna_pilot` holds the targets, variant frequencies and settings of a seven-gene test panel (NPM1, FLT3, CEBPA, KIT, NRAS, KRAS and PTPN11 hotspots on hg38), and the main output files of that run in `examples/dna_pilot/expected_output`. Give the paths of your own hg38 genome and BWA index and compare what you get with the expected output:

    nano-pcr dna design examples/dna_pilot/pilot_settings.ini --genome /path/to/hg38.fa --bwa-index /path/to/hg38.fa

## Cautions

Melting temperatures are estimates from the nearest-neighbour model in primer3. The calculators of polymerase suppliers can give values several degrees different for the same primer. Settle the annealing temperature at the bench.

The strengths given to mismatched binding sites are working assumptions, not measurements. A proofreading polymerase can remove a mismatched 3' base, so a mismatch at the 3' end is treated as weakening priming, not as preventing it.

The dimer burden is a fast estimate that was validated by its authors with one polymerase. After the first sequencing run, compare the dimer reads you observe with `interactions.tsv`, and adjust the thresholds or replace primers accordingly.

Two amplicons of the same pool can lie within a few thousand bases of each other, and the outer primers of such a pair can make a longer product. These are listed in `products.tsv`. They are a reason to keep the extension time no longer than the amplicons need.

Amplicons with very high or very low G and C content are listed in the report. They often amplify poorly whatever the primers, and may need an additive or a separate reaction.

The tiles of a long target are placed by geometry. For amplicons of several kilobases the ends of a tile can fall in a long repeat, where no specific primer exists; such amplicons are reported as failed or as having a primer that binds elsewhere.

See `LICENSE` and `NOTICE` for licence and patent notes (`GPL-3.0-or-later`, primer3/BWA licences, and the SADDLE patent application declaration).

## Tests

    python3 -m pip install -e ".[dev]"
    python3 -m pytest tests
