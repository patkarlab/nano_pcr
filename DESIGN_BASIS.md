# Where each part of panelprimer comes from

panelprimer was built on published software for multiplex primer design. This note says, part by part, which published tool or paper each part follows, how closely, and what was added because no published tool offered it. Where the code of a published tool is open, the code was read as well as the paper. References are at the end.

## The problem no single published tool solves

The tool has to take a BED file of human targets and a genome, give amplicons of one chosen size anywhere from 500 bases to 5 kilobases, keep primers specific in the whole human genome and off common variants, and keep primer dimers low in pools of hundreds of primers. NGS-PrimerPlex has the right inputs and knows the human genome, but was built for amplicons of about 100 bases and pools of a few dozen pairs. primalscheme3 and Olivar give uniform tiled amplicons for nanopore sequencing, but work on small reference sequences and not on a human genome with a BED file. SADDLE optimises the dimer burden of a whole pool, but checks neither specificity nor variants and its design code is not public. panelprimer joins these parts.

## Reading targets and planning amplicons

Covering a long target by overlapping amplicons that alternate between two pools is the scheme of the ARTIC tiled amplicon protocols (Quick and colleagues) and of primalscheme3 and Olivar. Holding every amplicon within a narrow window around one size follows the panel mode of primalscheme3, which holds amplicons within ten percent of a chosen size, and the rule in MPD that amplicons in one pool must be of similar length so that short products do not outcompete long ones. Hi-Plex is the earliest precedent for building the design around product size.

Added here: targets that fit into one amplicon together are joined; neighbouring amplicons form chains that take turns in the pools, with zones for the primers limited so that amplicons sharing a pool can never overlap; the room kept for primers grows with the amplicon size; a target that leaves no room for good primers gets one amplicon more; and an amplicon that turns out not to be needed once the primers are known, because its target bases lie in enough other amplicons, is left out.

Increased tiling, in which every base of a chosen region lies in two, three or more different amplicons, is not offered by any of the published primer design tools examined. The idea is taken from the tiling density of capture probe designs. The construction is new: amplicons of full length shifted by one step, so that the amplicons covering one base are staggered and have different primers. Such amplicons are fixed in place, so the tool tries four placements of each densely tiled region and keeps the one whose worst amplicon has the most usable primers. Because overlapping amplicons cannot share a tube, the tool also works out the smallest number of pools that keeps them apart.

## Candidate primers

For every possible 3' end, one candidate is made, with its length chosen so that all primers are equally stable. This is the method of the primer generator in Olivar (file design.py, class primer_generator), which lengthens each primer until its binding free energy at the annealing temperature reaches a set value, and of the candidate generation step of SADDLE. panelprimer uses the melting temperature calculated by primer3 as its measure of stability, where Olivar uses the free energy of the stacked base pairs.

The filters on G and C content, runs of one base, simple repeats, hairpins and self-dimers are the usual ones of Primer3-based tools such as NGS-PrimerPlex and MPD. Olivar filters on G and C content and on sequence complexity. The three sets of limits, strict and two relaxed, used only where the strict set gives too few primers, were added here.

## Common variants

Keeping primers off positions that vary in the population follows Olivar, whose risk score for each base includes variant frequency and which can reject candidates with a variant in the last five bases; NGS-PrimerPlex, which excludes primers over dbSNP variants above a chosen allele frequency; and MPD. NGS-PrimerPlex showed the cost of leaving this out: the amplicons that varied most between samples were those with variants under their primers. panelprimer reads allele frequencies from a small extract of gnomAD around the targets, uses the highest of the overall, the highest-group and the South Asian frequency, rejects strict primers over any variant at or above 1 percent, and penalises variants near the 3' end more.

## Specificity in the whole genome

Searching every candidate primer against the genome with the Burrows-Wheeler Aligner, and judging a second binding site by its 3' end, follows NGS-PrimerPlex. MPD penalises primers whose 3' end is not unique in the genome, and multiPrime screens the last nine bases of each primer against the host genome. multiply, Ultiplex and CREPE do the corresponding search with BLAST or in-silico amplification, and predict products between primers of different targets, which panelprimer also does. The search runs inside Python through the pybwa library, as in the prymer library of Fulcrum Genomics.

Added here: a quick first search that sets aside primers lying in repeats; a number of allowed mismatches that depends on primer length; a rough strength for each binding site from the fraction of mismatched bases and their distance from the 3' end; counting only near-perfect sites against a primer while using all sites to predict unintended products; a further search where repeats leave few specific primers; and the use of the exclusion list of the Genome Reference Consortium for the false duplications in hg38. The strengths are working assumptions and have not been measured.

## Choosing the primers of a pool together

Choosing one primer pair per amplicon so that the pool as a whole has the lowest dimer burden, by simulated annealing in which one amplicon changes its pair at each step, is SADDLE. Olivar contains an open implementation of it (function optimize in tiling_helper.py), which adds to the dimer loss a badness of each single primer; multiply likewise minimises a combined cost of dimers, off-target sites and variants. panelprimer follows that pattern: its cost is the dimer burden of every pool, the quality of the chosen pairs, and unintended products between primers that share a pool.

The differences from Olivar are in the search, not in the principle. Olivar lowers the temperature linearly to zero and recalculates the loss of the whole pool at each step. panelprimer keeps the loss in tables that are updated when one primer changes, which is what the SADDLE paper describes, lowers the temperature geometrically, repeats the search from several starting points, finishes with a pass that tries every alternative for every amplicon, and can also move a chain of amplicons from one pool to another.

## The dimer score

SADDLE estimates the dimer burden by counting stretches in one primer that are reverse-complementary to a stretch in another, weighted by length and by G and C content, and discounted by distance from the 3' ends. Two forms of this score are available, chosen with the setting `dimer_score`.

`formula` is Equation 2 of the SADDLE paper taken literally: every complementary stretch of 4 to 8 bases counts with weight 2 to the power of its length plus its number of G and C bases, divided by its distance from the 3' end of each primer plus one.

`olivar` is the form in the Olivar source code (function PrimerSetBadnessFast in design.py, version 1.3.3), written by one of the authors of SADDLE. It is stricter about what counts: a stretch of 4, 5 or 6 bases counts only if it lies exactly at the 3' end of one of the two primers, stretches of 7 and 8 bases count anywhere, and length carries fixed weights of 1, 4, 20, 100 and 500.

The `olivar` form in panelprimer was checked against the Olivar function itself. On 200 random pools of up to 30 primers the two agreed to within one part in a thousand million million, and the tests of panelprimer contain values produced by the Olivar function.

The two forms were compared on the 51-gene test panel, whose plan at that stage of development had 422 amplicons, from the same candidates and the same starting choice, with the weight of the dimer term set so that both runs ended with primers of the same quality. Each form does best by its own measure. Measured with the Olivar function, optimising the `formula` form lowered the dimer burden by 84 percent and optimising the `olivar` form by 89 percent. Measured with nearest-neighbour thermodynamics, which neither form uses, the `formula` form left fewer interactions that pair a 3' end: 1,422 at minus 5 kilocalories per mole or below against 2,323, and 26 at minus 8 or below against 48, from 4,356 and 206 at the start. `formula` is therefore the default. Neither comparison is with sequencing data, which is the test that counts; after a first run the choice should be revisited.

## The thermodynamic check

After the pool-level choice, every ordered pair of primers in a pool is examined with the nearest-neighbour model (the end stability calculation of primer3), and primers in strong 3' interactions are replaced. Judging dimers by a free-energy threshold is what NGS-PrimerPlex does pair by pair, and PrimerROC showed that a free-energy threshold predicts dimers well. In panelprimer this is a second line after the SADDLE optimisation, not the main method. The thresholds of minus 8 and minus 5 kilocalories per mole were chosen from the distribution seen in the test panels and are not calibrated against sequencing data.

## Tails and unique molecular identifiers

Including tail sequences in the dimer calculations follows NGS-PrimerPlex, which checks the structures that adapter tails create, and multiply, which adds the tails of Oxford Nanopore barcoding primers. Gimpel and colleagues found that self-priming next to adapter sequences is the main cause of poorly amplifying templates, which is why the 3' end of every candidate is examined against the tails.

With `umi = yes` each primer is ordered as universal tail, identifier, target-specific part. The default tails and the default identifier pattern are those in the configuration of the Oxford Nanopore pipeline pipeline-umi-amplicon: forward tail GTATCGTGTAGAGACTGCGTAGG, reverse tail AGTGATCGAGTCAGTGCGAGTG, identifier TTTVVVVTTVVVVTTVVVVTTVVVVTTT, where V stands for A, C or G. All three can be changed in the settings. None of the published design tools examined handles identifiers; the treatment here is new. Positions that differ from molecule to molecule are left out of the dimer score, the fixed parts are kept at their true distance from the 3' end, and candidates whose 3' end pairs with a universal tail are rejected, more strictly than for a single other primer because every primer of one direction carries the tail.

## Not taken from the published tools

Degenerate primers for diverse templates, which are the purpose of PMPrimer and multiPrime, are outside the brief. The risk score for each base that Olivar uses to decide where tiled amplicons begin and end has not been built in. panelprimer places the tiles of a long target by geometry and then searches for primers, which is a weakness where the ends of a tile fall in a long repeat; only for densely tiled regions does it compare a few placements. Placing every tile by such a risk score is the most useful thing still to take from Olivar. Calibrating the dimer score against the laboratory's own sequencing data, as the authors of multiPrime did, remains to be done after a first run.

Two newer methods for choosing the primers of a pool were not used, for different reasons. DIMPLE (Pinto and colleagues, preprint) builds a pool by adding primers one at a time under a hashed dimer score and reports pools of about a thousand primer pairs. Its code is offered on request only and it is presented as the technology of a company, so there was nothing to build on or to check against. PRISM (Chen and colleagues) is open. It uses the dimer score of Olivar with changed parameters and replaces simulated annealing by a local search with a guaranteed approximation bound. Its program tiles a genome sequence in blocks and has no target file, no check against the human genome, no variants and no pools, so it could not be used as it stands; its published evidence is lower dimer scores on viral genomes by calculation, where the annealing of SADDLE has laboratory evidence; and its guarantee holds for its own objective, not for a cost with further terms such as the one used here. Its search was not tested on this problem. Whether a local search of that kind finds a lower dimer burden than annealing from the same candidates is an open question that can be answered by trying it.

## RNA fusion transcripts and partial tandem duplications (`nano_pcr.rna`)

Unlike genomic DNA tiling, a fusion transcript panel joins one primer in a promiscuous 5' or 3' hub (*KMT2A*, *NUP98*, *ABL1*, *ABL2*, *PDGFRA*, *PDGFRB*, *PAX5*, *ETV6*, *TCF3*, *ZNF384*, *MEF2D*, *NUTM1*) with primers across dozens of partner genes and exon breakpoints on spliced complementary DNA.

The decoupled stepped-anchor planner (`rna/model.py`), dual spliced-transcriptome + genome BWA specificity search with hard Wild-Type Exclusion (`rna/specificity.py`), single-tube-first conflict-graph colouring (`rna/optimize.py`), and carryover-safe non-human-stuffer T7 synthetic QC minigenes (`rna/qc.py`) were designed specifically for `nano_pcr`. They support three biological junction geometries: canonical exon-to-exon joins (with automatic asymmetric offset shifting for short 5' UTR exons such as *P2RY8::CRLF2* and *STIL::TAL1*), intra-exonic breakpoint zones with cryptic intronic pseudoexons (*FIP1L1::PDGFRA* exon 12), and intragenic partial tandem duplications (*KMT2A*-PTD and *PAX5*-PTD / *PAX5* iAmp exons 2-5 and 2-7) whose primers are held strictly divergent on linear wild-type mRNA so they coexist in one PCR tube. Curated junctions draw on WHO-HAEM5, ICC 2022, the 2023 *KMT2A* recombinome (Meyer and colleagues), *NARASIMHA* (Patkar and colleagues, *Blood Cancer Journal* 2020), *NUP98* rearrangements (Michmerhuizen and colleagues), Ph-like ALL kinase reviews, and B-ALL *PAX5alt*/*PAX5amp* cohorts (Schwab and colleagues; Gu and colleagues).

## Licences

primer3 and the Burrows-Wheeler Aligner, on which panelprimer depends, and Olivar, NGS-PrimerPlex and primalscheme3, whose methods it follows, carry the GNU General Public License. No code was copied from any of them; the methods were written again. The SADDLE paper declares a patent application on its algorithm. These points matter if the software or a panel designed with it is distributed or sold.

## References

Xie NG and colleagues. Designing highly multiplex PCR primer sets with Simulated Annealing Design using Dimer Likelihood Estimation (SADDLE). Nature Communications 2022. https://doi.org/10.1038/s41467-022-29500-4

Wang MX and colleagues. Olivar: towards automated variant aware primer design for multiplex tiled amplicon sequencing of pathogens. Nature Communications 2024. https://doi.org/10.1038/s41467-024-49957-9 Code: https://github.com/treangenlab/Olivar

Kechin A and colleagues. NGS-PrimerPlex: High-throughput primer design for multiplex polymerase chain reactions. PLoS Computational Biology 2020. https://doi.org/10.1371/journal.pcbi.1008468 Code: https://github.com/aakechin/NGS-PrimerPlex

Wingo TS, Kotlar A, Cutler DJ. MPD: multiplex primer design for next-generation targeted sequencing. BMC Bioinformatics 2017. https://doi.org/10.1186/s12859-016-1453-3

Xia H and colleagues. MultiPrime: A reliable and efficient tool for targeted next-generation sequencing. iMeta 2023. https://doi.org/10.1002/imt2.143

Yang L and colleagues. A tool to automatically design multiplex PCR primer pairs for specific targets using diverse templates. Scientific Reports 2023. https://doi.org/10.1038/s41598-023-43825-0

Quick J and colleagues. Multiplex PCR method for MinION and Illumina sequencing of Zika and other virus genomes directly from clinical samples. Nature Protocols 2017. https://doi.org/10.1038/nprot.2017.066 Code: https://github.com/artic-network/primalscheme3

de Cesare M and colleagues. Flexible and cost-effective genomic surveillance of P. falciparum malaria with targeted nanopore sequencing. Nature Communications 2024. https://doi.org/10.1038/s41467-024-45688-z Code: https://github.com/JasonAHendry/multiply

Yuan J and colleagues. The web-based multiplex PCR primer design software Ultiplex and the associated experimental workflow: up to 100-plex multiplicity. BMC Genomics 2021. https://doi.org/10.1186/s12864-021-08149-1

Nguyen-Dumont T and colleagues. A high-plex PCR approach for massively parallel sequencing. BioTechniques 2013. https://doi.org/10.2144/000114052

Johnston AD and colleagues. PrimerROC: accurate condition-independent dimer prediction using ROC analysis. Scientific Reports 2019. https://doi.org/10.1038/s41598-018-36612-9

Gimpel AL and colleagues. Predicting sequence-specific amplification efficiency in multi-template PCR with deep learning. Nature Communications 2025. https://doi.org/10.1038/s41467-025-64221-4

Pitsch JW and colleagues. CREPE (CREate Primers and Evaluate): A Computational Tool for Large-Scale Primer Design and Specificity Analysis. Genes 2025. https://doi.org/10.3390/genes16091062

Chen Y and colleagues. Primer design through submodular function estimation (PRISM). Bioinformatics 2026. https://doi.org/10.1093/bioinformatics/btag478 Code: https://github.com/William-A-Wang/PRISM

Pinto A and colleagues. Scaling Multiplex qPCR Primer Design to 1000-plex using the Degenerate Incomplete Multiplex Primer List Extension (DIMPLE) Algorithm. bioRxiv 2026. https://doi.org/10.64898/2026.04.17.719221

Oxford Nanopore Technologies. pipeline-umi-amplicon. https://github.com/nanoporetech/pipeline-umi-amplicon

Fulcrum Genomics. prymer and pybwa. https://github.com/fulcrumgenomics/prymer and https://pypi.org/project/pybwa/
