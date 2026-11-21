# Changelog

All notable changes to `nano_pcr` are documented in this file.
Versioning follows [Semantic Versioning](https://semver.org/): versions `0.y.z` denote pre-production releases prior to wet-lab validation; `1.0.0` is reserved for the bench-validated clinical production release.

## [0.2.0] - 2026-11-21

### Added
- Initial repository structure for `nano_pcr` (`src/nano_pcr/{core,dna,rna}`), migrating `panelprimer` 0.2.0 into the genomic DNA module (`nano-pcr dna`) and extracting shared sequence, oligonucleotide, thermodynamic, dimer-scoring, variant, and BWA search utilities into `nano_pcr.core`.
- Command-line entry points `nano-pcr` and `nano_pcr` (`dna design`, `dna fetch-variants`, `dna example-settings`, `dna verify`).
- GitHub Actions continuous integration across Python 3.10, 3.11, 3.12, and 3.13 (`ruff` + `pytest`).
- `GPL-3.0-or-later` `LICENSE` and `NOTICE` documenting runtime library licences and the SADDLE patent disclosure.

### Clinical / Panel Impact
- Pure structural port of `panelprimer` 0.2.0: produces identical primer choices and output tables for existing DNA inputs.
