# Changelog

All notable changes to the CAS vs IHD Miami-plot analysis are documented in this file.

The format follows [Keep a Changelog 1.1.0](https://keepachangelog.com/en/1.1.0/).
The repository has no version tags, so all changes are listed under Unreleased.

## [Unreleased]

### Added

- Specification for the CAS (GRCh37, lifted to GRCh38) vs IHD (GRCh38) Miami plots in `spec/spec.md`.
- Genome build check (`task2/check_genome_build.py`). On chr21, CAS records agree with hg19 at 100% and with hg38 at 50.3% (chance 49.9%). IHD agrees with hg38 at 100% and with hg19 at 49.9%. This supports the build assumption in the spec.
- Miami plot code in `code/miami/` (I/O, shared x-axis layout, plotting) and first CAS vs IHD plots in `task2/`.
- Chromosome 9 and 19 liftOver chain plot (`task3/plot_chain.py`).
- hg19 to hg38 liftOver pipeline: `code/liftover_gwas.sh`, `code/gwas_to_bed.py`, `code/bed_to_gwas.py`. The CAS table lifts with 789,357 variants mapped and 372 unmapped.
- GRCh38 Miami plots for all chromosomes and chromosome 19 (`code/make_miami_grch38.py`).
- Gene-labelled Miami plot (`code/make_miami_annotated.py`) with greedy peak selection and nearest protein-coding gene from GENCODE v50 (`code/miami/annotate.py`).
- Unit tests for the conversion, layout and annotation code, using fictional fixtures (`tests/`).
- GitHub Actions workflow that runs the unit tests on push and pull request (`.github/workflows/tests.yml`).
- `AGENTS.md` making `spec/spec.md` the source of truth for intended behaviour.

### Changed

- The annotated plot script moved from `code/miami/` to `code/`.
- The Miami plot gained peak rings and staggered labels (`code/miami/plot.py`).
- `.gitignore` excludes `__pycache__/` and the derived task3 outputs (`task3/CAS_GRCh38.tsv.gz`, `task3/CAS_unmapped.bed`). Previously committed `.pyc` files were removed from Git.

### Fixed

- `code/bed_to_gwas.py` reads every column as text, so untouched values are written back exactly. Previously integer-valued text in float columns was rewritten (for example `128` became `128.0`).
