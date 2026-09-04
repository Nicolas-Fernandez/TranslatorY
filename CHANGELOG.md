# Changelog

All notable changes to this project will be documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- Comprehensive test suite (`pytest`) covering sequence cleaning, codon table registration, reading frame detection, back-translation, HTML reports, and end-to-end execution.
- Multi-OS continuous integration pipeline (`GitHub Actions`) testing against Linux and macOS across Python 3.9 through 3.12.
- Community guidelines and templates: `CONTRIBUTING.md`, bug report, and feature request issue templates.
- Repository status badges (CI, Bioconda version, downloads, license).

## [1.1.0] - 2026-03-28

### Added
- Implemented native `-v` / `--version` argument in the CLI using argparse version action.

### Fixed
- Added missing `run_exports` to the Conda `meta.yaml` to satisfy Bioconda linter requirements and ensure downstream pinning compatibility.

## [1.0.0] - 2026-03-26

### Added
- Complete rewrite of the original TranslatorX Perl script into a modern, single-file Python 3 pipeline.
- Native integration with Biopython for robust sequence parsing and translation using NCBI standard genetic codes.
- Support for custom historical genetic codes (100 for Ancestral Arthropod and 101 for Hemichordate).
- Direct embedding of alignments into a standalone, dependency-free HTML visual report.
- Dynamic PATH resolution for external aligners (MAFFT, MUSCLE, ClustalW, T-Coffee, Prank).
- Optional automated alignment cleaning using Gblocks (`-b` flag) with dynamic reading frame reconstruction.
- Safe directory path handling to prevent the accidental creation of hidden files.
