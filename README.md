# TranslatorX/Y

## TranslatorX

### Online

TranslatorX server : [http://161.111.160.230/index_v5.html](http://161.111.160.230/index_v5.html)

Nucleotide sequence alignment and alignment cleaning based on amino acid information.

Powered by **ReadSeq**, **GBlocks**, **Jalview**, **Muscle**, **Clustalw**, **MAFFT**, **T-Coffee** and **PRank**

### Perl Script
[Download local version of TranslatorX](http://161.111.160.230/cgi-bin/translatorx_vLocal.pl)

### Citation

Abascal F, Zardoya R, Telford MJ (2010)
**TranslatorX server: multiple alignment of nucleotide sequences guided by amino acid informations**
_Nucleic Acids Research_

## TranslatorX_updates (Nicolas FERNANDEZ NUÑEZ - 2026)

### Features :

- **Enhanced Portability**: Removed hardcoded absolute paths for aligners _(e.g., MAFFT, T-Coffee)_. The script now dynamically relies on the system's environment $PATH.
- **Input Sanitization**: Automatically strips pre-existing gaps _(- or .)_ from input sequences to prevent reading-frame calculation crashes and translation errors.
- **Explicit Aligner Selection**: The -p argument now robustly accepts full program names _(e.g., mafft, muscle, clustalw)_ case-insensitively, fixing the original single-letter regex bug.


## TranslatorY (python version - Nicolas FERNANDEZ NUÑEZ - 2026)

### Features

- **Biopython Core**: Leverages Biopython's native NCBI codon tables, replacing hundreds of lines of hardcoded translation dictionaries for improved accuracy and speed.
- **Modern CLI (argparse)**: Implements a standard, user-friendly command-line interface with comprehensive help menus and error handling.
- **Reproducible Environment**: Will include a Conda environment.yaml file to effortlessly deploy the script and all its external dependencies (MAFFT, Muscle, etc.) in a single command.
- **Interactive HTML Reports**: Replaces deprecated and blocked Java Applets with a lightweight, secure JavaScript library (MSAViewer) for seamless, browser-based alignment visualization.
- **Modular Architecture**: Drastically reduces code complexity (from ~900 lines of Perl to ~150 lines of Python), making future contributions and debugging a breeze.
