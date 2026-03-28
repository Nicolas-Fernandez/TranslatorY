# TranslatorY
## TranslatorY - pYthon successor to TranslatorX.
### Multiple alignment of nucleotide sequences guided by amino acid translations.

## *TranslatorY* _(python version - Nicolas FERNANDEZ NUÑEZ - 2026)_

### ~ Instalation

```shell
# Create a new conda environment containing TranslatorY and dependencies
conda create -n translatory -c conda-forge -c bioconda translatory --yes

# Activate the environment
conda activate translatory

# Display the help menu and verify the version
translatory --help
```

### ~ Usage

```shell
usage: 
  translatory [-h] -i INPUT [-o OUTPUT] [-p {muscle,mafft,clustalw,t_coffee,prank}] [-c CODE] [-g] [-b]

TranslatorY - pYthon successor to TranslatorX.
Multiple alignment of nucleotide sequences guided by amino acid translations.

options:
  -h, --help            show this help message and exit
  -v, --version         show program's version number and exit
  -i, --input INPUT     Input nucleotide FASTA file
  -o, --output OUTPUT   Output files prefix
  -p, --program {muscle,mafft,clustalw,t_coffee,prank}
                        Alignment program
  -c, --code CODE       Genetic code table number (default: 1)
  -g, --guess           Guess best reading frame to minimize stop codons
  -b, --gblocks         Apply Gblocks to clean the alignment

Available genetic codes (-c):
  1   Standard
  2   Vertebrate Mitochondrial
  3   Yeast Mitochondrial
  4   Mold, Protozoan, Coelenterate Mito; Mycoplasma; Spiroplasma
  5   Invertebrate Mitochondrial
  6   Ciliate, Dasycladacean, Hexamita Nuclear
  9   Echinoderm, Flatworm Mitochondrial
  10  Euplotid Nuclear
  11  Bacterial and Plant Plastid
  12  Alternative Yeast Nuclear
  13  Ascidian Mitochondrial
  14  Alternative Flatworm Mitochondrial
  15  Blepharisma Macronuclear
  16  Chlorophycean Mitochondrial
  21  Trematode Mitochondrial
  22  Scenedesmus obliquus Mitochondrial
  23  Thraustochytrium Mitochondrial
  100 Ancestral Arthropod Mitochondrial Code (AGG=K)
  101 Hemichordate Mitochondrial
```

### ~ Features

- **Biopython Core**: Leverages Biopython's native NCBI codon tables, replacing hundreds of lines of hardcoded translation dictionaries for improved accuracy and speed.
- **Modern CLI (argparse)**: Implements a standard, user-friendly command-line interface with comprehensive help menus and error handling.
- **Reproducible Environment**: Will include a Conda environment.yaml file to effortlessly deploy the script and all its external dependencies (MAFFT, Muscle, etc.) in a single command.
- **Interactive HTML Reports**: Replaces deprecated and blocked Java Applets with a lightweight, secure JavaScript library (MSAViewer) for seamless, browser-based alignment visualization.
- **Modular Architecture**: Drastically reduces code complexity (from ~900 lines of Perl to ~150 lines of Python), making future contributions and debugging a breeze.


## TranslatorX _(perl version - Federico ABASCAL - 2010)_

### Online

TranslatorX server : [http://161.111.160.230/index_v5.html](http://161.111.160.230/index_v5.html)

Nucleotide sequence alignment and alignment cleaning based on amino acid information.

Powered by **ReadSeq**, **GBlocks**, **Jalview**, **Muscle**, **Clustalw**, **MAFFT**, **T-Coffee** and **PRank**

### Perl Script _(vLocal)_
[Download local version of TranslatorX](http://161.111.160.230/cgi-bin/translatorx_vLocal.pl)

### Citation

Abascal F, Zardoya R, Telford MJ (2010)
**TranslatorX server: multiple alignment of nucleotide sequences guided by amino acid informations**
_Nucleic Acids Research_

## TranslatorX - updates _(perl version - Nicolas FERNANDEZ NUÑEZ - 2026)_

### Features :

- **Enhanced Portability**: Removed hardcoded absolute paths for aligners _(e.g., MAFFT, T-Coffee)_. The script now dynamically relies on the system's environment $PATH.
- **Input Sanitization**: Automatically strips pre-existing gaps _(- or .)_ from input sequences to prevent reading-frame calculation crashes and translation errors.
- **Explicit Aligner Selection**: The -p argument now robustly accepts full program names _(e.g., mafft, muscle, clustalw)_ case-insensitively, fixing the original single-letter regex bug.
