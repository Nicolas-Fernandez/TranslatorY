---
title: 'TranslatorY: A modern Python tool for multiple alignment of nucleotide sequences guided by amino acid translations'
tags:
  - Python
  - bioinformatics
  - sequence alignment
  - phylogenetics
  - genomics
authors:
  - name: Nicolas Fernandez
    orcid: 0000-0001-8490-3714
    affiliation: 1
  - name: Amandine Esteban
    orcid: 0000-0001-7161-4454
    affiliation: 1
  - name: Martine Peeter
    orcid: 0000-0001-6738-8730
    affiliation: 1
  - name: Ahidjo Ayouba
    orcid: 0000-0002-5081-1632
    affiliation: 1
affiliations:
 - name: TransVIHMI, Univ Montpellier, IRD, INSERM, Montpellier, France
   index: 1
date: 28 March 2026
bibliography: paper.bib
---

# Summary

Accurate multiple sequence alignments (MSAs) of protein-coding nucleotides are essential for downstream phylogenetic and evolutionary analyses. However, aligning nucleotide sequences directly often leads to the introduction of gaps that disrupt the reading frame, resulting in biologically meaningless alignments and false stop codons. 

`TranslatorY` is a lightweight, dependency-free Python command-line interface (CLI) that solves this problem by aligning nucleotide sequences based on their corresponding amino acid translations. The tool translates nucleotide sequences using standardized NCBI genetic codes, delegates the amino acid alignment to established high-performance external programs (e.g., MAFFT, MUSCLE), and subsequently maps the resulting gaps back to the original nucleotide sequences to preserve exact codon integrity.

# Statement of need

The methodology of translation-guided alignments is crucial for evolutionary biologists, as amino acid sequences are more conserved and easier to align accurately than raw nucleotides. This approach was highly popularized by `TranslatorX` [@Abascal:2010], a web server and local Perl script. 

While groundbreaking, the legacy local version of `TranslatorX` presents several modern engineering challenges: it relies on nearly 1,000 lines of complex Perl code, utilizes hardcoded absolute paths for external dependencies (making it brittle across different operating systems), includes deprecating visual Java applets for visualization, and requires manual management of translation dictionaries. 

Today's bioinformaticians require tools that seamlessly integrate into reproducible, automated workflows (like Snakemake or Nextflow) deployed on computing clusters. `TranslatorY` addresses this need by providing a fully modernized, robust, and easily installable Python 3 pipeline.

# State of the field

Several tools currently address the alignment of coding sequences. `MACSE` [@Ranwez:2011] is a powerful Java-based program that aligns coding sequences while allowing for frameshifts and stop codons. While highly accurate for pseudogenes or messy reads, `MACSE` can be computationally heavy and complex to integrate for standard, clean datasets. `PRANK` [@Loytynoja:2014] offers codon-aware evolutionary alignments but is notoriously slow on large datasets. 

Instead of building a new alignment algorithm from scratch, `TranslatorY` adopts a "wrapper" philosophy, standing on the shoulders of giants. It builds upon the original `TranslatorX` logic but modernizes the software ecosystem. Rather than contributing to the legacy Perl codebase, a complete rewrite was necessary to transition to the modern `Biopython` ecosystem and enable automated Conda distribution. `TranslatorY` fills the niche for a lightning-fast, lightweight, and easily deployable tool for researchers who already have their preferred standard aligners (MAFFT, MUSCLE) but need them to act in a codon-aware manner.

# Software design

`TranslatorY`'s architecture prioritizes portability, maintainability, and user experience:

* **Biopython Integration:** It leverages the `Biopython` library [@Cock:2009] to handle sequence parsing and translation natively. This replaces hundreds of lines of hardcoded dictionaries with robust calls to NCBI standard genetic codes (including custom historical tables like the Ancestral Arthropod code).
* **Dynamic Resolution & CLI:** Built with Python's `argparse`, it provides a standard interface. It automatically resolves paths for external aligners using the system's `$PATH`, eliminating the need for hardcoded directory structures.
* **Automated Cleaning:** It includes optional integration with `Gblocks` [@Castresana:2000] for automated alignment cleaning, featuring dynamic reading frame reconstruction to minimize stop codons.
* **Zero-Dependency Visualization:** It replaces deprecated Java Applets with a standalone HTML report generator. The interwoven amino acid and nucleotide alignments are rendered via lightweight HTML/CSS directly in any modern web browser.

# Research impact statement

`TranslatorY` demonstrates credible near-term significance by resolving deployment bottlenecks for translation-guided alignments. By natively packaging the software via the Bioconda channel [@Gruning:2018], `TranslatorY` and all its compiled dependencies (MAFFT, MUSCLE, T-Coffee, Gblocks) can be installed globally in a single command. 

This enables immediate integration into modern, large-scale comparative genomics pipelines. For example, `TranslatorY` is designed to be easily incorporated as a core module in automated virology workflows (such as GeVarLi), ensuring researchers can generate codon-aware alignments without manual intervention or dependency conflicts across high-performance computing (HPC) environments.

# AI usage disclosure

Generative AI tools (Google Gemini) were used to assist in the formatting, copy-editing, and structural drafting of this manuscript to meet JOSS guidelines. The author thoroughly reviewed, modified, and validated all AI-generated text, retaining full responsibility for the content, accuracy, and architectural decisions presented. No generative AI tools were used in the creation of the core `TranslatorY` Python codebase or its underlying logic.

# Acknowledgements

We acknowledge Federico Abascal, Rafael Zardoya and Maximilian J Telford, the original creators of TranslatorX, for pioneering the translation-guided alignment methodology that inspired this modernized software. We also thank the Bioconda core team for their continuous support in open-source software distribution.

# References
