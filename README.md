# BioPython-From-Zero-to-Hero
A hands-on educational project for learning bioinformatics with Python and Biopython through practical Jupyter Notebooks, step-by-step explanations, and biological applications.
<p align="center">
  <img src="Document/kinase_msa_plot .png" alt="Multiple sequence alignment of 15 protein kinase domains (residues 100-200) with per-column consensus" width="800">
</p>

<p align="center">
  <em>Residues 100-200 of a 15-kinase multiple sequence alignment, coloured by residue type with a per-column consensus â€” rendered with <code>pymsaviz</code> in Lesson 3.</em>
</p>

<h1 align="center">Practical Biopython Course</h1>

<p align="center">
  <em>A hands-on collection of Jupyter notebooks for learning bioinformatics with Python and Biopython.
  The biology is explained first, then implemented step by step in runnable code.</em>
</p>

<p align="center">
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/Python-3.13-3776AB?logo=python&logoColor=white" alt="Python 3.13"></a>
  <a href="https://biopython.org/"><img src="https://img.shields.io/badge/Biopython-1.88%2B-3776AB" alt="Biopython 1.88+"></a>
  <a href="https://jupyter.org/"><img src="https://img.shields.io/badge/Jupyter-Notebook-F37626?logo=jupyter&logoColor=white" alt="Jupyter Notebook"></a>
  <a href="#project-status"><img src="https://img.shields.io/badge/status-in%20development-orange" alt="Status: in development"></a>
  <a href="#learning-objectives"><img src="https://img.shields.io/badge/level-beginner-brightgreen" alt="Level: beginner"></a>
</p>

<hr>

## Table of Contents

1. [Project Overview](#project-overview)
2. [Learning Objectives](#learning-objectives)
3. [Topics Covered](#topics-covered)
4. [Repository Structure](#repository-structure)
5. [Learning Path and Notebook Roadmap](#learning-path-and-notebook-roadmap)
6. [Technologies and Tools](#technologies-and-tools)
7. [Installation and Setup](#installation-and-setup)
8. [How to Use the Notebooks](#how-to-use-the-notebooks)
9. [Target Audience](#target-audience)
10. [Project Status](#project-status)
11. [Future Improvements](#future-improvements)
12. [Author and Contact](#author-and-contact)

<hr>

## Project Overview

This repository is an **educational project** for people who want to learn bioinformatics through
Python. The material is delivered as Jupyter Notebooks: each notebook introduces one biological
concept, explains why it matters, and then builds the solution with Biopython code that you can run
and modify.

Everything is grounded in **real public data** rather than toy strings:

- the human **EGFR mRNA** record `NM_005228.5` (NCBI RefSeq), retrieved with `Bio.Entrez`;
- a panel of **15 protein kinases** downloaded from **UniProt** (EGFR and its orthologues, the ErbB
  family, and drug targets such as ABL1, SRC, BRAF, CDK2, MET, ALK, BTK and VEGFR2);
- a pre-computed **multiple sequence alignment** of the kinase panel, read with `Bio.AlignIO`.

A typical lesson looks like this â€” the biology is stated, the code follows, and the output is
something you can interpret:

```python
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

# EGFR mRNA downloaded from NCBI in Lesson 1
rec = SeqIO.read("NM_005228.fasta", "fasta")
print(len(rec.seq), "nt", round(gc_fraction(rec.seq), 3))
# 9905 nt 0.478

# translate the annotated coding sequence (positions 261-3894)
protein = rec.seq[261:3894].translate(to_stop=True)
print(len(protein), "aa")
# 1210 aa
```

The project currently runs **from Python fundamentals up to multiple sequence alignment**; see
[Project Status](#project-status) for exactly what is and is not available yet.

## Learning Objectives

By working through the notebooks in order, you will be able to:

- explain the biological idea behind each analysis **before** writing the code for it;
- create, slice and manipulate sequences with the Biopython `Seq` and `SeqRecord` objects;
- read and write sequence files (FASTA, GenBank) with `Bio.SeqIO`;
- retrieve records programmatically from **NCBI** (`Bio.Entrez`) and **UniProt**;
- compute GC content, transcribe, translate, and scan six reading frames for open reading frames;
- read GenBank **features** (CDS, exons, signal peptides, modification sites) and map a mutation
  residue back to its nucleotide, codon and exon;
- align two sequences globally and locally (`Bio.Align.PairwiseAligner`, BLOSUM62) and quantify
  their percent identity;
- load, inspect, visualise and interpret a **multiple sequence alignment**, including per-column
  conservation and consensus;
- practise the concepts with dedicated exercise notebooks.

## Topics Covered

| Area | Topics implemented in the notebooks |
|------|--------------------------------------|
| Python fundamentals<br>([`Python_Basics/Basics_python.ipynb`](Python_Basics/Basics_python.ipynb)) | data types, arithmetic / comparison / logical / membership operators, lists, dictionaries, `range()`, conditionals, loops, `break` / `continue` / `enumerate`, 8 biological exercises |
| Sequences and records<br>([Lesson 1](BioPython/Practical_Biopython_Course_1_.ipynb)) | `Seq` / `SeqRecord`, FASTA parsing with `SeqIO`, length and slicing, complement and reverse complement, GC content and a sliding-window GC profile plot, transcription and translation, alternative genetic codes, six-frame translation and ORFs, codon usage |
| Data retrieval<br>([Lesson 1](BioPython/Practical_Biopython_Course_1_.ipynb)) | `Bio.Entrez` `efetch` of GenBank and FASTA records, downloading a UniProt sequence panel with `requests` |
| GenBank annotation<br>([Lesson 2](BioPython/Practical_Biopython_Course_2_.ipynb)) | feature types, locations and qualifiers, extracting the CDS with `feature.extract`, verifying the annotated translation, an exon table with pandas, mapping residues to nucleotides, codons and exons, clinically relevant EGFR variants (E746, T790, C797, L858), a matplotlib feature map |
| Pairwise alignment<br>([Lesson 3](BioPython/Practical_Biopython_Course_3_.ipynb)) | global and local modes of `PairwiseAligner`, BLOSUM62 substitution matrix, gap opening / extension scores, alignment counts, percent identity, a 15 x 15 identity matrix and heatmap |
| Multiple sequence alignment<br>([Lesson 3](BioPython/Practical_Biopython_Course_3_.ipynb)) | reading a Clustal alignment with `AlignIO` (15 sequences x 377 columns), per-position information matrix with `logomaker`, MSA visualisation with `pymsaviz` (Zappo colouring, consensus and sequence counts â€” the banner image above), and a neighbour-joining tree built from the alignment with `Bio.Phylo` |
| Practice material<br>([`Practical Exercsis/`](Practical%20Exercsis/BioPython_Tasks.ipynb)) | 11 exercises covering Lessons 1-3 (mutations, ORFs, GC regions, features, gap penalties, identity, conservation, motifs) and a DNA mutation analysis problem set |


> **Note on `Python_Basics/Practical_Biopython_Course_01_.ipynb`:** this notebook contains the same
> material as Lessons 1 and 2 merged into a single file, plus a few extra cells (annotated
> modification sites and a kinase-domain feature map). The three notebooks in `BioPython/` are the
> main learning track described below.



| Step | Notebook | Focus | Status |
|------|----------|-------|--------|
| 0 | [`Python_Basics/Basics_python.ipynb`](Python_Basics/Basics_python.ipynb) | Python fundamentals with biological examples | Implemented |
| 1 | [`BioPython/Practical_Biopython_Course_1_.ipynb`](BioPython/Practical_Biopython_Course_1_.ipynb) | `Seq` / `SeqIO`, NCBI retrieval, GC content, translation, ORFs, codon usage | Implemented |
| 2 | [`BioPython/Practical_Biopython_Course_2_.ipynb`](BioPython/Practical_Biopython_Course_2_.ipynb) | GenBank features, CDS extraction, exons, mutation mapping, feature map | Implemented |
| 3 | [`BioPython/Practical_Biopython_Course_3_.ipynb`](BioPython/Practical_Biopython_Course_3_.ipynb) | Global and local pairwise alignment, identity matrix, multiple sequence alignment (current end point) | Implemented |
| â€” | [`Practical Exercsis/BioPython_Tasks.ipynb`](Practical%20Exercsis/BioPython_Tasks.ipynb) | 11 exercises on Lessons 1-3 | Available â€” no solutions yet |
| â€” | [`Practical Exercsis/DNA_Mutation_Analysis_.ipynb`](Practical%20Exercsis/DNA_Mutation_Analysis_.ipynb) | Compare a reference sequence with 5 samples and report the mutations | Available â€” problem statement only |
| â€” | Further lessons | BLAST, protein analysis, protein structures, and more exercises with worked solutions | **Planned â€” not written yet** |

## Technologies and Tools

| Tool | Where it is used | Purpose |
|------|------------------|---------|
| [Python](https://www.python.org/) 3.13 | Lessons 1-3 | recorded outputs show the course notebooks were last executed in Google Colab with Python 3.13 |
| [Biopython](https://biopython.org/) 1.88+ | Lessons 1-3 | `Bio.Seq`, `Bio.SeqIO`, `Bio.Entrez`, `Bio.SeqUtils`, `Bio.Align`, `Bio.AlignIO`, `Bio.Phylo` |
| [Jupyter Notebook](https://jupyter.org/) / [Google Colab](https://colab.research.google.com/) | all notebooks | interactive, cell-by-cell execution |
| pandas | Lessons 2-3 | exon tables, mutation tables, identity matrix as a data frame |
| NumPy | Lesson 3 | percent-identity matrix |
| matplotlib | Lessons 1-3 | GC profile, feature map, identity heatmap, tree drawing |
| `requests` | Lessons 1 and 3 | downloading FASTA files from the UniProt REST API |
| [logomaker](https://logomaker.readthedocs.io/) | Lesson 3 | per-position information matrix of the alignment |
| [pymsaviz](https://github.com/yamaton/pymsaviz) | Lesson 3 | multiple sequence alignment visualisation (banner image) |

**Data sources:** NCBI RefSeq / Entrez (`NM_005228.5`), UniProt (15 kinase entries), and a
Clustal-format alignment file read by Lesson 3.

## Target Audience

This project is written for:

- **bioinformatics beginners** who want a practical first contact with the field;
- **biology and biotechnology students** who need to analyse sequence data but have little
  programming experience;
- **students of computational biology** looking for worked, runnable examples;
- **Python learners** interested in applying the language to biological problems;
- **anyone** who wants to explore Biopython through realistic examples instead of API documentation.

The only requirement is a basic curiosity about Python; the fundamentals are covered in the first
notebook.


Work on the course stopped at the **Multiple Sequence Alignment** section. The roadmap above shows
what exists today; everything marked *planned* is future work, not available material.

## Future Improvements

The following are **planned** extensions, not existing content:

- new lessons on BLAST searches, protein property analysis, and protein structures with `Bio.PDB`;
- worked solutions for the exercise notebooks, and more exercises per lesson;

## Author and Contact

- **Author:** Gharib Abd Elkarim
- **Contact:**a.gharib.inf@lagh-univ.dz”
 

<hr>

<p align="center">
  <em>Learn bioinformatics the practical way: one concept, one notebook, one working analysis at a time.</em>
</p>
