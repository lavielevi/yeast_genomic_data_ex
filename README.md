# Recreating Figure 1 (Panels A, B, and D) from Zur & Tuller (2013) — *S. cerevisiae*

This repository contains the Python script and Jupyter notebook used to validate a processed *Saccharomyces cerevisiae* dataset and recreate **Figure 1 (Panels A, B, and D)** from Zur & Tuller (2013), using **PA1** (protein abundance) as the expression proxy.

## Repository Contents
- `./data/` — Directory containing the input datasets:
    - `yeast_parameters_table.xls`
    - `orf_genomic.fasta` (ORF coordinates and strand annotations)
    - `GCF_000146045.2_R64_genomic.fna` (*S. cerevisiae* R64 reference genome assembly used to extract upstream 5' UTR sequences).
- `exercise_script.py` — End-to-end script that extracts 50 nt upstream 5' UTR sequences from genomic coordinates, standardizes column names (`ORF_ID` and `CDS`), exports `./yeast_parameters_table_with_5utr.xlsx`, builds Position-Specific Scoring Matrices (PSSMs) and log-sum context scores, and generates `fig1.png` (Panels A, B, and D).
- `exercise_nb.ipynb` Jupyter Notebook — Step-by-step interactive walkthrough of the pipeline, mathematical formulations, plots, and discussion.
