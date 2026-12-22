# Recreating Figure 1 (Panels A, B, and D), Figure 3 (Row 1), and Figure 5 (Row 1) from Zur & Tuller (2013) — *S. cerevisiae*

This repository contains the Python script and Jupyter notebook used to validate a processed *Saccharomyces cerevisiae* dataset and recreate **Figure 1 (Panels A, B, and D)**, **Figure 3 (Row 1)**, and **Figure 5 (Row 1)** from Zur & Tuller (2013), using **PA1** (protein abundance) as the expression proxy in Figure 1 and 20 randomized genome replicates as the null model in Figure 5.

## Repository Contents
- `./data/` — Directory containing the input datasets:
  - `yeast_parameters_table.xls` (sheet `yeast_parameters_table`, containing `ORF` / `ORF.1` and expression metrics such as `PA1`)
  - `orf_genomic.fasta` (ORF genomic coordinates and strand/reverse-complement annotations)
  - `GCF_000146045.2_R64_genomic.fna` (*S. cerevisiae* R64 reference genome assembly used to extract upstream 5' UTR sequences)
  - `TableS4.xls` (experimental 5'-UTR length annotations keyed by ORF name)
- `exercise_script.py` — End-to-end script that:
  - Extracts 50 nt and 90 nt upstream 5' UTR sequences (`extract_5utr`) from `GCF_000146045.2_R64_genomic.fna` and `orf_genomic.fasta` (taking the reverse complement for reverse-strand ORFs), standardizes `ORF` / `ORF.1` to `ORF_ID` / `CDS` via `generate_xls_with_5utr_data`, and exports `./yeast_parameters_table_with_5utr_50.xlsx` and `./yeast_parameters_table_with_5utr_90.xlsx`.
  - Builds Position-Specific Scoring Matrices (PSSMs) and log-sum context scores (`-6..-1` and `+1..+3` around `ATG`) to recreate `fig1.png` (Panels A, B, and D).
  - Loads 5'-UTR lengths from `TableS4.xls` (`load_table_s4_utr_lengths`), provides a shared frame-aware `ATG` counter (`count_atg_profiles`), and counts `ATG` occurrences by reading frame (`p % 3` for `Frame0`, `Frame1`, and `Frame2`) across `-90` to `+90` nt relative to ORF start (`recreate_figure_3_row1`), saving `fig3_row1.png`.
  - Generates randomized genome replicates (`generate_randomized_genomes`, shuffling active 5' UTR regions up to `l_utr` and synonymously resampling CDS codons while preserving start `ATG`), evaluates empirical tail significance (`compute_null_dots` at `alpha = 0.05`), and compares real vs. null `ATG` counts across `-45` to `+45` nt (`recreate_figure_5_row1`), saving `fig5_row1.png`.
- `exercise_nb.ipynb` Jupyter Notebook — Step-by-step interactive walkthrough of the pipeline, mathematical formulations, plots (Figure 1, Figure 3 Row 1, and Figure 5 Row 1), and discussion.

## References & Data Sources
- **Primary Reference:** Zur, H., & Tuller, T. (2013). New universal rules of eukaryotic translation initiation fidelity. *PLOS Computational Biology*, 9(7), e1003136. https://doi.org/10.1371/journal.pcbi.1003136
- **5'-UTR Lengths (`./data/TableS4.xls`):** Obtained from the supplementary tables archive (`1158441_tables_s2_to_s6.zip`) accompanying Nagalakshmi, U., Wang, Z., Waern, K., Shou, C., Raha, D., Gerstein, M., & Snyder, M. (2008). *The transcriptional landscape of the yeast genome defined by RNA sequencing.* *Science*, 320(5881), 1344–1349. https://doi.org/10.1126/science.1158441