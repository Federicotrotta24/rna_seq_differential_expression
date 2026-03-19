# RNA-seq Differential Expression Analysis

## Overview
This repository contains a **partial representation** of a group-based RNA-seq analysis project developed during my postgraduate studies in bioinformatics.

The original project involved a complete transcriptomic analysis workflow. Due to its collaborative nature and data size constraints, this repository includes only selected scripts and outputs to illustrate the core analysis and results.

---

## Objective
The goal of the project was to explore differences in gene and transcript expression between tumor and non-tumor samples using RNA-seq data.

---

## Full Project Scope
The complete project included the following steps:

- RNA-seq data acquisition
- Quality control (e.g., FastQC)
- Transcript quantification (isoform-level data)
- Data preprocessing and filtering
- Differential expression analysis
- Clustering and exploratory analysis
- Visualization of expression patterns
- Biological interpretation of results

This repository focuses on the **differential expression analysis stage**.

---

## Repository Contents

- `scripts/dif_exp.R`  
  R script used to perform differential expression analysis using DESeq2

- `results/volcano_plot.pdf`  
  Volcano plot showing differential expression patterns

- `results/heatmap_plot.jpg`  
  Heatmap of the most variable transcripts

- `data/dif_exp_analysis.tsv` *(optional)*  
  Output table containing differential expression results

---

## My Contribution
This was a collaborative academic project. My contributions included:

- Understanding and interpreting the RNA-seq analysis workflow
- Supporting differential expression analysis
- Interpreting gene expression patterns
- Contributing to biological interpretation of results
- Explaining the methodological approach

---

## Methods (Summary)

- Isoform-level expression data was obtained from RNA-seq quantification
- Count matrices were constructed from multiple samples
- Samples were classified into:
  - Tumor
  - Non-tumor
- Differential expression analysis was performed using **DESeq2**
- Results were visualized using:
  - MA plot
  - Volcano plot
  - Heatmap

---

## Results (Interpretation)

- A limited number of differentially expressed transcripts were identified
- The results suggest **transcriptional heterogeneity** rather than a single dominant expression pattern
- Partial overlap was observed between differential expression and transcript structural clusters

---

## Limitations

- Very small sample size (n=2)
- Limited statistical power
- Results should be considered **exploratory**
- Lack of biological replicates reduces robustness of conclusions

---

## Future Directions

- Increase sample size for more robust statistical analysis
- Apply single-cell RNA-seq for higher resolution
- Integrate additional omics layers:
  - DNA methylation
  - Chromatin accessibility
- Perform pathway enrichment and functional annotation

---

## Notes

- Raw isoform-level data files are not included due to size constraints
- This repository is intended as a **demonstration of analytical approach and reasoning**, rather than a complete pipeline

---

## Author

MD transitioning into bioinformatics, with interest in transcriptomics, epigenomics, and computational biology.
