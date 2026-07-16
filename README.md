# Human Bone Marrow vs. Placenta Transcriptomic Profiling

This repository hosts an end-to-end bulk mRNA-seq differential expression pipeline comparing human bone marrow and placenta tissues. The project highlights distinct transcriptional signatures that mirror the divergent physiological specializations of these tissues (hematopoiesis vs. maternal-fetal exchange).

## 📊 Pipeline Architecture
- **Data Source:** Raw single-end bulk mRNA-seq data from the Human Protein Atlas.
- **Preprocessing & Alignment:** Quality control via FastQC, trimming via Trim Galore, reference genome alignment to GRCh38 using HISAT2, and gene-level quantification with featureCounts.
- **Statistical Modeling:** Negative Binomial Generalized Linear Models (GLMs) with empirical Bayes shrinkage moderation via `edgeR`.
- **Significance Thresholds:** $FDR < 0.05$ and $|log_2FC| > 1$.

## 📁 Stored Files
- `ngs_code.R`: Clean R script detailing normalization (TMM), dispersion calculations, and exact testing.

## 📈 Summary Findings
- Successfully identified **6,938 differentially expressed genes** (3,625 upregulated in placenta; 3,313 upregulated in bone marrow).
- **Placenta-upregulated genes** (*H19, DLK1, EGFL6, COL4A2*) demonstrated deep enrichment in functional pathways like angiogenesis and extracellular matrix architecture.
- **Bone Marrow-upregulated genes** (*RNASE3, CTSG, AZU1*) revealed explicit ties to active innate/adaptive immune responses and myeloid granule components.
