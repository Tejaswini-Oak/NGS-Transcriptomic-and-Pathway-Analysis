setwd("~/ngs_bm_pl")
# Core analysis
library(edgeR)
# Visualization
library(pheatmap)
library(ggplot2)
library(ggrepel)
# Optional enrichment (if you go there later)
library(clusterProfiler)
library(org.Hs.eg.db)
# Read featureCounts output (skip commented lines beginning with '#')
counts <- read.table(
"featureCounts_output.tabular",
header      = TRUE,
comment.char= "#",
row.names   = 1,
check.names = FALSE
)
# Keep only the columns ending in '.bam'
counts <- counts[, grep("bam$", colnames(counts), ignore.case = TRUE)]
# Rename columns: BM = Bone Marrow, PL = Placenta
colnames(counts) <- c(
"BM1", "BM2", "BM3", "BM4",
"PL1", "PL2", "PL3", "PL4"
)
# Read featureCounts output — gene IDs as rownames, check.names=FALSE to preserve sample names
counts <- read.table(
"featureCounts_output.tabular",
header = TRUE,
row.names = 1,
check.names = FALSE
)
dim(counts)
# Should return: [number of genes] x 8
# Replace with your actual sample names if needed
colnames(counts) <- c("BM1", "BM2", "BM3", "BM4", "PL1", "PL2", "PL3", "PL4")
head(counts)
colnames(counts)
group <- factor(c(rep("Bone Marrow", 4), rep("Placenta", 4)))
dge <- DGEList(counts = counts, group = group)
# Keep genes with sufficient counts
dge <- dge[filterByExpr(dge), , keep.lib.sizes = FALSE]
# Trimmed Mean of M-values normalization
dge <- calcNormFactors(dge)
# Estimate biological and technical dispersion
dge <- estimateDisp(dge)
# Biological Coefficient of Variation plot
plotBCV(dge)
# Exact test for two-group comparison
et <- exactTest(dge)
# Extract all results passing p.value < 0.05
tt <- topTags(et, n = nrow(dge), p.value = 0.05)
de_table <- tt$table
# Sort by FDR ascending
de_sorted <- de_table[order(de_table$FDR), ]
write.table(
de_sorted[, c("logFC", "FDR")],
file      = "final_diff_expression_results.txt",
sep       = "\t",
quote     = FALSE,
col.names = NA
)
# Output file will have Gene IDs in the first (unnamed) column.
# Set thresholds
fdr_thr   <- 0.05
logFC_thr <- 1
# Annotate DE status
de_table$DE_status <- "Not significant"
de_table$DE_status[
de_table$FDR < fdr_thr &
de_table$logFC >  logFC_thr
] <- "Upregulated"
de_table$DE_status[
de_table$FDR < fdr_thr &
de_table$logFC < -logFC_thr
] <- "Downregulated"
# Print summary
summary(de_table$DE_status)
# log2-CPM transformation
logCPM <- cpm(dge, log=TRUE)
# Run PCA on samples
pca      <- prcomp(t(logCPM), scale. = TRUE)
var_exp  <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
# Prepare data frame for plotting
pca_df <- data.frame(
PC1    = pca$x[,1],
PC2    = pca$x[,2],
Tissue = group
)
# Plot
ggplot(pca_df, aes(PC1, PC2, color = Tissue)) +
geom_point(size = 4) +
xlab(paste0("PC1 (", var_exp[1], "%)")) +
ylab(paste0("PC2 (", var_exp[2], "%)")) +
ggtitle("PCA: Bone Marrow vs Placenta") +
theme_minimal() +
theme(
plot.title   = element_text(hjust = 0.5, face = "bold"),
axis.title   = element_text(face = "bold")
)
# Rename columns for readability
colnames(logCPM) <- gsub("^BM", "Bone Marrow", colnames(logCPM))
colnames(logCPM) <- gsub("^PL", "Placenta"   , colnames(logCPM))
# Correlation matrix heatmap
pheatmap(
cor(logCPM),
main = "Sample Clustering Heatmap"
)
# Prepare for plotting
de_table$gene        <- rownames(de_table)
de_table$Significance <- ifelse(
de_table$FDR < fdr_thr & abs(de_table$logFC) > logFC_thr,
"Significant", "Not Sig"
)
# Basic volcano
ggplot(de_table, aes(logFC, -log10(FDR), color = Significance)) +
geom_point(alpha=0.6, size=1.5) +
scale_color_manual(values = c("grey", "red")) +
xlab("Log2 Fold Change") +
ylab("-Log10 FDR") +
ggtitle("Volcano Plot: Bone Marrow vs Placenta") +
theme_minimal() +
theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
axis.title = element_text(face = "bold")
)
top10 <- head(de_sorted, 10)
ggplot(de_table, aes(logFC, -log10(FDR), color = Significance)) +
geom_point(alpha=0.6, size=1.5) +
geom_text_repel(
data = top10,
aes(label = rownames(top10)),
size = 3, max.overlaps = 10
) +
scale_color_manual(values = c("grey", "red")) +
theme_minimal() +
xlab("Log2 Fold Change") +
ylab("-Log10 FDR") +
ggtitle("Volcano Plot with Top 10 Genes") +
theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
axis.title = element_text(face = "bold")
)
top10 <- head(de_sorted, 10)
ggplot(de_table, aes(logFC, -log10(FDR), color = Significance)) +
geom_point(alpha=0.6, size=1.5) +
geom_text_repel(
data = top10,
aes(label = rownames(top10)),
size = 3, max.overlaps = 10
) +
scale_color_manual(values = c("grey", "red")) +
theme_minimal() +
xlab("Log2 Fold Change") +
ylab("-Log10 FDR") +
ggtitle("Volcano Plot with Top 10 Genes") +
theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
axis.title = element_text(face = "bold")
)
# Define thresholds
fdr_threshold <- 0.05
logFC_threshold <- 1
# Create a significance column
de_table$Significance <- "Not significant"
de_table$Significance[de_table$FDR < fdr_threshold & abs(de_table$logFC) > logFC_threshold] <- "Significant"
# Top 10 genes for labeling
top10 <- head(de_table[order(de_table$FDR), ], 10)
ggplot(de_table, aes(logFC, -log10(FDR), color = Significance)) +
geom_point(alpha = 0.6, size = 1.5) +
geom_text_repel(
data = top10,
aes(label = rownames(top10)),
size = 3, max.overlaps = 10
) +
scale_color_manual(values = c("Not significant" = "grey", "Significant" = "red")) +
theme_minimal() +
xlab("Log2 Fold Change") +
ylab("-Log10 FDR") +
ggtitle("Volcano Plot with Top 10 Genes") +
theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
axis.title = element_text(face = "bold")
)
top10 <- head(de_table[order(de_table$FDR), ], 10)
ggplot(de_table, aes(logFC, -log10(FDR), color = Significance)) +
geom_point(alpha = 0.6, size = 1.5) +
geom_text_repel(
data = top10,
aes(label = rownames(top10)),
size = 3,
max.overlaps = 50
) +
scale_color_manual(values = c("Not significant" = "grey", "Significant" = "red")) +
theme_minimal() +
xlab("Log2 Fold Change") +
ylab("-Log10 FDR") +
ggtitle("Volcano Plot with Top 10 Genes") +
theme(
plot.title = element_text(hjust = 0.5, face = "bold"),
axis.title = element_text(face = "bold")
)
# Select top 25 by FDR
top25 <- rownames(de_sorted)[1:25]
mat25 <- logCPM[top25, ]
# Heatmap (row-scaled)
pheatmap(
mat25,
scale = "row",
main  = "Top 25 Differentially Expressed Genes"
)
# Select top 25 differentially expressed genes
top25_genes <- rownames(de_table[order(de_table$FDR), ])[1:25]
# Get logCPM values
logCPM <- cpm(dge, log = TRUE)
# Subset logCPM to top 25 genes
top25_logCPM <- logCPM[top25_genes, ]
# Rename columns to full names
colnames(top25_logCPM) <- gsub("BM", "Bone Marrow", colnames(top25_logCPM))
colnames(top25_logCPM) <- gsub("PL", "Placenta", colnames(top25_logCPM))
# Save a larger heatmap to file
pheatmap(top25_logCPM,
scale = "row",
clustering_distance_rows = "correlation",
clustering_distance_cols = "correlation",
main = "Top 25 Differentially Expressed Genes",
fontsize_row = 8,
fontsize_col = 10,
filename = "top25_heatmap.png",  # output file
width = 10, height = 8)  # in inches
# Select top 25 differentially expressed genes
top25_genes <- rownames(de_table[order(de_table$FDR), ])[1:25]
# Get logCPM values
logCPM <- cpm(dge, log = TRUE)
# Subset logCPM to top 25 genes
top25_logCPM <- logCPM[top25_genes, ]
# Rename columns to full names
colnames(top25_logCPM) <- gsub("BM", "Bone Marrow", colnames(top25_logCPM))
colnames(top25_logCPM) <- gsub("PL", "Placenta", colnames(top25_logCPM))
# Save a larger heatmap to file
pheatmap(top25_logCPM,
scale = "row",
clustering_distance_rows = "correlation",
clustering_distance_cols = "correlation",
main = "Top 25 Differentially Expressed Genes",
fontsize_row = 8,
fontsize_col = 10,
filename = "top25_heatmap.png",  # output file
width = 10, height = 8)  # in inches