if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GEOquery", "affy", "arrayQualityMetrics", "limma"), update=FALSE, ask=FALSE)
install.packages("dplyr", repos="https://cran.rstudio.com/")

library(GEOquery)
library(affy)
library(arrayQualityMetrics)
library(limma)
library(dplyr)

cat("\nDownloading GSE68849 dataset from GEO...\n")
gse <- getGEO("GSE68849", GSEMatrix = TRUE)
gse_data <- gse[[1]]

expr_matrix <- exprs(gse_data)
phenotype_data <- pData(gse_data)

# Log2 transform if needed
if (max(expr_matrix, na.rm=TRUE) > 100) {
  expr_matrix <- log2(expr_matrix + 1)
  cat("Data log2-transformed.\n")
} else {
  cat("Data already normalized.\n")
}

# Check dimensions
cat("Expression matrix dimensions:", dim(expr_matrix), "\n")
cat("Phenotype data dimensions:", dim(phenotype_data), "\n")

# QC before normalization
dir.create("QC_Report_Before", showWarnings = FALSE)
arrayQualityMetrics(expressionset = gse_data, outdir = "QC_Report_Before", force=TRUE)

# QC after normalization
gse_data_after <- gse_data
exprs(gse_data_after) <- expr_matrix
dir.create("QC_Report_After", showWarnings = FALSE)
arrayQualityMetrics(expressionset = gse_data_after, outdir = "QC_Report_After", force=TRUE)

# Boxplot
pdf("Boxplot_after_normalization.pdf", width=12, height=6)
boxplot(expr_matrix, main="Boxplot of GSE68849 Expression Values After Normalization",
        las=2, col="lightblue", outline=FALSE, ylab="log2(Expression Intensity)")
dev.off()

# PCA plot
pca <- prcomp(t(expr_matrix))
pdf("PCA_after_normalization.pdf", width=8, height=6)
plot(pca$x[,1], pca$x[,2], col="skyblue", pch=19,
     xlab="PC1", ylab="PC2", main="PCA After Normalization")
dev.off()

row_vars <- apply(expr_matrix, 1, var)
cutoff <- quantile(row_vars, 0.25)
filtered_expr <- expr_matrix[row_vars > cutoff, ]

cat("Probes before filtering:", nrow(expr_matrix), "\n")
cat("Probes after filtering:", nrow(filtered_expr), "\n")

group_info <- phenotype_data$characteristics_ch1.1
group_info <- trimws(group_info)
group_info <- gsub("control", "Normal", group_info, ignore.case=TRUE)
group_info <- gsub("treated|disease", "Treatment", group_info, ignore.case=TRUE)
group_factor <- factor(group_info)

cat("Group counts:\n")
print(table(group_factor))

dir.create("Results", showWarnings = FALSE)
write.csv(filtered_expr, "Results/GSE68849_filtered_expression.csv")
write.csv(phenotype_data, "Results/GSE68849_phenodata.csv")

browseURL("QC_Report_Before/index.html")
browseURL("QC_Report_After/index.html")
browseURL("Boxplot_after_normalization.pdf")
browseURL("PCA_after_normalization.pdf")

