# Load Libraries
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("DESeq2")
BiocManager::install("EnhancedVolcano")
install.packages("pheatmap")
library(DESeq2)
library(EnhancedVolcano)
library(pheatmap)

# List your files
files <- list.files(path = "/opt/projects/1357_BIP/2023-04_ORFvalidationPipeline/data/data.LIMITED_BACKUP/231113_EC/results", pattern = "*.isoforms.results", full.names = TRUE)

# Initialize an empty list to hold data
data_list <- list()

 Define a function to get the condition based on file path
get_condition <- function(file_path) {
  if (grepl("_N\\.", file_path)) {
    return("No-Tumor")
  } else if (grepl("_T\\.", file_path)) {
    return("Tumor")
  } else {
    stop("File name does not contain 'N' or 'T' indicating condition.")
  }
}

# Loop through files and read data
for (file in files) {
  sample_name <- basename(file)  # Get the sample name without extension
  sample_name <- gsub(".results", "", sample_name)  # Remove the .results extension
  
  # Identify sample condition
  sample_condition <- get_condition(sample_name)
  
  # Read the data
  data <- read.table(file, header = TRUE)
  
  # Keep only the transcript_id and expected_count columns
  data <- data[, c("transcript_id", "expected_count")]
  
  # Rename the expected_count column to the sample name
  colnames(data)[2] <- sample_name
  
  # Add the data frame to the list
  data_list[[sample_name]] <- data
}

# Merge all data frames by transcript_id
combined_data <- Reduce(function(x, y) merge(x, y, by = "transcript_id", all = TRUE), data_list)

# Replace NAs with 0 (if needed)
combined_data[is.na(combined_data)] <- 0

# Extract count data and set row names
countData <- combined_data[, -1]
rownames(countData) <- combined_data$transcript_id

# Create sample information
sample_names <- colnames(countData)
conditions <- sapply(sample_names, get_condition)

colData <- data.frame(
  row.names = sample_names,
  condition = factor(conditions, levels = c("No-Tumor", "Tumor"))
)
head(colData)
head(countData)

# Round countData to nearest integer
countData <- round(countData)
# Convert rounded counts to integers
countData <- as.data.frame(lapply(countData, as.integer))

# Clean up factor levels to use safe characters
colData$condition <- gsub("-", "_", colData$condition)  # Replace '-' with '_'
colData$condition <- gsub(" ", "_", colData$condition)  # Replace spaces with '_'

# Ensure condition is a factor with correct levels
colData$condition <- factor(colData$condition)

# Create DESeq2 dataset

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(countData = countData, colData = colData, design = ~ condition)

# Run DESeq2
dds <- DESeq(dds)
res <- results(dds)

# Summary of results
summary(res)

# Save results to CSV
write.csv(as.data.frame(res), file = "differential_expression_results.csv")

# MA Plot
plotMA(res, ylim = c(-2, 2))

# Volcano Plot
Volcano_plot <- function(Pvalue, FC, mainTitle, nom,threshold){
  
  logFC <- log2(FC)
  wh <- which(Pvalue == 0)
  Pvalue[wh] <- 0.000001
  logpval <- -log10(Pvalue)
  res <- data.frame(cbind(logFC, logpval))
  
  pdf(paste(nom, ".pdf", sep=""))
  with(res, plot(logFC, logpval, pch=20, main=paste("Volcano plot", mainTitle, sep=" "), ylab="p_value (in -log10)", 
                xlab="Fold change (in log2)"),cex.axis=3,cex.lab=3)

  # Add colored points: 
  with(subset(res, logpval < -log10(0.05) ), points(logFC, logpval, pch=20, col="black"))
  with(subset(res, logFC > log2(1) & logpval > -log10(0.05)), points(logFC,  logpval, pch=20, col="lightcoral"))
  with(subset(res, logFC < log2(1) & logpval > -log10(0.05)), points(logFC,  logpval, pch=20, col="lightblue"))
  with(subset(res, logFC > log2(threshold) & logpval > -log10(0.05)), points(logFC,  logpval, pch=20, col="red"))
  with(subset(res, logFC < log2(1/threshold) & logpval > -log10(0.05)), points(logFC,  logpval, pch=20, col="blue"))
  with(subset(res, logpval < -log10(0.05) & abs(logFC) > log2(threshold)), points(logFC, logpval, pch=20, col="gray"))
  
  abline(h=-log10(0.05), col="red", lwd=3)
  abline(v=log2(1/threshold), col="grey", lty=2)
  abline(v=log2(threshold), col="grey", lty=2)
  UP <- nrow(subset(res, logFC > log2(threshold) & logpval > -log10(0.05)))
  DO <- nrow(subset(res, logFC < log2(1/threshold) & logpval > -log10(0.05)))
  legend("topleft", legend=c(parse(text=sprintf("Upregulated : %s",UP)),parse(text=sprintf("Downregulated : %s",DO))),col=c("red", "blue"), lty=1:2, cex=0.8)
  
  dev.off()
  
}

# Heatmap
vsd <- vst(dds, blind = FALSE)
pheatmap(assay(vsd)[1:50, ], cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE)