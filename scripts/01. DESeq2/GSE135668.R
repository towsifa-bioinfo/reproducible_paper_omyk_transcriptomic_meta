# 00. Load required packages
library(DESeq2)
library(tidyverse)
library(ggrepel)
library(openxlsx)

# Ensure output directories exist
dir.create("outputs/DESeq2/Normalized Counts", recursive = TRUE, showWarnings = FALSE)
dir.create("figures/PCA", recursive = TRUE, showWarnings = FALSE)

# 01. Load raw counts
GSE135668 <- read.xlsx("data/Raw Counts/GSE135668.xlsx")
glimpse(GSE135668)

# 02. Load metadata
metadata <- read.csv("data/Raw Counts/metadata/GSE135668.csv", stringsAsFactors = FALSE)
glimpse(metadata)

# 03. Create a matrix & add gene IDs as row names
count_data <- GSE135668 |>
  distinct(Geneid, .keep_all = TRUE) |>
  column_to_rownames("Geneid") |>
  mutate(across(everything(), ~ round(as.numeric(.)))) |>
  as.matrix()

# 04. Match metadata with count data (order columns to match metadata$Samples)
metadata <- metadata |>
  filter(Samples %in% colnames(count_data)) |>
  arrange(match(Samples, colnames(count_data)))

count_data <- count_data[, metadata$Samples, drop = FALSE]

# 05. Prepare sample information
colData <- data.frame(
  condition = factor(metadata$Conditions),
  row.names = metadata$Samples
)

# 06. Create DESeq2 dataset object
dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = colData,
  design = ~ condition
)

# 07. Filter low-count genes (total count >= 10)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# 08. Run DESeq2
dds <- DESeq(dds)

# 09. Extract DE results and add Gene_ID column
res <- results(dds) |> as.data.frame()
res$Gene_ID <- sub("^gene:", "", rownames(res))

# 10. Export results to a CSV file
write.csv(res, "outputs/DESeq2/GSE135668.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 11. Get normalized counts
normalized_counts <- counts(dds, normalized = TRUE) |> as.data.frame()
normalized_counts$Gene_ID <- sub("^gene:", "", rownames(normalized_counts))
rownames(normalized_counts) <- NULL

# Save normalized counts to a file
write.csv(
  normalized_counts,
  "outputs/DESeq2/Normalized Counts/GSE135668_normalized_counts.csv",
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 12. Perform variance-stabilizing transformation (VST) for PCA
vsd <- vst(dds, blind = FALSE)

# Extract PCA data
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

# Define custom colors matching metadata$Conditions
custom_colors <- c(
  "control" = "#1c9099",
  "heat"    = "#de2d26"
)

# Plot PCA with custom styling
pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition)) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_text_repel(
    aes(label = name),
    box.padding = 1,
    max.overlaps = Inf,
    size = 3
  ) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("GSE135668") +
  scale_color_manual(values = custom_colors) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    legend.position = "right",
    aspect.ratio = 1
  ) +
  guides(color = guide_legend(title = "condition"))

# Export the plot
ggsave(
  filename = "figures/PCA/GSE135668.png",
  plot = pca_plot,
  width = 5,
  height = 5,
  units = "in",
  bg = "white",
  dpi = 600
)

