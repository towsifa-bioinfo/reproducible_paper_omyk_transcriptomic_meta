# Common differentially expressed genes across hypoxia studies

# 00. Load required packages
library(tidyverse)
library(VennDiagram)
library(ggVennDiagram)
library(openxlsx)

# 01. Load datasets
GSE253274 <- read.csv("outputs/DESeq2/GSE253274.csv")
GSE239806 <- read.csv("outputs/DESeq2/GSE239806.csv")

# 02. Filter significantly expressed genes
GSE253274 <- GSE253274 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)
GSE239806 <- GSE239806 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)

# 03. Create a list of gene sets
gene_sets <- list(
  GSE253274 = unique(na.omit(GSE253274$Gene_ID)),
  GSE239806 = unique(na.omit(GSE239806$Gene_ID))
)

# 04. Create Venn diagram
png(
  "figures/Venn Diagram/Venn_diagram_hypoxia.png",
  units = "in",
  width = 6,
  height = 6,
  res = 2000
)

venn.plot <- venn.diagram(
  x = gene_sets,
  filename = NULL,
  fill = c("#bcbddc", "#addd8e"),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c("#756bb1", "#2ca25f"),
  cat.pos = c(0, 0),
  cat.dist = c(0.02, 0.02),
  margin = 0.1,
  lwd = 2,
  scaled = FALSE,
  disable.logging = TRUE
)

grid.draw(venn.plot)
dev.off()

# 05. Retrieve intersection of gene sets
intersect_data <- process_region_data(Venn(gene_sets))

# 06. Extract genes that are common across both hypoxia studies
intersect_genes <- intersect_data |>
  filter(id == "1/2") |>
  pull(item) |>
  unlist() |>
  unique() |>
  as.data.frame()

colnames(intersect_genes) <- "Gene_ID"

write.csv(
  intersect_genes,
  "outputs/Venn Diagram/intersect_genes_hypoxia.csv",
  row.names = FALSE
)

