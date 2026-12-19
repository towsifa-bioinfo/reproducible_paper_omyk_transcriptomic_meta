# Common differentially expressed genes across stress related studies

# 00. Load required packages
library(tidyverse)
library(VennDiagram)
library(ggVennDiagram)
library(openxlsx)

# 01. Load datasets
GSE262612 <- read.csv("outputs/DESeq2/GSE262612.csv")
GSE253274 <- read.csv("outputs/DESeq2/GSE253274.csv")
GSE239806 <- read.csv("outputs/DESeq2/GSE239806.csv")
GSE135668 <- read.csv("outputs/DESeq2/GSE135668.csv")

# 02. Filter significantly expressed genes
GSE135668 <- GSE135668 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)
GSE239806 <- GSE239806 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)
GSE253274 <- GSE253274 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)
GSE262612 <- GSE262612 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)

# 03. Create a list of gene sets
gene_sets <- list(
  GSE135668 = unique(na.omit(GSE135668$Gene_ID)),
  GSE239806 = unique(na.omit(GSE239806$Gene_ID)),
  GSE253274 = unique(na.omit(GSE253274$Gene_ID)),
  GSE262612 = unique(na.omit(GSE262612$Gene_ID))
)

# Create Venn diagram
png("figures/Venn Diagram/Venn_diagram.png", units = "in", width = 6, 
    height = 6, res = 2000)

venn.plot <- venn.diagram(
  x = gene_sets,
  filename = NULL,
  fill = c("#99d8c9", "#addd8e", "#bcbddc", "#fec44f"),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c("#2ca25f", "#31a354", "#756bb1", "#e6550d"),
  cat.pos = c(-20, 20, -20, 20),
  cat.dist = c(0.22, 0.22, 0.1, 0.09),
  margin = 0.1,
  lwd = 2,
  disable.logging = TRUE
)

grid.draw(venn.plot)
dev.off()

# 06. Retrieve intersection of three gene sets
intersect <- process_region_data(Venn(gene_sets))

# 07. Extract genes that are common across all studies
intersect_genes <- intersect |> 
  filter(id == "1/2/3/4") |> 
  pull(item) |>  as.data.frame()

colnames(intersect_genes) <- "Gene_ID"

write.csv(intersect_genes, "outputs/Venn Diagram/intersect_genes.csv", row.names = FALSE)


