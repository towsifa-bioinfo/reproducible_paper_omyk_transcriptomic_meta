# Common differentially expressed genes across heat stress studies
# 00. Load required packages
library(tidyverse)
library(ggVennDiagram)
library(VennDiagram)
library(openxlsx)

# 01. Load datasets
GSE262612 <- read.csv("outputs/DESeq2/GSE262612.csv")
GSE135668 <- read.csv("outputs/DESeq2/GSE135668.csv")

# 02. Filter significantly expressed genes
GSE262612 <- GSE262612 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)
GSE135668 <- GSE135668 |> filter(padj < 0.05 & abs(log2FoldChange) > 1)

# 03. Create a list of gene sets
gene_sets <- list(
  GSE262612 = GSE262612$Gene_ID,
  GSE135668 = GSE135668$Gene_ID
)

# Create Venn diagram
png("figures/Venn Diagram/Venn_diagram_heat_stress.png",
    units = "in", width = 6, 
    height = 6, res = 2000)

venn.plot <- venn.diagram(
  x = gene_sets,
  filename = NULL,
  fill = c("#99d8c9", "#fec44f"),
  alpha = 0.6,
  cex = 0.8,
  cat.cex = 1,
  cat.col = c("#31a354","#e6550d"),
  cat.pos = c(0, 0),
  cat.dist = c(0.02 , 0.02),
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
  filter(id == "1/2") |> 
  pull(item) |>  as.data.frame()

colnames(intersect_genes) <- "Gene_ID"

write.csv(intersect_genes, "outputs/Venn Diagram/intersect_heat_genes.csv", row.names = FALSE)

