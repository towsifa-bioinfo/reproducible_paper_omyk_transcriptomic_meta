
# 00. Load required packages
library(MetaVolcanoR)
library(tidyverse)
library(biomaRt)
library(openxlsx)
library(dplyr)


# 01. Define datasets
gsedata <- c("GSE262612",
             "GSE253274",
             "GSE239806",
             "GSE135668")


# 02. Generate file paths
results <- paste0("outputs/DESeq2/", gsedata, ".csv")

# 03. Read all files into a list
names(studies) <- gsedata

# 4 Sanity check: every study must have the right columns
stopifnot(all(sapply(studies, function(d)
  all(c("Gene_ID", "log2FoldChange", "lfcSE", "padj") %in% names(d)))))

# 5 CLEAN: keep exactly the 4 columns REM needs, one Gene_ID column
studies <- lapply(studies, function(d) {
  d <- d[, !duplicated(names(d)), drop = FALSE]   # drop duplicate-named columns
  d[, c("Gene_ID", "log2FoldChange", "lfcSE", "padj"), drop = FALSE]
})

# 6 Consistency check: same gene-identifier type across studies
sapply(studies, function(d) head(d$Gene_ID, 3))


# 7 Output folder (rem_mv needs it to exist to write the PDF)
dir.create("figures/Meta-Analysis/", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/Meta-Analysis/", recursive = TRUE, showWarnings = FALSE)


# 8 Meta-Analysis — Random Effect Model
meta_degs_rem <- rem_mv(diffexp = studies,
                        pcriteria = 'padj',
                        foldchangecol = "log2FoldChange",
                        genenamecol = "Gene_ID",
                        geneidcol = "Gene_ID",
                        collaps = TRUE,
                        vcol = "lfcSE",
                        cvar = FALSE,
                        llcol = NULL,
                        rlcol = NULL,
                        metathr = 0.01,
                        jobname = "RandomEffectModel_MetaVolcano",
                        outputfolder = "figures/Meta-Analysis/",
                        draw = 'PDF',
                        ncores = 1)

meta_results <- meta_degs_rem@metaresult
head(meta_results)

# Annotation (rainbow trout)

# 9 Connect
mart <- useEnsembl(biomart = "genes", dataset = "omykiss_gene_ensembl")

# 10 Fetch annotations REM gene IDs
annotations <- getBM(
  attributes = c("ensembl_gene_id", "external_gene_name", "description"),
  filters    = "ensembl_gene_id",
  values     = unique(meta_results$Gene_ID),
  mart       = mart
)

# 11 Merge with REM results and rename columns
annotated_results <- merge(meta_results, annotations,
                           by.x = "Gene_ID", by.y = "ensembl_gene_id",
                           all.x = TRUE) |>
  rename(Gene_Symbol = external_gene_name,
         Gene_Description = description)

head(annotated_results)

# 12 Save
write.xlsx(annotated_results, "outputs/Meta-Analysis/Random Effect Model.xlsx")

# Load meta analysis results
annotated_results <- read.xlsx("outputs/Meta-Analysis/Random Effect Model.xlsx")

# 13 Filter out DEGs
# Filtering based on statistical significance
significant_genes <- annotated_results |> 
  filter(randomP < 0.05)

# 14 Filtering based reliable effect size estimates
key_genes <- significant_genes |> 
  filter(abs(randomSummary) >= 1)

# 15 Save filtered results
write.xlsx(key_genes,
           "outputs/Meta-Analysis/Filtered_Meta_DEGs.xlsx")

# 16 Define datasets
gsedata <- c("GSE262612",
             "GSE253274",
             "GSE239806",
             "GSE135668")

# 17 Generate file paths
results <- paste0("outputs/DESeq2/", gsedata, ".csv")

# 18 Read all files into a list and name them properly
studies <- lapply(results, read.csv)
names(studies) <- gsedata

# 19 Combining-approach: Mean
meta_degs_comb <- combining_mv(diffexp= studies,
                               pcriteria='padj',
                               foldchangecol= "log2FoldChange",
                               genenamecol= "Gene_ID",
                               metafc= 'Mean',
                               metathr= 0.01, 
                               collaps= TRUE,
                               jobname= "MetaVolcano",
                               outputfolder= "figures/Meta-Analysis/",
                               draw= 'PDF')

write.xlsx(meta_degs_comb@metaresult, "outputs/Meta-Analysis/Meta_combining-approach_mean.xlsx")

# 20 Load Venn Diagram results
intersect <- read.csv("outputs/Venn Diagram/intersect_genes.csv")

combined_meta <- meta_degs_comb@metaresult

intersects <- combined_meta |> 
  filter(Gene_ID %in% intersect$Gene_ID)

# 21 Fetch gene annotations
annotations <- getBM(
  attributes = c("ensembl_gene_id",
                 "external_gene_name",
                 "description"),
  filters = "ensembl_gene_id",
  values = intersects$Gene_ID,
  mart = mart
)

# 22 Merge annotations directly with the combined results
intersec_results <- merge(intersects, 
                          annotations, 
                          by.x = "Gene_ID", 
                          by.y = "ensembl_gene_id", 
                          all.x = TRUE)

intersec_results <- intersec_results |>
  rename(`Gene Symbol` = external_gene_name, 
         `Gene Description` = description)

write.csv(intersec_results,
          "outputs/Meta-Analysis/Meta_combining-approach_mean_intersect_genes.csv",
          row.names = FALSE)

# 23 Define datasets
gsedata <- c("GSE135668",
             "GSE262612")

# 24 Generate file paths
heat_results <- paste0("outputs/DESeq2/", gsedata, ".csv")

# 25 Read all files into a list and name them properly
heat_studies <- lapply(heat_results , read.csv)
names(heat_studies) <- gsedata

# Combining-approach: Mean
meta_degs_comb <- combining_mv(heat_studies,
                               pcriteria='padj',
                               foldchangecol= "log2FoldChange",
                               genenamecol= "Gene_ID",
                               metafc= 'Mean',
                               metathr= 0.01, 
                               collaps= TRUE,
                               jobname= "MetaVolcano",
                               outputfolder= "figures/Meta-Analysis/",
                               draw= 'PDF')

heat_meta <- meta_degs_comb@metaresult

# 26 Set up biomaRt for annotation
mart <- useMart("ensembl", dataset = "omykiss_gene_ensembl")

# 27 Fetch gene annotations
annotations <- getBM(
  attributes = c("ensembl_gene_id",
                 "external_gene_name",
                 "description"),
  filters = "ensembl_gene_id",
  values = heat_meta$Gene_ID,
  mart = mart
)

# 28 Merge annotations directly with the combined results
heat_results <- merge(heat_meta, 
                      annotations, 
                      by.x = "Gene_ID", 
                      by.y = "ensembl_gene_id", 
                      all.x = TRUE)

write.csv(heat_results,
          "outputs/Meta-Analysis/Meta_combined_heat_studies.csv",
          row.names = FALSE)

# for hypoxia
# 29 Define datasets 
gsedata <- c("GSE239806",
             "GSE262612")


# 30 Generate file paths
hypoxia <- paste0("outputs/DESeq2/", gsedata , ".csv")

# 31 Read all files into a list and name them properly
hypoxia_studies <- lapply(hypoxia , read.csv)
names(hypoxia_studies) <- gsedata

# Combining-approach: Mean
meta_degs_comb <- combining_mv(hypoxia_studies,
                               pcriteria='padj',
                               foldchangecol= "log2FoldChange",
                               genenamecol= "Gene_ID",
                               metafc= 'Mean',
                               metathr= 0.01, 
                               collaps= TRUE,
                               jobname= "MetaVolcano",
                               outputfolder= "figures/Meta-Analysis/",
                               draw= 'PDF')

hypoxia_meta <- meta_degs_comb@metaresult

# 32 Set up biomaRt for annotation
mart <- useMart("ensembl", dataset = "omykiss_gene_ensembl")

# 33 Fetch gene annotations
annotations <- getBM(
  attributes = c("ensembl_gene_id",
                 "external_gene_name",
                 "description"),
  filters = "ensembl_gene_id",
  values = hypoxia_meta$Gene_ID,
  mart = mart
)

# 34 Merge annotations directly with the combined results
hypoxia_results <- merge(hypoxia_meta, 
                         annotations, 
                         by.x = "Gene_ID", 
                         by.y = "ensembl_gene_id", 
                         all.x = TRUE)

write.csv(hypoxia_results,
          "outputs/Meta-Analysis/Meta_combined_hypoxia_studies.csv",
          row.names = FALSE)

