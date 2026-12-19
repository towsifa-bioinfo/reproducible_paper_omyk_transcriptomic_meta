# Retrieve summary of meta-analysis result
# Load necessary libraries
library(tidyverse)
library(openxlsx)

# Load data
meta_result <- read.xlsx("outputs/Meta-Analysis/Random Effect Model.xlsx")

# Rename columns 
meta_result <- meta_result |> 
  select(Gene_Symbol, randomSummary, randomP, Gene_Description) |> 
  rename(log2FC = randomSummary, P.Value = randomP)

# Define significance thresholds
meta_result <- meta_result %>%
  mutate(Significance = case_when(
    P.Value < 0.05 & log2FC > 1 ~ "Up",
    P.Value < 0.05 & log2FC < -1 ~ "Down",
    TRUE ~ "NoSignificant"
  ))

# Count the number of up-regulated and down-regulated genes
gene_stats <- meta_result %>% 
  filter(Significance != "NoSignificant") %>% 
  group_by(Significance) %>% 
  summarise(
    Count = n(),
    Percentage = n() / nrow(meta_result) * 100
  )
gene_stats

# Extract annotated differentially expressed genes 
annotated_genes <- meta_result |> 
  mutate(Gene_Symbol = na_if(Gene_Symbol, "")) |> # if there have no gene symbol mark it as NA
  filter(!is.na(Gene_Symbol)) |> # remove NA 
  filter(!Significance == "NoSignificant") # remove NoSignifican gene

# Export results
write.xlsx(annotated_genes, 
           "outputs/Meta-Analysis/Filtered_Meta_DEGs_annotated_only.xlsx")


# Load filtered results
filtered_results <- read.xlsx("outputs/Meta-Analysis/Filtered_Meta_DEGs.xlsx") |> 
  select(c(1,14,15)) # c(1,14,15) only take the column of gene id, gene symbol, gene description

stress_genes <- filtered_results[grepl("heat", filtered_results$Gene_Description), ] # grepl("heat"...) this is pattern maching function , searching for heat in gene_description

immune_genes <- filtered_results[grepl("immune", filtered_results$Gene_Description), ] # searching for immune gene in gene description and then save as immune gene

hypoxia_genes <- filtered_results[grepl("hypoxia", filtered_results$Gene_Description), ] # searching for hypoxia gene

damage_genes <- filtered_results[grepl("damage", filtered_results$Gene_Description), ] # searching for damage gene whether the DNA is damage

# Load filtered results
meta_results <- read.xlsx("outputs/Meta-Analysis/Filtered_Meta_DEGs.xlsx") |> 
  select(c(1,14,15))

# Import GeneCards search results
heat_stress <- read.csv("data/GeneCards/GeneCards-SearchResults_heat_stress.csv")
hypoxia <- read.csv("data/GeneCards/GeneCards-SearchResults_hypoxia.csv")

# Merge all datasets
genecards <-
  rbind(heat_stress[, 1:2]) %>% # marge heat_stress and hypoxia and remove duplicate
  rbind(hypoxia[, 1:2]) |> # [, 1:2] select the column only gene symbol description from heat+hypoxia
  distinct() # remove duplicate row gene , make a unique list

#Comparison with Meta-Analysis Results
key_genes <- meta_results |> 
  filter(toupper(Gene_Symbol) %in% genecards$Gene.Symbol)


# Export results
write.xlsx(key_genes, 
           "outputs/Meta-Analysis/Meta_DEGs_key_genes.xlsx")

# Add regulation in the meta_analysis result
meta_key_results <-  read.xlsx("outputs/Meta-Analysis/Filtered_Meta_DEGs.xlsx")

# Define genes based on regulation
meta_key_results <- meta_key_results |>
  select(Gene_ID,Gene_Symbol,Gene_Description, log2FoldChange = randomSummary,
         adj.P = randomP) |> # change the name randomSummary and randomP to log2FoldChang and adj.P
  mutate(Regulation = ifelse(log2FoldChange > 0, "UP", "DOWN"))

