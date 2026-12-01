rm(list=ls())

library(readr)
library(dplyr)
library(stringr)
library(readxl)
library(tidyverse)

#Load all the files  
in_dir <- "../scoary_clade/filtered_results v2 names fixed"
out_dir <- "."
anno_file <- "./panaroo/pangenome_annotation/summary_table.xlsx"


# Optional: keep top N genes overall by weight metric (by default, use 0, or keep all the genes)
top_n <- 300

#------------------------------
# Input files
#------------------------------
files <- list.files(in_dir, pattern="_sig\\.tsv$", full.names=TRUE)
if (length(files) == 0) {
  stop(paste0("No input files found in: ", in_dir))
}

dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

#------------------------------
# Build edge table
#------------------------------
edge_list <- list() # compiled list of edges 

for (file in files) {
  clade <- basename(file) %>% str_remove("_sig\\.tsv$")
  cat("Processing clade:", clade, "\n")

  df <- read.delim(file, header=TRUE, check.names=FALSE)
  if (nrow(df) == 0) next

  df2 <- df %>%
    transmute(
      source = clade,
      target = Gene,
      fisher_q = fisher_q,
      sensitivity = sensitivity,
      specificity = specificity,
      odds_ratio
    ) %>%
    filter(!is.na(target), target != "")

  if (nrow(df2) == 0) next

  df2 <- df2 %>%
    mutate(
      direction = case_when(
        !is.na(odds_ratio) & odds_ratio > 1 ~ "enriched",
        TRUE ~ "neutral"
      ),
      weight =pmax(0, -log10(pmax(fisher_q, 1e-30))) #minimum threshold 
    )

  edge_list[[clade]] <- df2
}

edges <- bind_rows(edge_list)
if (nrow(edges) == 0) {
  stop("No edges remaining.")
}

#------------------------------
# Build node table
#------------------------------
clade_nodes <- edges %>%
  count(source, name = "degree") %>%
  rename(name = source) %>%
  mutate(node_type = "Clade")

gene_nodes <- edges %>%
  count(target, name = "degree") %>%
  rename(name = target) %>%
  mutate(node_type = "Gene")

nodes <- bind_rows(clade_nodes, gene_nodes)

# Add annotation from summary_table.xlsx (for gene nodes)
anno <- read_excel(anno_file)

anno_small <- anno %>%
  transmute(
    name = Gene,
    Plot_class = Plot_class,
    Primary_label = Primary_label,
    label_source = label_source,
    Gene_name = Gene_name,
    Description = Description
  ) %>%
  filter(!is.na(name), name != "") %>%
  distinct(name, .keep_all=TRUE)

nodes<- nodes %>%
  left_join(anno_small, by="name") %>%
  mutate(
    Plot_class = ifelse(node_type == "Clade", "Clade", Plot_class),
    Primary_label = ifelse(node_type == "Clade", "Clade", Primary_label),
    label_source = ifelse(node_type == "Clade", "Clade", label_source),
    Gene_name = ifelse(node_type == "Clade", name, Gene_name),
    Description = ifelse(node_type == "Clade", "Clade node", Description)
  ) %>%
  select(name, node_type, degree, Plot_class, Primary_label, label_source, Gene_name, Description) 

### Just for the visualization purpose, tweak the plot class
nodes<- nodes %>% 
  mutate(Plot_class2=case_when(
    label_source=="Clade" ~ "Clade",
    label_source=="Eggnog" ~ sub("/.*","",Plot_class),
    TRUE ~ Plot_class
  )) %>% 
  relocate(Plot_class2,.after=Plot_class)


#Filter out genes in "Hypothetical/Others" & "MGE" category
nodes_small<-nodes %>% 
  filter(Plot_class2 != "Hypothetical/Unknown") %>% 
  filter(Plot_class2 != "MGE") %>% 
  filter(Plot_class2 != "Replication/Recombination") %>% 
  mutate(Plot_name=ifelse(str_detect(Gene_name,"group_"),"",Gene_name))
  

#Also filter edges according to the nodes
edges_small<-edges %>% 
  filter(target%in%nodes_small$name)

#------------------------------
# Now select top N genes to show in network figure
#------------------------------
if (top_n > 0) {
   top_n_genes<-edges_small %>%
    group_by(target) %>% 
    slice_max(order_by = weight, n = 1, with_ties = FALSE) %>% 
     ungroup() %>% 
     arrange(desc(weight)) %>% 
    slice_head(n=top_n) %>% pull(target)
     
  edges_small <- edges_small %>% 
    filter(target %in% top_n_genes)
  
  nodes_small <- nodes_small %>% 
    filter(node_type=="Clade" | name %in% top_n_genes)
  
  out_dir="./top genes"
  dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
}

#Add top 30 as different color for later purposes
edges_small<- edges_small %>% 
  arrange(desc(weight)) %>% 
  mutate(top_result=row_number() <= 30)

write.table(
  edges_small,
  file=file.path(out_dir, "network_edges.tsv"),
  sep="\t", row.names=FALSE, quote=FALSE
)

write.table(
  nodes_small,
  file=file.path(out_dir, "network_nodes.tsv"),
  sep="\t", row.names=FALSE, quote=FALSE
)

