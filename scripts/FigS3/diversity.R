#!/usr/bin/env Rscript
rm(list=ls())

library(dplyr)
library(tidyverse)
library(ape)
library(ggtree)
library(readxl)

#output file
output_file<-"data/Phylogroup/Diversity/diversity_calculation_output.tsv"
write_tsv(data.frame(ST_clade=character(),
               Total_strains=numeric(),
               Mean_pairwise_distance=numeric(),
               Mean_pairwise_ANI=numeric()),
          output_file)

#Read tree -> save tree variables in the list 
read_tree <- function(group){
  # read newick tree file from the final tree
  file <-paste0("data/Phylogroup/Recombination/fixed_tree_output_relabeled/",group, ".newick")
  tree<- read.tree(file)
  cat("################################################\n")
  cat("ST clade: ", group, "\n")
  cat("Is the tree rooted?: ", is.rooted(tree), "\n") #check if rooted
  cat("Total no. of strains in the tree: ", length(tree$tip.label), "\n") #call total no. of strains
  n <- length(tree$tip.label)
  strains<-tree$tip.label
  
  tree.var <-list(tree=tree,
       n=n,
       strains=strains)
  return(tree.var)
}


#Calculate sum(pariwise branch length)
branch_length <- function(group){
  #Call the variables saved in the list
  tree.var<- read_tree(group)
  tree <- tree.var$tree
  n<-tree.var$n
  strains<-tree.var$strains
  
  # calculate pairwise distances
  d <- cophenetic.phylo(tree)
  
  #calculate mean pairwise diatnace
  MPD <- 2/n/(n-1)*sum(d[upper.tri(d, diag = FALSE)])
  
  div.params<-list(
    Total_strains=strains,
    Mean_pairwise_distance=MPD)
  cat("Mean pairwise distance: ", MPD, "\n")
  return(div.params)
  }

## Load ANI results
data <- read.table("data/Phylogroup/fastani_final.txt", header=TRUE,sep="\t")
data_matrix <-data.frame(query=data$query, match=data$match, cor=data$ANI)
data_matrix <- as.data.frame.matrix(xtabs(cor ~ ., data_matrix))
#For self-ANI: make it symmetrical (take lower value)
data_matrix <- as.matrix(data_matrix)
data_matrix <- pmin(data_matrix, t(data_matrix) , na.rm = TRUE)
colnames(data_matrix) <- gsub(".fasta|.fna", "", colnames(data_matrix))
rownames(data_matrix) <- gsub(".fasta|.fna", "", rownames(data_matrix))

#Calculate ANI
ANI_comparison <- function(group){
  #Call variables saved in the list
  div.params<- branch_length(group)
  n<-length(div.params$Total_strains)
  strains<-div.params$Total_strains
  
  #Check if all the strains exist in ANI matrix
  CHECK=all(strains %in% rownames(data_matrix))
  cat("Do all strains exist in the ANI matrix?: ", ifelse(CHECK, "yes","no"), "\n")
  
  ANI_matrix <- data_matrix[strains,strains] #parse!
  ANI_matrix<-as.matrix(ANI_matrix)
  ANI_matrix[]<-as.numeric(sprintf("%.2f", ANI_matrix))
  
  upper_tri <- ANI_matrix[upper.tri(ANI_matrix)]
  mean_ANI <- as.numeric(sprintf("%.2f",mean(upper_tri, na.rm = TRUE)))
  cat("Mean pairwise ANI: ", mean_ANI, "\n")
  
  result_list<-list(ST_clade=group,
         Total_strains=n,
         Mean_pairwise_distance=div.params$Mean_pairwise_distance,
         Mean_pairwise_ANI=mean_ANI)
  
  return(result_list)
}

#Write output
write_output<- function(group){
  result<- ANI_comparison(group)
  write_tsv(as.data.frame(result), output_file, append=TRUE)
}
  

# Call functions
group_list<-read.table("data/Phylogroup/list.txt", header=FALSE, stringsAsFactors=FALSE)$V1
for (group in group_list){
  write_output(group)
}






