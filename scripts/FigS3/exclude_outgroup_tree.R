rm(list=ls())

library(dplyr)
library(tidyverse)
library(ape)

fix_tree <- function(group){
  cat("ST clade: ", group, "\n")
  file <-paste0("data/Phylogroup/Recombination/Tree_v1/",group, "_tree.newick") 
  tree<- read.tree(file)
  cat("Is the tree rooted?: ", is.rooted(tree), "\n") #check if rooted
  
  #Read ingroup file
  file <- paste0("data/Phylogroup/Recombination/list/",group,"_ingroup") 
  ingroup<-read.table(file,header=FALSE,sep="\t")$V1

  # Remove outgroup tips
  all<-tree$tip.label
  include<-all[grepl(paste(ingroup,collapse="|"),all)]
  exclude<-all[!all%in%include]
  new_tree <-drop.tip(tree,tip=exclude)
  cat("Is the new tree rooted?: ", is.rooted(new_tree), "\n") #check if rooted
  
  #Save tree
  output_tree=paste0("data/Phylogroup/Recombination/fixed_tree_output/",group,".newick")
  write.tree(new_tree, file = output_tree)
}

#Example)
group="ST438"
fix_tree(group)

list_path="data/Phylogroup/Recombination/list"
list_files<-list.files(list_path)
list_files<-list_files[!grepl("_ingroup$",list_files)]
for (group in list_files){
  cat("Working with ",group)
  fix_tree(group)
}
