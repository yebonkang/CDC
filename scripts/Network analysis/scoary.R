rm(list=ls())
library(readxl)
library(dplyr)
library(tidyverse)

file="./Genome_list_ALL.xlsx"
strains_df=read_excel(file,sheet=1)
strains=strains_df$NCBI_id
phylogroup_df=read_excel(file,sheet=2)


#### Generate gene list file ########
## Gene list
file <- "panaroo/gene_presence_absence.csv"
gene_list <- read.table(file,header=TRUE,sep=",",quote="",check.names = FALSE)
gene_list<-gene_list[,-c(2:3)]
##check
all(strains%in% colnames(gene_list))
all(colnames(gene_list)[-1]%in%strains)
#write.csv(gene_list,"gene-list.csv",row.names=FALSE,quote=FALSE)


### Generate traits file - each clade########
trait_df=strains_df %>% 
  select(NCBI_id,Phylogroup)
trait_df=trait_df %>% 
  pivot_wider(names_from = Phylogroup,values_from = Phylogroup)
trait_df<-trait_df %>% 
  mutate(across(-NCBI_id, ~ ifelse(is.na(.), 0, 1)))
#write.csv(trait_df,"trait_clade.csv",row.names=FALSE,quote=FALSE)
