rm(list=ls())

library(readxl)
library(dplyr)
library(xlsx) 

## Read significant genome list
file <- "data/Genome_list_sig.xlsx"
list_patho <- read_excel(file)
n <- nrow(list_patho) # 153


## Read sporadic genome list 
file <- "data/Genome_list_sporadic.xlsx"
list_sporadic <- read_excel(file)
table(list_sporadic$Phylogroup)

# only select occurrence = 1
list_sporadic<-list_sporadic %>% 
  add_count(Phylogroup) %>% 
  filter(n==1)
sampled <- sample(list_sporadic$NCBI_id, size=n, replace=FALSE)

list_sporadic_sampled <- list_sporadic %>% 
  filter(NCBI_id %in% sampled)

write.xlsx(as.data.frame(list_sporadic_sampled),"data/Genome_list_sporadic_sampled.xlsx",row.names = FALSE,showNA=FALSE)


##prepare input for Scoary
## subset list: separated list of isolates (csv) --restrict_to
scoary_subset <- c(list_patho$NCBI_id,list_sporadic_sampled$NCBI_id)
#write.table(scoary_subset,"scoary_subset.csv",sep=",",eol=",",col.names=FALSE,row.names=FALSE,quote=FALSE)
  
## binary traits - pathogenic (1) vs. sporadic (0)
traits <- data.frame(Isolates=scoary_subset) %>% 
  mutate(Significant.clades=ifelse(Isolates %in% list_patho$NCBI_id,1,0))
#write.csv(traits,"traits.csv",row.names=FALSE,quote=FALSE)

## Gene list
file <- "panaroo/gene_presence_absence_panaroo.csv"
gene_list <- read.table(file,header=TRUE,sep=",",quote="",check.names = FALSE)

#Let's just subset from here?
all(scoary_subset%in% colnames(gene_list))
gene_list_subset <- gene_list[,colnames(gene_list)%in%scoary_subset]
#add first column 
gene_list_subset<-cbind(Gene=gene_list$Gene,gene_list_subset)

write.csv(gene_list_subset,"gene-list.csv",row.names=FALSE,quote=FALSE)

