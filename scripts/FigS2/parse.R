#!/usr/bin/env Rscript
library(dplyr)
library(optparse)
library(tidyverse)

#Set Variable2: 1)STgroup (string) 2)main reference genome (string)
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) stop("Usage: Rscript parse.R [ST group name] [main reference genome name]")

ST_group =args[[1]]
reference=args[[2]]

test_function <- function(ST_group,reference){
  return(paste0("Input:",ST_group, ", Reference:", reference))
}

test_function(ST_group,reference)

#Load ST group
list_dir="data/Phylogroup/list"
list_files=list.files(path = list_dir, full.names = TRUE, recursive = FALSE)
list_file <- list_files[basename(list_files) == ST_group]
content=read.table(list_file)$V1
cat("Number of strains in",ST_group,":",length(content))

#parse ANI
parse.ANI <- function(ST_group,reference){
  print("Parsing ANI results...")
  dir="data/Phylogroup/ANI/fastani_final.txt"
  ANI_df=read.table(dir,header=TRUE, sep="\t")
  #remove .fasta from strain name
  ANI_df[] <- lapply(ANI_df, function(x) {
    gsub(".fasta|.fna", "", x)
  })
  
  #make ANI list
  ANI_list <- list()
  ANI_list_name <- paste0("ANI_", ST_group)
  ANI_list[[ANI_list_name]] <- ANI_df %>%
    filter(match==reference) %>%
    filter(query %in% content) %>% 
    select(query,match,ANI)
  cat("Are all strains mentioned included in the ANI data?:", all(content %in% ANI_list[[ANI_list_name]]$query),"\n")
  
  output_file=paste0("./ANI/",ANI_list_name,".tsv")
  write.table(ANI_list[[ANI_list_name]],file=output_file,sep="\t",quote=FALSE,na="",row.names=FALSE)
  cat("ANI parsing file written for",ST_group)
}

parse.ANI(ST_group,reference)


#parse cgMLST
parse.cgMLST <- function(ST_group,reference){
  print("Parsing cgmlst results...")
  
  file_paths=Sys.glob("data/Phylogroup/cgMLST/cgmlst*.csv") # read all cgMLST results since i added additional strain later
  # read all cgmlst results & append 
  cgmlst_df <- data.frame() # make empty dataframe
  for (file_path in file_paths){
    result=read.table(file_path,header = TRUE,sep=",")
    result<-result %>% 
      select(Genome.Name, Gene, Allele.ID)
    cgmlst_df<-bind_rows(cgmlst_df,result)
  }
  
  cgmlst_list=list()
  cgmlst_list_name =paste0("cgmlst_",ST_group)
  cgmlst_list[[cgmlst_list_name]]=cgmlst_df %>% 
    select(Genome.Name, Gene, Allele.ID) %>% 
    filter(Genome.Name %in% content)
  cgmlst_list=cgmlst_list[[cgmlst_list_name]]
  
  cgmlst_list <- cgmlst_list %>% 
    pivot_wider(names_from=Gene,values_from=Allele.ID)
  colnames(cgmlst_list)[1] <- "isolate"
  cat("Are all strains mentioned included in the cgMLST data?:", all(content %in% cgmlst_list$isolate),"\n")
  
  #convert as character in case there are novel alleles
  cgmlst_list <- cgmlst_list %>% mutate(across(-isolate, as.character))
  
  #count no. of missing alleles
  cgmlst_list <- cgmlst_list %>%
    mutate(missing = rowSums(is.na(across(-isolate))),.after=isolate) 
  
  #Calculate allelic difference - for missing allele, assume they are same as reference strain 
  cgmlst_ref<-cgmlst_list[cgmlst_list$isolate==reference,][3:ncol(cgmlst_list)]
  allelic_difference <- rowSums(mapply(
    function(a, b) (a != b) & !is.na(a) & !is.na(b),
    cgmlst_list[, 3:ncol(cgmlst_list)], cgmlst_ref
  ))
  cgmlst_list <- cgmlst_list %>% 
    mutate(difference=allelic_difference,.after=missing) %>% 
    select(isolate,missing,difference)
  
  output_file=paste0("data/Phylogroup/cgMLST/",cgmlst_list_name,".tsv")
  write.table(cgmlst_list,file=output_file,sep="\t",quote=FALSE,na="",row.names=FALSE)
  cat("cgmlst parsing file written for",ST_group)
  
  
}

parse.cgMLST(ST_group,reference)
  
 
