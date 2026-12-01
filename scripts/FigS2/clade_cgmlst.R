library(dplyr)
library(tidyverse)
library(gplots)

#Load ST group
list_dir="data/Phylogroup/list"
cgmlst_list_files=list.files(path = list_dir, full.names = TRUE, recursive = FALSE)

#specify your file
cgmlst_files<-Sys.glob("data/Phylogroup/cgMLST/cgmlst*.csv")
cgMLST_data <- data.frame()
for (file_path in cgmlst_files){
  result<-read.csv(file_path, header=T, sep=",")
  cgMLST_data <- bind_rows(cgMLST_data, result)
}

#Variable 1)ST_group:STxx 2)strain_order: read from iToL Tree leaves
cgMLST.parse <- function(ST_group){
  #Extract strains of interest
  cat("Parsing cgMLST results for",ST_group,"...\n")
  
  #Load ST group
  list_file <- cgmlst_list_files[basename(cgmlst_list_files) == ST_group]
  content=read.table(list_file)$V1
  
  #specify strain order according to the tree
  strain_order=read.table("clipboard",sep="\t")$V1
  strain_order=gsub("/","_",strain_order)
  strain_order=gsub("C 7641","C_7641",strain_order)
  strain_order=gsub("CNCTC 6536","CNCTC_6536",strain_order)
  strain_order=unlist(lapply(strain_order,function(x) strsplit(x," ",TRUE)[[1]][1]))
  
  clade_cgmlst <-cgMLST_data %>% 
    select(Genome.Name, Gene, Allele.ID) %>% 
    filter(Genome.Name %in% content)
  
  
  #Check if all the strains exist in cgmlst dataframe
  result=all(strain_order %in% unique(clade_cgmlst$Genome.Name))
  cat("Do all strains exist in cgMLST result?:",result,"\n")
  
  clade_cgmlst <- clade_cgmlst %>% 
    pivot_wider(names_from=Gene,values_from=Allele.ID)
  colnames(clade_cgmlst)[1] <- "isolate"
  
  #convert as character in case there are novel alleles
  clade_cgmlst <- clade_cgmlst %>% mutate(across(-isolate, as.character))
  
  #convert into matrix
  clade_cgmlst <- as.data.frame(clade_cgmlst)
  rownames(clade_cgmlst) <- clade_cgmlst $isolate
  clade_cgmlst $isolate <- NULL
  clade_cgmlst  <- as.matrix(clade_cgmlst )
  
 
  #Calculate allelic difference - for missing allele, assume they are same as reference strain 
  calculate_difference <- function(profile1, profile2) {
    sum(profile1 != profile2 & !is.na(profile1) & !is.na(profile2))
  }
  n <- nrow(clade_cgmlst)
  difference_matrix <- matrix(0, n, n)
  # Fill the matrix with allelic differences
  for (i in 1:(n-1)) {
    for (j in (i+1):n) {
      difference_matrix[i, j] <- calculate_difference(clade_cgmlst[i, ], clade_cgmlst[j, ])
      difference_matrix[j, i] <- difference_matrix[i, j]  # Symmetric
    }
  }
  
  rownames(difference_matrix) <- rownames(clade_cgmlst)
  colnames(difference_matrix) <- rownames(clade_cgmlst)
  
  # Reorder the allelic difference matrix so that it matches the tree order 
  difference_matrix <-difference_matrix[strain_order,strain_order]
  
  #write the result
  output_file=paste0("data/Phylogroup/cgMLST/pairwise matrix/",ST_group,".tsv")
  write.table(difference_matrix,output_file,sep="\t",quote=FALSE)
  
  #save the result
  output_file=paste0("data/Phylogroup/cgMLST/Heatmap/",ST_group,".pdf")
  pdf(output_file, height=13, width=25)
  heatmap.2(as.matrix(difference_matrix), trace="n",
            Rowv = FALSE,
            Colv = FALSE,key=TRUE,keysize=0.5,mar=c(20,20),
            cellnote = difference_matrix,
            notecex=0.3, notecol="black")
  dev.off()
}


cgMLST.parse("ST8") #Example run



