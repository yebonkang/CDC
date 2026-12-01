rm(list=ls())
library(dplyr)
library(tidyverse)
library(gplots)
library(RColorBrewer)

#Load ST group
list_dir="data/Phylogroup/list"
list_files=list.files(path = list_dir, full.names = TRUE, recursive = FALSE)

data <- read.table("data/Phylogroup/fastani_final.txt", header=TRUE,sep="\t")
data_matrix <-data.frame(query=data$query, match=data$match, cor=data$ANI)
data_matrix <- as.data.frame.matrix(xtabs(cor ~ ., data_matrix))
#For self-ANI: make it symmetrical (take lower value)
data_matrix <- as.matrix(data_matrix)
data_matrix <- pmin(data_matrix, t(data_matrix) , na.rm = TRUE)
colnames(data_matrix) <- gsub(".fasta|.fna", "", colnames(data_matrix))
rownames(data_matrix) <- gsub(".fasta|.fna", "", rownames(data_matrix))


#Variable 1)ST_group:STxx 2)strain_order: read from iToL Tree leaves
ANI.plot <- function(ST_group){
  #Extract strains of interest
  cat("Parsing ANI results for",ST_group,"...\n")
  
  #Load ST group
  list_file <- list_files[basename(list_files) == ST_group]
  content=read.table(list_file)$V1
  
  #specify strain order according to the tree
  strain_order=read.table("clipboard",sep="\t")$V1
  strain_order=gsub("/","_",strain_order)
  strain_order=gsub("C 7641","C_7641",strain_order)
  strain_order=gsub("CNCTC 6536","CNCTC_6536",strain_order)
  strain_order=gsub("3568-07","3568_07",strain_order)
  strain_order=unlist(lapply(strain_order,function(x) strsplit(x," ",TRUE)[[1]][1]))

  #Check if all the strains exist in ANI matrix
  result=all(strain_order %in% rownames(data_matrix))
  cat("Do all strains exist in ANI result?:",result,"\n")
  
  ANI_matrix <- data_matrix[content,content] #parse!
  ANI_matrix <-ANI_matrix[strain_order,strain_order] # reorder
  ANI_matrix<-as.matrix(ANI_matrix)
  ANI_matrix[]<-as.numeric(sprintf("%.2f", ANI_matrix))


  #write the result
  output_file=paste0("data/Phylogroup/ANI/pairwise matrix/",ST_group,".tsv")
  write.table(ANI_matrix,output_file,sep="\t",quote=FALSE)
  
  #Plotting
  dissimilarity_matrix <- 100 - ANI_matrix
  color_palette <- colorRampPalette(brewer.pal(9, "YlOrRd"))(100)
  col_breaks <- seq(min(ANI_matrix), 100, length=101) # has to be one more than no. of colors
  
  output_file=paste0("data/Phylogroup/ANI/heatmap/",ST_group,".pdf")
  pdf(output_file, height=10, width=15)
  heatmap.2(as.matrix(ANI_matrix), trace="n",col=color_palette, breaks=col_breaks,
            Rowv = FALSE,
            Colv = FALSE,key=TRUE,keysize=0.7,mar=c(20,20),
            cellnote = ANI_matrix,
            notecex=0.3, notecol="black")
  dev.off()
  }

ANI.plot("ST8") #Example run

