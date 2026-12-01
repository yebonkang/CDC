rm(list=ls())
library(dplyr)
library(stringr)
library(readxl)

result_list=list.files("scoary_clade/COMPILED/", pattern="*result.tsv", full.names=T)

#write summary file
summary_output="scoary_clade/filtering_summary.tsv"
write.table(data.frame(Clade=character(), Initial_Associations=integer(), After_Filtering=integer()), summary_output, sep="\t", quote=F, row.names=F)

##Threshold: fisher q-value < 0.05 & sensitivity >= 70 specificity >=70
threshold_val=0.05

for (file in result_list){
  res <- read.delim(file)
  clade=gsub("scoary_clade/COMPILED/(.*)_result.tsv", "\\1", file)
  cat(paste0("Processing clade:", clade, "\n"))
  cat("Initial number of associations:", nrow(res), "\n")
  
  
  res <- res %>% 
    filter(fisher_q<threshold_val) %>% 
    filter(sensitivity>=70 & specificity>=70) %>% 
    filter(odds_ratio>1) %>% 
    arrange(fisher_q)
  cat("After filtering:", nrow(res), "\n")
  out_dir="scoary_clade/filtered_results/"
  if (!dir.exists(out_dir)){
    dir.create(out_dir)
  }
  output=paste0(out_dir, clade, "_sig.tsv")
  write.table(res, output, sep="\t", quote=F, row.names=F)
  
  summary_df <- data.frame(
    Clade = clade,
    Initial_Associations = nrow(read.delim(file)),
    After_Filtering = nrow(res)
  )
  write.table(summary_df, summary_output, sep="\t", quote=F, row.names=F, col.names=F,append=TRUE)
}

