rm(list=ls())

library(tidyverse)


##pyseer global
file<-"pyseer_binary/pyseer_gene_results.tsv"
res_pyseer <- read.delim(file)

#lrt-pvalue < threshold & beta > 0 & no “bad-chi”
treshold<-9.72E-06
res_pyseer_tidy<-res_pyseer %>% 
  filter(lrt.pvalue < treshold & beta > 0 & !grepl("bad-chi", notes))

