rm(list=ls())

library(readxl)
library(dplyr)

#####Load files######
#VF annotation result
file<-"vf_hits_filtered.tsv"
annotation<-read.table(file,header=TRUE)

#VF database
file<-"VFDB_setA_pro_description.xlsx"
VF_DB<-read_excel(file)


annotation<- annotation %>% 
  mutate(vfg_id=gsub("\\(.*","",annotation$sseqid)) %>% 
  relocate(vfg_id,.after=qseqid)

merged_annotation<-annotation %>% 
  left_join(select(VF_DB,vfg_id,VFID,VF_Name,gene_symbol,VFcategory),by=c("vfg_id"="vfg_id"))

write.table(merged_annotation,"VF_annotation.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="")
