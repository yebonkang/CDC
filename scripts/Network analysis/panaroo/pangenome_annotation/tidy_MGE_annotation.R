rm(list=ls())

library(readxl)
library(dplyr)

#####Load files######
#MGE annotation result
file<-"MGE_hits_filtered.tsv"
annotation<-read.table(file,header=TRUE)

#database
file<-"C:\\Users\\bigye\\OneDrive\\바탕 화면\\tool_scripts & database\\mobileOG-db-beatrix-1.6-All.csv"
MGE_DB<-read.csv(file)


annotation<- annotation %>% 
  mutate(mobileOG_id=gsub("\\|.*","",annotation$sseqid)) %>% 
  relocate(mobileOG_id,.after=qseqid)
#Choose one with the highest bit score
annotation<- annotation %>% 
  group_by(qseqid) %>% 
  slice_max(order_by=bitscore, n=1) %>% 
  ungroup()


merged_annotation<-annotation %>% 
  left_join(select(MGE_DB,mobileOG.Entry.Name,Manual.Annotation,	Major.mobileOG.Category),by=c("mobileOG_id"="mobileOG.Entry.Name"))

write.table(merged_annotation,"MGE_annotation.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="")
