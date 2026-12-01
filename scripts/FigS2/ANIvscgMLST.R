rm(list=ls())
library(dbplyr)
library(tidyverse)

###Comparing with reference genome
library(readxl)
file<-"data/Table S6 ST clades.xlsx"
data <- read_excel(file,sheet=2)
data <- data %>% 
  select(Strain_ID,Phylogroup,Reference,ANI,cgMLST)

library(ggplot2)
library(scales)
library(cowplot)

plt<-ggplot(data)+
  geom_point(aes(x=ANI,y=cgMLST),size=2)+
  theme_bw()
plt

ggplot(data)+
  geom_point(aes(x=ANI,y=cgMLST),size=2)+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  draw_label("genomovar",x=99.45,y=2200,size=10,color="red3",fontface="bold",angle=90)


#lenient (include everything ANI>=99.5% w/o considering cgMLST allelic difference)
cgMLST_crit<- data %>% 
  filter(ANI>=99.5) %>% 
  slice_max(cgMLST) %>% 
  as.data.frame() %>% 
  pull(cgMLST) #893

ggplot(data)+
  geom_point(aes(x=ANI,y=cgMLST),size=2)+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 835,size=10,color="darkblue",fontface ="bold")+
  draw_label("ANI \u2265 99.5%",x=99.9,y=1400,size=12)

#add outliers (51)
outliers <- data %>% 
  filter(ANI<99.5 & cgMLST < cgMLST_crit)
nrow(outliers)

ggplot()+
  geom_point(data=data,mapping=aes(x=ANI,y=cgMLST),size=2)+
  geom_point(data=outliers,mapping=aes(x=ANI,y=cgMLST),colour="red3",size=2)+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 835,size=10,color="darkblue",fontface ="bold")+
  draw_label("ANI \u2265 99.5%",x=99.9,y=1400,size=12)


# strict (ANI>=99.5% &cgMLST allelic difference <= 707)
cgMLST_crit<- data %>% 
  filter(ANI<99.5) %>% 
  slice_min(cgMLST) %>% 
  as.data.frame() %>% 
  pull(cgMLST) %>% 
  nth(1) #748

ggplot(data)+
  geom_point(aes(x=ANI,y=cgMLST),size=2)+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 810,size=10,color="darkblue",fontface ="bold")+
  draw_label(paste("ANI \u2265 99.5%, cgMLST \u2265",cgMLST_crit),x=99.85,y=1400,size=12)


#add outliers (39)
outliers <- data %>% 
  filter(ANI>=99.5 & cgMLST > cgMLST_crit)
nrow(outliers)

ggplot()+
  geom_point(data=data,mapping=aes(x=ANI,y=cgMLST),size=2)+
  geom_point(data=outliers,mapping=aes(x=ANI,y=cgMLST),size=2,colour="red3")+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 810,size=10,color="darkblue",fontface ="bold")+
  draw_label(paste("ANI \u2265 99.5%, cgMLST \u2265",cgMLST_crit),x=99.85,y=1400,size=12)



### Relationship bt ANI & cgMLST allelic difference (pair-wise)
#Load ANI result
data <- read.table("data/Phylogroup/fastani_final.txt", header=TRUE,sep="\t")
data_matrix <-data.frame(query=data$query, match=data$match, cor=data$ANI)
data_matrix <- as.data.frame.matrix(xtabs(cor ~ ., data_matrix))
colnames(data_matrix) <- gsub(".fasta|.fna", "", colnames(data_matrix))
rownames(data_matrix) <- gsub(".fasta|.fna", "", rownames(data_matrix))
data_matrix<- as.matrix(data_matrix)

#Load cgMLST result
cgmlst_files<-Sys.glob("data/Phylogroup/cgMLST/cgmlst*.csv")
cgMLST_data <- data.frame()
for (file_path in cgmlst_files){
  result<-read.csv(file_path, header=T, sep=",")
  cgMLST_data <- bind_rows(cgMLST_data, result)
}
#Formatting
data <- data %>% 
  select(Genome.Name, Gene, Allele.ID)
cgMLSTresult_compiled <- data %>% 
  pivot_wider(names_from=Gene,values_from=Allele.ID)
colnames(cgMLSTresult_compiled)[1] <- "isolate"

#convert as character in case there are novel alleles
cgMLSTresult_compiled <- cgMLSTresult_compiled %>% mutate(across(-isolate, as.character))
#convert into matrix
cgMLSTresult_compiled <- as.data.frame(cgMLSTresult_compiled)
rownames(cgMLSTresult_compiled) <- cgMLSTresult_compiled$isolate
cgMLSTresult_compiled $isolate <- NULL
cgMLSTresult_compiled <- as.matrix(cgMLSTresult_compiled)

#Calculate allelic difference - for missing allele, assume they are same as reference strain 
calculate_difference <- function(profile1, profile2) {
  sum(profile1 != profile2 & !is.na(profile1) & !is.na(profile2))
}
n <- nrow(cgMLSTresult_compiled)
difference_matrix <- matrix(0, n, n)
# Fill the matrix with allelic differences
for (i in 1:(n-1)) {
  for (j in (i+1):n) {
    difference_matrix[i, j] <- calculate_difference(cgMLSTresult_compiled[i, ], cgMLSTresult_compiled[j, ])
    difference_matrix[j, i] <- difference_matrix[i, j]  # Symmetric
  }
}

rownames(difference_matrix) <- rownames(cgMLSTresult_compiled)
colnames(difference_matrix) <- rownames(cgMLSTresult_compiled)

##Compare ANI vs. cgMLST
#Reorder cgMLST matrix to have same order as ANI matrix
all(rownames(data_matrix)%in%rownames(difference_matrix))
idx<-which(!rownames(data_matrix)%in%rownames(difference_matrix))
data_matrix<-data_matrix[-idx,-idx]
dim(data_matrix)
dim(difference_matrix)
all(rownames(data_matrix)==rownames(difference_matrix))
difference_matrix<-difference_matrix[rownames(data_matrix),rownames(data_matrix)]#reorder

idx <- upper.tri(data_matrix,diag=FALSE)
df_compiled <- data.frame(ANI=data_matrix[idx],cgMLST=difference_matrix2[idx])

#Add two strain names
idx_strains <- which(idx,arr.ind = TRUE)
strain1 <- rownames(data_matrix)[idx_strains[, 1]]
strain2 <- colnames(data_matrix)[idx_strains[, 2]]
df_compiled$Strain1 <- strain1
df_compiled$Strain2 <- strain2

ggplot(df_compiled)+
  geom_point(aes(x=ANI,y=cgMLST),size=1,alpha=0.5)+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  draw_label("genomovar",x=99.45,y=2200,size=10,color="red3",fontface="bold",angle=90)



#lenient (include everything ANI>=99.5% w/o considering cgMLST allelic difference)
cgMLST_crit<- df_compiled %>% 
  filter(ANI>=99.5) %>% 
  slice_max(cgMLST) %>% 
  as.data.frame() %>% 
  pull(cgMLST) #868

#add outliers (242)
outliers <- df_compiled %>% 
  filter(ANI<99.5 & cgMLST < cgMLST_crit)
nrow(outliers)

ggplot()+
  geom_point(data=df_compiled,mapping=aes(x=ANI,y=cgMLST),size=2)+
  geom_point(data=outliers,mapping=aes(x=ANI,y=cgMLST),colour="red3",size=2)+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 835,size=10,color="darkblue",fontface ="bold")+
  draw_label("ANI \u2265 99.5%",x=99.9,y=1400,size=12)


# strict (ANI>=99.5% &cgMLST allelic difference <= 549)
cgMLST_crit<- df_compiled %>% 
  filter(ANI<99.5) %>% 
  slice_min(cgMLST) %>% 
  as.data.frame() %>% 
  pull(cgMLST) %>% 
  nth(1) #549

#add outliers (247)
outliers <- df_compiled %>% 
  filter(ANI>=99.5 & cgMLST > cgMLST_crit)
nrow(outliers)

ggplot()+
  geom_point(data=df_compiled,mapping=aes(x=ANI,y=cgMLST),size=2)+
  geom_point(data=outliers,mapping=aes(x=ANI,y=cgMLST),size=2,colour="red3")+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 600,size=10,color="darkblue",fontface ="bold")+
  draw_label("ANI \u2265 99.5%, cgMLST \u2265 549",x=99.85,y=1400,size=12)

##What if apply previous criteria? [748]
cgMLST_crit <- 748
#add outliers (25)
outliers <- df_compiled %>% 
  filter(ANI>=99.5 & cgMLST > cgMLST_crit)
nrow(outliers)

ggplot()+
  geom_point(data=df_compiled,mapping=aes(x=ANI,y=cgMLST),size=2)+
  geom_point(data=outliers,mapping=aes(x=ANI,y=cgMLST),size=2,colour="red3")+
  xlim(99.0,100.0)+
  scale_y_continuous(limits = c(0, 1400),
                     breaks = breaks_extended(n = 10))+
  theme_bw()+
  geom_vline(xintercept=99.5,colour="red3",linetype=2)+
  geom_hline(yintercept=cgMLST_crit,color="darkblue",linetype=1)+
  draw_label(cgMLST_crit,x = 99, y = 800,size=10,color="darkblue",fontface ="bold")+
  draw_label("ANI \u2265 99.5%, cgMLST \u2265 748",x=99.85,y=1400,size=12)

write.table(outliers,file="outliers.tsv",sep="\t",row.names=FALSE,quote = FALSE)

ggplot(data=df_compiled,aes(ANI))+
  geom_histogram()+
  theme_bw()
  scale_x_continuous(breaks = seq(99,100, by = 0.1))

df <- df_compiled %>% 
  filter(ANI>98)

ggplot(data=df,aes(ANI))+
  geom_histogram()+
  theme_bw()+
  scale_x_continuous(breaks = seq(98,100, by = 0.1))
