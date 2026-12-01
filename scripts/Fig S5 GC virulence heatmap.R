rm(list=ls())
library(dplyr)
library(tidyverse)
library(readxl)
library(gplots)
library(pheatmap)
library(ComplexHeatmap)
library(cols4all)
#######################
#1) Load Vc VF category 
#######################
#VF info (both gene cluster and genotypes)
file<-"data/Gulf Coast virulence/Virulence genes for screening.xlsx"
VF_cluster<-read_excel(file, sheet=2) %>% 
  relocate(Island,.after=`Locus Tag`) %>% 
  group_by(Island) %>% 
  mutate(total_loci=n()) %>% 
  ungroup() %>% 
  relocate(total_loci,.after=Island)
VF_genotype <- read_excel(file, sheet = 1)
#Load blast result
file<-"data/Gulf Coast virulence/vf_filtered.tsv"
data <- read.delim(file)
#Fix problematic names
data$qseqid<-gsub("vf_hits_","",data$qseqid)
#tree branches order for each branch 
file<-"data/Gulf Coast virulence/Strain_order.xlsx"
strains<-read_excel(file, sheet=1)
Clades<-unique(strains$Clade)
strain_order<-list()
for (clade in Clades){
  print(clade)
  strain_order[[clade]]<-strains %>% filter(Clade==clade) %>% pull(Leaves)
}

#################################
#2) Genotyping CTX & Other VFs
#################################
#Capture all the variants
hits_genotypes_all <- data %>%
  filter(sseqid %in% VF_genotype$genotype) %>%
  inner_join(select(VF_genotype,genotype, Category,characteristic_name,Length),by = c("sseqid" = "genotype")) %>%
  mutate(Class=case_when(
    pident == 100 & scov == 100 & gapopen==0  ~ "Present",
    length== Length & gapopen==0 ~ "Novel", #Capture all the variants as long as it's there
    TRUE ~ "Incomplete"
  )) %>% 
  group_by(qseqid, Category) %>% 
  slice_max(bitscore, with_ties = FALSE) %>%
  ungroup()

hits_genotypes_presence<-hits_genotypes_all %>% 
  select(qseqid,Category,characteristic_name,Class) %>% 
  mutate(value=case_when(
    Class=="Novel" ~ "Novel",
    Class=="Incomplete"~NA,
    TRUE ~ characteristic_name
  )) %>% 
  select(-c(characteristic_name,Class)) %>% 
  pivot_wider(names_from = Category, values_from = value)

write.table(hits_genotypes_presence,file="hits_genotype.tsv",sep="\t",row.names=FALSE,quote=FALSE,na="")

#################################
#3) Gene Cluster presence/absence
#################################
hits <- data %>%
  filter(sseqid %in% VF_cluster$`Locus Tag`) %>%
  inner_join(select(VF_cluster,`Locus Tag`, Island,total_loci,Gene,Product),by = c("sseqid" = "Locus Tag")) %>%
  mutate(Class=case_when(
    pident >= 90 & scov >= 95  ~ "Present",
    pident >= 50 & scov >= 60 ~ "Incomplete",
    TRUE ~ "Absent"
  )) %>% 
  group_by(qseqid, Island, sseqid) %>%
  slice_max(bitscore, with_ties = FALSE) %>% 
  ungroup()

write.table(hits,file="best_hits.tsv",sep="\t",row.names=FALSE,quote=FALSE)


hits_wide<-hits %>% 
  group_by(qseqid) %>% 
  select(qseqid, sseqid, Class) %>%
  pivot_wider(names_from = sseqid, values_from = Class) %>% 
  as.data.frame()



hits_wide2<-hits_wide %>% 
  select(-qseqid) %>% 
  replace(is.na(.), 0) %>% 
  replace(. == "Present", 2) %>% 
  replace(. == "Incomplete", 1) %>% 
  replace(. == "Absent", 0)

hits_wide2<- hits_wide2 %>% 
  mutate(Label = hits_wide$qseqid) %>% 
  relocate(Label,.before=everything())
row.names(hits_wide2)<-hits_wide2$Label
hits_wide2<-hits_wide2[,-1]

# ## Add missing locus for full heatmap
# missing_locus<-VF_cluster$`Locus Tag`[!VF_cluster$`Locus Tag` %in% colnames(hits_wide2)]
# hits_wide3<-hits_wide2
# for (i in 1:length(missing_locus)){
#   locus=missing_locus[i]
#   hits_wide3[[locus]]<-rep(0,nrow(hits_wide))
# }
# colnames(hits_wide3)


extract_clade <- function (clade){
  strain_list<-strain_order[[clade]]
  cat("##############",clade,"##############\n")
  strain_list<-gsub(" .*","",strain_list)
  #Fix problematic names
  strain_list[grepl("3528_08",strain_list)]<-"3528-08"
  #Extract & Reorder
  cat("All tree leaves in blast result?:", all(strain_list %in% rownames(hits_wide2)),"\n")
  strain_list[!strain_list %in% rownames(hits_wide2)]
  hits_wide_clade<-hits_wide2[strain_list,]#reorder rows according to the tree
  #Reorder columns according to the order of the genes in VF table
  idx <- match(VF_cluster$`Locus Tag`, colnames(hits_wide_clade))
  idx <- idx[!is.na(idx)]
  hits_wide_clade<- hits_wide_clade[, idx] 
  #change all the values into numeric
  hits_wide_clade[] <- lapply(hits_wide_clade, as.numeric)
  # #Delete the column if all the results are "absent"
  # hits_wide_clade<-hits_wide_clade[,colSums(hits_wide_clade) > 0]
  mat <- as.matrix(hits_wide_clade)
  
  
  #Change gene name if available
  lookup <- setNames(VF_cluster$Gene, VF_cluster$`Locus Tag`)
  new_names <- lookup[colnames(mat)]
  new_names <- as.character(new_names)
  colnames(mat) <- ifelse(
    !is.na(new_names) & nzchar(new_names),
    new_names,
    colnames(mat)
  )
  #for duplicated genes -> use locus tags instead
  colnames(mat)[grepl("rstR2", colnames(mat))]<-c("VC_1462","VC_1464")
  colnames(mat)[grepl("orfA",colnames(mat))]<-c("VC_1477","VC_1790")
  colnames(mat)[grepl("orfB",colnames(mat))]<-c("VC_1478","VC_1789")  
  
  
  colnames(mat)<-gsub("_","",colnames(mat))#remove the extra info after the gene name
  
  
  #Also for CTX & rstR & tcpA genes, label them "Present" as long as they have exact match in genotype 
  cat("Checking if all the rownames in matrix exist in virulence profile: ",all(rownames(mat) %in% hits_genotypes_presence$qseqid),"\n")
  rownames(mat)[!rownames(mat) %in% hits_genotypes_presence$qseqid]
  grep("ctxB|rstR|tcpA",colnames(mat),value=TRUE)
  idx_ctxB<-grep("ctxB",colnames(mat),fixed=TRUE)
  idx_rstR<-grep("rstR",colnames(mat),fixed=TRUE)
  idx_tcpA<-grep("tcpA",colnames(mat),fixed=TRUE)
  
  for (i in 1:nrow(mat)){
    strain=rownames(mat)[i]
    if (strain %in% hits_genotypes_presence$qseqid) {
      # If the strain has a match in hits_genotypes, check for ctxB and rstR
      mat[i, idx_ctxB] <- ifelse(mat[i, idx_ctxB] %in% c(0,1) & is.character(hits_genotypes_presence$CTX[hits_genotypes_presence$qseqid == strain])& !is.na(hits_genotypes_presence$CTX[hits_genotypes_presence$qseqid == strain]),
                                 2, mat[i, idx_ctxB])
      mat[i, idx_rstR] <- ifelse(mat[i, idx_rstR] %in% c(0,1) & is.character(hits_genotypes_presence$rstR[hits_genotypes_presence$qseqid == strain])& !is.na(hits_genotypes_presence$rstR[hits_genotypes_presence$qseqid == strain]),
                                 2, mat[i, idx_rstR])
      mat[i, idx_tcpA] <- ifelse(mat[i, idx_tcpA] %in% c(0,1) & is.character(hits_genotypes_presence$tcpA[hits_genotypes_presence$qseqid == strain])& !is.na(hits_genotypes_presence$tcpA[hits_genotypes_presence$qseqid == strain]),
                                 2, mat[i, idx_tcpA])
    }
  }
  
  mat<<-mat
  hits_wide_clade<<-hits_wide_clade
  
  ## Save matrix as separate TSV file 
  VF_matrix<-mat
  VF_matrix<-as.data.frame(VF_matrix)
  VF_matrix$Strain<-rownames(VF_matrix)
  rownames(VF_matrix)<-NULL
  VF_matrix<-VF_matrix %>% 
    relocate(Strain,.before=everything()) 
  VF_matrix<-VF_matrix %>% 
    replace(. ==  2,"Present") %>% 
    replace(. ==  1,"Incomplete") %>% 
    replace(. == 0,"Absent")
  output_f=paste0("VF_matrix_",clade,".tsv")
  write.table(VF_matrix,file=output_f,sep="\t",row.names=FALSE,quote=FALSE)
  cat("###########################################\n")
}

plot_heatmap<- function (clade,hits_wide_clade){
  ## Island category side colors
  idx<-match(colnames(hits_wide_clade), VF_cluster$`Locus Tag`)
  table(VF_cluster[idx, "Island"])
  table(VF_cluster$Island)
  tab <- table(VF_cluster[idx, "Island"])
  grp <- rep(names(tab), tab)
  
  col_pal<-c4a("cols4all.area7", 5)
  
  ha_top = HeatmapAnnotation(
    group = grp,
    col = list(group = setNames(col_pal[1:length(unique(grp))], unique(grp))),
    annotation_height = unit(3, "mm"),
    show_annotation_name = FALSE,
    annotation_label = "Pathogenicity Islands"
  )
  
  
  
 
  plt<-Heatmap(
    mat,
    col = c("white", "grey50","grey10"),
    cluster_rows = FALSE, cluster_columns = FALSE,
    #top_annotation = ha_top,
    column_names_side = "top",
    column_names_gp = gpar(fontsize = 10, fontface = "italic"),
    row_names_gp = gpar(fontsize = 10),
    show_row_names = TRUE,
    column_split = grp,
    column_gap = unit(1.5, "mm"),
    border = TRUE,
    rect_gp = gpar(col = "grey70"),
    width  = unit(ncol(mat) * 3.5, "mm"),
    height = unit(nrow(mat) * 3.5, "mm"),
  
    
    heatmap_legend_param = list(
      at = c(0, 1,2),
      labels = c("Not found", "Incomplete","Present"),
      title = "",
      legend_direction = "vertical"
    )
  )
  output_f=paste0("virulence_heatmap_",clade,".svg")
  svg(output_f, width = 20, height = 20)
  draw(
    plt,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE,
    column_title=clade,
    column_title_gp=grid::gpar(fontsize=14,fontface="bold")
  )
  dev.off()

  #########Simpler heatmap#######
  cat("Plotting simpler virulence heatmap for ",clade,"\n")
  mat.simple<-mat
  mat.simple<-mat.simple[,!grepl("VC\\d+",colnames(mat.simple))] 
  ## Island category side colors
  idx<-match(colnames(mat.simple), VF_cluster$Gene)
  table(VF_cluster[idx, "Island"])
  table(VF_cluster$Island)
  tab <- table(VF_cluster[idx, "Island"])
  grp <- rep(names(tab), tab)
  
  col_pal<-c4a("cols4all.area7", 5)
  
  ha_top = HeatmapAnnotation(
    group = grp,
    col = list(group = setNames(col_pal[1:length(unique(grp))], unique(grp))),
    annotation_height = unit(3, "mm"),
    show_annotation_name = FALSE,
    annotation_label = "Pathogenicity Islands"
  )
  
  plt2<-Heatmap(
    mat.simple,
    col = c("white", "grey50","grey10"),
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_names_side = "top",
    column_names_gp = gpar(fontsize = 12, fontface = "italic"),
    row_names_gp = gpar(fontsize = 10),
    show_row_names = TRUE,
    column_split = grp,
    column_gap = unit(1.5, "mm"),
    border = TRUE,
    rect_gp = gpar(col = "grey70"),
    width  = unit(ncol(mat) * 2, "mm"),
    height = unit(nrow(mat) * 4.5, "mm"),
    #top_annotation = ha_top,
    heatmap_legend_param = list(
      at = c(0, 1,2),
      labels = c("Not found", "Incomplete","Present"),
      title = "",
      legend_direction = "vertical"
    )
  )
  output_f=paste0("virulence_heatmap_simple_",clade,".svg")
  svg(output_f, width = 20, height = 20)
  draw(
    plt2,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legends = TRUE,
    column_title=clade,
    column_title_gp=grid::gpar(fontsize=14,fontface="bold")
  )
  dev.off()

}

clade=names(strain_order)[1]
extract_clade(clade)
#generate & save the heatmap
plot_heatmap(clade,hits_wide_clade)



