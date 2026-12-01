rm(list=ls())

library(dplyr)
library(dendextend)

# 1. Load data
file<-"data/O1_snp_distance_ATGC.csv"
dat<-read.csv(file, header=T, row.names=1)
summary(dat)
mat<-as.matrix(dat)
summary(as.vector(mat))
tree <- hclust(as.dist(mat), method = "average")
plot(tree,hang=-1,cex=0.4,main="",sub="") #check
pdf("tree.pdf", height=10, width=15)
plot(tree,cex=0.5,main="",sub="")
dev.off()


tree2 <- cutree(tree, h = 20)  
dat$cluster <- as.integer(tree2)
dat <- dat %>% 
  mutate(strain=rownames(dat)) %>% 
  select(strain, cluster)
rownames(dat)<-NULL
write.table(dat, file="O1_cluster.csv", row.names=F, quote=F, sep=",")


pdf("tree2.pdf", height=10, width=15)
#Cutting trees using height -> 13 clusters
#chose 1000 as cut off b/c can distinguish paracholerae O139 vs. PG O139
plot(tree, hang = -1, cex = 1)
#abline(h = 20, col = "red", lty = 2)   
rect.hclust(tree, h = 20, border = "red")
dev.off()

pdf("tree3.pdf", height=15, width=20)
tree3 <- as.dendrogram(tree)
tree3 <- color_branches(tree3, h=20)
tree3 <- set(tree3, "labels_cex", 1)
plot(tree3)
ord <- order.dendrogram(tree3)
cl_ord <- tree2[ord]
# x positions of leaves are 1:n in dendrogram plot
x <- seq_along(cl_ord)

# find center of each cluster block and add cluster number
for (grp in unique(cl_ord)) {
  idx <- which(cl_ord == grp)
  xmid <- mean(range(x[idx]))
  yloc <- 50   # slightly above cut height
  text(xmid, yloc, labels = grp, col = "blue", cex = 2)
}
dev.off()


#Compare SNP range
cluster1=names(cl_ord[cl_ord %in% c(1,2)])
idx=which(rownames(mat) %in% cluster1)
mat[idx,idx]
range(mat[idx,idx])

PG=names(cl_ord[cl_ord %in%c(3,5)])
idx=which(rownames(mat) %in% PG)
range(mat[idx,idx])

mat[colnames(mat)=="O1_2497_86",colnames(mat)=="O1_A6"]
mat[colnames(mat)=="O1_C_7641",colnames(mat)=="O1_Ogawa"]

