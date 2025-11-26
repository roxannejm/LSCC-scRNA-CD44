options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(infercnv)
library(copykat)
library(tidyverse)
sce1 = sce
names(sce1@assays$RNA@layers)
sce1[["RNA"]]$counts 
LayerData(sce1, assay = "RNA", layer = "counts")
dim(sce1[["RNA"]]$counts )
as.data.frame(sce1@assays$RNA$counts[1:10, 1:2])
head(sce1@meta.data, 10)
table(sce1$orig.ident)
expr <- sce1[["RNA"]]$counts
copykat <- copykat(rawmat=expr,
                   id.type="S",
                   cell.line="no",
                   ngene.chr=5,
                   win.size=25,
                   KS.cut=0.15,
                   sam.name="copykatout",
                   distance="euclidean",
                   n.cores=16,
                   genome ="hg20")
pred.test <- data.frame(copykat$prediction)
pred.test <- pred.test[-which(pred.test$copykat.pred=="not.defined"),]
write.table(pred.test,file = "sample.pred.tsv",sep="\t",row.names = F,quote=F)
CNA.test <- data.frame(copykat$CNAmat)
write.table(CNA.test,file = "sample.CNA.tsv",sep="\t",quote=F)
head(pred.test)
head(CNA.test[ , 1:5])
my_palette <- colorRampPalette(rev(RColorBrewer::brewer.pal(n = 3, name = "RdBu")))(n = 999)
chr <- as.numeric(CNA.test$chrom) %% 2+1
rbPal1 <- colorRampPalette(c('black','grey'))
CHR <- rbPal1(2)[as.numeric(chr)]
chr1 <- cbind(CHR,CHR)
rbPal5 <- colorRampPalette(RColorBrewer::brewer.pal(n = 8, name = "Dark2")[2:1])
com.preN <- pred.test$copykat.pred
pred <- rbPal5(2)[as.numeric(factor(com.preN))]
cells <- rbind(pred,pred)
col_breaks = c(seq(-1,-0.4,length=50),seq(-0.4,-0.2,length=150),seq(-0.2,0.2,length=600),seq(0.2,0.4,length=150),seq(0.4, 1,length=50))
pdf("sample.CNA.pdf",width = 8,height = 7)
heatmap.3(t(CNA.test[,4:ncol(CNA.test)]),dendrogram="r", distfun = function(x) parallelDist::parDist(x,threads =4, method = "euclidean"),
          hclustfun = function(x) hclust(x, method="ward.D2"),
          RowSideColors=cells,Colv=NA, Rowv=TRUE,
          ColSideColors=chr1,notecol="black",col=my_palette,breaks=col_breaks, key=TRUE,
          keysize=1, density.info="none", trace="none",
          cexRow=0.1,cexCol=0.1,cex.main=1,cex.lab=0.1,
          symm=F,symkey=F,symbreaks=T,cex=1, cex.main=4, margins=c(10,10))
legend("topright", paste("pred.",names(table(com.preN)),sep=""), pch=15,col=RColorBrewer::brewer.pal(n = 8, name = "Dark2")[2:1], cex=0.6, bty="n")
dev.off()
tumor.cells <- pred.test$cell.names[which(pred.test$copykat.pred=="aneuploid")]
tumor.cells <- gsub("-",".",tumor.cells)
tumor.cells_mat <- CNA.test[, which(colnames(CNA.test) %in% tumor.cells)]
tumor.cells_cnv <- hclust(parallelDist::parDist(t(tumor.cells_mat),threads =4, method = "euclidean"), method = "ward.D2")
hc.umap <- cutree(tumor.cells_cnv,2)
rbPal6 <- colorRampPalette(RColorBrewer::brewer.pal(n = 8, name = "Dark2")[3:4])
subpop <- rbPal6(2)[as.numeric(factor(hc.umap))]
cells <- rbind(subpop,subpop)
pdf("sample.tumor.CNA.pdf",width = 8,height = 7)
heatmap.3(t(tumor.cells_mat),dendrogram="r", distfun = function(x) parallelDist::parDist(x,threads =4, method = "euclidean"), hclustfun = function(x) hclust(x, method="ward.D2"),
          ColSideColors=chr1,RowSideColors=cells,Colv=NA, Rowv=TRUE,
          notecol="black",col=my_palette,breaks=col_breaks, key=TRUE,
          keysize=1, density.info="none", trace="none",
          cexRow=0.1,cexCol=0.1,cex.main=1,cex.lab=0.1,
          symm=F,symkey=F,symbreaks=T,cex=1, cex.main=4, margins=c(10,10))
legend("topright", c("c1","c2"), pch=15,col=RColorBrewer::brewer.pal(n = 8, name = "Dark2")[3:4], cex=0.9, bty='n')
dev.off()
p <- pred.test
p1 <- sce1@meta.data%>%add_rownames("cell.names")
p <- left_join(p1,p,by="cell.names")  
sce1$pred <- p$copykat.pred
table(sce1$tissue)
sce1@meta.data$pred[is.na(sce1@meta.data$pred)] <- "undefined"
out_gene_umi=as.matrix(sce1@meta.data)
row_name=c("Cell",rownames(out_gene_umi))
out_gene_umi=rbind(colnames(out_gene_umi),out_gene_umi)
out_gene_umi=as.data.frame(cbind(as.matrix(row_name),out_gene_umi))
write.table(out_gene_umi,file="ngene_numi_result.txt",sep="\t",quote=F,row.names=F,col.names=F)
p <- DimPlot(sce1,group.by = "pred",reduction = "umap")+ scale_color_manual(values = c('#E64A35','#4DBBD4' , "gray"))
p1 <- DimPlot(sce1,group.by = "pred",reduction = "tsne")+ scale_color_manual(values = c('#E64A35','#4DBBD4' , "gray"))
p1 <- DimPlot(sce1,group.by='score1',reduction = "tsne")+ 
  scale_color_manual(values = c('#E64A35','#4DBBD4' , "gray"))
p2 <- DimPlot(sce1,group.by = "tissue",reduction = "tsne")+ 
  scale_color_manual(values = c('#E64A35','#4DBBD4'))
p3 <- DimPlot(sce1,group.by = "pred",reduction = "tsne")+
  scale_color_manual(values = c('#E64A35', '#4DBBD4',"gray"))
p=p1+p2+p3
p1 <- DimPlot(sce1,group.by='score1',reduction = "umap")+ 
  scale_color_manual(values = c('#E64A35','#4DBBD4' , "gray"))
p2 <- DimPlot(sce1,group.by = "tissue",reduction = "umap")+ 
  scale_color_manual(values = c('#E64A35','#4DBBD4'))
p3 <- DimPlot(sce1,group.by = "pred",reduction = "umap")+
  scale_color_manual(values = c('#E64A35', '#4DBBD4',"gray"))
p=p1+p2+p3
library(reshape2)
library (gplots) 
tb=table(sce1$tissue, sce1$pred)
head(tb)
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
col =c(
  '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#E68552',
  '#FABEBE', '#EFE3C3', '#DBB0D4', '#DBE6B3','#C1747B')
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20) 
  )
p1
unique(sce1@meta.data$sample)
tb=table(sce1$score1, sce1$pred)
head(tb)
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20,angle = 45, hjust = 1),   # 设置 X 轴刻度标签字体大小
    axis.text.y = element_text(size = 20)    # 设置 Y 轴刻度标签字体大小
  )
p1
tb=table(sce1$sample, sce1$pred)
head(tb)
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
write.csv(bar_per,file = "sample_pred_by_group_percent.csv")
col =c(
  '#FABEBE', '#EFE3C3', '#DBB0D4', '#DBE6B3','#C1747B', 
  '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#E68552')
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20) 
  )
p1

feature_plot <- FeaturePlot(sce1, features = c('EPCAM','KRT19','KRT7', 'KRT17','PROM1', 'ALDH1A1', 'CD24'),
                            reduction='umap', pt.size = 1.5,order = TRUE, ncol = 2)
feature_plot
sce2 = sce1[, sce1$pred %in% c( 'aneuploid' )]
names(sce2@assays$RNA@layers)
sce2[["RNA"]]$counts 
LayerData(sce2, assay = "RNA", layer = "counts")
dim(sce2[["RNA"]]$counts )
as.data.frame(sce2@assays$RNA$counts[1:10, 1:2])
head(sce2@meta.data, 10)
table(sce2$orig.ident)
expr <- sce2[["RNA"]]$counts
aneuploid_cells <- pred.test$cell.names[which(pred.test$copykat.pred == "aneuploid")]
aneuploid_expr <- sce1[["RNA"]]$counts[, colnames(sce1[["RNA"]]$counts) %in% aneuploid_cells]
standard10X = function(dat,nPCs=50,res=1.0,verbose=FALSE){
  srat = CreateSeuratObject(dat)
  srat = NormalizeData(srat,verbose=verbose)
  srat = ScaleData(srat,verbose=verbose)
  srat = FindVariableFeatures(srat,verbose=verbose)
  srat = RunPCA(srat,verbose=verbose)
  srat = RunTSNE(srat,dims=seq(nPCs),verbose=verbose)
  srat = FindNeighbors(srat,dims=seq(nPCs),verbose=verbose)
  srat = FindClusters(srat,res=res,verbose=verbose)
  return(srat)
}
aneuploid_standardized <- standard10X(expr, nPCs=30, res=0.1, verbose=TRUE)
print(aneuploid_standardized)
aneuploid_clusters <- aneuploid_standardized@meta.data$seurat_clusters
sce2$aneuploid_cluster <- NA
sce2$aneuploid_cluster[colnames(sce2) %in% aneuploid_cells] <- aneuploid_clusters
head(sce2@meta.data)
cols <- c(
  '#FABEBE', '#EFE3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#8ED19B', 
  '#C1747B', '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#E68552',  
  '#929F74', '#679AC3', '#CF8DB4', '#9E9DCB', '#A3CFBE', '#57B3C3', 
  '#377EB7', '#2A4492', '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2', 
  '#BCF60C', '#E1C270', '#008080', '#E6BEFF', '#9A6324', '#FFFAC8'
)
p <- DimPlot(sce2, group.by = "aneuploid_cluster", reduction = "umap",cols = mycolors, 
             pt.size = 0.8,label = T,label.box = F)
p
p1 <- DimPlot(sce2,group.by = "aneuploid_cluster", reduction = "umap",label = TRUE, pt.size = 1.5) +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 14)
  )
p2 <- DimPlot(sce2, group.by = "tissue",reduction = "umap", pt.size = 1.5) +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14), 
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
  )
p3 <- DimPlot(sce2, group.by = "patient", reduction = "umap",pt.size = 1.5) +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14), 
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
  )
combined_plot <- p1 + p2 + p3
library(tidyr)
library(reshape2)
tb=table(sce2$tissue, sce2$aneuploid_cluster)
head(tb)
library (gplots) 
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
col =c(
  '#95cdc1','#48ad64','#d9e4a8','#f1b65b','#EFE3C3',
  '#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd')
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20), 
    axis.text.y = element_text(size = 20) 
  )
p1
unique(sce2@meta.data$sample)
tb=table(sce2$patient, sce2$aneuploid_cluster)
head(tb)
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20,angle = 45, hjust = 1), 
    axis.text.y = element_text(size = 20)
  )
p1
unique(sce2@meta.data$sample)
tb=table(sce2$sample, sce2$aneuploid_cluster)
head(tb)
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2), stat = "identity") + 
  coord_flip() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right", 
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"), 
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA)
  ) +
  labs(y = " ", fill = NULL) +
  labs(x = 'Relative proportion(%)') +
  scale_fill_manual(values = col) +
  theme_few() +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.text.x = element_text(size = 20,angle = 45, hjust = 1), 
    axis.text.y = element_text(size = 20) 
  )
p1
library(grid)
library(ggplot2)
library(gridExtra)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(GOplot)
Idents(sce2) <- sce2$aneuploid_cluster
class(sce2$aneuploid_cluster)
levels(sce2$aneuploid_cluster)
sce2$aneuploid_cluster <- factor(sce2$aneuploid_cluster, 
                                 levels = c("1", "2", "3")) 
markers <- FindAllMarkers(object = sce2, 
                          only.pos = TRUE, 
                          min.pct = 0.25, 
                          thresh.use = 0.25,
                          group.by = "aneuploid_cluster")
library(dplyr) 
gene = markers[markers$p_val <0.01 & markers$avg_log2FC >2,]$gene
entrezIDs = bitr(gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb= "org.Hs.eg.db", drop = TRUE)
gene<- entrezIDs$ENTREZID
marker_new = markers[markers$gene %in% entrezIDs$SYMBOL,]
marker_new = marker_new[!duplicated(marker_new$gene),]
identical(marker_new$gene, entrezIDs$SYMBOL)
p = identical(marker_new$gene, entrezIDs$SYMBOL);p
if(!p) entrezIDs = entrezIDs[match(marker_new$gene,entrezIDs$SYMBOL),]
marker_new$ID = entrezIDs$ENTREZID
gcSample=split(marker_new$ID, marker_new$cluster) 
xx <- compareCluster(gcSample,
                     fun = "enrichGO",
                     OrgDb = "org.Hs.eg.db",
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.05
)
xx@compareClusterResult$Cluster <- factor(xx@compareClusterResult$Cluster, levels = c("1", "2", "3"))
p <- dotplot(xx)
library(ggthemes)
p + theme(axis.text.x = element_text(
  angle = 45,
  vjust = 0.5, hjust = 0.5
))+theme_few()
result <- xx@compareClusterResult
result <- result %>%
  mutate(
    Observed = Count, 
    Expected = map_dbl(BgRatio, ~ {
      split_ratio <- str_split(.x, "/", simplify = TRUE)
      expected_val <- as.numeric(split_ratio[1]) / as.numeric(split_ratio[2]) * sum(Count)
      return(expected_val)
    }), 
    z_score = (Observed - Expected) / sqrt(Expected) 
  )
write.csv(result, file = "GO_enrichment_results_with_zscore.csv")
enrichment_results <- read.csv("GO_enrichment_results_with_zscore.csv")
gene_ids <- unique(unlist(strsplit(enrichment_results$geneID, "/")))
mapped_genes <- bitr(gene_ids, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
gene_map <- setNames(mapped_genes$SYMBOL, mapped_genes$ENTREZID)
enrichment_results$gene_symbols <- sapply(enrichment_results$geneID, function(x) {
  paste(gene_map[unlist(strsplit(x, "/"))], collapse = ", ")
})
write.csv(enrichment_results, file = "GO_enrichment_results_with_gene_symbols.csv", row.names = FALSE)
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(ggthemes)
p<-dotplot(object=xx, showCategory = 10) +
  theme_bw()+ #设置主题
  scale_fill_gradient(low = '#a974af', high = '#9EA0A4') + 
  geom_point(aes(size = GeneRatio),shape=21, stroke=0,alpha = 0.7)+
  scale_size(range = c(3, 8)) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 14, face = "italic"),
    axis.text.x = element_text(
      angle = 0, vjust = 0.5, hjust = 0.5, size = 12),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 14),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )+
  labs(
    title = "",
    subtitle = "GO Biological Processes (BP)", 
    x = "Cluster",
    y = "Biological Process") 
p