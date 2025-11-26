options(stringsAsFactors = F)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
table(sce.all$celltype)
sce1 = sce.all[, sce.all$celltype %in% c( 'Fibroblasts' )]
LayerData(sce1, assay = "RNA", layer = "counts")
sce1 <- JoinLayers(sce1)
as.data.frame(sce1@assays$RNA$counts[1:10, 1:2])
head(sce1@meta.data, 10)
table(sce1$orig.ident) 
sce = sce1
sce <- NormalizeData(sce, normalization.method =  "LogNormalize",  
                     scale.factor = 1e4)
GetAssay(sce,assay = "RNA")
sce <- FindVariableFeatures(sce, 
                            selection.method = "vst", nfeatures = 2000)  
sce <- ScaleData(sce) 
sce <- RunPCA(object = sce, pc.genes = VariableFeatures(sce)) 
sce <- FindNeighbors(sce, dims = dim.use)
sce <- FindClusters(sce, resolution = 0.05)
table(sce@meta.data$active.ident)  
tumor=sce
tumor <- RunUMAP(object = tumor, dims = dim.use, do.fast = TRUE)
table(tumor$seurat_clusters)
tumor$celltype = paste0('F',tumor$seurat_clusters)
table(tumor$celltype)
mycolors <- c(
  '#E1C270', '#EFE3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#E68552',
  '#C1747B', '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#8ED19B',  
  '#929F74', '#679AC3', '#CF8DB4', '#9E9DCB', '#A3CFBE', '#57B3C3', 
  '#377EB7', '#2A4492', '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2', 
  '#BCF60C', '#FABEBE', '#008080', '#E6BEFF', '#9A6324', '#FFFAC8'
)
p2 <- DimPlot(tumor, reduction = "umap", group.by = "celltype", 
              label = TRUE, label.size = 7, cols = mycolors,pt.size = 0.01) +
  theme_few() +
  theme(
    panel.border = element_blank(),
    #legend.text = element_text(size = 6),
    legend.title = element_text(size = 16),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    plot.title = element_text(size = 16),
    axis.line = element_line(color = "black"),
    axis.line.x.top = element_blank(),
    axis.line.y.right = element_blank()
  )
p2
library(ggplot2)
Idents(tumor) <- tumor$celltype  
markers <- FindAllMarkers(tumor, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top_markers <- markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC)
tumor <- ScaleData(tumor,features =  top_markers$gene) 
library(paletteer) 
color <- c('#E1C270', '#EFE3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#E68552')
unique(tumor$celltype)
ord = c("F0","F1","F2","F3","F4")
tumor$celltype = factor(tumor$celltype ,levels = ord)
ll = split(top_markers$gene,top_markers$cluster)
ll = ll[ord]
rmg=names(table(unlist(ll))[table(unlist(ll))>1])
ll = lapply(ll, function(x) x[!x %in% rmg])
library(ggplot2)
DoHeatmap(tumor,
          features = unlist(ll),
          group.by = "celltype",
          assay = 'RNA',
          group.colors = color,label = F)+
  scale_fill_gradientn(colors = c("white","grey","firebrick3"))
library(tidyr)
library(reshape2)
tb=table(tumor$tissue, tumor$celltype)
head(tb)
library (gplots) 
dev.off()
balloonplot(tb)
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
col =c('#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd',
       '#95cdc1','#48ad64','#d9e4a8','#f1b65b')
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
unique(tumor@meta.data$patient)
tb=table(tumor$patient, tumor$celltype)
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
    axis.text.x = element_text(size = 20), 
    axis.text.y = element_text(size = 20)
  )
p1
library(Nebulosa)
plot_density(tumor, 
             features = c('COL1A1', 'DCN', 'GSN', 'LUM', 'FGF7', 'MME',
                          'FAP', 'ACTA2','COL3A1'),
             reduction = 'umap') + 
  plot_layout(ncol = 3)
Fibroblast_marker <- c('COL1A1', 'DCN', 'GSN', 'LUM', 'FGF7', 'MME',
                       'FAP', 'ACTA2','COL3A1')
FeaturePlot(tumor,features = Fibroblast_marker,reduction = "umap",cols = c("#E0DFE2" ,"#AC6E98"),ncol=3,raster=FALSE)+
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16), 
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14) ,
    plot.title = element_text(size = 20)
  )
sce = tumor
library(grid)
library(ggplot2)
library(gridExtra)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(GOplot)
markers <- FindAllMarkers(object = sce, only.pos = TRUE, 
                          min.pct = 0.25, 
                          thresh.use = 0.25)
table(markers$cluster)
library(dplyr) 
gene = markers[markers$p_val <0.01 & markers$avg_log2FC >1,]$gene
group <- data.frame(gene=markers$gene,group=markers$cluster)
Gene_ID <- bitr(markers$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
data <- data[!duplicated(data$SYMBOL),]
data <- data[match(gene, data$SYMBOL),]
xx <- compareCluster(ENTREZID~group,
                     data=data,
                     fun = "enrichGO",
                     OrgDb = "org.Hs.eg.db",
                     ont = "BP",
                     pAdjustMethod = "BH",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 0.05
)
data_GO1 = setReadable(xx,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
data_GO1 <- data_GO1@compareClusterResult
data_GO=data_GO1
data_GO <- data_GO %>% 
  group_by(Cluster) %>% 
  top_n(n = 10, wt = -qvalue) 
data_GO <- data_GO %>%
  mutate(Cluster = paste0("F", Cluster))
data_GO$Cluster <- factor(data_GO$Cluster, levels = c("F0", "F1", "F2", "F3", "F4"))
data_GO$Description <- str_wrap(data_GO$Description, width = 35)
data_GO <- data_GO[order(data_GO$Cluster), ]
data_GO$Description <- make.unique(as.character(data_GO$Description))
data_GO$Description <- factor(data_GO$Description, levels = unique(data_GO$Description))
data_GO <- data_GO %>%
  mutate(GeneRatio = sapply(strsplit(GeneRatio, "/"), function(x) {
    as.numeric(x[1]) / as.numeric(x[2])
  }))
p <- ggplot(data_GO, aes(x = Cluster, y = Description, size = GeneRatio, color = p.adjust)) +
  geom_point(alpha = 0.9,shape=16) + 
  theme_bw() + 
  scale_size(range = c(3, 9)) + 
  scale_color_gradient(
    low = "#a974af", 
    high = "#9EA0A4",
    limits = c(0, 0.05) 
  ) +  
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0, size = 12),
    axis.text.y = element_text(size = 10),
    legend.title = element_text(size = 12), 
    legend.text = element_text(size = 10)
  ) +
  labs(
    x = "Cluster", 
    y = "Biological Process",
    size = "Gene Ratio", 
    color = "Adjusted p-value"
  )