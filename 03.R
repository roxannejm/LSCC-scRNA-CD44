library(Seurat)
sce.all <- SetIdent(sce.all, value = "RNA_snn_res.0.05")
Idents(sce.all)
pdf("Epithelial_umap.pdf",width = 10,height = 8)
DimPlot(sce.all,label=T,
        reduction = "umap",pt.size = 0.2,
        cells.highlight=list(
          Epithelial=WhichCells(sce.all, idents = c(1,6))
        ),
        cols.highlight = c("#DBB0D4"),cols = "#E0DFE2")+
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14) ,
    plot.title = element_text(size = 20)
  )
dev.off()
Epithelial_marker <- c('EPCAM', 'KRT19', 'KRT7', 'KRT17','PROM1', 'ALDH1A1', 'CD24')
pdf("Epithelial_marker_umap.pdf",width = 30,height = 24)
FeaturePlot(sce.all,features = Epithelial_marker,reduction = "umap",cols = c("#E0DFE2" ,"#AC6E98"),ncol=3,raster=FALSE)+
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14) ,
    plot.title = element_text(size = 20)
  )
dev.off()
pdf("Fibroblast_umap.pdf",width = 10,height = 8)
DimPlot(sce.all,label=T,
        reduction = "umap",pt.size = 0.2,
        cells.highlight=list(
          Fibroblast=WhichCells(sce.all, idents = c(2))
        ),
        cols.highlight = c("#DBB0D4"),cols = "#E0DFE2")+
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14) ,
    plot.title = element_text(size = 20)
  )
dev.off()
Fibroblast_marker <- c('COL1A1', 'DCN', 'GSN', 'LUM', 'FGF7', 'MME',
                       'FAP', 'ACTA2','COL3A1')
pdf("Fibroblast_marker_umap.pdf",width = 24,height = 24)
FeaturePlot(sce.all,features = Fibroblast_marker,reduction = "umap",cols = c("#E0DFE2" ,"#AC6E98"),ncol=3,raster=FALSE)+
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16),
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14) ,
    plot.title = element_text(size = 20)
  )
dev.off()
genes_to_check =c(
  'EPCAM', 'KRT19', 'KRT7', 'KRT17','PROM1', 'ALDH1A1', 'CD24',
  'PECAM1','VWF',
  'CD3D', 'CCL5', 'IL32', 'CD3E', 'CD8A', 'CD2', 'PTPRC',
  'CD79A', 'MZB1',
  'COL1A1', 'DCN', 'GSN', 'LUM', 'FGF7', 'MME',
  'FAP', 'ACTA2','COL3A1',
  'AIF1', 'C1QC', 'C1QB', 'LYZ', 
  'ADGRE1', 'CD14', 'CD68','CD163')
library(ggplot2)
pdf("all_marker_umap.pdf",width = 40,height = 25)
FeaturePlot(sce.all, features =genes_to_check, 
            cols = c("#E0DFE2" ,"#AC6E98"),
            reduction = "umap",
            ncol = 8 ) & NoLegend() & NoAxes() & theme(
              panel.border = element_rect(color = "black", size = 1)
            )
dev.off()
Idents(sce.all) = sce.all$celltype
missing_genes <- genes_to_check[!genes_to_check %in% rownames(sce.all)]
if (length(missing_genes) > 0) {
  warning(paste("The following genes are not found in the dataset:", paste(missing_genes, collapse = ", ")))
}
valid_genes <- genes_to_check[genes_to_check %in% rownames(sce.all)]
sce.all <- NormalizeData(sce.all, assay = "RNA", verbose = FALSE)
sce.all <- ScaleData(sce.all, features = valid_genes, assay = "RNA", verbose = FALSE)
pdf("marker_heatmap.pdf",width = 10,height = 10)
DoHeatmap(
  sce.all,
  features = valid_genes,
  assay = "RNA",
  group.by = "celltype",
  label = FALSE  # 禁用顶部标签
) + 
  scale_fill_gradientn(colors = c("blue", "white", "red")) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_blank(), 
    axis.title.y = element_text(size = 12),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = unit(c(1, 1, 1, 1), "cm") 
  )
dev.off()
pdf("EPCAM_KRT19.pdf",width = 36,height = 8)
FeaturePlot(sce.all, features = c('EPCAM', 'KRT19'),
            reduction = "umap",
            cols = c("#E0DFE2", "#449E37", "#F68728"),
            blend=T,blend.threshold=0)
dev.off()
umap_df <- as.data.frame(sce.all@reductions$umap@cell.embeddings)
umap_df$cluster <- as.factor(sce.all$celltype)
head(umap_df)
gene_df <- as.data.frame(GetAssayData(object = sce.all, slot = "data")[c('FAP', 'ACTA2','COL3A1'), ])
library(ggnewscale)
merged_df <- merge(t(gene_df), umap_df, by = 0, all = TRUE)
head(merged_df)
colnames(merged_df)
merged_df$combined_expression <- rowMeans(merged_df[, c('FAP', 'ACTA2','COL3A1')], na.rm = TRUE)
pdf("Combined_FAP_ACTA2_COL3A1.pdf",width = 10,height = 8)
ggplot(merged_df, aes(x = umap_1, y = umap_2, colour = combined_expression)) +
  geom_point(size = 0.3, alpha = 1) +
  scale_colour_gradientn(colours = c("#E0DFE2", "#449E37", "#3375B2", "#AC6E98"), limits = c(0, 0.3), oob = scales::squish) +
  theme_classic() +
  ggtitle("Combined Expression of FAP, ACTA2, COL3A1")
dev.off()
Idents(sce.all) = sce.all$celltype
sce.markers <- FindAllMarkers(object = sce.all, only.pos = TRUE, 
                              min.pct = 0.25, 
                              thresh.use = 0.25)
write.csv(sce.markers,file='sce.markers.csv')
library(dplyr) 
top5 <- sce.markers %>% group_by(cluster) %>% top_n(5, avg_log2FC)
DoHeatmap(subset(sce.all,downsample=100),top5$gene,size=3,label = FALSE)+
  scale_fill_gradientn(colors=c("blue","white","red"))
top5_dotplot <- DotPlot(sce.all, features = top5$gene,group.by = "celltype",)+
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1))
top5_dotplot
ggsave("top5_dotplot.pdf",plot=top5_dotplot,width = 10,height = 6)
feature_plot <- FeaturePlot(sce.all, features = c('STATH','PIP','FGF3', 'AZGP1','SOX10', 'NFE4', 'BPIFB4','HTN1','EDN3','MYBPC1'),
                            reduction='umap', pt.size = 1.5,order = TRUE, ncol = 2)
feature_plot