sel.clust = "RNA_snn_res.0.05"
sce.all.int <- SetIdent(sce.all.filt.all, value = sel.clust)
table(sce.all.int@active.ident) 
colnames(sce.all.int@meta.data) 
scRNA=sce.all.int
genes_to_check =c(
  'EPCAM', 'KRT19', 'KRT7', 'KRT17','PROM1', 'ALDH1A1', 'CD24',
  'PECAM1','VWF',
  'CD3D', 'CCL5', 'IL32', 'CD3E', 'CD8A', 'CD2', 'PTPRC',
  'CD79A', 'MZB1',
  'FGFBP2', 'CX3CR1', 'KLRD1', 'KLRF1', 'AREG','NKG7', 'XCL2',
  'COL1A1', 'DCN', 'GSN', 'LUM', 'FGF7', 'MME',
  'FAP', 'ACTA2','COL3A1',
  'AIF1', 'C1QC', 'C1QB', 'LYZ', 
  'ADGRE1', 'CD14', 'CD68','CD163',
  'CXCL3',
  'XCR1', 'FLT3', 'CCR7','CD1E',  #cDC#
  'CLEC10A', 'CLEC12A', 'CLEC4C', 'SCT', 'NR4A3',  #pDC#
  'SPN','CD300E',
  'KIT', 'HPGDS')
missing_genes <- genes_to_check[!genes_to_check %in% rownames(scRNA)]
if (length(missing_genes) > 0) {
  print(paste("以下基因未找到:", paste(missing_genes, collapse = ", ")))
  genes_to_check <- genes_to_check[genes_to_check %in% rownames(scRNA)]
}
library(ggplot2)
p = DotPlot(scRNA, features = unique(genes_to_check), assay = 'RNA') + coord_flip()
print(p)
scRNA = FindClusters(scRNA, resolution = 0.05)
table(scRNA@active.ident) 
mycolors <- c(
  '#E1C270', '#EFE3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#E68552',
  '#C1747B', '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#8ED19B',  
  '#929F74', '#679AC3', '#CF8DB4', '#9E9DCB', '#A3CFBE', '#57B3C3', 
  '#377EB7', '#2A4492', '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2', 
  '#BCF60C', '#FABEBE', '#008080', '#E6BEFF', '#9A6324', '#FFFAC8'
)
tSNE0.2<-DimPlot(scRNA, reduction = "tsne", cols = mycolors, pt.size = 0.8, 
                 group.by = "RNA_snn_res.0.2", label = T, label.box = F)
tSNE0.05<-DimPlot(scRNA, reduction = "tsne", cols = mycolors, pt.size = 0.8, 
                  group.by = "RNA_snn_res.0.05", label = T, label.box = F)
com_tSNE<-tSNE0.2+tSNE0.05
UMAP0.2<-DimPlot(scRNA, reduction = "umap", cols = mycolors, pt.size = 0.8, 
                 group.by = "RNA_snn_res.0.2", label = T, label.box = F)
UMAP0.05<-DimPlot(scRNA, reduction = "umap", cols = mycolors, pt.size = 0.8, 
                  group.by = "RNA_snn_res.0.05", label = T, label.box = F)
com_UMAP<-UMAP0.2+UMAP0.05
celltype = data.frame(ClusterID = 0:6, 
                      celltype = 0:6) 
celltype[celltype$ClusterID %in% c(1,6), 2] <- 'Epithelial Cells'
celltype[celltype$ClusterID %in% c(3), 2] <- 'Endothelial Cells'
celltype[celltype$ClusterID %in% c(0), 2] <- 'T Cells'
celltype[celltype$ClusterID %in% c(5), 2] <- 'B Cells'
celltype[celltype$ClusterID %in% c(2), 2] <- 'Fibroblasts'
celltype[celltype$ClusterID %in% c(4), 2] <- 'Macrophages'
scRNA@meta.data$celltype = "NA"
for (i in 1:nrow(celltype)) {
  scRNA@meta.data[which(scRNA@meta.data$RNA_snn_res.0.05 == celltype$ClusterID[i]), 'celltype'] <- celltype$celltype[i]
}
print(celltype)
table(scRNA@meta.data$celltype)
th = theme(axis.text.x = element_text(angle = 45, 
                                      vjust = 0.5, hjust = 0.5)) 
library(patchwork)
mycolors <- c(
  '#E1C270', '#EFE3C3', '#DBB0D4', '#679AC3','#DBE6B3','#8ED19B', 
  '#7B537D', '#C1747B','#CF8DB4','#E6BEFF', '#DEA368','#929F74','#9A6324',    
  '#CADD93', '#A79798', '#BDD9B6','#9E9DCB', '#A3CFBE', '#57B3C3', '#E68552',
  '#377EB7', '#2A4492', '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2', 
  '#BCF60C', '#FABEBE', '#008080',   '#FFFAC8'
)
celltype_UMAP = DimPlot(scRNA, reduction = "umap", cols = mycolors, pt.size = 0.01,
                        group.by = "celltype", label = T)+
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
sample_UMAP = DimPlot(scRNA, reduction = "umap", cols = mycolors, pt.size = 0.01,
                      group.by = "sample") +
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
patient_UMAP = DimPlot(scRNA, reduction = "umap", cols = mycolors, pt.size = 0.01,
                       group.by = "patient") +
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
library(dplyr)
metadata <- FetchData(scRNA, c("tissue","celltype"))
cell_counts <- metadata %>%
  count(tissue, celltype)
total_cells_by_celltype <- cell_counts %>% 
  group_by(celltype) %>% 
  summarise(total = sum(n)) %>% 
  arrange(desc(total))
total_cells_by_celltype$celltype <- factor(total_cells_by_celltype$celltype,
                                           levels = total_cells_by_celltype$celltype[order(total_cells_by_celltype$total, decreasing = TRUE)])
p1 <- ggplot(total_cells_by_celltype, aes(x = total, y = reorder(celltype, total), fill = celltype)) +
  geom_bar(stat = "identity") +
  theme_classic() +
  theme(text = element_text(size = 15, colour = "black"),
        axis.text.x = element_text(angle = 0, hjust = 0.5, colour = "black"),
        axis.text.y = element_text(colour = "black"),
        legend.position = "none") +
  labs(x = 'Number of Cells', y = NULL) +
  scale_fill_manual(values = mycolors) +
  geom_text(aes(label = total),
            hjust = 0.5,
            size = 4,
            color = "black")