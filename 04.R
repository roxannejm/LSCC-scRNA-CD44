options(stringsAsFactors = F) 
library(tidyverse)
library(data.table) 
proj = "TCGA-LSCC"
dir.create("input")
clinical = read.csv(paste0("input/","LSCC_GDC_phenotype.csv"),fill = T,header = T)
surv = read.csv(paste0("input/","LSCC_GDC_survival.csv"),header = T) 
head(surv)
dat = read.csv(paste0("input/","LSCC_GDC_htseq_counts.csv"),check.names = F,row.names = 1,header = T)
dat <- data.table::fread(paste0("input/","LSCC_GDC_htseq_counts.csv"),
                         data.table = F)
a = dat[60483:60488,]
dat = dat[1:60483,]
rownames(dat) = dat$Ensembl_ID
a = dat
a = a[,-1]
exp = a
exp = exp[rowSums(exp)>0,]
nrow(exp)
exp = exp[apply(exp, 1, function(x) sum(x > 0) > 0.5*ncol(exp)), ]
nrow(exp)
library(stringr)
head(rownames(exp))
library(AnnoProbe)
rownames(exp) = substr(rownames(exp), 1, 15)
re = annoGene(rownames(exp),ID_type = "ENSEMBL");head(re)
library(tinyarray)
exp = trans_array(exp,ids = re,from = "ENSEMBL",to = "SYMBOL")
exp[1:4,1:4]
table(str_sub(colnames(exp),14,15))  
table(str_sub(colnames(exp),14,16)) 
Group = ifelse(as.numeric(str_sub(colnames(exp),14,15)) < 10,'tumor','normal')  
Group = factor(Group,levels = c("normal","tumor"))
table(Group)
group = make_tcga_group(exp)
table(group)
library(edgeR)
dge <- DGEList(counts=exp,group=Group)
dge$samples$lib.size <- colSums(dge$counts)
dge <- calcNormFactors(dge) 
design <- model.matrix(~Group)
dge <- estimateGLMCommonDisp(dge, design)
dge <- estimateGLMTrendedDisp(dge, design)
dge <- estimateGLMTagwiseDisp(dge, design)
fit <- glmFit(dge, design)
fit <- glmLRT(fit) 
DEG2=topTags(fit, n=Inf)
class(DEG2)
DEG2=as.data.frame(DEG2)
head(DEG2)
logFC_t = 1
pvalue_t = 0.05
k1 = (DEG2$PValue < pvalue_t)&(DEG2$logFC < -logFC_t)
k2 = (DEG2$PValue < pvalue_t)&(DEG2$logFC > logFC_t)
DEG2$change = ifelse(k1,"DOWN",ifelse(k2,"UP","NOT"))
head(DEG2)
table(DEG2$change)
DEG2$gene <- rownames(DEG2)
DEG2 <- DEG2[, c("gene", setdiff(colnames(DEG2), "gene"))]
write.csv(DEG2, file = "DEG2.csv", row.names = FALSE)
library(ggplot2)
library(tinyarray)
library(edgeR)
dat = log2(cpm(exp)+1)
pdf("Group_pca_plot.pdf", width = 10, height = 8)
pca.plot = draw_pca(dat,Group)#;pca.plot
print(pca.plot)
dev.off()
cg2 = rownames(DEG2)[DEG2$change !="NOT"]
pdf("DEGs_heatmap.pdf",width = 15,height = 15)
h2 = draw_heatmap(dat[cg2,],Group)
h2
dev.off()
library(ggplot2)
library(ggrepel)
logFC_t = 1
pvalue_t = 0.05
DEG2$Significance <- "No Change"
DEG2$Significance[DEG2$logFC > logFC_t & DEG2$PValue < pvalue_t] <- "UP"
DEG2$Significance[DEG2$logFC < -logFC_t & DEG2$PValue < pvalue_t] <- "DOWN"
volcano_plot <- ggplot(DEG2, aes(x = logFC, y = -log10(PValue), color = Significance)) +
  geom_point(alpha = 0.7, size = 2) +
  scale_color_manual(values = c("UP" = '#E64A35', "DOWN" = '#4DBBD4', "No Change" = "#E0DFE2")) + 
  theme_minimal() +
  labs(
    title = "",
    x = "log2 Fold Change",
    y = "-log10 P-value",
    color = "Significance"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.text = element_text(size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(size = 0.6, color = "black") 
  ) +
  geom_vline(xintercept = c(-logFC_t, logFC_t), linetype = "dashed", color = "black", linewidth = 1) + 
  geom_hline(yintercept = -log10(pvalue_t), linetype = "dashed", color = "black", linewidth = 1) +
  geom_text_repel(
    data = subset(DEG2, abs(logFC) > logFC_t & PValue < pvalue_t), 
    aes(label = gene),
    size = 3, box.padding = 0.5, max.overlaps = 10, 
    color = "black", fontface = "italic"
  )
library(Seurat)
table(sce.all$celltype)
sce1 = sce.all[, sce.all$celltype %in% c( 'Epithelial Cells' )]
names(sce1@assays$RNA@layers)
sce1[["RNA"]]$counts 
LayerData(sce1, assay = "RNA", layer = "counts")
dim(sce1[["RNA"]]$counts )
as.data.frame(sce1@assays$RNA$counts[1:10, 1:2])
head(sce1@meta.data, 10)
table(sce1$orig.ident) 
sce = sce1
sce <- NormalizeData(sce, normalization.method =  "LogNormalize", scale.factor = 1e4)
GetAssay(sce,assay = "RNA")
sce <- FindVariableFeatures(sce, selection.method = "vst",
                            nfeatures = 2000)  
sce <- ScaleData(sce) 
sce <- RunPCA(object = sce, pc.genes = VariableFeatures(sce)) 
sce <- FindNeighbors(sce, dims = dim.use)
sce <- FindClusters(sce, resolution = 0.1)
table(sce@meta.data$RNA_snn_res.0.1) 
sce <- RunUMAP(object = sce, dims = dim.use, do.fast = TRUE)
mycolors <- c(
  '#E1C270', '#EFE3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#E68552',
  '#C1747B', '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#8ED19B',  
  '#929F74', '#679AC3', '#CF8DB4', '#9E9DCB', '#A3CFBE', '#57B3C3', 
  '#377EB7', '#2A4492', '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2', 
  '#BCF60C', '#FABEBE', '#008080', '#E6BEFF', '#9A6324', '#FFFAC8'
)
pdf("umap.pdf",width = 10,height = 8)
p = DimPlot(sce,reduction = "umap",label=T,cols = mycolors)
p
dev.off()
sce = readRDS('Epithelial.rds')
DEG2<-read.csv("DEG2.csv",header = T,check.names = F,row.names = 1)
head(DEG2)
table(DEG2$change)
UP = DEG2[DEG2$change == 'UP' & DEG2$FDR <0.01,]
DOWN = DEG2[DEG2$change == 'DOWN' & DEG2$FDR <0.01,]
sorted_up = UP[order(UP$FDR),]
top_50_upgene = rownames(sorted_up[1:50, ]) 
sorted_down = DOWN[order(DOWN$FDR),]
top_50_downgene = rownames(sorted_down[1:50, ])
library(UCell)
marker <- list(top_50_upgene,top_50_downgene)
names(marker)[1] <- 'tumor'
names(marker)[2] <- 'normal'
score <- AddModuleScore_UCell(sce,features=marker)
sce2 = score
df = sce2@meta.data
df$score = df$tumor_UCell - df$normal_UCell
table(df$score)
dim(sce)
df$score1 = 'unknown'
df[df$score > -0.02,]$score1 = 'malignant'
table(df$score1)
df[df$score < -0.02,]$score1 = 'nonmalignant'
table(df$score1)
sce2@meta.data = df
p1<-DimPlot(sce2, reduction = "umap",pt.size = 0.01,
            group.by = "score1",label = T,label.size = 3,label.box = T)+
  scale_color_manual(values = c('#E64A35','#4DBBD4' , "gray"))+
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
p1
tb=table(sce2$tissue, sce2$score1)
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
  '#CF8DB4','#9E9DCB','#C1747B', '#E6BEFF', '#929F74', '#679AC3', '#A3CFBE', '#57B3C3', 
  '#636363', '#9EA0A4', '#BDBFC3', '#E0DFE2','#BCF60C', 
  '#008080',  '#9A6324', '#FFFAC8'
)
colnames(bar_per)
library(ggthemes)
p1 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=col)+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5),
        axis.text.x = element_text(size = 20),
        axis.text.y = element_text(size = 20)
  )
p1
tb=table(sce2$sample, sce2$score1)
head(tb)
library (gplots) 
balloonplot(tb)
dev.off()
bar_data <- as.data.frame(tb)
bar_per <- bar_data %>% 
  group_by(Var1) %>%
  mutate(sum(Freq)) %>%
  mutate(percent = Freq / `sum(Freq)`)
head(bar_per) 
colnames(bar_per)
library(ggthemes)
p2 = ggplot(bar_per, aes(x = percent, y = Var1)) +
  geom_bar(aes(fill = Var2) , stat = "identity") + coord_flip() +
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(y = " ", fill = NULL)+labs(x = 'Relative proportion(%)')+
  scale_fill_manual(values=col)+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5)) + 
  theme(axis.text.x = element_text(size = 20,angle = 45, hjust = 1),
        axis.text.y = element_text(size = 20)
  )
p2
tumor1 = sce2[, sce2$score1 %in% c( 'malignant' )]
tumor1[["RNA"]]$counts 
LayerData(tumor1, assay = "RNA", layer = "counts")
tumor1 <- JoinLayers(tumor1)
dim(tumor1[["RNA"]]$counts )
as.data.frame(tumor1@assays$RNA$counts[1:10, 1:2])
head(tumor1@meta.data, 10)
table(tumor1$orig.ident) 
tumor1 <- NormalizeData(tumor1, normalization.method =  "LogNormalize",  
                        scale.factor = 1e4)
GetAssay(tumor1,assay = "RNA")
table(sce2$tissue)
sce3 = sce2[, sce2$tissue %in% c( 'LN','PT' )]
names(sce3@assays$RNA@layers)
sce3[["RNA"]]$counts 
LayerData(sce3, assay = "RNA", layer = "counts")
dim(sce3[["RNA"]]$counts )
as.data.frame(sce3@assays$RNA$counts[1:10, 1:2])
head(sce3@meta.data, 10)
table(sce3$orig.ident)
table(sce3$score1)
tumor = sce3[, sce3$score1 %in% c( 'malignant' )]
tumor[["RNA"]]$counts 
LayerData(tumor, assay = "RNA", layer = "counts")
tumor <- JoinLayers(tumor)
dim(tumor[["RNA"]]$counts )
as.data.frame(tumor@assays$RNA$counts[1:10, 1:2])
head(tumor@meta.data, 10)
table(tumor$orig.ident) 
tumor <- NormalizeData(tumor, normalization.method =  "LogNormalize",  
                       scale.factor = 1e4)
GetAssay(tumor,assay = "RNA")
tumor <- FindVariableFeatures(tumor, 
                              selection.method = "vst", nfeatures = 2000)  
tumor <- ScaleData(tumor) 
tumor <- RunPCA(object = tumor, pc.genes = VariableFeatures(tumor)) 
tumor <- FindNeighbors(tumor, dims = dim.use)
tumor <- FindClusters(tumor, resolution = 0.02)
table(tumor@meta.data$RNA_snn_res.0.02)  
tumor <- RunUMAP(object = tumor, dims = dim.use, do.fast = TRUE)
table(tumor$seurat_clusters)
tumor$celltype = paste0('EP',tumor$seurat_clusters)
table(tumor$celltype)
mycolors <- c(
  '#E1C270', '#57B3C3', '#DBB0D4', '#DBE6B3', '#7B537D', '#E68552',
  '#C1747B', '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#8ED19B',  
  '#929F74', '#679AC3', '#CF8DB4', '#9E9DCB', '#A3CFBE',  '#EFE3C3',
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
hallmark_sets <- msigdbr::msigdbr(species = "Homo sapiens", category = "H") %>%
  split(x = .$gene_symbol, f = .$gs_name)
exprMat <- as.matrix(GetAssayData(sce2, assay = "RNA", layer = "data"))
stopifnot(nrow(exprMat) > ncol(exprMat))
auc_matrix <- AUCell::AUCell_run(exprMat = exprMat, 
                                 geneSets = hallmark_sets)
class(exprMat)
dim(exprMat)
sapply(hallmark_sets[1:3], function(x) 
  mean(x %in% rownames(exprMat)))  # 应 >0.5
class(auc_matrix)
library(AUCell)
library(pheatmap)
library(viridis)
auc_values <- AUCell::getAUC(auc_matrix)  # 返回基因集×细胞的矩阵
class(auc_values)
dim(auc_values)
pheatmap::pheatmap(auc_values[, order(sce2$score)],
                   cluster_rows = TRUE,
                   show_colnames = FALSE,
                   annotation_col = data.frame(Malignancy = sce2$score),
                   color = viridis::magma(100))
genesets <- read.gmt("EMT_genesets.v2024.1.Hs.gmt")
dput(unique(genesets$term))
EMT <- subset(genesets)
EMT <- list(EMT$gene)
names(EMT)[1] <- 'EMT'
Epi=tumor
DefaultAssay(Epi) <- 'RNA'
Epi <- AddModuleScore(Epi, features = EMT, name = "EMT_score", assay = "RNA")
metadata <- Epi@meta.data
mycolors <- c(
  '#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd',
  '#95cdc1','#48ad64','#d9e4a8','#f1b65b')
ggplot(Epi@meta.data, aes(x = celltype, y = EMT_score1, fill = celltype)) + 
  scale_fill_manual(values = mycolors) +
  geom_boxplot(linewidth = 0.8) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "none",
        panel.background = element_blank(),
        axis.line = element_line(color = 'black', size = 0.6),
        axis.ticks = element_line(color = 'black', size = 0.6),
        axis.text = element_text(color = 'black', size = 12),
        axis.title.y = element_text(color = 'black', size = 14)) + 
  xlab(NULL) + 
  ylab("EMT Scores")
library(ggpubr)
library(rstatix)
plot_data <- Epi@meta.data
plot_data$celltype <- factor(plot_data$celltype)
stat.test <- plot_data %>%
  wilcox_test(EMT_score1 ~ celltype, p.adjust.method = "bonferroni") %>%
  add_significance("p") %>%
  add_xy_position(x = "celltype", dodge = 0.8)
stat.test$group1 <- stat.test$group1
stat.test$group2 <- stat.test$group2
mycolors <- c('#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd',
              '#95cdc1','#48ad64','#d9e4a8','#f1b65b')[1:length(unique(plot_data$celltype))]
p <- ggplot(plot_data, aes(x = celltype, y = EMT_score1)) + 
  geom_boxplot(aes(fill = celltype), linewidth = 0.8, outlier.shape = NA) +
  scale_fill_manual(values = mycolors) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    panel.background = element_blank(),
    axis.line = element_line(color = 'black', size = 0.6),
    axis.ticks = element_line(color = 'black', size = 0.6),
    axis.text = element_text(color = 'black', size = 12),
    axis.title.x = element_text(color = 'black', size = 12),
    axis.title.y = element_text(color = 'black', size = 12)
  ) + 
  xlab(NULL) + 
  ylab("EMT Scores") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
p <- p + stat_pvalue_manual(
  stat.test,
  xmin = "group1",
  xmax = "group2",
  y.position = "y.position",
  label = "p.signif",
  label.size = 6,
  tip.length = 0.01,
  hide.ns = TRUE
)
ggplot(Epi@meta.data, aes(x = tissue, y = EMT_score1, fill = tissue)) + 
  scale_fill_manual(values = mycolors) +
  geom_boxplot(linewidth = 0.8) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "none",
        panel.background = element_blank(),
        axis.line = element_line(color = 'black', size = 0.6),
        axis.ticks = element_line(color = 'black', size = 0.6),
        axis.text = element_text(color = 'black', size = 12),
        axis.title.y = element_text(color = 'black', size = 14)) + 
  xlab(NULL) + 
  ylab("EMT Scores")
ggplot(Epi@meta.data, aes(x = sample, y = EMT_score1, fill = sample)) + 
  scale_fill_manual(values = mycolors) +
  geom_boxplot(linewidth = 0.8) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "none",
        panel.background = element_blank(),
        axis.line = element_line(color = 'black', size = 0.6),
        axis.ticks = element_line(color = 'black', size = 0.6),
        axis.text = element_text(color = 'black', size = 12),
        axis.title.y = element_text(color = 'black', size = 14)) + 
  xlab(NULL) + 
  ylab("EMT Scores")
plot_data <- Epi@meta.data
plot_data$sample <- factor(plot_data$sample)
stat.test <- plot_data %>%
  wilcox_test(EMT_score1 ~ sample, p.adjust.method = "bonferroni") %>%
  add_significance("p")
keep_pairs <- data.frame(
  group1 = c("LC_C2", "LC_C4", "LC_C5"),
  group2 = c("LC_N2", "LC_N4", "LC_N5")
)
stat.test <- stat.test %>%
  semi_join(keep_pairs, by = c("group1", "group2")) %>%
  add_xy_position(x = "sample", dodge = 0.8)
sample_colors <- c('#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd',
                   '#95cdc1','#48ad64','#d9e4a8','#f1b65b')[1:length(unique(plot_data$sample))]
p <- ggplot(plot_data, aes(x = sample, y = EMT_score1)) + 
  geom_boxplot(aes(fill = sample), linewidth = 0.8, outlier.shape = NA) +
  scale_fill_manual(values = sample_colors) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    panel.background = element_blank(),
    axis.line = element_line(color = 'black', size = 0.6),
    axis.ticks = element_line(color = 'black', size = 0.6),
    axis.text = element_text(color = 'black', size = 12),
    axis.title.y = element_text(color = 'black', size = 14)
  ) + 
  xlab(NULL) + 
  ylab("EMT Scores") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
p <- p + stat_pvalue_manual(
  stat.test,
  xmin = "group1",
  xmax = "group2",
  y.position = "y.position",
  label = "p.signif",
  tip.length = 0.01,
  hide.ns = TRUE
)
tb=table(sce.all$celltype, sce.all$sample)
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
  '#FABEBE', '#EFE3C3', '#DBB0D4', '#DBE6B3','#C1747B', 
  '#DEA368', '#CADD93', '#A79798', '#BDD9B6', '#E68552'
)
colnames(bar_per)
library(ggthemes)
p1 <- ggplot(bar_per, aes(x = Var1, y = percent, fill = Var2)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(
    aes(label = sprintf("%.2f%%", percent * 100)),
    position = position_stack(vjust = 0.5),
    size = 5,
    color = "black"
  ) +
  scale_y_continuous(labels = function(x) sprintf("%.0f%%", x * 100)) +
  scale_fill_manual(values = col) +
  labs(
    x = " ",
    y = "Relative proportion(%)",
    fill = NULL
  ) +
  theme_few() +
  theme(
    axis.ticks = element_line(linetype = "blank"),
    legend.position = "right",
    legend.key.size = unit(0.8, "cm"),
    legend.text = element_text(size = 16),
    panel.grid.minor = element_line(colour = NA, linetype = "blank"),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(colour = NA),
    plot.title = element_text(size = 12, hjust = 0.5),
    axis.title.y = element_text(size = 18),
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1), 
    axis.text.y = element_text(size = 16)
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
  mutate(Cluster = paste0("EP", Cluster))
data_GO$Cluster <- factor(data_GO$Cluster, levels = c("EP0","EP1","EP2"))
data_GO$Description <- str_wrap(data_GO$Description, width = 35) 
data_GO <- data_GO[order(data_GO$Cluster), ]
data_GO$Description <- make.unique(as.character(data_GO$Description))
data_GO$Description <- factor(data_GO$Description, levels = unique(data_GO$Description))
data_GO <- data_GO %>%
  mutate(GeneRatio = sapply(strsplit(GeneRatio, "/"), function(x) {
    as.numeric(x[1]) / as.numeric(x[2])
  }))
p <- ggplot(data_GO, aes(x = Cluster, y = Description, size = GeneRatio, color = p.adjust)) +
  geom_point(alpha = 0.9) + 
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
library(Seurat)
library(dplyr)
library(ggplot2)
library(cowplot)
library(reshape2)
cutoff <- -0.02 
score_col <- "score" 
copykat_col <- "pred"
meta_raw <- Epi@meta.data
df <- meta_raw
df$ScoreGroup <- ifelse(df[[score_col]] > cutoff, "Score-High", "Score-Low")
df$ScoreGroup <- factor(df$ScoreGroup, levels = c("Score-Low","Score-High"))
df$score <- df[[score_col]]
p_density <- ggplot(df, aes(x = score)) +
  geom_histogram(aes(y = ..density..), bins = 60, alpha = 0.25) +
  geom_density(size = 1) +
  geom_vline(xintercept = cutoff, linetype = 2, size = 0.8) +
  annotate("text",
           x = cutoff, y = Inf,
           vjust = 1.5, hjust = -0.1,
           label = paste0("cutoff = ", cutoff)) +
  labs(
    x = "Malignancy score",
    y = "Density",
    title = "Distribution of malignancy scores (epithelial cells)"
  ) +
  theme_cowplot()
p_density
df_sorted <- df %>%
  arrange(score) %>%
  mutate(rank = dplyr::row_number())

p_growth <- ggplot(df_sorted, aes(x = rank, y = score)) +
  geom_line(size = 0.6) +
  geom_hline(yintercept = cutoff, linetype = 2) +
  labs(
    x = "Cells (sorted by malignancy score)",
    y = "Malignancy score",
    title = "Score growth curve (sorted cells)"
  ) +
  theme_cowplot()
p_growth
table(Epi1$tissue)
table(Epi1$pred)
meta_raw <- Epi1@meta.data
df <- meta_raw %>%
  dplyr::select(all_of(c(score_col, copykat_col))) %>%
  dplyr::filter(
    !is.na(.data[[score_col]]),
    !is.na(.data[[copykat_col]]),
    .data[[copykat_col]] != "undefined"
  )
df$CopyKAT <- ifelse(df[[copykat_col]] == "aneuploid", "CNV+", "CNV-")
df$CopyKAT <- factor(df$CopyKAT, levels = c("CNV-", "CNV+"))
df$ScoreGroup <- ifelse(df[[score_col]] > cutoff, "Score-High", "Score-Low")
df$ScoreGroup <- factor(df$ScoreGroup, levels = c("Score-Low","Score-High"))
df$score <- df[[score_col]]
p_density <- ggplot(df, aes(x = score)) +
  geom_histogram(aes(y = ..density..), bins = 60, alpha = 0.25) +
  geom_density(size = 1)
tab <- table(Score = df$ScoreGroup, CopyKAT = df$CopyKAT)
print(tab)
TP <- tab["Score-High","CNV+"]
FN <- tab["Score-Low","CNV+"]
FP <- tab["Score-High","CNV-"]
TN <- tab["Score-Low","CNV-"]
acc  <- (TP + TN) / sum(tab) 
sens <- TP / (TP + FN + 1e-9)
spec <- TN / (TN + FP + 1e-9)
prec <- TP / (TP + FP + 1e-9) 
f1   <- 2 * prec * sens / (prec + sens + 1e-9)
metrics <- data.frame(
  Metric = c("Accuracy","Sensitivity","Specificity","Precision","F1"),
  Value  = round(c(acc, sens, spec, prec, f1), 3)
)
print(metrics)
tab_df <- as.data.frame(tab)
p_cm <- ggplot(tab_df, aes(x = Score, y = CopyKAT, fill = Freq)) +
  geom_tile() +
  geom_text(aes(label = Freq), size = 5) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  labs(
    title = "Confusion matrix: expression-based vs CNV-based malignancy",
    x = "Score-based label",
    y = "CopyKAT label"
  ) +
  theme_cowplot()
p_cm
