library(tidyverse)
library(tinyarray)
library(data.table) 
library(Seurat)
library(clusterProfiler)
head(scRNA@meta.data)
Idents(scRNA) = scRNA$celltype
markers <- FindAllMarkers(object = scRNA, only.pos = TRUE, 
                          min.pct = 0.25, 
                          thresh.use = 0.25)
top5 <- markers %>% group_by(cluster) %>% top_n(5, avg_log2FC)
top5_dotplot <- DotPlot(scRNA, features = top5$gene,group.by = "celltype",)+
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1))
top5_dotplot
gene = markers[markers$p_val <0.01 & markers$avg_log2FC >0.585,]$gene
Gene_ID <- bitr(markers$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb="org.Hs.eg.db")
data  <- merge(Gene_ID,group,by.x='SYMBOL',by.y='gene')
data <- data[!duplicated(data$SYMBOL),]
data <- data[match(gene, data$SYMBOL),]
data_KEGG <- compareCluster(ENTREZID~group,
                            data=data,
                            fun = "enrichKEGG",
                            pAdjustMethod = "BH",
                            pvalueCutoff = 0.05,
                            qvalueCutoff = 0.05,
                            organism= "hsa")
data_KEGG = setReadable(data_KEGG,OrgDb = "org.Hs.eg.db", keyType = "ENTREZID")
df_KEGG <- data_KEGG@compareClusterResult
df_KEGG <- df_KEGG %>% 
  group_by(Cluster) %>% 
  top_n(n = 6, wt = -qvalue) 
df_KEGG$Cluster <- factor(df_KEGG$Cluster, levels = c("EP0","EP1","EP2"))
df_KEGG <- df_KEGG[order(df_KEGG$Cluster), ]
df_KEGG$Description <- make.unique(as.character(df_KEGG$Description))
df_KEGG$Description <- factor(df_KEGG$Description, levels = unique(df_KEGG$Description))
df_KEGG$geneID  <- sapply(strsplit(df_KEGG$geneID , "/"), function(x) paste(x[1:5], collapse = "/"))
p1 = ggplot(df_KEGG, aes(x = -log10(qvalue), y = rev(Description), fill = Cluster))+
  geom_bar(stat = "identity", width = 0.5)+
  geom_text(aes(x=0.1,y=rev(Description),label = Description),size=3.5, hjust =0)+
  theme_classic()+
  theme(axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line = element_line(colour = 'black', linewidth =0.5),
        axis.text.x = element_text(colour = 'black', size = 10),
        axis.ticks.x = element_line(colour = 'black'),
        axis.title.x = element_text(colour = 'black', size = 12),
        legend.position = "none")+
  scale_x_continuous(expand = c(0,0))+
  scale_fill_manual(values = c('#7B537D','#E1C270', '#929F74'))+
  geom_text(data = df_KEGG,
            aes(x = 0.1, y = rev(Description), label = geneID, color = Cluster),
            size = 4,
            fontface = 'italic', 
            hjust = 0,
            vjust = 2.3)+
  scale_color_manual(values = c('#7B537D','#E1C270', '#929F74'))+
  scale_y_discrete(expand = c(0.05,0))+
  ggtitle("Enrichment of celltype marker genes")
df_anno <- df_KEGG[,1]
p2 = ggplot(df_anno, aes(x=1,y=rev(Cluster),fill=Cluster))+
  geom_tile(alpha=0.2) + 
  geom_text(data = df_anno,
            aes(x = 1, y = rev(Cluster), label = Cluster),
            size = 4,
            # fontface = 'italic', 
            angle = 90)+
  theme_classic()+
  theme(axis.text = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.line = element_blank(),
        legend.position = "none")+
  scale_fill_manual(values = c('#7B537D','#E1C270', '#929F74'))+
  scale_y_discrete(expand = c(0.15,0))+
  scale_x_continuous(expand = c(0,0))
library(deeptime)
p=ggarrange2(p2, p1, nrow = 1,widths=c(0.05,1))
p
Idents(scRNA)
scRNA1 = scRNA
scRNA1 <-  ScaleData(scRNA1,features = rownames(scRNA1))
cells = subset(scRNA1,downsample=300)
rownames(cells)
gene_order <- c('CD63','CLDN4','EGR1','SRGN','VIM','LAPTM5','AGR2','MT1C','S100A6','PLCG2','SAT1','TSPYL2')
gene <- factor(gene_order, levels = unique(gene_order))
cells2 <- cells[rownames(cells) %in% gene,]
df <- as.data.frame(AverageExpression(object = cells2)$RNA)
df <- df[gene_order, ]
df = na.omit(df)
library(pheatmap)
pheatmap(df, cluster_rows = FALSE, cluster_cols = FALSE,
         show_colnames = TRUE, scale = "row",gaps_row = c(seq(3, 11,3)), gaps_col = c(1:3))
df <- as.matrix(df)
pheatmap(df,
         cluster_cols = F,
         color = colorRampPalette(c("#f5bed8", "white", "#6D006A"))(300),
         show_colnames = T,
         show_rownames = T,
         cluster_rows = T,
         scale="row",
         border_color = 'lightgray',
         fontsize = 9,
         fontsize_row=12,
         fontsize_col=12,
         angle_col = "0")
gene_order <- c('PROM1','NID1','TWIST1','ALDH1A1','SOX4','FRZB')
gene <- factor(gene_order, levels = unique(gene_order))
cells2 <- cells[rownames(cells) %in% gene,]
df <- as.data.frame(AverageExpression(object = cells2)$RNA)
df <- df[gene_order, ]
df = na.omit(df)
pheatmap(df, cluster_rows = FALSE, cluster_cols = FALSE,
         show_colnames = TRUE, scale = "row")
df <- as.matrix(df)
pheatmap(df,
         cluster_cols = F,
         color = colorRampPalette(c("#f5bed8", "white", "#6D006A"))(300),
         show_colnames = T,
         show_rownames = T,
         cluster_rows = T,
         scale="row",
         border_color = 'lightgray',
         fontsize = 9,
         fontsize_row=12,
         fontsize_col=12,
         angle_col = "0"
)
gene_order <- c('CCND1','MKI67','MCM7','PHGDH','PCNA','JAG1')
gene <- factor(gene_order, levels = unique(gene_order))
cells2 <- cells[rownames(cells) %in% gene,]
df <- as.data.frame(AverageExpression(object = cells2)$RNA)
df <- df[gene_order, ]
df = na.omit(df)
pheatmap(df, cluster_rows = FALSE, cluster_cols = FALSE,
         show_colnames = TRUE, scale = "row")
df <- as.matrix(df)
pheatmap(df,
         cluster_cols = F,
         color = colorRampPalette(c("#f5bed8", "white", "#6D006A"))(300),
         show_colnames = T,
         show_rownames = T,
         cluster_rows = T,
         scale="row",
         border_color = 'lightgray',
         fontsize = 9,
         fontsize_row=12,
         fontsize_col=12,
         angle_col = "0"
)
genes <- c('CCND1','MKI67','MCM7','PHGDH','PCNA','JAG1')
plist <- list()
for (i in seq_along(genes)) {
  gene <- genes[i]
  if (!gene %in% rownames(scRNA)) {
    warning(paste("Gene", gene, "not found in the expression matrix. Skipping."))
    next
  }
  b <- FetchData(scRNA, vars = gene)
  colnames(b) <- gene 
  if (nrow(b) == 0 || all(is.na(b))) {
    warning(paste("Expression data for gene", gene, "is empty or contains only NA values. Skipping."))
    next
  }
  dat <- data.frame(expression = b[[gene]], group = scRNA$celltype)
  if (nrow(dat) == 0) {
    warning(paste("No valid data for gene", gene, "after filtering. Skipping."))
    next
  }
  p <- ggplot(data = dat, aes(x = group, y = expression)) +
    geom_violin(aes(fill = as.factor(group)), linewidth = 1) + 
    geom_boxplot(aes(fill = as.factor(group)), width = 0.05) +
    stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.1, cex = 1) +
    stat_summary(geom = "point", fun = "mean", size = 0.2, pch = 16) + 
    stat_summary(aes(group = 1), fun = "mean", geom = "line", cex = 1) +
    scale_fill_manual(values = c(
      'EP0' = '#9e76aa', 'EP1' = '#f5bed8', 'EP2' = '#d3d4f2')) + 
    theme_bw() +
    theme(
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.text.x = element_text(size = 12, color = "black", hjust = 0.5),
      axis.text.y = element_text(size = 12, color = "black"), 
      legend.position = "none", 
      plot.title = element_text(hjust = 0.5, size = 12, face = "italic")
    ) +
    labs(x = "", y = "Expression Level") + 
    ggtitle(gene) + 
    stat_compare_means(
      method = "wilcox.test", 
      comparisons = list(c("EP0", "EP1"), c("EP0", "EP2"), c("EP1", "EP2")), 
      label = "p.signif", 
      symnum.args = list(
        cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
        symbols = c("****", "***", "**", "*", "ns")
      )
    )
  plist[[i]] <- p
}
library(gridExtra)
combined_plot <- grid.arrange(grobs = plist, nrow = 3, ncol = 2)
library(UCell)
proliferation = c('CCND1','MKI67','MCM7','PHGDH','PCNA','JAG1')
stem = c('ALCAM','NID1','TWIST1','CD44','SOX4','ALDH1A1')
marker <- list(proliferation,stem)
names(marker)[1] <- 'proliferation'
names(marker)[2] <- 'stem'
score <- AddModuleScore_UCell(scRNA,
                              features=marker)
raw.data = as.matrix(score@assays$RNA$counts)
raw.data[1:6,1:6]
length(colnames(raw.data))
rownames(score)
a = score$proliferation_UCell
a1 = score$stem_UCell
colnames(raw.data) = score$celltype
library(ggcorrplot)
library(ggthemes)
data = raw.data
colnames(data)
table(colnames(data))
b = data.frame(expression = a,group = colnames(data))
b1 = data.frame(expression = a1,group = colnames(data))
data = as.data.frame(b)
data1 = as.data.frame(b1)
dat$group=factor(dat$group, levels = c("EP0","EP1","EP2"))
str(data$group)
str(data$expression)
data = na.omit(data)
data1 = na.omit(data1)
median_values <- data %>%
  group_by(group) %>%
  summarise(median_expression = median(expression, na.rm = TRUE))
median_values1 <- data1 %>%
  group_by(group) %>%
  summarise(median_expression1 = median(expression, na.rm = TRUE))
print(median_values)
print(median_values1)
p <- ggplot(data = data, aes(x = group, y = expression)) +
  geom_violin(aes(fill = as.factor(group)), linewidth = 1) +
  geom_boxplot(aes(fill = as.factor(group)), width = 0.05) +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.1, cex = 1) +
  stat_summary(geom = "point", fun = "mean", size = 0.2, pch = 16) +
  stat_summary(aes(group = 1), fun = "mean", geom = "line", cex = 1) +
  scale_fill_manual(values = c(
    'EP0' = '#9e76aa', 'EP1' = '#f5bed8', 'EP2' = '#d3d4f2')) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    axis.text.x = element_text(size = 12, color = "black", hjust = 0.5),
    axis.title.y = element_text(size = 12, color = "black"), 
    legend.position = "none", 
    plot.title = element_text(hjust = 0.5, size = 12)
  ) +
  labs(x = "", y = "Score") +
  ggtitle('Proliferation Score') +
  # 添加显著性标签
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("EP0", "EP1"), c("EP0", "EP2"), c("EP1", "EP2")),
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****", "***", "**", "*", "ns")
    )
  )
print(p)
p <- ggplot(data = data1, aes(x = group, y = expression)) +
  geom_violin(aes(fill = as.factor(group)), linewidth = 1) +
  geom_boxplot(aes(fill = as.factor(group)), width = 0.05) +
  stat_summary(fun.data = "mean_se", geom = "errorbar", width = 0.1, cex = 1) +
  stat_summary(geom = "point", fun = "mean", size = 0.2, pch = 16) + 
  stat_summary(aes(group = 1), fun = "mean", geom = "line", cex = 1) +
  scale_fill_manual(values = c(
    'EP0' = '#9e76aa', 'EP1' = '#f5bed8', 'EP2' = '#d3d4f2')) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    axis.text.x = element_text(size = 12, color = "black", hjust = 0.5), 
    axis.title.y = element_text(size = 12, color = "black"), 
    legend.position = "none", 
    plot.title = element_text(hjust = 0.5, size = 12)
  ) +
  labs(x = "", y = "Score") +
  ggtitle('Stemness Score') +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("EP0", "EP1"), c("EP0", "EP2"), c("EP1", "EP2")),
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1), 
      symbols = c("****", "***", "**", "*", "ns")
    )
  )
print(p)