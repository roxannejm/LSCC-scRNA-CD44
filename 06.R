library(igraph)
library(tidyverse)
library(tinyarray)
library(data.table) 
library(Matrix)
library(SeuratObject)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(dplyr)
library(monocle)
sce = sce.all
table(sce$celltype)
Idents(sce) = sce$celltype
allCells=names(Idents(sce))
allType = levels(Idents(sce))
cg_sce = sce
table(Idents(cg_sce))
Mono_tj<-cg_sce
Mono_matrix<-as(as.matrix(GetAssayData(Mono_tj,slot = "counts")), 'sparseMatrix')
feature_ann<-data.frame(gene_id=rownames(Mono_matrix),gene_short_name=rownames(Mono_matrix))
rownames(feature_ann)<-rownames(Mono_matrix)
Mono_fd<-new("AnnotatedDataFrame", data = feature_ann)
sample_ann<-Mono_tj@meta.data
rownames(sample_ann)<-colnames(Mono_matrix)
Mono_pd<-new("AnnotatedDataFrame", data =sample_ann)
Mono.cds<-newCellDataSet(Mono_matrix,phenoData =Mono_pd,featureData =Mono_fd,expressionFamily=negbinomial.size())
head(pData(Mono.cds))
head(fData(Mono.cds))
Mono.cds <- estimateSizeFactors(Mono.cds)
Mono.cds <- estimateDispersions(Mono.cds)
disp_table <- dispersionTable(Mono.cds)
unsup_clustering_genes <- subset(disp_table, mean_expression >= 0.1)
Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes$gene_id)
Mono.cds <- reduceDimension(
  Mono.cds,
  max_components = 2,
  method = 'DDRTree')
Mono.cds <- orderCells(Mono.cds)
head(pData(Mono.cds))
plot_cell_trajectory(Mono.cds,cell_size = 1)
my_colors<-c(
  "#FF6700", "#9370DB", "#F8D568","#00AD43", "#89CFF0", "#BA160C",
  "#FF91AF", "#A6A6A6", "#006DB0","#C154C1", "#D99A6C", "#96C8A2",
  "#FBEC5D", "#77B5FE", "#E29CD2","#007F5C", "#ACBF60", "#7B68EE",
  "#00FFCD", "#D3AF37", "#50C878","#1974D2", "#FF0000", "#9F00FF",
  "#91A3B0", "#8B4513", "#4166F5","#C19A6B", "#6EAEA1", "#39FF14",
  "#0247FE", "#AF6E4D", "#FF66CC","#9400D3", "#A57164", "#00FFFF",
  "#DF00FF", "#FFAA1D", "#20B2AA","#CB6D51", "#5218FA", "#BC8F8F","#000000")
p1 = plot_cell_trajectory(Mono.cds, color_by = "Pseudotime", cell_size = 0.01, show_backbone = TRUE) +
  theme(#axis.text = element_text(size = 14), 
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 12), 
    legend.title = element_text(size = 12))
p2 = plot_cell_trajectory(Mono.cds, color_by = "celltype", cell_size = 0.01, show_backbone = TRUE) +
  theme(#axis.text = element_text(size = 14), 
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12))+
  scale_color_manual(values = my_colors)
p3 = plot_cell_trajectory(Mono.cds, cell_size = 0.01, show_backbone = TRUE) +
  theme(#axis.text = element_text(size = 14), 
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12))+
  scale_color_manual(values = my_colors)
p = p1 + p2 + p3
p
plot_cell_trajectory(Mono.cds, cell_size = 0.01,color_by = "celltype") + 
  facet_wrap("~sample", nrow = 1) + 
  theme(#axis.text = element_text(size = 14), 
    axis.title = element_text(size = 12), 
    legend.text = element_text(size = 12), 
    legend.title = element_text(size = 12))+
  scale_color_manual(values = my_colors)
plot_cell_trajectory(Mono.cds, color_by = "celltype") + 
  facet_wrap("~patient", nrow = 1) + 
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 16), 
    strip.text = element_text(size = 16),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14)
  )+
  scale_color_manual(values = my_colors)
my_colors<-c("#FF6700", "#9370DB", "#F8D568")
plot_cell_trajectory(Mono.cds, cell_size = 0.01,color_by = "celltype") +
  facet_wrap("~tissue", nrow = 1) +
  theme(
    axis.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12))+
  scale_color_manual(values = my_colors)
plot_complex_cell_trajectory(Mono.cds, x = 1, y = 2, color_by = "celltype") +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14), 
    strip.text = element_text(size = 16)
  )+
  scale_color_manual(values = my_colors)
library(ggpubr)
df <- pData(Mono.cds)
ggplot(df,aes(Pseudotime, colour = celltype, fill=celltype))+
  geom_density(bw=0.5,size=1,alpha =0.5)+theme_classic2()
head(unsup_clustering_genes)
s.genes <- c("NOC2L","PLEKHN1","HES4","ISG15")
p1 <- plot_genes_jitter(Mono.cds[s.genes,],
                        grouping = "celltype", color_by = "celltype")
p2 <- plot_genes_violin(Mono.cds[s.genes,],
                        grouping = "celltype", color_by = "celltype")
p3 <- plot_genes_in_pseudotime(Mono.cds[s.genes,], color_by = "celltype")
p1+p2+p3
s.genes <- "CD44"
p3 <- plot_genes_in_pseudotime(Mono.cds[s.genes,], color_by = "celltype")
p3
disp_table <- dispersionTable(Mono.cds)
disp.genes <- subset(disp_table, mean_expression >= 0.5&dispersion_empirical >= 1*dispersion_fit)
disp.genes <- as.character(disp.genes$gene_id)
mycds_sub <- Mono.cds[disp.genes,]
plot_cell_trajectory(mycds_sub)
disp.genes <- subset(disp_table, mean_expression >= 0.5&dispersion_empirical >= 1*dispersion_fit)
disp.genes <- as.character(disp.genes$gene_id)
diff_test <- differentialGeneTest(Mono.cds[disp.genes,], cores = 4, 
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)")
sig_gene_names <- row.names(subset(diff_test, qval < 1e-50))
p1<-plot_pseudotime_heatmap(Mono.cds[sig_gene_names[1:50],],num_clusters=3, 
                            show_rownames=T, return_heatmap=T)
p2 <- plot_pseudotime_heatmap(Mono.cds[sig_gene_names[1:50],],
                              num_cluster = 3,
                              show_rownames = T,
                              return_heatmap = T,
                              hmcols = colorRampPalette(c("navy","white","firebrick3"))(100))
library(RColorBrewer)
p3 <- plot_pseudotime_heatmap(Mono.cds[sig_gene_names[1:50],],
                              num_cluster = 3,
                              show_rownames = T,
                              return_heatmap = T,
                              hmcols =colorRampPalette(rev(brewer.pal(9, "PRGn")))(100))
library(viridis)
p4 <- plot_pseudotime_heatmap(Mono.cds[sig_gene_names[1:50],],
                              num_cluster = 3,
                              show_rownames = T,
                              return_heatmap = T,
                              hmcols = viridis(256))
diff_test_res1 <-diff_test%>%rownames_to_column("gene")
tryCatch({
  p <-plot_pseudotime_heatmap(Mono.cds[sig_gene_names[1:50],],
                              num_clusters = 3,
                              cores = 4,
                              show_rownames = T,
                              return_heatmap=T)
  clusters <- cutree(p$tree_row, k = 3)
  clustering <- as.data.frame(clusters)%>%rownames_to_column(var = "gene")
  colnames(clustering) <- c("gene","cluster")
  write.table(clustering,file=paste0(outputDir,'/',"pseudotime_dependent_gene_heatmap_top50_gene_by_cluster.xls"),sep="\t",quote = F,col.names = T,row.names = F)
}, error = function(e) {
  print("Fewer than 50 significant genes")
})
library(org.Hs.eg.db)
library(enrichplot)
library(clusterProfiler)
dir.create('GO')
error_file <- file("GO/error_messages.txt", "a")
writeLines(c("Error log for GO enrichment analysis:", 
             "------------------------------------------------",
             'starting time at:', format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             "------------------------------------------------"), 
           error_file, useBytes = FALSE)
for (i in unique(clustering$cluster)) {
  gene <- tryCatch({
    bitr(geneID = clustering$gene[clustering$cluster == i],
         fromType = 'SYMBOL',
         toType = 'ENTREZID',
         OrgDb = 'org.Hs.eg.db')}, 
    error = function(e) {
      message_text <- paste("Error in gene ID conversion for :", i, ": ", e$message)
      writeLines(message_text, error_file, useBytes = FALSE)
      return(NULL)})
  if (is.null(gene)) {
    next  }
  ego <- tryCatch({
    enrichGO(gene = gene$ENTREZID,
             OrgDb = 'org.Hs.eg.db',
             ont = "BP",
             pvalueCutoff = 0.05,
             qvalueCutoff = 0.05,
             readable = TRUE)
  }, error = function(e) {
    message_text <- paste("Error in GO enrichment analysis for :", i, ": ", e$message)
    writeLines(message_text, error_file, useBytes = FALSE)
    return(NULL)})
  if (is.null(ego) || nrow(summary(ego)) == 0) {
    message_text <- paste("No enriched GO terms found for :", i)
    writeLines(message_text, error_file, useBytes = FALSE)
    next}
  file_ego <- paste0("GO/",'Cluster_',i, "_Upregulated_GO_terms.csv", sep = "")
  write.csv(summary(ego), file_ego)
  file_name <- paste0("GO/Barplot_GO_terms_enriched_in_Cluster_", i, ".pdf")
  p <- barplot(ego, title = paste0("GO terms enriched in cluster ", i))
  ggsave(file_name, plot = p, width = 8, height = 6)
  file_name <- paste0("GO/Dotplot_GO_terms_enriched_in_Cluster_", i, ".pdf")
  p<- dotplot(ego, x = 0, title = paste0("GO terms enriched in cluster ", i, sep = ""))
  ggsave(file_name, plot = p,width = 8, height = 6)
}
close(error_file)
beam_res <- BEAM(mycds_sub, branch_point = 1, progenitor_method = "duplicate")
beam_res <- beam_res[order(beam_res$qval),]
beam_res <- beam_res[,c("gene_short_name", "pval", "qval")]
mycds_sub_beam <- mycds_sub[row.names(subset(beam_res, qval < 1e-4)),]
plot_genes_branched_heatmap(mycds_sub_beam[1:50],  branch_point = 1, num_clusters=3, show_rownames = T)
p2<-plot_genes_branched_heatmap(mycds_sub_beam[1:50],  
                                branch_point = 1,
                                num_cluster = 4,
                                show_rownames = T,
                                hmcols = colorRampPalette(c("navy","white","firebrick3"))(65))
p2 <- plot_genes_branched_heatmap(mycds_sub_beam[1:50],  
                                  branch_point = 1,
                                  num_cluster = 4,
                                  show_rownames = T,
                                  hmcols = colorRampPalette(c("navy","white","firebrick3"))(65),
                                  return_heatmap = TRUE)
if(!dir.exists('Branch_GO')) dir.create('Branch_GO')
clusters <- cutree(p2$ph_res$tree_row, k = 4)
clustering <- data.frame(gene = names(clusters), cluster = clusters)
error_file <- file("Branch_GO/error_messages.txt", "a")
writeLines(c("Error log for Branch GO analysis:", format(Sys.time())), error_file)
for(i in 1:4){
  cluster_genes <- clustering$gene[clustering$cluster == i]
  if(length(cluster_genes) < 3){
    msg <- paste("Cluster",i,"has too few genes (",length(cluster_genes),"), skipping")
    writeLines(msg, error_file)
    next
  }
  gene_entrez <- tryCatch({
    conv <- bitr(cluster_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = "org.Hs.eg.db")
    if(nrow(conv) < 3){
      msg <- paste("Cluster",i,"only",nrow(conv),"genes converted, skipping")
      writeLines(msg, error_file)
      NULL
    } else {
      conv
    }
  }, error = function(e){
    writeLines(paste("Cluster",i,"gene conversion error:", e$message), error_file)
    NULL
  })
  
  if(is.null(gene_entrez)) next
  ego <- tryCatch({
    res <- enrichGO(gene = gene_entrez$ENTREZID, 
                    OrgDb = org.Hs.eg.db,
                    ont = "BP",
                    pvalueCutoff = 0.05,
                    qvalueCutoff = 0.05,
                    minGSSize = 1,
                    maxGSSize = 500)
    if(is.null(res) || nrow(res) == 0){
      msg <- paste("Cluster",i,"no GO terms enriched")
      writeLines(msg, error_file)
      NULL
    } else {
      res
    }
  }, error = function(e){
    writeLines(paste("Cluster",i,"GO error:", e$message), error_file)
    NULL
  })
  
  if(is.null(ego)) next
  tryCatch({
    write.csv(as.data.frame(ego), file = paste0("Branch_GO/cluster",i,"_GO.csv"))
    pdf(paste0("Branch_GO/cluster",i,"_GO_barplot.pdf"), width = 8, height = 6)
    print(barplot(ego, showCategory = min(8, nrow(ego)), 
                  title = paste0("GO terms enriched in cluster ", i, sep = "")))
    dev.off()
    pdf(paste0("Branch_GO/cluster",i,"_GO_dotplot.pdf"), width = 8, height = 6)
    print(dotplot(ego, showCategory = min(8, nrow(ego)), 
                  title = paste0("GO terms enriched in cluster ", i, sep = "")))
    dev.off()
  }, error = function(e){
    writeLines(paste("Cluster",i,"output error:", e$message), error_file)
  })
}
close(error_file)
library(org.Hs.eg.db)
library(clusterProfiler)
library(ggplot2)
library(enrichplot)
target_cluster <- 2
cluster2_genes <- clustering$gene[clustering$cluster == target_cluster]
if(length(cluster2_genes) < 3) {
  stop(paste("Cluster", target_cluster, "has too few genes (", length(cluster2_genes), ")"))
}
gene_entrez <- bitr(cluster2_genes, 
                    fromType = "SYMBOL", 
                    toType = "ENTREZID", 
                    OrgDb = "org.Hs.eg.db")
ego <- enrichGO(gene = gene_entrez$ENTREZID,
                OrgDb = org.Hs.eg.db,
                ont = "BP",
                pvalueCutoff = 0.06,
                qvalueCutoff = 0.06,
                minGSSize = 1,
                maxGSSize = 500)
if(nrow(ego) == 0) {
  stop("No GO terms enriched for cluster2")
}
write.csv(as.data.frame(ego), file = "cluster2_GO_results.csv")
pdf("cluster2_GO_barplot_custom.pdf", width = 8, height = 6)
barplot(ego, 
        showCategory = 8,
        color = "pvalue",
        title = paste("GO terms enriched in cluster 2"))
dev.off()
pdf("cluster2_GO_cnetplot.pdf", width = 12, height = 10)
cnetplot(ego, 
         categorySize = "pvalue", 
         foldChange = NULL, 
         showCategory = 10,
         circular = FALSE, 
         colorEdge = TRUE) + 
  ggtitle(paste("GO terms enriched in cluster 2", target_cluster))
dev.off()
pdf("cluster2_GO_emapplot.pdf", width = 10, height = 10)
emapplot(pairwise_termsim(ego),
         showCategory = 15,
         color = "p.adjust",
         layout = "kk") +
  ggtitle(paste("GO Similarity Network for Cluster", target_cluster))
dev.off()

DimPlot(sce, reduction="umap",label = T)
sce_sub <- sce[,sce$celltype %in% c("EP0","EP1","EP2")]
library(CytoTRACE2)
cytotrace2_sce <- cytotrace2(sce_sub,
                             is_seurat = TRUE, 
                             slot_type = "counts",
                             species = 'human')
class(cytotrace2_sce)
annotation <- data.frame(phenotype = sce_sub$celltype)
rownames(annotation) <- colnames(sce_sub)
plots <- plotData(cytotrace2_result = cytotrace2_sce, 
                  annotation = annotation, 
                  is_seurat = TRUE)
library(cowplot)
plot_grid(plots[[1]],plots[[3]],plots[[4]],
          plots[[5]],ncol=2)
p1<-plots$CytoTRACE2_UMAP
p1
p2<-plots$CytoTRACE2_Relative_UMAP
p2
p3<-plots$Phenotype_UMAP
p3
p4<-plots$CytoTRACE2_Boxplot_byPheno
p4
library(cowplot)
plot_grid(plots[[1]],plots[[3]],plots[[4]],
          plots[[5]],ncol=2)