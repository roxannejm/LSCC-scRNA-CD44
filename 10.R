library(slingshot)
library(Seurat)
library(devtools)
library(Seurat)
library(cowplot)
library(ggplot2)
library(Matrix)
library(dplyr)
library(tradeSeq)
library(RColorBrewer)
sce <- as.SingleCellExperiment(sce.all, assay = "RNA")
sce_slingshot1 <- slingshot(sce,
                            reducedDim = 'UMAP',
                            clusterLabels = sce$celltype,
                            approx_points = 150)
expdata <- as.matrix(GetAssayData(object = sce.all, slot = "data"))
sce <- SingleCellExperiment(assays = List(counts = expdata))
reduction_sce <- Embeddings(object = sce.all, reduction = "umap")
reducedDims(sce) <- SimpleList(UMAP = reduction_sce)
colData(sce)$celltype <- sce.all@meta.data$celltype
colData(sce)$sample <- sce.all@meta.data$sample 
sce_slingshot2 <- slingshot(sce, 
                            clusterLabels = 'celltype', 
                            reducedDim = 'UMAP', 
                            approx_points = 150)
SlingshotDataSet(sce_slingshot2)
color <- colorRampPalette(brewer.pal(11, 'Spectral')[-6])(100)
plotcol <- color[cut(sce_slingshot2$slingPseudotime_1, breaks = 100)]
plotcol[is.na(plotcol)] <- "lightgrey"
plot(reducedDims(sce_slingshot2)$UMAP, 
     col = plotcol,
     pch = 16,
     asp = 1,
     xlab = "UMAP 1",
     ylab = "UMAP 2",
     cex.lab = 1.2,
     cex.axis = 1,
     main = "Trajectory1",
     cex.main = 1.5,
     bty = "n", 
     xaxt = "n",
     yaxt = "n")
lines(SlingshotDataSet(sce_slingshot2), 
      lwd = 4,
      col = brewer.pal(9, "Set1"))
axis(1, at = seq(-5, 5, by = 2.5), lwd = 2, cex.axis = 1) 
axis(2, at = seq(-3, 5, by = 2), lwd = 2, cex.axis = 1)  
library(fields)
image.plot(legend.only = TRUE, 
           zlim = range(sce_slingshot2$slingPseudotime_1, na.rm = TRUE),
           col = color, 
           legend.lab = "Pseudotime",
           legend.line = 3,
           legend.cex = 0.8,
           legend.shrink = 0.4)
cell_pal <- function(cell_vars, pal_fun,...) {
  if (is.numeric(cell_vars)) {
    pal <- pal_fun(100, ...)
    return(pal[cut(cell_vars, breaks = 100)])
  } else {
    categories <- sort(unique(cell_vars))
    pal <- setNames(pal_fun(length(categories), ...), categories)
    return(pal[cell_vars])
  }
}
group_colors <- cell_pal(sce_slingshot2$sample, brewer_pal("qual", "Set2"))
plot(reducedDims(sce_slingshot2)$UMAP, 
     col = group_colors,
     pch = 16, 
     asp = 1,
     xlab = "UMAP 1",
     ylab = "UMAP 2",
     cex.lab = 1.2,
     cex.axis = 1,
     main = "Sample Groups",
     cex.main = 1.5,
     bty = "n", 
     xaxt = "n",
     yaxt = "n")
lines(SlingshotDataSet(sce_slingshot2), 
      lwd = 4, 
      col = brewer.pal(9, "Set1")) 
axis(1, at = seq(-5, 5, by = 2.5), lwd = 2, cex.axis = 1) 
axis(2, at = seq(-3, 5, by = 2), lwd = 2, cex.axis = 1)  
legend("top",
       pch = 16,
       legend = unique(sce_slingshot2$sample),
       col = unique(group_colors),
       bty = "n",
       cex = 0.8,
       pt.cex = 1.2,
       horiz = TRUE,
       x.intersp = 0.8, 
       text.width = 1)
SlingshotDataSet(sce_slingshot2)
density1 <- list(a_1 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "F2", 1], na.rm = T),
                 a_2 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "F1", 1], na.rm = T),
                 a_3 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "F0", 1], na.rm = T),
                 a_4 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "F3", 1], na.rm = T),
                 a_5 = density(slingPseudotime(sce_slingshot2)[colData(sce_slingshot2)$celltype == "F4", 1], na.rm = T))
xlim <- range(c(density1$a_1$x, density1$a_2$x, density1$a_3$x, density1$a_4$x,density1$a_5$x))
ylim <- range(c(density1$a_1$y, density1$a_2$y, density1$a_3$y, density1$a_4$y, density1$a_5$y))
par(mar = c(5, 5, 2, 2),
    bty = "l",
    xpd = FALSE)
plot(xlim, ylim, type = "n", 
     xlab = "Pseudotime", 
     ylab = "Density",
     axes = FALSE)
axis(1, lwd = 1, lwd.ticks = 1)
axis(2, lwd = 1, lwd.ticks = 1)
box(bty = "l")
library(scales)
colors <- brewer.pal(5, "Set1")
for(i in 1:5) {
  polygon(c(min(density1[[i]]$x), density1[[i]]$x, max(density1[[i]]$x)), 
          c(0, density1[[i]]$y, 0),
          col = alpha(colors[i], 0.5),
          border = colors[i], lwd = 1)
}
legend("right",
       legend = c("F2","F1","F0","F3","F4"),
       fill = alpha(colors, 0.5),
       border = colors,
       bty = "n",
       title = "celltype",
       cex = 0.8)
library(SingleCellExperiment)
library(slingshot)
library(tradeSeq)
library(Seurat)
slingsce<-SlingshotDataSet(sce_slingshot2)
pseudotimeED <- slingPseudotime(slingsce, na = FALSE)
cellWeightsED <- slingCurveWeights(slingsce)
counts<-sce_slingshot2@assays@data@listData$counts
n_cells <- 2000 
if (is.null(colnames(counts))) {
  colnames(counts) <- paste0("Cell_", seq_len(ncol(counts)))
}
sampled_cells <- sample(colnames(counts), size = n_cells)
counts_sampled <- counts[, sampled_cells]
pseudotime_sampled <- pseudotimeED[sampled_cells, ]
weights_sampled <- cellWeightsED[sampled_cells, ]
sce_fit <- fitGAM(
  counts = counts_sampled,
  pseudotime = pseudotime_sampled,
  cellWeights = weights_sampled,
  nknots = 5, 
  verbose = TRUE
)
summary(sce_fit)
mean(rowData(sce_fit)$tradeSeq$converged)
rowData(sce_fit)$assocRes <- associationTest(sce_fit, lineages = TRUE, l2fc = log2(2))
assocRes <- rowData(sce_fit)$assocRes
output_dir <- "CAF_plots"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
genes_plot <- c("FAP", "PDPN", "CAV1","IL1R1", 
                "CXCL12", "COL1A1")
for (gene in genes_plot) {
  tryCatch({
    p <- plotSmoothers(
      sce_fit, 
      counts = assays(sce_fit)$counts,
      gene = gene, 
      alpha = 0.6, 
      border = TRUE, 
      lwd = 2
    ) + 
      ggtitle(paste0(gene)) +
      theme_classic()
    safe_gene <- gsub("[^[:alnum:]]", "_", gene) 
    pdf_file <- file.path(output_dir, paste0("Pseudotime_", safe_gene, ".pdf"))
    pdf(pdf_file, width = 6, height = 4)
    print(p)
    dev.off()
    message(paste("已保存:", pdf_file))
    
  }, error = function(e) {
    warning(paste("基因", gene, "绘图失败:", e$message))
  })
}
combined_plot <- CombinePlots(lapply(genes_plot, function(gene) {
  plotSmoothers(sce_fit, assays(sce_fit)$counts, gene = gene, 
                alpha = 0.6, border = TRUE, lwd = 2) +
    ggtitle(gene)
}), ncol = 3)
pdf(file.path(output_dir, "Combined_pseudotime_plots.pdf"), width = 12, height = 8)
print(combined_plot)
dev.off()
sce_slingshot2$sling_pseudotime = sce_slingshot2[[paste0("slingPseudotime_1")]]
sce.all$sling_pseudotime = sce_slingshot2$sling_pseudotime
sce_slingshot2_l1 = sce_slingshot2[,!is.na(sce_slingshot2$sling_pseudotime)]
seur = sce.all[,!is.na(sce.all$sling_pseudotime)]
sce_slingshot2_l1 <- fitGAM(counts(sce_slingshot2_l1), 
                            cellWeights = rep(1, ncol(sce_slingshot2_l1)), 
                            pseudotime = sce_slingshot2_l1$sling_pseudotime)
ATres <- associationTest(sce_slingshot2_l1)
association_test_tab = as_tibble(cbind(gene = rownames(ATres), ATres))
rowData(sce_slingshot2_l1)$assocRes <- ATres
assocRes <- rowData(sce_slingshot2_l1)$assocRes
seurat_obj=seur
slingshot_for_plotMatrix <- function(seurat_obj,
                                     n_bins,
                                     min_exp)
{
  seurat_meta = seurat_obj@meta.data
  seurat_meta = as_tibble(cbind(cell.id = as.character(rownames(seurat_meta)), seurat_meta))
  seurat_meta = seurat_meta[order(seurat_meta$sling_pseudotime),]
  pl_cells = as.character(seurat_meta$cell.id)
  exp = seurat_obj@assays$RNA@layers$data
  exp = exp[,colnames(exp) %in% pl_cells]
  expr_mat = exp[,order(match(colnames(exp), pl_cells))]
  expr_mat = as.matrix(expr_mat[rownames(expr_mat) %in% association_test_tab$gene,])
  clust_expr_mat = matrix(nrow = nrow(expr_mat), 
                          ncol = n_bins, dimnames = list(rownames(expr_mat), 1:n_bins))
  max_pseudotime = max(seurat_meta$sling_pseudotime)
  pseudotime_bin_size = max_pseudotime/n_bins
  pseudotime_cluster_stat = NULL
  seurat_obj$pseudotime_bin = NA_integer_
  for (i in 1 : n_bins){
    bin_cells = seurat_meta$cell.id[(seurat_meta$sling_pseudotime > (i-1)*pseudotime_bin_size & 
                                       seurat_meta$sling_pseudotime <= i*pseudotime_bin_size)]
    seurat_obj$pseudotime_bin[colnames(seurat_obj) %in% bin_cells] = i
    if (length(bin_cells)>10){
      m2 = expr_mat[,colnames(expr_mat) %in% bin_cells]
      clust_expr_mat[,i] = apply(m2, 1, mean, na.rm = TRUE)
    }
  }
  mm1 = clust_expr_mat - apply(clust_expr_mat, 1, mean, na.rm = TRUE)
  mm2 = mm1[apply(abs(mm1),1, max, na.rm = TRUE)>min_exp,]
  return(mm2)
}