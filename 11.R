library(Seurat)
seurat=readRDS("sce_celltype.rds")
str(seurat@meta.data)
seurat_list <- SplitObject(seurat, split.by = "tissue")
PT_seurat <- seurat_list[["PT"]]
NT_seurat <- seurat_list[["NT"]]
LN_seurat <- seurat_list[["LN"]]
saveRDS(PT_seurat, file = "cellchat_PT_dataset.rds")
saveRDS(NT_seurat, file = "cellchat_NT_dataset.rds")
saveRDS(LN_seurat, file = "cellchat_LN_dataset.rds")
library(Seurat)
library(ggplot2)
library(CellChat)
library(patchwork)
library(NMF)
setwd("PT_cellchat")
seurat=readRDS( "cellchat_PT_dataset.rds")
# 创建cellchat对象
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
CellChatDB <- CellChatDB.human 
showDatabaseCategory(CellChatDB)
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways
saveRDS(cellchat, file = "PT_cellchat.rds")

seurat=readRDS("cellchat_NT_dataset.rds")
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
CellChatDB <- CellChatDB.human
showDatabaseCategory(CellChatDB)
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 1)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways
saveRDS(cellchat, file = "NT_cellchat.rds")

seurat=readRDS( "ellchat_LN_dataset.rds")
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
CellChatDB <- CellChatDB.human
showDatabaseCategory(CellChatDB)
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 1)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways
saveRDS(cellchat, file = "LN_cellchat.rds")

library(CellChat)
library(Seurat)
library(patchwork)
cellchat.PT <- readRDS("PT_cellchat/PT_cellchat.rds")
cellchat.NT <- readRDS("NT_cellchat/NT_cellchat.rds")
cellchat.LN <- readRDS("LN_cellchat/LN_cellchat.rds")
object.list <- list(PT = cellchat.PT, NT = cellchat.NT, LN = cellchat.LN)
object.list = lapply(object.list, function(x){
  x = netAnalysis_computeCentrality(x)
  return(x)
})
cellchat <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)
object.list_PL <- list(PT = cellchat.PT, LN = cellchat.LN)
object.list_PL = lapply(object.list_PL, function(x){
  x = netAnalysis_computeCentrality(x)
  return(x)
})
cellchat_PL <- mergeCellChat(object.list_PL, add.names = names(object.list_PL), cell.prefix = TRUE)
par(mfrow = c(1,2), xpd=TRUE)
p1<-netVisual_diffInteraction(cellchat, 
                              weight.scale = T,
                              comparison = c('PT','LN'),
                              arrow.size = 0.8)
p2<-netVisual_diffInteraction(cellchat, 
                              weight.scale = T, 
                              measure = "weight",
                              comparison = c('PT','LN'),
                              arrow.size = 0.8)
gg1 <- netVisual_heatmap(cellchat,comparison = c('PT','LN'))
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c('PT','LN'))
gg1 + gg2
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 15,arrow.size = 1, 
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
table(cellchat.PT@idents)
table(cellchat.NT@idents)
table(cellchat.LN@idents)
group.cellType <- c('Epithelial Cells', 'Fibroblasts', 'Endothelial Cells')
group.cellType <- factor(group.cellType, levels = c('Epithelial Cells', 'Fibroblasts', 'Endothelial Cells'))
object.list1 <- lapply(object.list, function(x) {mergeInteractions(x, group.cellType)})
cellchat1 <- mergeCellChat(object.list1, add.names = names(object.list1))
weight.max <- getMaxWeight(object.list1, slot.name = c("idents", "net", "net"), attribute = c("idents","count", "count.merged"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list1)) {
  netVisual_circle(object.list1[[i]]@net$count.merged,
                   weight.scale = T, label.edge= T,
                   edge.label.cex = 1.2,
                   edge.weight.max = weight.max[3],
                   edge.width.max = 15,
                   arrow.size = 1,
                   title.name = paste0("Number of interactions - ", names(object.list1)[i]))
}
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link))
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
patchwork::wrap_plots(plots = gg)
cellchat_PL@netP$LN$pathways
cellchat_PL@netP$PT$pathways
gg1 <- netAnalysis_signalingChanges_scatter(
  cellchat_PL, 
  idents.use = "Epithelial Cells",
)
gg2 <- netAnalysis_signalingChanges_scatter(
  cellchat_PL, idents.use = "Fibroblasts", 
)
gg1+gg2
source("CellChat_issue167_netClusteringFix.R")
cellchat <- computeNetSimilarityPairwise_GitHub(cellchat, type = "functional",comparison = c('PT','LN'))
cellchat <- netEmbedding_GitHub(cellchat, type = "functional",comparison = c('PT','LN'))
cellchat <- netClustering_GitHub(cellchat, type = "functional",comparison = c('PT','LN'))
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5,comparison = c('PT','LN'))

cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional",comparison = c('PT','LN'))
cellchat <- netEmbedding(cellchat, type = "functional",comparison = c('PT','LN'))
cellchat <- netClustering(cellchat, type = "functional",comparison = c('PT','LN'))
netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5,comparison = c('PT','LN'))
cellchat <- computeNetSimilarityPairwise(cellchat, type = "structural",comparison = c('PT','LN'))
cellchat <- netEmbedding(cellchat, type = "structural",comparison = c('PT','LN'))
cellchat <- netClustering(cellchat, type = "structural",comparison = c('PT','LN'))
netVisual_embeddingPairwise(cellchat, type = "structural", label.size = 3.5,comparison = c('PT','LN'))
rankSimilarity(cellchat,type = "functional",comparison1 =c('PT','LN'),comparison2 =c('PT','LN'))
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,comparison = c('PT','LN'))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,comparison = c('PT','LN'))
gg1 + gg2
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,comparison = c(1,3))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,comparison = c(1,3))
gg1 + gg2
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,comparison = c(3,2))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,comparison = c(3,2))
gg1 + gg2

library(Seurat)
library(multtest)
library(dplyr)
library(ggplot2)
library(patchwork)
library(SeuratData)
library(tidyverse)
library(CellChat)
Epi<-readRDS('malignant_noNT_EMT.rds')
Fib1<-readRDS("Fibroblast.rds")
table(Fib1$tissue)
Fib1 = Fib1[, Fib1$tissue %in% c( 'PT','LN' )]
names(Fib1@assays$RNA@layers)
Fib1[["RNA"]]$counts 
LayerData(Fib1, assay = "RNA", layer = "counts")
dim(Fib1[["RNA"]]$counts )
as.data.frame(Fib1@assays$RNA$counts[1:10, 1:2])
head(Fib1@meta.data, 10)
table(Fib1$orig.ident)
Fib=Fib1
sceList = list(
  Epi = CreateSeuratObject(
    counts = Epi@assays$RNA$counts,
    data = Epi@assays$RNA$data,
    meta.data = Epi@meta.data
  ), 
  Fib = CreateSeuratObject(
    counts = Fib@assays$RNA$counts,
    data = Fib@assays$RNA$data,
    meta.data = Fib@meta.data
  )
)
sce.all=merge(x=sceList[[1]],
              y=sceList[ -1 ],
              add.cell.ids = c('Epi','Fib')  ) 
names(sce.all@assays$RNA@layers)
sce.all[["RNA"]]$counts 
LayerData(sce.all, assay = "RNA", layer = "counts")
sce.all <- JoinLayers(sce.all)
dim(sce.all[["RNA"]]$counts )
table(Epi$orig.ident)
table(Fib$orig.ident)
table(sce.all$celltype) 
seurat=sce.all
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data 
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
cellchat <- addMeta(cellchat, meta = meta)
cellchat <- setIdent(cellchat, ident.use = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
showDatabaseCategory(CellChatDB.human)
CellChatDB <- CellChatDB.human
head(CellChatDB$interaction)
dplyr::glimpse(CellChatDB$interaction)
CellChatDB.use <- subsetDB(CellChatDB, search = 'Secreted Signaling') 
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways

seurat=readRDS("Epi_Fib.rds")
str(seurat@meta.data)
seurat_list <- SplitObject(seurat, split.by = "tissue")
PT_seurat <- seurat_list[["PT"]]
LN_seurat <- seurat_list[["LN"]]
seurat=PT_seurat
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
CellChatDB <- CellChatDB.human
showDatabaseCategory(CellChatDB)
ggsave("PT_配受体分类pie.pdf",width = 12,height = 8)
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 1)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
seurat=LN_seurat
data.input = as.matrix(GetAssayData(seurat, assay = "RNA", slot = "data"))
meta = seurat@meta.data
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
levels(cellchat@idents)
groupSize <- as.numeric(table(cellchat@idents))
groupSize
CellChatDB <- CellChatDB.human 
showDatabaseCategory(CellChatDB)
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))
cellchat@DB <- CellChatDB
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 1)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat@netP$pathways
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

object.list <- list(PT = cellchat.PT, LN = cellchat.LN)
object.list = lapply(object.list, function(x){
  x = netAnalysis_computeCentrality(x)
  return(x)
})
cellchat <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)
cellchat
object.list_PL <- list(PT = cellchat.PT, LN = cellchat.LN)
object.list_PL = lapply(object.list_PL, function(x){
  x = netAnalysis_computeCentrality(x)
  return(x)
})
cellchat_PL <- mergeCellChat(object.list_PL, add.names = names(object.list_PL), cell.prefix = TRUE)
gg1 <- netVisual_heatmap(cellchat,comparison = c('PT','LN'))
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c('PT','LN'))
gg1 + gg2

pathways.show <- c("COLLAGEN") 
weight.max <- getMaxWeight(object.list_PL, slot.name = c("netP"), attribute = pathways.show)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list_PL)) {
  netVisual_aggregate(object.list_PL[[i]], 
                      signaling = pathways.show, 
                      layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 15, 
                      arrow.size = 1,
                      signaling.name = paste(pathways.show, names(object.list_PL)[i]))
}
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list_PL)) {
  ht[[i]] <- netVisual_heatmap(object.list_PL[[i]], signaling = pathways.show, 
                               color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ",names(object.list_PL)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list_PL)) {
  netVisual_aggregate(object.list_PL[[i]], signaling = pathways.show, 
                      layout = "chord", 
                      signaling.name = paste(pathways.show, names(object.list_PL)[i]))
}
pathways.show <- c("FN1") 
weight.max <- getMaxWeight(object.list_PL, slot.name = c("netP"), attribute = pathways.show)
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list_PL)) {
  netVisual_aggregate(object.list_PL[[i]], 
                      signaling = pathways.show, 
                      layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 15, 
                      arrow.size = 1,
                      signaling.name = paste(pathways.show, names(object.list_PL)[i]))
}
par(mfrow = c(1,2), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list_PL)) {
  ht[[i]] <- netVisual_heatmap(object.list_PL[[i]], signaling = pathways.show, 
                               color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ",names(object.list_PL)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list_PL)) {
  netVisual_aggregate(object.list_PL[[i]], signaling = pathways.show, 
                      layout = "chord", 
                      signaling.name = paste(pathways.show, names(object.list_PL)[i]))
}
cellchat_PL@meta$datasets = factor(cellchat_PL@meta$datasets, 
                                   levels = c("PT", "LN")
)
p<-plotGeneExpression(cellchat_PL, signaling = "COLLAGEN", split.by = "datasets")
p <- p & scale_color_manual(values = c("PT" = "#9E9DCB", "LN" = "#CF8DB4")) &
  scale_fill_manual(values = c("PT" = "#9E9DCB", "LN" = "#CF8DB4"))
p
cellchat_PL
p<-plotGeneExpression(cellchat_PL, signaling = "FN1", split.by = "datasets")
p <- p & scale_color_manual(values = c("PT" = "#9E9DCB", "LN" = "#CF8DB4")) &
  scale_fill_manual(values = c("PT" = "#9E9DCB", "LN" = "#CF8DB4"))
p
table(cellchat_PL@meta$celltype)
netVisual_bubble(cellchat_PL, 
                 sources.use = c(4,8), 
                 targets.use = c(1,3),  
                 comparison = c(1, 2), # PT，LN
                 angle.x = 45)
gg1 <- netVisual_bubble(cellchat_PL, 
                        sources.use = c(4,8), 
                        targets.use = c(1,3),  
                        comparison = c(1, 2), 
                        max.dataset = 2, 
                        title.name = "Increased signaling in LN", 
                        angle.x = 45, 
                        remove.isolate = T)
gg2 <- netVisual_bubble(cellchat_PL, 
                        sources.use = c(4,8), 
                        targets.use = c(1,3),  
                        comparison = c(1, 2), 
                        max.dataset = 1, 
                        title.name = "Decreased signaling in LN", 
                        angle.x = 45, 
                        remove.isolate = T)
gg1 + gg2
pos.dataset = "LN"
features.name = pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat_PL, 
                                       group.dataset = "datasets", 
                                       pos.dataset = pos.dataset, 
                                       features.name = features.name, 
                                       only.pos = FALSE, thresh.pc = 0.1, 
                                       thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
net.up <- subsetCommunication(cellchat, net = net, datasets = "LN",
                              ligand.logFC = 0.2, receptor.logFC = 0.2)
write.csv(net.up,file = 'LN_up_ligand_receptor.csv')
net.down <- subsetCommunication(cellchat, net = net, datasets = "LN",
                                ligand.logFC = -0.2, receptor.logFC = -0.2)
write.csv(net.down,file = 'LN_down_ligand_receptor.csv')
gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)
pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up, 
                        sources.use = c(4:8), targets.use = c(1,3), 
                        comparison = c(1, 2),  angle.x = 45, 
                        remove.isolate = T,
                        title.name = paste0("Up-regulated signaling in ", 
                                            names(object.list_PL)[2]))
pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, 
                        sources.use = c(4:8), targets.use = c(1,3), 
                        comparison = c(1, 2),  angle.x = 45, remove.isolate = T,
                        title.name = paste0("Down-regulated signaling in ", 
                                            names(object.list_PL)[2]))
gg1 + gg2
par(mfrow = c(1,2), xpd=TRUE)
netVisual_chord_gene(object.list_PL[[1]], 
                     sources.use = c(4:8), targets.use = c(1,3), 
                     slot.name = 'net', net = net.down, 
                     lab.cex = 0.4, small.gap = 3.5, 
                     title.name = paste0("Down-regulated signaling in ", 
                                         names(object.list_PL)[1]))
netVisual_chord_gene(object.list_PL[[2]], 
                     sources.use = c(4:8), targets.use = c(1,3), 
                     slot.name = 'net', net = net.up, 
                     lab.cex = 0.4, small.gap = 3.5, 
                     title.name = paste0("Up-regulated signaling in ", 
                                         names(object.list_PL)[2]))

pathways.show <- "FN1"
groupSize <- as.numeric(table(LN_cellchat@idents)) 
vertex.receiver = c(1,2,3)
par(mar = c(1, 1, 6, 1),
    xpd = FALSE)
netVisual_aggregate(LN_cellchat, 
                    signaling = pathways.show, 
                    layout = "hierarchy", 
                    vertex.receiver = vertex.receiver, 
                    vertex.weight  = groupSize)  
groupSize <- as.numeric(table(PT_cellchat@idents)) 
vertex.receiver = c(1,2,3)
par(mar = c(1, 1, 6, 1), 
    xpd = FALSE)
netVisual_aggregate(PT_cellchat, 
                    signaling = pathways.show, 
                    layout = "hierarchy", 
                    vertex.receiver = vertex.receiver, 
                    vertex.weight  = groupSize)  
pathways.show <- "COLLAGEN"
groupSize <- as.numeric(table(LN_cellchat@idents)) 
vertex.receiver = c(1,2,3)
par(mar = c(1, 1, 6, 1),
    xpd = FALSE)
netVisual_aggregate(LN_cellchat, 
                    signaling = pathways.show, 
                    layout = "hierarchy", 
                    vertex.receiver = vertex.receiver, 
                    vertex.weight  = groupSize)  
groupSize <- as.numeric(table(PT_cellchat@idents)) 
vertex.receiver = c(1,2,3)
par(mar = c(1, 1, 6, 1),
    xpd = FALSE)
netVisual_aggregate(PT_cellchat, 
                    signaling = pathways.show, 
                    layout = "hierarchy", 
                    vertex.receiver = vertex.receiver, 
                    vertex.weight  = groupSize)  
par(mfrow = c(1,2), xpd=F)
netVisual_aggregate(LN_cellchat, 
                    signaling = pathways.show, 
                    layout = "chord",
                    title.name = "Chord diagram  1")
netVisual_chord_cell(LN_cellchat, 
                     signaling = pathways.show,
                     title.name = "Chord diagram  2: show cell type")
netAnalysis_contribution(LN_cellchat, signaling = pathways.show)
netAnalysis_contribution(PT_cellchat, signaling = pathways.show)
