library(dplyr)
library(DT)
library(tximport)
library(readr)
library(dplyr)
library(stringr)
library(data.table)
library(biomaRt)
library(tibble)
counts<-read.csv(file = 'TCGA_LSCC_RNA_count.csv',header = T)
clinical<-read.csv(file='LSCC_GDC_clinical.csv',header = T)
exp<-read.csv(file = 'TCGA_LSCC_RNA_TPM.csv',header = T)
row_sums <- rowSums(counts[, -1])
counts <- counts[row_sums > 0, ]
counts <- counts[!duplicated(counts$id), ]
rownames(counts)<-counts$id
counts <- counts[, -1]
counts1<-t(counts)
counts1 <- as.data.frame(counts1)
counts1$sample <- rownames(counts1)
counts1 <- counts1[, c("sample", setdiff(colnames(counts1), "sample"))]
samesample_counts1<- intersect(as.vector(counts1$sample), clinical$sample)
counts1 <- counts1[counts1$sample %in% samesample_counts1, ]
table(counts1$sample == clinical$sample)
counts1 <- counts1[order(counts1$sample), ]
clinical <- clinical[order(clinical$sample), ]
table(counts1$sample == clinical$sample)
counts1 <- counts1[, -1]
rownames(clinical)<-clinical$sample
clinical <- clinical[, -1]
counts=t(counts1)
table(colnames(counts) == rownames(clinical))
row_sums <- rowSums(exp[, -1])
exp <- exp[row_sums > 0, ]
exp <- exp[!duplicated(exp$id), ]
rownames(exp)<-exp$id
exp <- exp[, -1]
exp1<-t(exp)
exp1 <- as.data.frame(exp1)
exp1$sample <- rownames(exp1)
exp1 <- exp1[, c("sample", setdiff(colnames(exp1), "sample"))]
samesample_exp1<- intersect(as.vector(exp1$sample), rownames(clinical))
exp1 <- exp1[exp1$sample %in% samesample_exp1, ]
table(exp1$sample == rownames(clinical))
exp1 <- exp1[order(exp1$sample), ]
clinical <- clinical[order(rownames(clinical)), ]
table(exp1$sample == rownames(clinical))
exp1 <- exp1[, -1]
exp <- t(exp1)
exp <- log2(exp+1)
library(DESeq2)
dds <- DESeqDataSetFromMatrix(counts,
                              colData = clinical,
                              design = ~ N)
dds <- DESeq(dds)
counts <- data.frame(counts(dds, normalized=TRUE))
counts[1:5,1:5]
library(DEFormats)
dge <- as.DGEList(dds)
rownames(dge$samples)
colnames(counts) <- rownames(dge$samples)
pheno <- as(dge$samples, "AnnotatedDataFrame")
eset <- ExpressionSet(assayData = as.matrix(counts), phenoData = pheno)

library(BisqueRNA)
library(Seurat)
library(dplyr)
library(ggplot2)
library(reshape)
library(Biobase)
library(survival)
scRNA <- readRDS("sce_celltype.rds")
scRNA_M <- readRDS("Fibroblast.rds")
scRNA_other <- scRNA[,! scRNA$celltype %in% c("Fibroblasts")]
scRNA_other$subcelltype<-scRNA_other$celltype
scRNA_M$subcelltype<-scRNA_M$celltype
sccell<-merge(scRNA_other,y=c(scRNA_M))
table(sccell$subcelltype)
sccell <- JoinLayers(sccell)
sccell_v4 <- UpdateSeuratObject(sccell)
gc()
scrna_eset <- SeuratToExpressionSet(sccell_v4, delimiter="_", position=2,version="v3")
Idents(sccell_v4)<-sccell_v4$celltype
scrna_eset@phenoData$celltype <- Idents(sccell_v4)
scrna_eset@phenoData$cellType <- Idents(sccell_v4)
levels(Idents(sccell_v4))
res <- BisqueRNA::ReferenceBasedDecomposition(eset, scrna_eset, 
                                              markers=NULL, 
                                              use.overlap=F)
bulk<-res$bulk.props
table(rownames(clinical)==colnames(bulk))
cellinfo<-cbind(clinical,t(bulk))  #细胞比例
write.csv(cellinfo,file="TCGA_LSCC_deconvolution.csv")
scRNA_v4 <- UpdateSeuratObject(scRNA)
scrna_eset <- SeuratToExpressionSet(scRNA_v4, delimiter="_", position=2,version="v3")
Idents(scRNA_v4)<-scRNA_v4$celltype
scrna_eset@phenoData$celltype <- Idents(scRNA_v4)
scrna_eset@phenoData$cellType <- Idents(scRNA_v4)
levels(Idents(scRNA_v4))
res <- BisqueRNA::ReferenceBasedDecomposition(eset, scrna_eset, 
                                              markers=NULL, 
                                              use.overlap=F)
save(res,file = 'bisque_res_all.Rdata')
bulk<-res$bulk.props
table(rownames(clinical)==colnames(bulk))
cellinfo<-cbind(clinical,t(bulk))  #细胞比例
write.csv(cellinfo,file="TCGA_LSCC_all_deconvolution.csv")

library(corrplot)
TME_data <- read.csv("TCGA_LSCC_all_deconvolution.csv",header = T,row.names = 1)
head(TME_data)
TME_data1 <- TME_data[, 7:12] 
TME_New = TME_data1
TME_New$N <- as.factor(TME_data$N)
TME_New$sample <- row.names(TME_New)
head(TME_New)
TME_New = reshape2::melt(TME_New)
colnames(TME_New)=c("N","Sample","Celltype","Composition")
head(TME_New)
library(ggplot2)
library(dplyr)
plot_data <- TME_New %>%
  group_by(N, Celltype) %>%
  summarise(Mean_Percentage = mean(Composition)) %>%
  ungroup()
col <- c(
  '#9e76aa','#f5bed8','#d3d4f2','#4980a1','#57c4bd',
  '#95cdc1','#48ad64','#d9e4a8','#f1b65b')
p <- ggplot(plot_data, aes(x = Mean_Percentage, y = N, fill = Celltype)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) + 
  labs(
    x = "Percentage", 
    y = "Group(N)", 
    fill = "Celltype",
    title = ""
  ) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) + 
  scale_fill_manual(values = col) +
  theme_minimal() + 
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black"), 
    axis.text.x = element_text(angle = 0, hjust = 1, vjust = 1),
    axis.ticks = element_line(color = "black"), 
    plot.title = element_text(hjust = 0.5)
  )
print(p)

library(vegan)
library(dplyr)
library(ggcor)
library(ggplot2)
library(corrplot) 
colnames(cellinfo)
df <- cellinfo[,c(10)]
df = exp(df)
env <- cellinfo[,c(12:16)]
env = exp(env)
df_mantel = fortify_mantel(df, env, 
                           spec.select = list('Epithelial Cells' = 1
                           )) %>% 
  mutate(r = cut(r, breaks = c(-Inf, 0.25, 0.5, Inf), 
                 labels = c("<0.25", "0.25-0.5", ">=0.5"),
                 right = FALSE),
         p.value = cut(p.value, breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),  
                       labels = c("<0.001", "0.001-0.01", "0.01-0.05", ">=0.05"),
                       right = FALSE))
fibro_order <- c("F0", "F1", "F2", "F3", "F4")
env_ordered <- env[, fibro_order]
quickcor(env_ordered,method = "spearman", type = "upper", cor.test = T, cluster.type = "none") +
  geom_square() +
  geom_mark(r = NA,sig.thres = 0.05, size = 3.5, colour = "black")+
  scale_fill_gradient2( high = '#DC0000FF', mid = 'white',low = '#4DBBD5FF') +
  add_link(df_mantel, mapping = aes(colour = p.value, size = r),
           diag.label = TRUE)+
  scale_size_manual(values = c(0.5, 1, 1.5, 2))+
  guides(fill = guide_colorbar(title = "correlation", order = 1),
         size = guide_legend(title = "Mantel's r",order = 2),
         color = guide_legend(title = "Mantel's p", order = 3),
         linetype = "none")
library(survival)
library(survminer)
library(dplyr)
library(Seurat)
Idents(sccell)=sccell$subcelltype
table(sccell$subcelltype)
lev<-levels(Idents(sccell))
res<-list()
length(lev)
for (i in 1:length(lev)){
  gene_exp<-cellinfo[,lev[i]]
  group<-ifelse(gene_exp>median(gene_exp),"Group_1","Group_0")
  survival_dat <- data.frame(group=group,time=cellinfo$OS.time,status=cellinfo$OS,
                             stringsAsFactors = F)
  m=coxph(Surv(time, status) ~  group, data =  survival_dat)
  beta <- coef(m)
  se <- sqrt(diag(vcov(m)))
  HR <- exp(beta)
  HRse <- HR * se
  tmp <- round(cbind(coef = beta, se = se, z = beta/se, p = 1 - pchisq((beta/se)^2, 1),
                     HR = HR, HRse = HRse,
                     HRz = (HR - 1) / HRse, HRp = 1 - pchisq(((HR - 1)/HRse)^2, 1),
                     HRCILL = exp(beta - qnorm(.975, 0, 1) * se),
                     HRCIUL = exp(beta + qnorm(.975, 0, 1) * se)), 3)
  
  res[[i]]=tmp["groupGroup_1",]
}
res_data<-as.data.frame(res)
colnames(res_data)<-lev
res_data<-t(res_data)
library(forestplot)
res_data<-res_data%>%data.frame()%>%arrange(coef)
res_data
pdf("celltype_forestplot.pdf",width=6,height=6)
forestplot::forestplot(
  labeltext = rownames(res_data),
  res_data[, c("HR", "HRCILL", "HRCIUL")],
  boxsize = 0.2,
  zero = 1,
  xlog = F,txt_gp=fpTxtGp(cex=1),xlab="HR (95%CI)",
  col = fpColors(lines = "#3C5488FF", box = "#DC0000FF")
)
dev.off()
library(survminer)
library(survival)
gene_exp <- cellinfo$'Epithelial Cells'
cutpoint <- surv_cutpoint(
  data = data.frame(exp = gene_exp, 
                    time = cellinfo$OS.time, 
                    status = cellinfo$OS),
  time = "time",
  event = "status",
  variables = "exp"
)
optimal_cutoff <- tryCatch({
  cutpoint$cutpoint$cutpoint
}, error = function(e) {
  message("Using median as fallback cutoff due to error: ", e$message)
  median(gene_exp, na.rm = TRUE)
})
group <- ifelse(gene_exp > optimal_cutoff, "High", "Low")
survival_dat <- data.frame(
  group = group,
  time = cellinfo$OS.time/30,
  status = cellinfo$OS,
  stringsAsFactors = FALSE
)
diff <- survdiff(Surv(time, status) ~ group, data = survival_dat)
fit <- survfit(Surv(time, status) ~ group, data = survival_dat)
pdf("Epithelial_KM.pdf", width = 8, height = 8)
print(
  ggsurvplot(
    fit,
    data = survival_dat,
    conf.int = TRUE,
    legend.title = "Epithelial Cells Proportion",
    legend.labs = c(paste0("High (>", round(optimal_cutoff, 3), ")"), 
                    paste0("Low (≤", round(optimal_cutoff, 3), ")")),
    palette = c("#F8766D", "#00BFC4"),
    risk.table = TRUE,
    pval = TRUE,
    pval.method = TRUE,
    pval.coord = c(0.1, 0.1),
    title = paste("Survival by Epithelial Cells Proportion\nOptimal Cutoff =", 
                  round(optimal_cutoff, 3)),
    xlab = "Time (months)",
    ylab = "Survival Probability",
    break.time.by = 12,
    risk.table.y.text = FALSE,
    risk.table.height = 0.25
  ),
  newpage = FALSE
)
dev.off()
colnames(cellinfo)
cell_prop = cellinfo[,c(12:16)]
cordata = cor(cell_prop)
corrplot(cordata, method = 'square', order = 'FPC', 
         type = 'lower', diag = FALSE)
Mac_prop = cellinfo[,c(12:16)]
othercell_prop = cellinfo[,c(10)]
identical(rownames(Mac_prop),rownames(othercell_prop))
cor<-sapply(othercell_prop,function(x,y) cor(x,y,method="spearman"), Mac_prop) 
rownames(cor) <- colnames(Mac_prop)
cor_res <- cor.mtest(cor,#计算p值
                     conf.level = 0.95)
cor_res$p
pdf("Mac_corplot.pdf",height=4,width=7)
corrplot(cor,  #尺寸10*8
         method = "color",#相关性矩阵展示的图形
         col=colorRampPalette(c("#01468b","white","#ee0000"))(100),
         addCoef.col = "black",#为相关系数添加颜色
         tl.col="black",#设置文本标签的颜色
         number.cex = 0.5,
         tl.cex = 0.7,
         cl.align = "l")
dev.off()