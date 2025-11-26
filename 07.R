proj = "TCGA-LSCC"
library(stringr)
table(Group)
exprSet = exp[,Group=='tumor']
ncol(exp)
ncol(exprSet)
k = apply(exprSet,1, function(x){sum(x>0)>0.5*ncol(exprSet)});table(k)
exprSet = exprSet[k,]
nrow(exprSet)
k = apply(exprSet,1, function(x){sum(x>10)>0.5*ncol(exprSet)});table(k)
exprSet = exprSet[k,]
nrow(exprSet)
exprSet[1:4,1:4]
exprSet=log2(edgeR::cpm(exprSet)+1)
exprSet[1:4,1:4]
exprSet = exprSet[,sort(colnames(exprSet))]
k = !duplicated(str_sub(colnames(exprSet),1,12));table(k)
exprSet = exprSet[,k] 
ncol(exprSet)
library(dplyr)
clinical = read.csv('LSCC_GDC_phenotype.csv',header = T, sep = ",", stringsAsFactors = F)
surv = read.csv('LSCC_GDC_survival.csv',header = T, sep = ",", stringsAsFactors = F) 
head(surv)
colnames(clinical)
colnames(surv)
meta = left_join(surv,clinical,by = c("sample"= "sample"))
colnames(meta)
nrow(meta)
length(unique(meta$sample))
meta = distinct(meta,sample,.keep_all = T)
k1 = meta$OS.time >= 30;table(k1)
k2 = !(is.na(meta$OS.time)|is.na(meta$OS));table(k2)
meta = meta[k1&k2,]
tmp = data.frame(colnames(meta))
meta$OS.time<-meta$OS.time/365
meta = meta[,c(
  'sample',
  'OS',
  'OS.time',
  'ajcc_clinical_m.diagnoses',
  'ajcc_clinical_n.diagnoses' ,
  'ajcc_clinical_t.diagnoses'
)]
colnames(meta)=c('ID','event','time','M','N','T')
str(meta)
table(meta$event)
meta[meta==""] = NA
table(meta$N)
table(meta$M,useNA = "always")
table(meta$N,useNA = "always")
table(meta$T,useNA = "always")
meta$N <- gsub("^N2[a-c]$", "N2", meta$N)
meta$N <- as.factor(meta$N)
table(meta$N, useNA = "always")
str(meta)
rownames(meta) <- meta$ID
head(rownames(meta))
head(colnames(exprSet))
colnames(exprSet) = str_sub(colnames(exprSet),1,16)
s = intersect(rownames(meta),colnames(exprSet));length(s)
exprSet = exprSet[,s]
meta = meta[s,]
dim(exprSet)
dim(meta)
identical(rownames(meta),colnames(exprSet))
save(meta,exprSet,proj,file = paste0(proj,"_sur_model.Rdata"))
exprSet[1:4,1:4]
str(meta)
library(survival)
library(survminer)
sfit <- survfit(Surv(time, event) ~ N, data = meta)
color <- c('#F8766D', '#00BFC4','#DEA368', '#CF8DB4', '#9E9DCB')
p1<-plot_combined <- ggsurvplot(sfit,
                                palette = rev(color),
                                risk.table = TRUE,
                                pval = TRUE,
                                conf.int = F,
                                risk.table.height = 0.3,
                                ggtheme = theme_bw(), 
                                legend.title = "Group",
                                xlab = "Time (years)"
)
print(p1)
library(gridExtra)
combined_grid <- gridExtra::grid.arrange(p1$plot, p1$table, heights = c(3, 1))
pairwise_survdiff(Surv(time, event) ~ N, data = meta)
gs = c('MKI67','CCND1','ITGB2','PDGFC','JAG1','PHGDH',
       'VIM','SNAI1','MMP9','AREG','ARID5B' ,'CDH1')
missing_genes <- gs[!gs %in% rownames(exprSet)]
if (length(missing_genes) > 0) {
  message("Missing genes: ", paste(missing_genes, collapse = ", "))
  gs <- gs[gs %in% rownames(exprSet)]
}
exp_s_best_cutoff <- function(exprSet, meta, color = c("#00BFC4", "#F8766D")) {
  splots <- lapply(gs, function(g) {
    tryCatch({
      i <- which(gs == g)
      if (!g %in% rownames(exprSet)) {
        message(paste("Gene", g, "is missing in exprSet"))
        return(NULL)
      }
      if (!all(colnames(exprSet) %in% rownames(meta))) {
        stop("Sample names in exprSet and meta do not match!")
      }
      meta_with_gene <- cbind(meta, g_expr = exprSet[g, ])
      cutpoint <- surv_cutpoint(meta_with_gene, time = "time", event = "event", variables = "g_expr")
      meta$gene <- ifelse(exprSet[g, ] > cutpoint$cutpoint[[1]], 'high', 'low')
      if (length(unique(meta$gene)) == 1) {
        message(paste("Gene", g, "has no valid grouping due to low expression"))
        return(NULL)
      }
      sfit1 <- survfit(Surv(time, event) ~ gene, data = meta)
      p <- ggsurvplot(
        sfit1,
        pval = TRUE,
        palette = rev(color),
        data = meta,
        legend = c(0.8, 0.8),
        title = gs[[i]],
        legend.title = 'Group',
        legend.labs = c("High", "Low"),
        xlab = "Years",
        ylab = "Survival Probability",
        surv.median.line = 'hv',
        risk.table = TRUE,
        #risk.table.pos = c('in'),
        ggtheme = theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
            axis.title.x = element_text(size = 14, face = "bold"),
            axis.title.y = element_text(size = 14, face = "bold"),
            axis.text = element_text(size = 12),
            legend.text = element_text(size = 12),
            legend.position = c(0.8, 0.8),
            legend.background = element_rect(fill = "white", color = "black", size = 0.5), 
            legend.key = element_rect(fill = "gray", colour = "white"),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "black", size = 1),
            panel.background = element_rect(fill = "white")
          )
      )
      return(p)
    }, error = function(e) {
      message(paste("Error processing gene:", g, ":", e$message))
      return(NULL)
    })
  })
  splots <- splots[!sapply(splots, is.null)]
  return(splots)
}
splots <- exp_s_best_cutoff(exprSet, meta)
if (length(splots) > 0) {
  combined_plot <- arrange_ggsurvplots(splots, print = FALSE, ncol = 5, nrow = 2)
  ggsave("score_gene_survival_plots_combined.pdf", combined_plot, width = 30, height = 12)
} else {
  message("No valid survival plots to display.")
}
gs = c('CEACAM5','ADH7','IGF2BP3','KRT13','RORA')
missing_genes <- gs[!gs %in% rownames(exprSet)]
if (length(missing_genes) > 0) {
  message("Missing genes: ", paste(missing_genes, collapse = ", "))
  gs <- gs[gs %in% rownames(exprSet)]
}
exp_s_best_cutoff <- function(exprSet, meta, color = c("#00BFC4", "#F8766D")) {
  splots <- lapply(gs, function(g) {
    tryCatch({
      i <- which(gs == g)
      if (!g %in% rownames(exprSet)) {
        message(paste("Gene", g, "is missing in exprSet"))
        return(NULL)
      }
      if (!all(colnames(exprSet) %in% rownames(meta))) {
        stop("Sample names in exprSet and meta do not match!")
      }
      meta_with_gene <- cbind(meta, g_expr = exprSet[g, ])
      cutpoint <- surv_cutpoint(meta_with_gene, time = "time", event = "event", variables = "g_expr")
      meta$gene <- ifelse(exprSet[g, ] > cutpoint$cutpoint[[1]], 'high', 'low')
      if (length(unique(meta$gene)) == 1) {
        message(paste("Gene", g, "has no valid grouping due to low expression"))
        return(NULL)
      }
      sfit1 <- survfit(Surv(time, event) ~ gene, data = meta)
      p <- ggsurvplot(
        sfit1,
        pval = TRUE,
        palette = rev(color), 
        data = meta,
        legend = c(0.8, 0.8),
        title = gs[[i]],
        legend.title = 'Group',
        legend.labs = c("High", "Low"),
        xlab = "Years",
        ylab = "Survival Probability",
        surv.median.line = 'hv',
        risk.table = TRUE,
        #risk.table.pos = c('in'),
        ggtheme = theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
            axis.title.x = element_text(size = 14, face = "bold"),
            axis.title.y = element_text(size = 14, face = "bold"),
            axis.text = element_text(size = 12),
            legend.text = element_text(size = 12),
            legend.position = c(0.8, 0.8),
            legend.background = element_rect(fill = "white", color = "black", size = 0.5),
            legend.key = element_rect(fill = "gray", colour = "white"),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "black", size = 1),
            panel.background = element_rect(fill = "white")
          )
      )
      return(p)
    }, error = function(e) {
      message(paste("Error processing gene:", g, ":", e$message))
      return(NULL)
    })
  })
  splots <- splots[!sapply(splots, is.null)]
  return(splots)
}
splots <- exp_s_best_cutoff(exprSet, meta)
if (length(splots) > 0) {
  combined_plot <- arrange_ggsurvplots(splots, print = FALSE, ncol = 5, nrow = 1)
  ggsave("EP0_gene_survival_plots_combined.pdf", combined_plot, width = 30, height = 6)
} else {
  message("No valid survival plots to display.")
}
gs = c('NPAS2','ARHGEF11','COL4A2','SLC39A10','CBFA2T2')
missing_genes <- gs[!gs %in% rownames(exprSet)]
if (length(missing_genes) > 0) {
  message("Missing genes: ", paste(missing_genes, collapse = ", "))
  gs <- gs[gs %in% rownames(exprSet)]
}
exp_s_best_cutoff <- function(exprSet, meta, color = c("#00BFC4", "#F8766D")) {
  splots <- lapply(gs, function(g) {
    tryCatch({
      i <- which(gs == g)
      if (!g %in% rownames(exprSet)) {
        message(paste("Gene", g, "is missing in exprSet"))
        return(NULL)
      }
      if (!all(colnames(exprSet) %in% rownames(meta))) {
        stop("Sample names in exprSet and meta do not match!")
      }
      meta_with_gene <- cbind(meta, g_expr = exprSet[g, ])
      cutpoint <- surv_cutpoint(meta_with_gene, time = "time", event = "event", variables = "g_expr")
      meta$gene <- ifelse(exprSet[g, ] > cutpoint$cutpoint[[1]], 'high', 'low')
      if (length(unique(meta$gene)) == 1) {
        message(paste("Gene", g, "has no valid grouping due to low expression"))
        return(NULL)
      }
      sfit1 <- survfit(Surv(time, event) ~ gene, data = meta)
      p <- ggsurvplot(
        sfit1,
        pval = TRUE,
        palette = rev(color),
        data = meta,
        legend = c(0.8, 0.8),
        title = gs[[i]],
        legend.title = 'Group',
        legend.labs = c("High", "Low"),
        xlab = "Years",
        ylab = "Survival Probability",
        surv.median.line = 'hv',
        risk.table = TRUE,
        #risk.table.pos = c('in'),
        ggtheme = theme_bw(base_size = 12) +
          theme(
            plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
            axis.title.x = element_text(size = 14, face = "bold"),
            axis.title.y = element_text(size = 14, face = "bold"),
            axis.text = element_text(size = 12),
            legend.text = element_text(size = 12),
            legend.position = c(0.8, 0.8),
            legend.background = element_rect(fill = "white", color = "black", size = 0.5),
            legend.key = element_rect(fill = "gray", colour = "white"),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "black", size = 1),
            panel.background = element_rect(fill = "white")
          )
      )
      return(p)
    }, error = function(e) {
      message(paste("Error processing gene:", g, ":", e$message))
      return(NULL)
    })
  })
  splots <- splots[!sapply(splots, is.null)]
  return(splots)
}
splots <- exp_s_best_cutoff(exprSet, meta)
if (length(splots) > 0) {
  combined_plot <- arrange_ggsurvplots(splots, print = FALSE, ncol = 5, nrow = 1)
  ggsave("EP2_gene_survival_plots_combined.pdf", combined_plot, width = 30, height = 6)
} else {
  message("No valid survival plots to display.")
}
library(compareGroups)
exp1=t(exp)
samesample1=intersect(rownames(exp1), clinical$sample)
samesample2=intersect(rownames(exp1), surv$sample)
clinical1 <- clinical[clinical$sample %in% samesample1, ]
surv1 <- surv[surv$sample %in% samesample2, ]
clinical1 <- clinical1[order(clinical1$sample), ]
surv1 <- surv1[order(surv1$sample), ]
table(clinical1$sample == surv1$sample)
clinical1$survival_time=surv1$OS.time
colnames(clinical1)
cli_table<-clinical1[,c(1,12,15,94,14,52,62,61,59)]
colnames(cli_table)=c("Sample","Gender","Age","OS.time","Status","Stage","T","N","M") 
write.csv(cli_table,'clinicalfile.csv',row.names = F)
cli_table$OS.time=cli_table$OS.time/30
cli_table$Age=ifelse(cli_table$Age>median(cli_table$Age),"older","young")
sapply(names(cli_table), function(x)sum(is.na(cli_table[x])))
cli_table<-na.omit(cli_table)
sapply(names(cli_table), function(x)sum(is.na(cli_table[x])))
tab=descrTable(Status~ Gender + Age + Stage  + T +M + N, cli_table, show.all = T)
export2csv(tab, "table1. csv", sep = '\t')