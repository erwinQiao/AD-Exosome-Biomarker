library(ggplot2)
library(FactoMineR)
library(factoextra)
library(sva)
library(tidyverse)

#-------------------------
#   01 PCA data
#-------------------------

# boxplot check
boxplot(countdata,las =1)

coldata <- coldata %>%
  mutate(sample = case_when(
    batch == 'batch1' ~ 'GSE182740',
    batch == 'batch2' ~ 'GSE120721',
    batch == 'batch3' ~ 'GSE32924',
    batch == 'batch4' ~ 'GSE27887'))

# Group batch
Group <- factor(coldata$type,levels = c("ANL","AL","Normal"))
batch <- factor(coldata$batch, levels = c("batch1","batch2","batch3","batch4"))
sample <-factor(coldata$sample, levels = c("GSE182740","GSE120721","GSE32924","GSE27887")) 

dat <- as.data.frame(t(countdata))
dat.pca <- PCA(dat, graph = FALSE)

#pdf("PCA_before_batch_removal.pdf", width = 8, height = 6)
fviz_pca_ind(dat.pca,
             geom.ind = c("point"),
             col.ind = sample,
             palette = c("#00AFBB","#E7B800","#FC4E07","#8B5CF6"),
             addEllipses = TRUE)+
    theme_minimal()+
  xlab(paste0("PC1 (", round(dat.pca$eig[1, 2], 1), "%)"))+
  ylab(paste0("PC2 (", round(dat.pca$eig[1, 2], 1), "%)"))+
  labs(title = "PCA of Samples before Batch Effect Removal")


# remove battch
count_combat <- ComBat(dat = as.matrix(countdata), batch = coldata$batch,par.prior = TRUE)
boxplot(count_combat)

dat_rm.pca <- PCA(as.data.frame(t(count_combat)), graph = FALSE)

#pdf("PCA_after_batch_removal.pdf", width = 8, height = 6)
fviz_pca_ind(dat_rm.pca,
             geom.ind = "point",
             col.ind = sample,
             palette = c("#00AFBB","#E7B800","#FC4E07","#8B5CF6"),
             addEllipses = TRUE)+
  xlab(paste0("PC1 (", round(dat.pca$eig[1, 2], 1), "%)"))+
  ylab(paste0("PC2 (", round(dat.pca$eig[1, 2], 1), "%)"))+
  labs(title = "PCA of Samples after Batch Effect Removal")



#-------------------------
#   02 DEG analysis
#-------------------------
library(limma)

# create design
design <-model.matrix(~0+Group)
colnames(design) <- levels(Group)
rownames(design) <- rownames(coldata)

# compare group each
pairwise_contrasts <- combn(levels(Group),2,FUN = function(x) paste0(x[1],"-",x[2]))

# contrast matrix
contrast.matrix <- makeContrasts(contrasts = pairwise_contrasts, levels = design)

# limma
fit <- lmFit(count_combat,design)
fit <- contrasts.fit(fit, contrast.matrix)
fit <- eBayes(fit)

# DEG list
DEG_list <- lapply(1:ncol(design), function(i){
  topTable(fit, coef = i, number = Inf)
})
names(DEG_list) <- colnames(contrast.matrix)

# AL vs Normal
AL_Normal <- DEG_list[['AL-Normal']]%>%
  dplyr::select("logFC","adj.P.Val")%>%
  mutate('direction' = 
           case_when(logFC > 1 & adj.P.Val <0.05 ~ 'up',
                     logFC < -1 & adj.P.Val <0.05 ~ 'down',
                     TRUE ~ 'None'))%>%
  rownames_to_column(var = "Gene")

# ANL vs Normal
ANL_Normal <-DEG_list[['ANL-Normal']]%>%
  dplyr::select("logFC","adj.P.Val")%>%
  mutate('direction' = 
           case_when(logFC > 0.7 & adj.P.Val <0.05 ~ 'up',
                     logFC < - 0.7 & adj.P.Val <0.05 ~ 'down',
                     TRUE ~ 'None'))%>%
  rownames_to_column(var = "Gene")

# DEG
DEG_AL_Normal <- AL_Normal%>%
  filter(direction != 'None')

DEG_ANL_Normal <- ANL_Normal%>%
  filter(direction != 'None')


#-------------------------
#   03 exosome gene data
#-------------------------

library(tidyverse)
library(openxlsx2)

exosome_gene <- read_xlsx(file = "overlap_genes.xlsx")%>%
  dplyr::select("Gene" = "GENE SYMBOL")

# select gene
AL_genecard <- intersect(DEG_AL_Normal$Gene, exosome_gene$Gene)
ANL_genecard <- intersect(DEG_ANL_Normal$Gene,exosome_gene$Gene)
common_genecard <- intersect(AL_genecard, ANL_genecard)