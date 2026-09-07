#=============================================================================
# 02 - Quality control, batch correction and differential expression
#=============================================================================
# Purpose:
#   Assess and correct batch effects across the four GEO datasets (PCA
#   before/after ComBat), then identify differentially expressed genes
#   (DEGs) for AL-vs-Normal and ANL-vs-Normal contrasts, and intersect
#   them with the exosome-related gene list (Vesiclepedia overlap).
#
# Inputs:
#   - countdata : genes x samples expression matrix (from script 01)
#   - coldata   : sample metadata with columns type, batch (from script 01)
#   - data/overlap_genes.xlsx : exosome/vesicle-related gene list
#     (Vesiclepedia-derived, column "GENE SYMBOL")
#
# Outputs (in-memory objects passed to scripts 03-06):
#   - count_combat     : batch-corrected expression matrix
#   - AL_Normal / ANL_Normal : full limma result tables with direction
#   - DEG_AL_Normal / DEG_ANL_Normal : significant DEGs only
#   - AL_genecard / ANL_genecard / common_genecard : DEGs overlapping the
#     exosome gene list (AL-specific, ANL-specific, shared)
#   - exosome_gene     : the exosome gene list as a data frame
#
# DEG thresholds (see Methods):
#   AL  vs Normal : |log2FC| > 1.0, adj. P < 0.05
#   ANL vs Normal : |log2FC| > 0.7, adj. P < 0.05
#=============================================================================

library(ggplot2)
library(FactoMineR)
library(factoextra)
library(sva)
library(tidyverse)
library(qs)

#-------------------------------------------------------------
#   01 PCA - visualise batch effects before correction
#-------------------------------------------------------------

# Distribution check across samples (expression should be comparable)
countdata <- qread(file="./data/countdata.qs")
boxplot(countdata,las =1)

# Map batch tags to study accessions for plot legends
coldata <- coldata %>%
  mutate(sample = case_when(
    batch == 'batch1' ~ 'GSE182740',
    batch == 'batch2' ~ 'GSE120721',
    batch == 'batch3' ~ 'GSE32924',
    batch == 'batch4' ~ 'GSE27887'))

# Factors for grouping (Group: disease status; batch/sample: study of origin)
Group <- factor(coldata$type,levels = c("ANL","AL","Normal"))
batch <- factor(coldata$batch, levels = c("batch1","batch2","batch3","batch4"))
sample <-factor(coldata$sample, levels = c("GSE182740","GSE120721","GSE32924","GSE27887"))

# PCA on samples (genes as variables; FactoMineR scales by default)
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
  ylab(paste0("PC2 (", round(dat.pca$eig[2, 2], 1), "%)"))+
  labs(title = "PCA of Samples before Batch Effect Removal")

#-------------------------------------------------------------
#   02 ComBat batch correction
#-------------------------------------------------------------
# NOTE: `batch` is confounded with study of origin. ComBat is run without
# a `mod` argument here, i.e. group effects are not explicitly protected.
# See audit notes - consider `mod = model.matrix(~ Group)` to preserve
# biological group differences during correction.

# Remove batch effects (empirical Bayes, parametric priors)
count_combat <- ComBat(dat = as.matrix(countdata), batch = coldata$batch,par.prior = TRUE)
boxplot(count_combat)

# PCA after correction - samples should no longer cluster by study
dat_rm.pca <- PCA(as.data.frame(t(count_combat)), graph = FALSE)

#pdf("PCA_after_batch_removal.pdf", width = 8, height = 6)
fviz_pca_ind(dat_rm.pca,
             geom.ind = "point",
             col.ind = sample,
             palette = c("#00AFBB","#E7B800","#FC4E07","#8B5CF6"),
             addEllipses = TRUE)+
  xlab(paste0("PC1 (", round(dat_rm.pca$eig[1, 2], 1), "%)"))+
  ylab(paste0("PC2 (", round(dat_rm.pca$eig[2, 2], 1), "%)"))+
  labs(title = "PCA of Samples after Batch Effect Removal")



#-------------------------------------------------------------
#   03 DEG analysis (limma)
#-------------------------------------------------------------
library(limma)

# One column per group; rows follow coldata/sample order
design <-model.matrix(~0+Group)
colnames(design) <- levels(Group)
rownames(design) <- rownames(coldata)

# All pairwise group contrasts: ANL-AL, ANL-Normal, AL-Normal
pairwise_contrasts <- combn(levels(Group),2,FUN = function(x) paste0(x[1],"-",x[2]))

# contrast matrix
contrast.matrix <- makeContrasts(contrasts = pairwise_contrasts, levels = design)

# Fit linear models per gene and moderate t-statistics (eBayes)
fit <- lmFit(count_combat,design)
fit <- contrasts.fit(fit, contrast.matrix)
fit <- eBayes(fit)

# Full result table per contrast
DEG_list <- lapply(1:ncol(contrast.matrix), function(i){
  topTable(fit, coef = i, number = Inf)
})
names(DEG_list) <- colnames(contrast.matrix)

# AL vs Normal: |log2FC| > 1, adj. P < 0.05
AL_Normal <- DEG_list[['AL-Normal']]%>%
  dplyr::select("logFC","adj.P.Val")%>%
  mutate('direction' =
           case_when(logFC > 1 & adj.P.Val <0.05 ~ 'up',
                     logFC < -1 & adj.P.Val <0.05 ~ 'down',
                     TRUE ~ 'None'))%>%
  rownames_to_column(var = "Gene")

# ANL vs Normal: |log2FC| > 0.7, adj. P < 0.05
ANL_Normal <-DEG_list[['ANL-Normal']]%>%
  dplyr::select("logFC","adj.P.Val")%>%
  mutate('direction' =
           case_when(logFC > 0.7 & adj.P.Val <0.05 ~ 'up',
                     logFC < - 0.7 & adj.P.Val <0.05 ~ 'down',
                     TRUE ~ 'None'))%>%
  rownames_to_column(var = "Gene")

# Keep significant DEGs only
DEG_AL_Normal <- AL_Normal%>%
  filter(direction != 'None')

DEG_ANL_Normal <- ANL_Normal%>%
  filter(direction != 'None')


#-------------------------------------------------------------
#   04 Intersect DEGs with exosome-related genes
#-------------------------------------------------------------
# The reference list is Vesiclepedia-derived (data/overlap_genes.xlsx,
# column "GENE SYMBOL"). Variables keep the historical "*_genecard" names
# for compatibility with scripts 03-06.

library(tidyverse)
library(openxlsx2)

exosome_gene <- read_xlsx(file = "./data/overlap_genes.xlsx")%>%
  dplyr::select("Gene" = "GENE SYMBOL")

# DEGs that are also exosome-related
AL_genecard <- intersect(DEG_AL_Normal$Gene, exosome_gene$Gene)
ANL_genecard <- intersect(DEG_ANL_Normal$Gene,exosome_gene$Gene)
common_genecard <- intersect(AL_genecard, ANL_genecard)
