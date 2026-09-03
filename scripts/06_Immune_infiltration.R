#=============================================================================
# 06 - Immune cell infiltration analysis (ssGSEA) and biomarker correlation
#=============================================================================
# Purpose:
#   Quantify immune cell infiltration with single-sample GSEA (ssGSEA)
#   across the two contrasts (AL vs Normal, ANL vs Normal), compare
#   infiltration scores between groups (Wilcoxon), and correlate the final
#   biomarker panel with immune cell abundance.
#
# Inputs (in-memory objects from scripts 01-02):
#   - count_combat : batch-corrected expression matrix
#   - coldata      : sample metadata (geo_accession, type)
#   - data/immunelist.xlsx : immune cell signature gene sets
#     (columns: Metagene, Cell type, Immunity)
#
# Outputs:
#   - AL_ssGSEA_matrix / ANL_ssGSEA_matrix : cell types x samples
#     enrichment score matrices
#   - Figures rendered to the active device (pdf export commented out)
#=============================================================================

#-------------------------------------------------------------
#   01 ssGSEA enrichment (GSVA)
#-------------------------------------------------------------

library(GSVA)
library(rio)

# Build the gene set list: named list of metagenes per immune cell type
geneset <- rio::import("./data/immunelist.xlsx",skip = 0)
geneset <- split(geneset$Metagene, geneset$`Cell type`)
lapply(geneset[1:3], head)

# Per-contrast sample groups (each keeps Normal plus one AD group)
AL_group <-coldata %>%
  filter(type != "ANL")

ANL_group <- coldata %>%
  filter(type != "AL")


# Expression matrices restricted to each contrast's samples
AL_matrix <- count_combat %>%
  as.data.frame()%>%
  dplyr::select(AL_group$geo_accession)%>%
  as.matrix()

ANL_matrix <- count_combat %>%
  as.data.frame()%>%
  dplyr::select(ANL_group$geo_accession)%>%
  as.matrix()


# ssGSEA (rank-normalised enrichment scores per cell type per sample)
AL_gsvaPar <- ssgseaParam(exprData = AL_matrix,
                       geneSets = geneset,
                       normalize = TRUE)

ANL_gsvaPar <- ssgseaParam(exprData = ANL_matrix,
                       geneSets = geneset,
                       normalize = TRUE)

AL_ssGSEA_matrix <- gsva(AL_gsvaPar,verbose = TRUE)
ANL_ssGSEA_matrix <- gsva(ANL_gsvaPar,verbose = TRUE)

#-------------------------------------------------------------
#   02 Infiltration score boxplots (AL / ANL vs Normal)
#-------------------------------------------------------------

library(tinyarray)
library(Hmisc)
library(ggpubr)
library(grid)
library(patchwork)

#load(file = "/home/erwin/projectQiao/ADImmunology/data/AL_ANL_ssGESA.rds")

# Long-format score tables (sample x cell type -> rows)
dat_AL <- as.data.frame(t(AL_ssGSEA_matrix)) %>%
  tibble::rownames_to_column("sample") %>%
  mutate(group = AL_group$type) %>%
  tidyr::gather(rows, exp, -sample, -group)

dat_ANL <- as.data.frame(t(ANL_ssGSEA_matrix)) %>%
  tibble::rownames_to_column("sample") %>%
  mutate(group = ANL_group$type) %>%
  tidyr::gather(rows, exp, -sample, -group)

# Wilcoxon rank-sum test per cell type (disease vs Normal).
# NOTE: p-values are nominal (not adjusted for the number of cell types);
# state this in the Methods if significance stars are reported.
p_values_AL <- apply(AL_ssGSEA_matrix, 1, function(x) wilcox.test(x ~ AL_group$type)$p.value)
gene_order_AL <- names(sort(p_values_AL))

p_values_ANL <- apply(ANL_ssGSEA_matrix, 1, function(x) wilcox.test(x ~ ANL_group$type)$p.value)
gene_order_ANL <- names(sort(p_values_ANL))


# Order cell types by ascending p-value (each panel has its own order)
dat_AL$rows <- factor(dat_AL$rows, levels = gene_order_AL, ordered = TRUE)
dat_ANL$rows <- factor(dat_ANL$rows, levels = gene_order_ANL, ordered = TRUE)


# Boxplots: p1 = AL vs Normal (x labels hidden, panel stacked on top),
# p2 = ANL vs Normal (bottom panel carries the cell type labels).
# The two panels are ordered independently - columns do not align across
# panels by design.
p1 <- ggplot(dat_AL, aes(x = rows, y = exp, fill = group)) +
  geom_boxplot(width = 0.7, outlier.shape = NA, linewidth = 0.4, fatten = 1) +
  geom_vline(xintercept = seq(0.5, length(gene_order_AL) + 0.5),
             linetype = "dashed", color = "grey92", linewidth = 0.3) +
  theme_classic(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#FCFCFC", color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.line = element_line(color = "black", linewidth = 0.3),
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    legend.position = "right"
  ) +
  scale_fill_manual(values = c("#DA3E3E", "#4A90E2")) +
  labs(x = "Cells", y = "ssGSEA enrichment score", fill = "") +
  ggpubr::stat_compare_means(aes(group = group, label = after_stat(p.signif)),
                             method = "wilcox.test")

p2 <- ggplot(dat_ANL, aes(x = rows, y = exp, fill = group)) +
  geom_boxplot(width = 0.7, outlier.shape = NA, linewidth = 0.4, fatten = 1) +
  geom_vline(xintercept = seq(0.5, length(gene_order_ANL) + 0.5),
             linetype = "dashed", color = "grey92", linewidth = 0.3) +
  theme_classic(base_size = 10) +
  theme(
    panel.background = element_rect(fill = "#FCFCFC", color = NA),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    axis.line = element_line(color = "black", linewidth = 0.3),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
    axis.title = element_text(size = 10),
    legend.position = "right"
  ) +
  scale_fill_manual(values = c("#E88E7E", "#4A90E2")) +
  labs(x = "Cells", y = "ssGSEA enrichment score", fill = "") +
  ggpubr::stat_compare_means(aes(group = group, label = after_stat(p.signif)),
                             method = "wilcox.test")
#pdf(file = "AL_ANL_ssGSEAboxplot.pdf", width = 16,height = 8)
print(p1/p2)

#-------------------------------------------------------------
#   03 Correlation heatmap: biomarker panel x immune cells (AL)
#-------------------------------------------------------------

library(pheatmap)

# Final AL biomarker panel (all five genes; this runs on the training
# expression matrix, where SVIP is available)
mygene <- c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2")

# Sample-level matrix: ssGSEA scores (cell types) + biomarker expression
nc <- t(rbind(AL_ssGSEA_matrix,AL_matrix[mygene,]))

# Spearman correlations (Hmisc::rcorr) computed once;
# rows = cell types, columns = biomarker genes
rc <- rcorr(nc)
m <- rc$r[1:nrow(AL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]
p <- rc$P[1:nrow(AL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]

# Significance stars for the heatmap cells
tmp <- matrix(
  case_when(
    as.vector(p) < 0.001 ~ "***",
    as.vector(p) < 0.01 ~ "**",
    as.vector(p) < 0.05 ~ "*",
    TRUE ~ ""
  ),
  nrow = nrow(p)
)

p1 <- pheatmap(t(m),
               main = "Correlation Between Target Genes and Immune Infiltration",
               display_numbers = t(tmp),
               angle_col = "45",
               color = colorRampPalette(c("#92b7d1","white","#d71e22"))(100),
               border_color = "white",
               cellwidth = 25,cellheight = 22,
               fontsize = 6,fontsize_row = 8,fontsize_col = 8,
               treeheight_col = 0,treeheight_row = 0,
               name = "Correlation")
#pdf(file = "AL_ssGSEA_cor.pdf", width = 12.5,height = 5)
print(p1)
#dev.off()

#-------------------------------------------------------------
#   04 Correlation heatmap: biomarker panel x immune cells (ANL)
#-------------------------------------------------------------

# Final ANL biomarker panel
mygene <- c("NT5C","B3GAT3")

# Sample-level matrix: ssGSEA scores (cell types) + biomarker expression
nc <- t(rbind(ANL_ssGSEA_matrix,ANL_matrix[mygene,]))

# Spearman correlations (computed once); rows = cell types, columns = genes
rc <- rcorr(nc)
m <- rc$r[1:nrow(ANL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]
p <- rc$P[1:nrow(ANL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]

# Significance stars for the heatmap cells
tmp <- matrix(
  case_when(
    as.vector(p) < 0.001 ~ "***",
    as.vector(p) < 0.01 ~ "**",
    as.vector(p) < 0.05 ~ "*",
    TRUE ~ ""
  ),
  nrow = nrow(p)
)

p2 <- pheatmap(t(m),
               main = "Correlation Between Target Genes and Immune Infiltration",
               display_numbers = t(tmp),
               angle_col = "45",
               color = colorRampPalette(c("#92b7d1","white","#d71e22"))(100),
               border_color = "white",
               cellwidth = 25,cellheight = 22,
               fontsize = 6,fontsize_row = 8,fontsize_col = 8,
               treeheight_col = 0,treeheight_row = 0,
               name = "Correlation")
#pdf(file = "ANL_ssGSEA_cor.pdf", width = 12.5,height = 5)
print(p2)
#dev.off()