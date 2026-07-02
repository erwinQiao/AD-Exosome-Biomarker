#-------------------------
#   01 GSVA ssGSEA
#-------------------------

library(GSVA)
library(rio)

# geneset
geneset <- rio::import("./data/immunelist.xlsx",skip = 0)
geneset <- split(geneset$Metagene, geneset$`Cell type`)
lapply(geneset[1:3], head)

# AL_coldata
AL_group <-coldata %>%
  filter(type != "ANL")

ANL_group <- coldata %>%
  filter(type != "AL")
  

# data matrix
AL_matrix <- count_combat %>%
  as.data.frame()%>%
  dplyr::select(AL_group$geo_accession)%>%
  as.matrix()

ANL_matrix <- count_combat %>%
  as.data.frame()%>%
  dplyr::select(ANL_group$geo_accession)%>%
  as.matrix()


# ssgsea
AL_gsvaPar <- ssgseaParam(exprData = AL_matrix,
                       geneSets = geneset,
                       normalize = TRUE)

ANL_gsvaPar <- ssgseaParam(exprData = ANL_matrix,
                       geneSets = geneset,
                       normalize = TRUE)
                    
AL_ssGSEA_matrix <- gsva(AL_gsvaPar,verbose = TRUE)
ANL_ssGSEA_matrix <- gsva(ANL_gsvaPar,verbose = TRUE)

#-------------------------
#   02 boxplot
#-------------------------

library(tinyarray)
library(Hmisc)
library(ggpubr)
library(grid)

#load(file = "/home/erwin/projectQiao/ADImmunology/data/AL_ANL_ssGESA.rds")

# data
dat_AL <- as.data.frame(t(AL_ssGSEA_matrix)) %>%
  tibble::rownames_to_column("sample") %>%
  mutate(group = AL_group$type) %>%
  tidyr::gather(rows, exp, -sample, -group)

dat_ANL <- as.data.frame(t(ANL_ssGSEA_matrix)) %>%
  tibble::rownames_to_column("sample") %>%
  mutate(group = ANL_group$type) %>%
  tidyr::gather(rows, exp, -sample, -group)

# p value
p_values_AL <- apply(AL_ssGSEA_matrix, 1, function(x) wilcox.test(x ~ AL_group$type)$p.value)
gene_order_AL <- names(sort(p_values_AL))

p_values_ANL <- apply(ANL_ssGSEA_matrix, 1, function(x) wilcox.test(x ~ ANL_group$type)$p.value)
gene_order_ANL <- names(sort(p_values_ANL))
                    
             
dat_AL$rows <- factor(dat_AL$rows, levels = gene_order_AL, ordered = TRUE)
dat_ANL$rows <- factor(dat_ANL$rows, levels = gene_order_ANL, ordered = TRUE)


# plot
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
  labs(x = "Cells", y = "Expression", fill = "") +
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
  labs(x = "Cells", y = "Expression", fill = "") +
  ggpubr::stat_compare_means(aes(group = group, label = after_stat(p.signif)),
                             method = "wilcox.test")
#pdf(file = "AL_ANL_ssGSEAboxplot.pdf", width = 16,height = 8)
print(p1/p2)

#-------------------------
#   03 heatmap plot
#-------------------------

library(pheatmap)
mygene <- c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2")

nc <- t(rbind(AL_ssGSEA_matrix,AL_matrix[mygene,]))

# cor
m <- rcorr(nc)$r[1:nrow(AL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]
p <- rcorr(nc)$P[1:nrow(AL_ssGSEA_matrix), (ncol(nc) - length(mygene)+1):ncol(nc)]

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
               main = "Correlation Between Target Genes and Immune Infiltrarion",
               display_numbers = t(tmp),
               angle_col = "45",
               color = colorRampPalette(c("#92b7d1","white","#d71e22"))(100),
               border_color = "white",
               cellwidth = 25,cellheight = 22,
               fontsize = 6,fontsize_row = 8,fontsize_col = 8,
               treeheight_col = 0,treeheight_row = 0,
               name = "Correlation")
#pdf(file = "ANL_ssGSEA_cor.pdf", width = 12.5,height = 5)
print(p1)