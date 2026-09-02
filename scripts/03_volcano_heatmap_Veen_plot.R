#=============================================================================
# 03 - Visualisation of DEGs: volcano plots, heatmaps and Venn diagram
#=============================================================================
# Purpose:
#   Produce the main DEG overview figures: volcano plots (AL and ANL vs
#   Normal), hierarchical-clustering heatmaps of DEGs with group annotation,
#   and a Venn diagram of DEG overlap with the exosome gene list.
#
# Inputs (in-memory objects from scripts 01-02):
#   - AL_Normal / ANL_Normal       : limma tables with direction labels
#   - DEG_AL_Normal / DEG_ANL_Normal : significant DEGs only
#   - AL_genecard / ANL_genecard   : exosome-related DEGs (AL / ANL)
#   - common_genecard              : exosome DEGs shared by AL and ANL
#   - exosome_gene                 : full exosome gene list (data frame)
#   - count_combat                 : batch-corrected expression matrix
#   - coldata                      : sample metadata (type, batch)
#
# Outputs:
#   - Figures rendered to the active device (pdf export commented out)
#=============================================================================

#-------------------------------------------------------------
#   01 Volcano plots
#-------------------------------------------------------------

plot_volcano <- function(df,logFC_cutoff = 1,p_cutoff = 0.05,
                         merge_gene = NULL,
                         xlab = "Log2FoldChange"){
  library(ggplot2)
  library(ggrepel)
  library(ggtext)
  p <- ggplot(df, aes(x = logFC, y= -log10(adj.P.Val), color=direction))+
    geom_point(aes(size = -log10(adj.P.Val), alpha = 0.7))+
    scale_color_manual(values = c("up"="#C6295C","down"="#2C6DB3","None"="grey"))+
    scale_size_continuous(range = c(1,3))+
    geom_vline(xintercept = c(-logFC_cutoff,logFC_cutoff), linetype="dashed")+
    geom_hline(yintercept = -log10(p_cutoff),linetype = "dotted",color = "grey50")+
    geom_text_repel(data = subset(df, Gene %in% merge_gene),
                  aes(label = Gene), size = 3, 
                  segment.size=0.5, max.overlaps = 20,box.padding = 0.5, 
                  segment.color = "grey50",show.legend = FALSE)+
    labs(x = xlab,y = expression(-log[10]~"(adjust P Value)"),
         color="Direction")+
    guides(size = guide_legend(order = 1))+
    theme_test()+
    theme(axis.text = element_text(colour = "black"),
        axis.title = element_markdown())+
  guides(alpha = "none")
  return(p)
}

# AL vs Normal - label exosome-related DEGs
#pdf(file = "AL_volcano.pdf", width = 8,height = 6)
plot_volcano(df = AL_Normal,merge_gene = AL_genecard,
             xlab = "Log2FoldChange (AL vs Normal)")


# ANL vs Normal - label exosome-related DEGs (threshold |log2FC| > 0.7)
#pdf(file = "ANL_volcano.pdf", width = 8,height = 6)
plot_volcano(df = ANL_Normal, merge_gene = ANL_genecard,
             xlab = "Log2FoldChange (ANL vs Normal)",
             logFC_cutoff = 0.7)

#-------------------------------------------------------------
#   02 DEG heatmaps (ComplexHeatmap)
#-------------------------------------------------------------

# General-purpose DEG heatmap: rows = DEGs (split by regulation direction),
# columns = samples (split by group), z-scored expression.
# Samples are matched to metadata via the `geo_accession` column of coldata.
plot_deg_heatmap <- function(
  count_mat,
  coldata,
  deg_df,
  highlight_genes = NULL,
  group_levels = c("AL", "Normal"),
  group_colors = c("Normal" = "#4A90E2", "AL" = "#DA3E3E"),
  zlim = c(-2, 0, 2)
) {

  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(tibble)

  group_df <- coldata %>%
    filter(type %in% group_levels) %>%
    dplyr::select(-geo_accession) %>%
    mutate(sample = case_when(
      batch == 'batch1' ~ 'GSE182740',
      batch == 'batch2' ~ 'GSE120721',
      batch == 'batch3' ~ 'GSE32924',
      batch == 'batch4' ~ 'GSE27887'
    )) %>%
    dplyr::select(-batch)

  group_factor <- factor(group_df$type, levels = group_levels)

  
  htmap_col <- colorRamp2(
    breaks = zlim,
    colors = c("#4575B4", "#F7F7F7", "#D73027")
  )

  exp_df <- count_mat[rownames(count_mat) %in% deg_df$Gene, ] %>%
    as.data.frame() %>%
    dplyr::select(rownames(group_df)) %>%
    rownames_to_column(var = "Gene") %>%
    left_join(
      deg_df %>% dplyr::select(Gene, direction),
      by = "Gene"
    ) %>%
    column_to_rownames(var = "Gene")


  exp_scaled <- t(scale(t(exp_df[, -ncol(exp_df)])))

  use_mark <- interactive()

  right_anno <- NULL
  if (!is.null(highlight_genes)) {
    idx <- which(rownames(exp_scaled) %in% highlight_genes)
    right_anno <- rowAnnotation(
      mark_gene = anno_mark(
        at = idx,
        labels = rownames(exp_scaled)[idx],
        labels_gp = gpar(fontsize = 6)
      )
    )
  }

  ht <- Heatmap(
    exp_scaled,
    col = htmap_col,
    show_row_names = FALSE,
    row_split = exp_df$direction,
    row_title = NULL,
    show_column_dend = FALSE,
    show_row_dend = FALSE,
    show_column_names = FALSE,
    column_split = group_factor,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_heatmap_legend = TRUE,
    name = "z-score",
    border = TRUE,
    border_gp = gpar(col = "black", lwd = 1),
    heatmap_legend_param = list(
      legend_direction = "horizontal",
      legend_width = unit(4, "cm")
    ),
    right_annotation = right_anno,
    top_annotation = HeatmapAnnotation(
      Group = group_factor,
      annotation_name_side = "right",
      annotation_name_gp = gpar(
        fontsize = 12,
        fontface = 2,
        col = "black"
      ),
      simple_anno_size = unit(6, "mm"),
      col = list(Group = group_colors)
    )
  )

  return(ht)
}

# AL vs Normal
#pdf(file = "AL_heatmap.pdf", width = 8,height = 6)
p1 <- plot_deg_heatmap(count_mat = count_combat,coldata = coldata,
                 deg_df = DEG_AL_Normal,
                 group_levels = c("AL", "Normal"),
                 group_colors = c("Normal" = "#4A90E2", "AL" = "#DA3E3E"),
                 zlim = c(-2, 0, 2),
                 highlight_genes = common_genecard)
draw(p1, heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     legend_grouping = "original",merge_legends=TRUE)
#dev.off()

# ANL vs Normal
#pdf(file = "ANL_heatmap.pdf", width = 8,height = 6)
p2 <- plot_deg_heatmap(count_mat = count_combat,coldata = coldata,
                 deg_df = DEG_ANL_Normal,
                 group_levels = c("ANL", "Normal"),
                 group_colors = c("Normal" = "#4A90E2", "ANL" = "#E88E7E"),
                 zlim = c(-2, 0, 2),
                 highlight_genes = common_genecard)
draw(p2, heatmap_legend_side = "bottom",
     annotation_legend_side = "bottom",
     legend_grouping = "original",merge_legends=TRUE)
#dev.off()

#-------------------------------------------------------------
#   03 Venn diagram (DEGs x exosome gene list)
#-------------------------------------------------------------

library(VennDiagram)

# Three sets: AL DEGs, ANL DEGs, exosome-related genes
gene_list <- list(
  A = DEG_AL_Normal$Gene,
  B = DEG_ANL_Normal$Gene,
  C = exosome_gene$Gene
)
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
VennDiagram<-venn.diagram (
    x=gene_list,
    category.names = c("AL vs Normal","ANL vs Normal","Exosome Related Gene"),
    filename = NULL,
    output = FALSE,
    disable.logging = TRUE,
    imagetype = 'png',
    height = 480,
    width = 480,
    resolution = 600,
    compression = "lzw",
    lwd = 2,
    lty = 'blank',
    fill = c("#80C8CF", "#FBB9C0","#FEF392"),
    alpha = 0.5,
    cex = 1.0,
    fontface = "plain",
    fontfamily = "sans",
    cat.cex = 1.0,
    cat.fontface = "bold",
    cat.default.pos = "outer",
    cat.pos = c(-30,30,135),
    cat.dist = c(0.055, 0.055, 0.075),
    cat.fontfamily = "sans",
    rotation = 1
)

#pdf(file = "Venn.pdf", width = 6,height = 5)
cowplot::plot_grid(VennDiagram)
