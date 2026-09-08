#=============================================================================
# 04 - Functional enrichment analysis of exosome-related DEGs (GO / KEGG)
#=============================================================================
# Purpose:
#   Run GO (BP/CC/MF) and KEGG pathway enrichment on the exosome-related
#   DEGs of each contrast (AL and ANL vs Normal), using all expressed
#   genes as the background universe, and visualise the results.
#
# Inputs (in-memory objects from scripts 01-02):
#   - count_combat            : batch-corrected expression matrix
#                               (defines the background gene universe)
#   - AL_genecard / ANL_genecard : exosome-related DEG gene symbols
#                               (character vectors from script 02)
#
# Outputs (in-memory objects passed to script 05):
#   - AL_genecard / ANL_genecard : REBOUND here as data.frames with columns
#     SYMBOL + ENTREZID. Script 05 expects this data.frame form
#     (AL_genecard[["SYMBOL"]]). NOTE: bitr() silently drops genes without
#     an Entrez ID, so these objects may hold fewer genes than the
#     character vectors produced by script 02.
#   - AL_go / ANL_go               : enrichGO result objects
#   - AL_ego_result / ANL_ego_result : GO result tables (data.frames)
#   - AL_kegg_res / ANL_kegg_res   : KEGG result tables (data.frames)
#   - Figures rendered to the active device (pdf export commented out)
#=============================================================================

library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)

#-------------------------------------------------------------
#   01 GO enrichment analysis
#-------------------------------------------------------------

# Background universe: map all expressed genes (symbol -> Entrez ID)
background_genes <-bitr(rownames(count_combat),
                        fromType = "SYMBOL",
                        toType = "ENTREZID",
                        OrgDb = org.Hs.eg.db)

# Map exosome-related DEGs to Entrez IDs (unmappable genes are dropped).
# Results are kept in *_genecard_bitr; the historical variable names
# are rebound below for compatibility with script 05.
## AL_exo gene
AL_genecard_bitr <- bitr(AL_genecard,fromType = "SYMBOL",
               toType = "ENTREZID",
               OrgDb = org.Hs.eg.db)
## ANL_exo gene
ANL_genecard_bitr <- bitr(ANL_genecard,fromType = "SYMBOL",
               toType = "ENTREZID",
               OrgDb = org.Hs.eg.db)

# Intentional overwrite: script 05 indexes these as data.frames
# (AL_genecard[["SYMBOL"]]); see header note on dropped genes
AL_genecard <- AL_genecard_bitr
ANL_genecard <- ANL_genecard_bitr

# Over-representation analysis (hypergeometric test, BH-adjusted)
goEnrich <- function(df){
  enrichGO(gene = df$ENTREZID,
                        universe = background_genes$ENTREZID,
                        OrgDb = org.Hs.eg.db,
                        ont = "ALL",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05,
                        readable = TRUE)}

AL_go <- goEnrich(AL_genecard)
ANL_go <- goEnrich(ANL_genecard)

AL_ego_result <- as.data.frame(AL_go@result)
ANL_ego_result <- as.data.frame(ANL_go@result)

#-------------------------------------------------------------
#   02 GO plots (hybrid bar / dot-line plot per ontology)
#-------------------------------------------------------------
# Custom layout per ontology class (BP, CC, MF), top 10 terms by p-value:
#   - Bars (right side) : -log10(p-value) per term
#   - Dot-line track (left side, negative x): GeneRatio rescaled into the
#     left quarter of the axis; dot size = gene count
#   - Term descriptions printed as text to the right of the bars
plot_go <-function(df){

  library(ggplot2)
  # one colour per ontology class
  colos <- c("#7f4ea8","#009eff","#ffa61d")
  classes <- c("BP","CC","MF")

  for (i in 1:3){

    class <- classes[i]
    colo <- colos[i]

    # top 10 terms of this ontology class, ordered by p-value
    go_select <-df %>%
      filter(ONTOLOGY == class)%>%
      arrange(pvalue) %>%
      head(10)%>%
      dplyr::mutate(Description = factor(Description,
                                         levels = rev(unique(Description))))

    # GeneRatio as numeric ("k/n" -> k/n)
    go_select$GeneRatio <- sapply(strsplit(go_select$GeneRatio,"/"),function(x) as.numeric(x[1]) / as.numeric(x[2]))

    # Left quarter of the x-axis is reserved for the GeneRatio track;
    # rescale GeneRatio into that negative range
    negline <- max(-log10(go_select$pvalue))/4
    gr_range <- range(go_select$GeneRatio)
    go_select$scaled_gr <- scales::rescale(
      go_select$GeneRatio,
      to = c(-negline* 3/4, -negline*1/4),
      from = gr_range
    )

    # ggplot2 go
    p <- ggplot(go_select)+
      geom_path(aes(x = scaled_gr, y = Description, group =1),
                color = "gray40",
                linewidth = 0.8,
                lineend = "round")+
      geom_point(aes(x = scaled_gr, y= Description, size = Count),
                 color = colo) +
      geom_bar(aes( x= -log10(pvalue), y = Description),
               stat = "identity",
               fill = paste0 (colo, '50'),
               width = 0.8,
               position = position_nudge(y=0.2))+
      geom_text(aes(x = 0.05, y=Description, label = Description),
                hjust = 0, vjust = 1, size = 3.5, lineheight = 0.8,
                nudge_y =0.35, color = "black")+
      scale_x_continuous(
        name = "GeneRatio(%)  and  -Log10(pvalue)",
        limits = c(-negline, max(-log10(go_select$pvalue))*1.01),
        expand = c(0,0))+
      scale_size_continuous(
        name = "Gene Count",
        range = c(3,6))+
      theme_minimal()+
      theme(
        axis.text.y = element_blank(),
        axis.title.x = element_text(color = "black", size = 12),
        axis.title = element_text(color = "black",size = 12),
        axis.title.y = element_blank(),
        axis.line.x = element_line(color = "black",linewidth = 0.8),
        axis.ticks.x = element_line(color = "black"),
        panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
        panel.grid = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(color = "black",size = 13),
        axis.text.x.bottom = element_text(color = "black")

      )+
      labs(x =NULL, title = class)

    print(p)
  }
}

# AL
#pdf(file = "AL_GO.pdf",width = 8,height = 5)
plot_go(AL_ego_result)
#dev.off()

# ANL
#pdf(file = "ANL_GO.pdf",width = 8,height = 5)
plot_go(ANL_ego_result)
#dev.off()

#-------------------------------------------------------------
#   03 KEGG pathway enrichment
#-------------------------------------------------------------

KEGG_Enrich <- function(df){

  library(clusterProfiler)
  kegg <- enrichKEGG(
    gene = df$ENTREZID,
    organism = 'hsa',
    pAdjustMethod = 'BH',
    qvalueCutoff = 0.05,
    pvalueCutoff = 0.05,
    universe = background_genes$ENTREZID
  )

  # Convert Entrez IDs back to gene symbols in the result table
  kegg <- setReadable(
    kegg,
    OrgDb = org.Hs.eg.db,
    keyType = 'ENTREZID'
  )

  # kegg results
  kegg_res <- kegg@result
  return(kegg_res)
}

# AL
AL_kegg_res <- KEGG_Enrich(AL_genecard)

#ANL
ANL_kegg_res <- KEGG_Enrich(ANL_genecard)

#------------------------
# KEGG plot
#------------------------
kk_dt <- as.data.frame(AL_kegg_res)
kk_dt <- kk_dt[kk_dt$category != "Human Diseases",]
kk_dt <- na.omit(kk_dt)

kk_dt_top10 <- kk_dt[order(kk_dt$p.adjust), ][1:min(10, nrow(kk_dt)), ]
kk_dt_top10$GeneRatio
dt <- kk_dt_top10

library(ggplot2)
library(stringr)
mytheme = theme(axis.text.x = element_text(hjust = 0.5,size = 20),
                axis.text.y = element_text(size = 20),
                axis.title.x = element_text(size = 20),
                axis.title.y = element_text(size = 20),
                #axis.line = element_line(size = 1), # axis line thickness
                plot.margin = unit(c(1,1,1,1), "cm"), # canvas margin: top/right/bottom/left
                plot.title = element_text(hjust = 0.5,size =  22),
                legend.title = element_text(size = 22), 
                legend.text = element_text(size = 22), 
                legend.position = "right",
                legend.background = element_rect(fill = 'transparent'))

# GeneRatio as decimal ("k/n" -> k/n)
dt$GeneRatio <- as.numeric(str_extract(dt$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(dt$GeneRatio, "(?<=/)[0-9]+"))
dt$richFactor <- dt$Count / as.numeric(sub("/\\d+", "", dt$BgRatio))
dt2 <- dt[order(dt$GeneRatio),]
dt2$Description <- factor(dt2$Description,levels = dt2$Description)  

# plot
p_kegg <- ggplot(data = dt2, aes(x = Description, y = GeneRatio, fill = -log10(pvalue))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") + # scatter points
  labs(
    x = NULL,
    y = "GeneRatio",
    title = "KEGG Enrichment",
    fill = bquote("-"~Log[10]~"(Pvalue)"),
    size = "Gene Count"
  ) +
  scale_fill_gradientn(colours = c("#9B72CF", "#009eff", "#ffa61d")) + # colour scale
  scale_size_continuous(range = c(4, 8)) + # point size range
  coord_flip() + 
  theme_bw() + 
  mytheme + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, color = "black", face = "bold"), # title colour and style
    axis.title.y = element_text(size = 20, color = "darkred"), # y-axis title colour
    axis.title.x = element_text(size = 10, color = "darkgreen"), # x-axis title colour
    axis.text.x = element_text(size = 12, color = "black"), # x-axis label colour
    axis.text.y = element_text(size = 12, color = "black"), # y-axis label colour
    legend.title = element_text(size = 10, color = "#9B72CF"), # legend title colour
    legend.text = element_text(size = 10, color = "brown") # legend label colour
  ) +
  scale_x_discrete(labels = function(dat) str_wrap(dat, width = 50)) # wrap long pathway names

pdf(file = "AL_KEGG.pdf",width = 8.5,height =7)
print(p_kegg)
dev.off()