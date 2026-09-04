# change date
pseudo_scemerge_sub <- AggregateExpression(scemerge_sub, assays = "RNA", 
                                   return.seurat = T, 
                                   group.by = c("groups", "samples", "CellType"))

# add group name
pseudo_scemerge_sub$celltype.group <- paste(pseudo_scemerge_sub$CellType, 
                                           pseudo_scemerge_sub$groups, sep = "_")

Idents(pseudo_scemerge_sub) <- "celltype.group"

# DE function
run_DESeq2_markers <- function(
    obj,ident1,ident2,logFC_cutoff = 0.5,p_cutoff = 0.05,test = "DESeq2") {
  FindMarkers(
    object = obj,
    ident.1 = ident1,
    ident.2 = ident2,
    test.use = test) %>%
    rownames_to_column("gene") %>%
    mutate(
      direction = case_when(
        avg_log2FC >  logFC_cutoff & p_val < p_cutoff ~ "up",
        avg_log2FC < -logFC_cutoff & p_val < p_cutoff ~ "down",
        TRUE ~ "None"
      )
    ) %>%
    mutate(
      celltype = gsub("_(AL|Normal|ANL)$", "", ident1),
      comparison = paste0(ident1, "_vs_", ident2)
    )
}

celltypes <- c(
  "fibroblasts",
  "keratinocytes",
  "vascular endothelial cells",
  "dendritic cell",
  "mural cells",
  "lymphatic endothelial cells",
  "macrophages",
  "T cells"
)

## AL
AL_vs_Normal_DEGs <- map(
  celltypes,
  ~ run_DESeq2_markers(
    obj    = pseudo_scemerge_sub,
    ident1 = paste0(.x, "_AL"),
    ident2 = paste0(.x, "_Normal")
  )
)
names(AL_vs_Normal_DEGs) <- celltypes

## ANL
ANL_vs_Normal_DEGs <- map(
  celltypes,
  ~ run_DESeq2_markers(
    obj    = pseudo_scemerge_sub,
    ident1 = paste0(.x, "_ANL"),
    ident2 = paste0(.x, "_Normal"),
    logFC_cutoff = 0.25
  )
)
names(ANL_vs_Normal_DEGs) <- celltypes

# AL
fb_AL <- AL_vs_Normal_DEGs[["fibroblasts"]]
KC_AL <- AL_vs_Normal_DEGs[["keratinocytes"]]
vec_AL <- AL_vs_Normal_DEGs[["vascular endothelial cells"]]
sc_AL <- AL_vs_Normal_DEGs[["dendritic cell"]]
mu_AL <- AL_vs_Normal_DEGs[["mural cells"]]
lec_AL <- AL_vs_Normal_DEGs[["lymphatic endothelial cells"]]
mc_AL <- AL_vs_Normal_DEGs[["macrophages"]]
T_AL <- AL_vs_Normal_DEGs[["T cells"]]

dt <- rbind(fb_AL,KC_AL,vec_AL,sc_AL,mu_AL,lec_AL,mc_AL,T_AL)

dt$celltype <- factor(dt$celltype, levels = unique(dt$celltype))

sig <- dt %>%
  filter(gene %in% AL_features)

p <- ggplot()+
  geom_point(data = dt, aes(x = avg_log2FC, y = -log10(p_val)),
             size = 0.8, color = "grey")+
  coord_flip()

p1 <- p + facet_grid(.~celltype)

p2 <- p1 +
  geom_point(data = sig,
             aes(x = avg_log2FC, y = -log10(p_val),
                 color = celltype))

mycol<- c('#c0322f', '#26aee7', '#96ca39', '#51aa44', '#f7bcd0', 
           '#f1bd58', '#68c2b2',"#3565ab")

#参数美化：
p3<- p2 +
  geom_vline(xintercept = c(-0.5, 0.5), 
             size= 0.5, color = "grey50", lty = 'dashed')+ #添加阈值线
  scale_color_manual(values = mycol)+ #更改配色
  theme_bw()+
  theme(
    legend.position = 'none', #去掉图例
    panel.grid = element_blank(), #去掉背景网格
    axis.text = element_text(size = 10), #坐标轴标签大小
    axis.text.x = element_text(angle = 45, vjust = 0.8), #x轴标签旋转
    strip.text.x = element_text(size = 10, face = 'bold') #加粗分面标题
  )
p3

p5<- p3 +
  geom_text_repel(
    data= sig,
    aes(x = avg_log2FC, y = -log10(p_val), 
        label= gene, color = celltype),
    fontface= 'italic',
    seed= 233,
    size= 3,
    min.segment.length = 0, #始终为标签添加指引线段；若不想添加线段，则改为Inf
    force= 12, #重叠标签间的排斥力
    force_pull= 2, #标签和数据点间的吸引力
    box.padding = 0.1, #标签周边填充量，默认单位为行
    max.overlaps = Inf, ##排斥重叠过多标签，设置为Inf则可以保持始终显示所有标签
    segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
    segment.alpha = 0.5, #线段不透明度
    nudge_y= 150 - (-log10(sig$p_val_adj)), #标签x轴起始位置
    direction= "y", #按y轴调整标签位置方向，若想水平对齐则为x
    hjust= 0.5 #0右对齐，1左对齐，0.5居中
  )
p5

# ANL


fb_ANL <- ANL_vs_Normal_DEGs[["fibroblasts"]]
KC_ANL <- ANL_vs_Normal_DEGs[["keratinocytes"]]
vec_ANL <- ANL_vs_Normal_DEGs[["vascular endothelial cells"]]
sc_ANL <- ANL_vs_Normal_DEGs[["dendritic cell"]]
mu_ANL <- ANL_vs_Normal_DEGs[["mural cells"]]
lec_ANL <- ANL_vs_Normal_DEGs[["lymphatic endothelial cells"]]
mc_ANL <- ANL_vs_Normal_DEGs[["macrophages"]]
T_ANL <- ANL_vs_Normal_DEGs[["T cells"]]

dt <- rbind(fb_ANL,KC_ANL,vec_ANL,sc_ANL,mu_ANL,lec_ANL,mc_ANL,T_ANL)

dt$celltype <- factor(dt$celltype, levels = unique(dt$celltype))

sig <- dt %>%
  filter(gene %in% ANL_features)

p <- ggplot()+
  geom_point(data = dt, aes(x = avg_log2FC, y = -log10(p_val)),
             size = 0.8, color = "grey")+
  coord_flip()

p1 <- p + facet_grid(.~celltype)

p2 <- p1 +
  geom_point(data = sig,
             aes(x = avg_log2FC, y = -log10(p_val),
                 color = celltype))

mycol<- c('#c0322f', '#26aee7', '#96ca39', '#51aa44', '#f7bcd0', 
           '#f1bd58', '#68c2b2',"#3565ab")

#参数美化：
p3<- p2 +
  geom_vline(xintercept = c(-0.5, 0.5), 
             size= 0.5, color = "grey50", lty = 'dashed')+ #添加阈值线
  scale_color_manual(values = mycol)+ #更改配色
  theme_bw()+
  theme(
    legend.position = 'none', #去掉图例
    panel.grid = element_blank(), #去掉背景网格
    axis.text = element_text(size = 10), #坐标轴标签大小
    axis.text.x = element_text(angle = 45, vjust = 0.8), #x轴标签旋转
    strip.text.x = element_text(size = 10, face = 'bold') #加粗分面标题
  )
p3

p5<- p3 +
  geom_text_repel(
    data= sig,
    aes(x = avg_log2FC, y = -log10(p_val), 
        label= gene, color = celltype),
    fontface= 'italic',
    seed= 233,
    size= 3,
    min.segment.length = 0, #始终为标签添加指引线段；若不想添加线段，则改为Inf
    force= 12, #重叠标签间的排斥力
    force_pull= 2, #标签和数据点间的吸引力
    box.padding = 0.1, #标签周边填充量，默认单位为行
    max.overlaps = Inf, ##排斥重叠过多标签，设置为Inf则可以保持始终显示所有标签
    segment.linetype = 3, #线段类型,1为实线,2-6为不同类型虚线
    segment.alpha = 0.5, #线段不透明度
    nudge_y= 150 - (-log10(sig$p_val_adj)), #标签x轴起始位置
    direction= "y", #按y轴调整标签位置方向，若想水平对齐则为x
    hjust= 0.5 #0右对齐，1左对齐，0.5居中
  )
p5