#=============================================================================
# 11 - Virtual gene knockout of biomarkers (scTenifoldKnk)
#=============================================================================
# Purpose:
#   Simulate knockout of each final biomarker in its disease-relevant
#   cell type and rank downstream differentially regulated genes:
#   build a single-cell gene regulatory network from the subset's HVGs,
#   zero the target gene's outgoing edges, realign, and test for
#   differential regulation (scTenifoldKnk workflow).
#
# Inputs (in-memory objects from script 07):
#   - scemerge_sub : singlet-only annotated Seurat object with metadata
#     columns groups / CellType. Alternative after a fresh session:
#     qread("./data/scemerge_sub.qs") - the matching qsave() sits
#     commented-out at the end of script 07.
#
# Outputs:
#   - KC_ADAM19 / KC_EZH2 / KC_KIF14 : knockout results in AL
#     keratinocytes (list: result / seurat / expr / variable_features;
#     result$diffRegulation holds the per-gene perturbation table)
#   - DC_B3GAT3 / DC_NT5C : knockout results in ANL dendritic cells
#   - Top-20 differential-regulation bar plots per knockout
#
# Notes:
#   - plot_top20_diff_genes is a LOCAL function defined below - it is
#     NOT an export of the scTenifoldKnk package (which only exports
#     scTenifoldKnk() and plotKO()).
#   - Three STALE copy-paste calls reference objects that no longer
#     exist and will ERROR if executed (they sit after their valid
#     counterparts; comment out or delete):
#       plot_top20_diff_genes(DC_ADAM19, ...)  # <- KC_ADAM19? see line
#       plot_top20_diff_genes(DC_SVIP, ...)    # <- DC_B3GAT3
#       plot_top20_diff_genes(DC_NT5, ...)     # <- DC_NT5C
#   - gKO must be among the subset's VariableFeatures, i.e. among the
#     top `nfeatures` HVGs of the subset - otherwise scTenifoldKnk()
#     errors ("gene not found"). nfeatures is raised for the ANL
#     dendritic-cell runs (5000 / 10000) to capture B3GAT3 / NT5C.
#   - Heavy compute: builds networks from up to 10000 genes; nCores =
#     80 (adjust to your machine).
#=============================================================================

#-------------------------------------------------------------
#   01 Knockout wrapper: subset -> HVGs -> scTenifoldKnk
#-------------------------------------------------------------
# Run one virtual knockout: subset cells by group + cell type, keep the
# top `nfeatures` HVGs of the subset, and pass raw counts to
# scTenifoldKnk (network construction, knockout, manifold alignment).
run_scTenifoldKnk <- function(
    seu,
    group,
    celltype,
    gKO,
    assay = "RNA",
    nfeatures = 4000,
    nCores = 80,
    seed = 2026,
    qc = TRUE
){

  # Load required packages
  library(Seurat)
  library(scTenifoldKnk)

  # Subset cells by group and cell type
  seu_sub <- subset(
    seu,
    subset = groups == group & CellType == celltype
  )

  message("Number of cells: ", ncol(seu_sub))
  print(table(seu_sub$CellType))

  # Identify highly variable genes
  seu_sub <- FindVariableFeatures(
    seu_sub,
    nfeatures = nfeatures
  )

  # Extract count matrix
  expr <- as.matrix(seu_sub[[assay]]$counts)

  # Keep only highly variable genes
  expr <- expr[VariableFeatures(seu_sub), ]

  # Set random seed for reproducibility
  set.seed(seed)

  # Perform virtual gene knockout
  result <- scTenifoldKnk(
    countMatrix = expr,
    gKO = gKO,
    nCores = nCores,
    qc = qc
  )

  # Return results
  return(list(
    result = result,
    seurat = seu_sub,
    expr = expr,
    variable_features = VariableFeatures(seu_sub)
  ))
}

#-------------------------------------------------------------
#   02 Top-20 differential-regulation bar plot (LOCAL function)
#-------------------------------------------------------------
# Bar plot of the 20 genes with the largest positive log2FC among
# significantly differentially regulated genes (p.value < 0.05) after
# the knockout. NOTE: `name` is accepted but unused; df_KC is named for
# keratinocytes but reused for every cell type.
plot_top20_diff_genes <- function(results_obj, name = "ADAM19") {
  
  df_KC <- results_obj$result$diffRegulation
  df_KC$log2FC <- log2(df_KC$FC)
  
  top20 <- df_KC %>%
    filter(p.value < 0.05 & log2FC > 0) %>% 
    arrange(desc(log2FC)) %>%
    slice_head(n = 20)
  
  p <- top20 %>%
    mutate(gene = fct_reorder(gene, log2FC)) %>%
    ggplot(aes(x = gene, y = log2FC, fill = log2FC)) +
    geom_col(width = 0.7, show.legend = FALSE) +
    coord_flip() +
    geom_text(
      aes(label = round(log2FC, 1)),
      hjust = -0.15,
      size = 3.6,
      color = "grey20"
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    scale_fill_gradient(low = "#9ecae1", high = "#08519c") +
    labs(
      title = "Top Differentially Regulated Genes",
      subtitle = paste0("Ranked by log2FC"),
      x = NULL,
      y = "log2FC"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 16),
      plot.subtitle = element_text(color = "grey40")
    )
  
  return(p)
}

#-------------------------------------------------------------
#   03 Biomarker knockouts: AL keratinocytes / ANL dendritic cells
#-------------------------------------------------------------
# AL panel - keratinocytes (nfeatures = 2000: ADAM19 / EZH2 / KIF14
# all rank in the top 2000 HVGs of this subset)
# ADAM19
KC_ADAM19 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "ADAM19",nfeatures = 2000)

plot_top20_diff_genes(KC_ADAM19,name = "ADAM19")

# EZH2
KC_EZH2 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "EZH2",nfeatures = 2000)

plot_top20_diff_genes(KC_EZH2,name = "EZH2")

# KIF14
KC_KIF14 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "KIF14",nfeatures = 2000)
plot_top20_diff_genes(KC_KIF14,name = "KIF14")


# ANL panel - dendritic cells (nfeatures raised to 5000 / 10000 so
# that B3GAT3 / NT5C make it into the HVG set; see header note)
# B3GAT3
DC_B3GAT3 <- run_scTenifoldKnk(scemerge_sub, group = "ANL", celltype= "dendritic cell", gKO = "B3GAT3",nfeatures = 5000)
plot_top20_diff_genes(DC_ADAM19,name = "B3GAT3")

# NT5C
DC_NT5C <- run_scTenifoldKnk(scemerge_sub, group = "ANL", celltype= "dendritic cell", gKO = "NT5C",nfeatures = 10000)

plot_top20_diff_genes(DC_SVIP,name = "SVIP")


plot_top20_diff_genes(DC_B3GAT3,name = "B3GAT3")
plot_top20_diff_genes(DC_NT5,name = "NT5C")