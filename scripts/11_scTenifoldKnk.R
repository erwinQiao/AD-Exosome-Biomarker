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


# ADAM19
KC_ADAM19 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "ADAM19",nfeatures = 2000)

plot_top20_diff_genes(KC_ADAM19,name = "ADAM19")

# EZH2
KC_EZH2 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "EZH2",nfeatures = 2000)

plot_top20_diff_genes(KC_EZH2,name = "EZH2")

# KIF14
KC_KIF14 <- run_scTenifoldKnk(scemerge_sub, group = "AL", celltype= "keratinocytes", gKO = "KIF14",nfeatures = 2000)
plot_top20_diff_genes(KC_KIF14,name = "KIF14")


# B3GAT3
DC_B3GAT3 <- run_scTenifoldKnk(scemerge_sub, group = "ANL", celltype= "dendritic cell", gKO = "B3GAT3",nfeatures = 5000)
plot_top20_diff_genes(DC_ADAM19,name = "B3GAT3")

# NT5C
DC_NT5C <- run_scTenifoldKnk(scemerge_sub, group = "ANL", celltype= "dendritic cell", gKO = "NT5C",nfeatures = 10000)

plot_top20_diff_genes(DC_SVIP,name = "SVIP")


plot_top20_diff_genes(DC_B3GAT3,name = "B3GAT3")
plot_top20_diff_genes(DC_NT5,name = "NT5C")