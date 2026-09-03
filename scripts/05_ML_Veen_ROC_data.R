#=============================================================================
# 05 - Machine-learning feature selection and ROC validation
#=============================================================================
# Purpose:
#   Narrow the exosome-related DEGs to a diagnostic gene panel with three
#   feature-selection algorithms (LASSO, Random Forest, SVM-RFE), intersect
#   their outputs (Venn), and validate the final panels on an independent
#   GEO dataset (GSE5667) with ROC curves.
#
# Inputs (in-memory objects from scripts 01-04):
#   - count_combat : batch-corrected expression matrix (script 02)
#   - coldata      : sample metadata (geo_accession, type, batch, sample)
#   - AL_genecard / ANL_genecard : exosome-related DEGs, REBOUND as
#     data.frames (SYMBOL + ENTREZID) by script 04 - script 04 MUST run
#     first (gene sets are indexed by the SYMBOL column)
#   - GSE5667 (validation): downloaded here via GEOquery (platform GPL96,
#     Affymetrix HG-U133A; 17 samples: 5 Normal, 6 non-lesional, 6 lesional)
#
# Outputs:
#   - AL_LASSO / ANL_LASSO         : LASSO fits and selected genes
#   - AL_train / ANL_train         : binary training matrices (genes + type),
#                                    checkpointed as AL_train.qs / ANL_train.qs
#   - RF_results/                  : Random Forest importance tables + plots
#   - AL_Profile / ANL_Profile     : SVM-RFE profiles and optimal variables
#   - *_cv_plot.png, AL_SVM.pdf    : model diagnostic plots
#   - Figures rendered to the active device (pdf export commented out)
#
# Notes:
#   - Random seed 2026 throughout; parallel backend uses a 60-core cluster
#     (adjust `makeCluster(60)` to your machine)
#   - The gene lists hardcoded in the Venn section are the recorded outputs
#     of the runs above - regenerate and update them if inputs change
#=============================================================================

#-------------------------------------------------------------
#   01 LASSO feature selection
#-------------------------------------------------------------

run_lasso_selection <- function(count_data,
                                metadata,
                                target_type = "AL",
                                cut_type = "ANL",
                                symbol_col = "SYMBOL",
                                positive_label = "Normal",
                                negative_label = NULL,
                                seed = 2026,
                                nfolds = 10) {

  if (!require(glmnet)) install.packages("glmnet"); library(glmnet)
  if (!require(e1071)) install.packages("e1071"); library(e1071)
  if (!require(dplyr)) install.packages("dplyr"); library(dplyr)
  if (!require(tibble)) install.packages("tibble"); library(tibble)
  if (!require(qs)) install.packages("qs"); library(qs)

  set.seed(seed)

  cat(paste0("Preparing ", target_type, " training data...\n"))

  # Candidate genes: exosome-related DEGs of the target contrast
  # (data.frame form provided by script 04)
  if (target_type == "AL") {
    target_genes <- AL_genecard[[symbol_col]]
  } else if (target_type == "ANL") {
    target_genes <- ANL_genecard[[symbol_col]]
  } else {
    stop("target_type must be 'AL' or 'ANL'")
  }

  # Build the binary training set: target group vs Normal (the third
  # group is removed via cut_type). Only the `type` column is kept as
  # the label - all other metadata columns (batch, sample) are dropped
  # so that the predictor matrix contains genes only.
  train_data <- as.data.frame(t(count_data)) %>%
    dplyr::select(all_of(target_genes)) %>%
    rownames_to_column(var = 'geo_accession') %>%
    left_join(metadata, by = 'geo_accession') %>%
    dplyr::select(-batch, -sample) %>%
    column_to_rownames(var = 'geo_accession') %>%
    filter(type != cut_type)  # remove the unused group

  # Checkpoint the training matrix to disk
  save_file <- paste0(target_type, "_train.qs")
  qsave(train_data, file = save_file)
  cat(paste0("Training data saved to: ", save_file, "\n"))

  # Predictors (genes) and binary outcome (Normal = 1, disease = 0)
  x <- as.matrix(train_data[, -ncol(train_data)])
  y <- ifelse(train_data$type == positive_label, 1, 0)

  cat(paste0("Sample distribution: ", positive_label, " (", sum(y == 1), "), ",
             negative_label, " (", sum(y == 0), ")\n"))

  cat("Fitting LASSO model (binomial, alpha = 1)...\n")
  fit <- glmnet(x = x,
                y = y,
                family = "binomial",
                alpha = 1)

  cat("Running 10-fold cross-validation...\n")
  cvfit <- cv.glmnet(x = x,
                     y = y,
                     nfolds = nfolds,
                     family = "binomial",
                     type.measure = 'class',
                     alpha = 1)

  lambda_min <- cvfit$lambda.min
  lambda_1se <- cvfit$lambda.1se

  cat(paste0("lambda.min: ", round(lambda_min, 5), "\n"))
  cat(paste0("lambda.1se: ", round(lambda_1se, 5), "\n"))

  # Genes with non-zero coefficients at lambda.min (intercept excluded)
  coef_min <- coef(fit, s = lambda_min)
  selected_genes <- rownames(coef_min)[coef_min[, 1] != 0]
  selected_genes <- setdiff(selected_genes, "(Intercept)")

  # Genes with non-zero coefficients at lambda.1se (sparser model)
  coef_1se <- coef(fit, s = lambda_1se)
  selected_genes_sparse <- rownames(coef_1se)[coef_1se[, 1] != 0]
  selected_genes_sparse <- setdiff(selected_genes_sparse, "(Intercept)")

  cat(paste0("Genes selected at lambda.min: ", length(selected_genes), "\n"))
  cat(paste0("Genes selected at lambda.1se: ", length(selected_genes_sparse), "\n"))

  # Cross-validation curve (misclassification error vs log lambda)
  plot_file <- paste0(target_type, "_cv_plot.png")
  png(plot_file, width = 800, height = 600)
  plot(cvfit)
  dev.off()
  cat(paste0("CV plot saved to: ", plot_file, "\n"))

  results <- list(
    target_type = target_type,
    selected_genes = selected_genes,
    selected_genes_sparse = selected_genes_sparse,
    lambda_min = lambda_min,
    lambda_1se = lambda_1se,
    model = fit,
    cv_model = cvfit,
    x_matrix = x,
    y_vector = y,
    train_data = train_data,
    sample_distribution = table(y)
  )

  return(results)
}

# AL vs Normal (ANL samples removed)
AL_LASSO <- run_lasso_selection(count_data = count_combat,
                                target_type = "AL",cut_type = "ANL",
                                metadata = coldata,
                                negative_label = "AL")

# ANL vs Normal (AL samples removed)
ANL_LASSO <- run_lasso_selection(count_data = count_combat,
                                 target_type = "ANL",
                                 cut_type = "AL",
                                 metadata = coldata,
                                 negative_label = "ANL")

# Training matrices used by the downstream sections (RF, SVM-RFE, ROC);
# alternative after a fresh session: AL_train <- qread("AL_train.qs")
AL_train  <- AL_LASSO$train_data
ANL_train <- ANL_LASSO$train_data


# LASSO coefficient path: all genes in grey, selected genes highlighted,
# vertical line at lambda.min
plot_lasso_path <- function(results, top_n = 10, label_size = 3) {

  library(tidyverse)
  library(ggrepel)
  library(patchwork)

  # Coefficient matrix: rows = genes, columns = lambda steps
  fit <- results$model
  coef_matrix <- as.matrix(fit$beta)

  plot_data <- coef_matrix %>%
    as.data.frame() %>%
    rownames_to_column("gene") %>%
    pivot_longer(cols = starts_with("s"),
                 names_to = "step_name",
                 values_to = "coefficient") %>%
    mutate(
      step_idx = as.numeric(gsub("s", "", step_name)) + 1,
      log_lambda = log(fit$lambda[step_idx])
    )

  # Label the strongest selected genes (top_n by |coefficient|),
  # placed at the right end of the path (smallest lambda)
  target_genes <- results$selected_genes

  label_data <- plot_data %>%
    filter(gene %in% target_genes) %>%
    group_by(gene) %>%
    filter(log_lambda == min(log_lambda)) %>%
    ungroup() %>%
    slice_max(order_by = abs(coefficient), n = top_n)

  p <- ggplot(plot_data, aes(x = log_lambda, y = coefficient, group = gene)) +
    # background paths: all candidate genes (light grey)
    geom_line(color = "grey90", alpha = 0.4, linewidth = 0.4) +
    # highlighted paths: selected genes
    geom_line(data = filter(plot_data, gene %in% target_genes),
              aes(color = gene), linewidth = 0.7, alpha = 0.9) +
    # reference line: lambda.min
    geom_vline(xintercept = log(results$lambda_min),
               linetype = "dashed", color = "#E41A1C", alpha = 0.7) +
    # gene labels
    geom_text_repel(data = label_data,
                    aes(label = gene, color = gene),
                    size = label_size,
                    nudge_x = -0.2,
                    direction = "y",
                    hjust = 1,
                    segment.color = "grey50",
                    segment.size = 0.3) +
    scale_color_viridis_d(option = "D") +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(
      title = "LASSO Coefficient Path",
      subtitle = "Red line: lambda.min",
      x = expression(bold(log(lambda))),
      y = expression(bold(Coefficients))
    )

  return(p)
}

#pdf(file = "AL_LASSO.pdf", width = 6,height = 5.5)
plot_lasso_path(AL_LASSO)
#dev.off()

#pdf(file = "ANL_LASSO.pdf", width = 6,height = 5.5)
plot_lasso_path(ANL_LASSO)
#dev.off()


#-------------------------------------------------------------
#   02 Random Forest feature selection
#-------------------------------------------------------------

run_random_forest <- function(train_data,
                              metadata,
                              target_type = "AL",
                              cut_type = "ANL",
                              ntree = 500,
                              seed = 2026,
                              importance_metric = "both",
                              plot_results = TRUE,
                              top_n_genes = 10,
                              output_dir = "RF_results") {


  if (!require(randomForest)) install.packages("randomForest"); library(randomForest)
  if (!require(gridExtra)) install.packages("gridExtra"); library(gridExtra)
  if (!require(dplyr)) install.packages("dplyr"); library(dplyr)
  if (!require(tibble)) install.packages("tibble"); library(tibble)
  if (!require(ggplot2)) install.packages("ggplot2"); library(ggplot2)

  set.seed(seed)

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  cat("Preparing sample information...\n")

  # Sample labels: matched to expression rows via the geo_accession
  # column (coldata row names are not GSM accessions)
  sample_info <- metadata %>%
    dplyr::select('sample' = "geo_accession", 'group' = "type") %>%
    filter(group != cut_type)

  sample_info[, c('sample', 'group')] <- lapply(
    sample_info[, c('sample', 'group')],
    as.factor
  )

  # Align expression rows and labels by sample
  common_samples <- intersect(rownames(train_data), sample_info$sample)
  train_data <- train_data[common_samples, ]
  sample_info <- sample_info[match(common_samples, sample_info$sample), ]

  # Response variable
  group <- as.factor(sample_info$group)

  cat(paste0("Sample size: ", nrow(train_data), "\n"))
  cat("Class distribution:\n")
  print(table(group))

  # Train the Random Forest model
  cat("Training Random Forest model...\n")

  # Drop the trailing type column if present
  if (colnames(train_data)[ncol(train_data)] == "type") {
    x_data <- train_data[, -ncol(train_data)]
  } else {
    x_data <- train_data
  }

  rf_model <- randomForest(
    x = x_data,
    y = group,
    ntree = ntree,
    importance = TRUE,
    proximity = TRUE,
    keep.forest = TRUE
  )

  # Feature importance (MeanDecreaseAccuracy / MeanDecreaseGini)
  cat("Extracting feature importance...\n")

  imp_matrix <- importance(rf_model)

  importance_data <- data.frame(
    Gene = rownames(imp_matrix),
    MeanDecreaseAccuracy = imp_matrix[, "MeanDecreaseAccuracy"],
    MeanDecreaseGini = imp_matrix[, "MeanDecreaseGini"],
    row.names = NULL
  ) %>%
    arrange(desc(MeanDecreaseAccuracy))

  # Model performance: training accuracy and OOB error
  cat("Evaluating model performance...\n")

  train_pred <- predict(rf_model, x_data)
  train_confusion <- table(Predicted = train_pred, Actual = group)
  train_accuracy <- sum(diag(train_confusion)) / sum(train_confusion)

  # Out-of-bag error at the final tree
  oob_error <- rf_model$err.rate[ntree, "OOB"]

  cat("\nModel Performance Summary:\n")
  cat(paste0("Training Accuracy: ", round(train_accuracy * 100, 2), "%\n"))
  cat(paste0("OOB Error Rate: ", round(oob_error * 100, 2), "%\n"))
  cat(paste0("Number of Trees: ", ntree, "\n"))
  cat(paste0("Number of Features: ", ncol(x_data), "\n"))

  # Diagnostic plots (error curve, importance, confusion matrix, MDS)
  if (plot_results) {
    cat("Generating plots...\n")

    # Error rate vs number of trees
    p1 <- plot_error_curve(rf_model, target_type)

    # Variable importance
    p2 <- plot_importance(importance_data, target_type, top_n_genes, importance_metric)

    # Confusion matrix heatmap
    p3 <- plot_confusion_matrix(train_confusion, target_type)

    # MDS plot of the proximity matrix (if the matrix is small enough)
    if (nrow(rf_model$proximity) < 1000) {
      p4 <- plot_mds(rf_model, group, target_type)
      ggsave(file.path(output_dir, paste0(target_type, "_RF_all_plots.png")),
             grid.arrange(p1, p2, p3, p4, ncol = 2),
             width = 16, height = 12, dpi = 300)
    } else {
      ggsave(file.path(output_dir, paste0(target_type, "_RF_plots.png")),
             grid.arrange(p1, p2, p3, ncol = 2),
             width = 16, height = 10, dpi = 300)
    }
  }

  # Save importance table and model summary
  cat("Saving results...\n")

  write.csv(importance_data,
            file.path(output_dir, paste0(target_type, "_RF_importance.csv")),
            row.names = FALSE)

  model_summary <- list(
    target_type = target_type,
    n_samples = nrow(train_data),
    n_features = ncol(x_data),
    ntree = ntree,
    train_accuracy = train_accuracy,
    oob_error = oob_error,
    class_distribution = table(group)
  )

  write.table(capture.output(print(model_summary)),
              file.path(output_dir, paste0(target_type, "_RF_summary.txt")),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  results <- list(
    model = rf_model,
    importance_data = importance_data,
    train_data = list(x = x_data, y = group),
    performance = list(
      train_accuracy = train_accuracy,
      oob_error = oob_error,
      confusion_matrix = train_confusion
    ),
    sample_info = sample_info,
    top_genes = head(importance_data, top_n_genes),
    model_summary = model_summary
  )

  cat(paste0("\nAnalysis completed! Results saved in '", output_dir, "' directory.\n"))

  return(results)
}

#' Error-rate curve: OOB and per-class error vs number of trees
plot_error_curve <- function(rf_model, target_type) {
  err_data <- data.frame(
    Trees = 1:nrow(rf_model$err.rate),
    OOB = rf_model$err.rate[, "OOB"]
  )

  # Per-class error rates, if present
  class_cols <- setdiff(colnames(rf_model$err.rate), "OOB")
  if (length(class_cols) > 0) {
    for (class in class_cols) {
      err_data[[class]] <- rf_model$err.rate[, class]
    }
  }

  p <- ggplot(err_data, aes(x = Trees)) +
    geom_line(aes(y = OOB, color = "OOB"), linewidth = 1) +
    labs(title = paste0(target_type, " - Random Forest Error Rate"),
         x = "Number of Trees",
         y = "Error Rate",
         color = "Type") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "top")

  if (length(class_cols) > 0) {
    for (i in seq_along(class_cols)) {
      p <- p + geom_line(aes(y = .data[[class_cols[i]]],
                             color = class_cols[i]),
                         linewidth = 0.5, alpha = 0.7)
    }
  }

  return(p)
}

#' Variable importance plot (top genes by MeanDecreaseAccuracy)
plot_importance <- function(importance_data, target_type, top_n = 20, metric = "both") {

  plot_data <- head(importance_data, top_n)
  plot_data$Gene <- factor(plot_data$Gene,
                           levels = plot_data$Gene[order(plot_data$MeanDecreaseAccuracy)])

  if (metric == "accuracy" || metric == "both") {
    p1 <- ggplot(plot_data, aes(x = MeanDecreaseAccuracy, y = Gene)) +
      geom_bar(stat = "identity", fill = "steelblue", alpha = 0.8) +
      labs(title = paste0(target_type, " - Mean Decrease Accuracy"),
           x = "Mean Decrease Accuracy",
           y = "") +
      theme_minimal() +
      theme(plot.title = element_text(hjust = 0.5, size = 12))
  }

  if (metric == "gini" || metric == "both") {
    p2 <- ggplot(plot_data, aes(x = MeanDecreaseGini, y = Gene)) +
      geom_bar(stat = "identity", fill = "darkorange", alpha = 0.8) +
      labs(title = paste0(target_type, " - Mean Decrease Gini"),
           x = "Mean Decrease Gini",
           y = "") +
      theme_minimal() +
      theme(plot.title = element_text(hjust = 0.5, size = 12))
  }

  if (metric == "both") {
    return(grid.arrange(p1, p2, ncol = 2))
  } else if (metric == "accuracy") {
    return(p1)
  } else {
    return(p2)
  }
}

#' Confusion matrix heatmap
plot_confusion_matrix <- function(conf_matrix, target_type) {
  conf_df <- as.data.frame(as.table(conf_matrix))
  colnames(conf_df) <- c("Predicted", "Actual", "Count")

  conf_df$Percentage <- round(conf_df$Count / sum(conf_df$Count) * 100, 1)

  p <- ggplot(conf_df, aes(x = Predicted, y = Actual, fill = Count)) +
    geom_tile(color = "white", alpha = 0.8) +
    geom_text(aes(label = paste0(Count, "\n(", Percentage, "%)")),
              color = "black", size = 4) +
    scale_fill_gradient(low = "white", high = "steelblue") +
    labs(title = paste0(target_type, " - Confusion Matrix"),
         x = "Predicted Class",
         y = "Actual Class") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          axis.text = element_text(size = 10),
          legend.position = "none")

  return(p)
}

#' MDS plot of the RF proximity matrix
plot_mds <- function(rf_model, groups, target_type) {
  mds_data <- cmdscale(1 - rf_model$proximity, eig = TRUE, k = 2)
  mds_points <- as.data.frame(mds_data$points)
  colnames(mds_points) <- c("Dim1", "Dim2")
  mds_points$Group <- groups

  var_exp <- round(mds_data$eig[1:2] / sum(mds_data$eig) * 100, 1)

  p <- ggplot(mds_points, aes(x = Dim1, y = Dim2, color = Group)) +
    geom_point(size = 3, alpha = 0.7) +
    stat_ellipse(level = 0.95, linetype = 2) +
    labs(title = paste0(target_type, " - MDS Plot (Proximity Matrix)"),
         x = paste0("Dim1 (", var_exp[1], "%)"),
         y = paste0("Dim2 (", var_exp[2], "%)"),
         color = "Group") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "top")

  return(p)
}

# AL vs Normal (ANL samples removed)
AL_RF <- run_random_forest(train_data = AL_train,
                           metadata = coldata,
                           target_type = "AL",
                           cut_type = "ANL")

# ANL vs Normal (AL samples removed)
ANL_RF <- run_random_forest(train_data = ANL_train,
                            metadata = coldata,
                            target_type = "ANL",
                            cut_type = "AL")

#-------------------------------------------------------------
#   03 SVM-RFE feature selection (caret)
#-------------------------------------------------------------

library(e1071)
library(kernlab)
library(caret)
library(ggplot2)
library(BiocParallel)
library(doParallel)

set.seed(2026)

# Parallel backend for rfe; adjust the cluster size to your machine.
# The cluster is stopped after both RFE runs below.
core <- makeCluster(60)
registerDoParallel(core)

# Candidate feature-set sizes 1..10, 10-fold CV
feature_sizes <- c(seq(1,10,by=1))

# AL vs Normal: labels follow coldata order restricted to AL + Normal,
# matching AL_train row order by construction (script 01 orders the
# expression columns by coldata)
AL_sample_info <- coldata%>%
  dplyr::select('group'="type")%>%
  filter(group != 'ANL')

# NOTE: y is passed as the NUMERIC coding of the group factor, so caret
# runs SVM-RFE in regression mode (RMSE-based ranking). This is the
# setting that produced the reported results - changing y to a factor
# would switch to classification mode and alter the selected features.
AL_Profile <- rfe(
  x = AL_train[,-ncol(AL_train)],  # drop the trailing type column
  y = as.numeric(as.factor(AL_sample_info$group)),
  sizes = feature_sizes,
  rfeControl = rfeControl(
    functions = caretFuncs,
    method = "cv",
    number = 10
  ),
  method = "svmLinear"
)

optSize <- AL_Profile$optsize
optVariables <- AL_Profile$optVariables
print(optVariables)

# ANL vs Normal (radial kernel)
ANL_sample_info <- coldata%>%
  dplyr::select('group'="type")%>%
  filter(group != 'AL')

ANL_Profile <- rfe(
  x = ANL_train[,-ncol(ANL_train)],  # drop the trailing type column
  y = as.numeric(as.factor(ANL_sample_info$group)),
  sizes = feature_sizes,
  rfeControl = rfeControl(
    functions = caretFuncs,
    method = "cv",
    number = 10
  ),
  method = "svmRadial"
)

optSize <- ANL_Profile$optsize
optVariables <- ANL_Profile$optVariables
print(optVariables)

stopCluster(core)

# Accuracy/CV profile of the AL RFE run
pdf(file = "AL_SVM.pdf", width = 6,height = 4)
plot(AL_Profile, type = c("g", "o"),
     main = "AL vs Normal")
dev.off()

#pdf(file = "ANL_SVM.pdf", width = 6,height = 4)
#plot(ANL_Profile, type = c("g", "o"),
#     main = "ANL vs Normal")
#dev.off()

#-------------------------------------------------------------
#   04 Venn diagram of the three feature-selection outputs
#-------------------------------------------------------------
# Gene lists below are the recorded selections from the runs above
# (LASSO lambda.min / Random Forest importance / SVM-RFE optVariables).
# Regenerate and update these lists if any upstream input changes.

library(VennDiagram)

# AL
gene_list <- list(
  A = c("KIF14", "SVIP", "ADAM19", "FGR", "CYP2J2", "EZH2"),
  B = c("WIF1", "ADAM19", "SVIP", "SNX18", "JAK3","KIF14","FOXM1","CYP2J2","EZH2","FAM20A"),
  C = c("SVIP", "SNX18", "KIF14", "ADAM19", "WIF1", "CYP2J2", "FOXM1","EZH2")
)

# TODO (ANL): add the analogous ANL Venn from the ANL selections above

VennDiagram<-venn.diagram (
    x=gene_list,
    category.names = c("LASSO","Random Forest ","SVM-REF"),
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
    cat.dist = c(0.050, 0.055, 0.065),
    cat.fontfamily = "sans",
    rotation = 1
)

#pdf(file = "AL_Venn.pdf", width = 6,height = 5)
cowplot::plot_grid(VennDiagram)
#dev.off()


#-------------------------------------------------------------
#   05 ROC validation on the independent dataset GSE5667
#-------------------------------------------------------------
# GSE5667 (platform GPL96, Affymetrix HG-U133A): 5 normal, 6 non-lesional
# AD and 6 lesional AD skin biopsies (the series also contains U133B
# arrays, which are not used here). Sample order in the expression
# matrix: 5 Normal, then 6 ANL, then 6 AL (verified against GEO metadata).

library(GEOquery)
library(pROC)
library(ggplot2)
library(ggprism)

# Download with annotation; files cached under data/GEO/
dir.create("./data/GEO", recursive = TRUE, showWarnings = FALSE)
ges5667 <- getGEO("GSE5667", destdir = "./data/GEO", AnnotGPL = TRUE, getGPL = TRUE)

gse5667_exprs <- exprs(ges5667[[1]])%>%
  as.data.frame()

pdata5667 <- pData(ges5667[[1]])
fdata5667 <- fData(ges5667[[1]])

# Probe annotation: keep the first gene symbol of "///"-separated entries
GPL5667 <- fdata5667 %>%
  dplyr::select(ID, `Gene symbol`) %>%
  dplyr::mutate(
    `Gene symbol` = trimws(sub("\\s*///.*", "", `Gene symbol`))
  )

gse5667_exprs <- gse5667_exprs%>%
  rownames_to_column(var = "ID")

ges5667count <- gse5667_exprs %>%
  left_join(GPL5667,by = "ID")

ges5667count <- ges5667count %>%
  dplyr::mutate(
    `Gene symbol` = trimws(`Gene symbol`),
    `Gene symbol` = dplyr::na_if(`Gene symbol`, "")
  )

# Collapse probes to genes (max expression per gene)
gse5667_count <- ges5667count %>%
  dplyr::filter(!is.na(`Gene symbol`)) %>%
  dplyr::group_by(`Gene symbol`) %>%
  dplyr::summarise(
    dplyr::across(where(is.numeric), ~ max(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  column_to_rownames(var = "Gene symbol")

# Group labels derived from sample titles (robust to column reordering);
# equivalent to the verified positional order 5 Normal / 6 ANL / 6 AL
pdata5667 <- pdata5667 %>%
  dplyr::select(geo_accession, title) %>%
  dplyr::mutate(
    type = case_when(
      str_detect(title, "normal_Healthy") ~ "Normal",
      str_detect(title, "nonlesional")    ~ "ANL",
      str_detect(title, "[Ll]esional")    ~ "AL"
    )
  )

## ---- AL panel: Normal (cols 1-5) + lesional AD (cols 12-17) ----
# SVIP is absent from the GPL96 platform annotation (no probe), so the
# AL panel is validated on the remaining four genes.
gse5667_count_AL <- gse5667_count%>%
  dplyr::select(1:5, (ncol(.) - 5):ncol(.))

# Final AL feature genes (three-algorithm intersection, see Venn above)
featureGene <- c("KIF14", "ADAM19", "CYP2J2", "EZH2")

# Response labels in the selected column order (5 Normal, then 6 AL)
group = c(rep("Normal", 5), rep("AL", 6))

dataROC <- as.data.frame(t(gse5667_count_AL))%>%
  dplyr::select(all_of(featureGene))%>%
  mutate(Group = group)

# roc() with a multi-predictor formula returns a named list with one ROC
# object per gene; ggroc() overlays all curves.
# NOTE: levels = c("AL","Normal") designates AL as control / Normal as
# case (direction = "auto" keeps AUC >= 0.5). Keep consistent with the
# published figure if re-running.
roc <- roc(
  Group ~ KIF14 + ADAM19 + CYP2J2 + EZH2,
  data = dataROC,
  percent = FALSE,
  ci = TRUE,
  smooth = FALSE,
  levels = c("AL","Normal")
)

print(roc)

# AUC annotation per gene
auc_labels <- sapply(names(roc), function(featureGene){
  sprintf("%s AUC = %.3f",featureGene, roc[[featureGene]]$auc )
})

subtitle_text <- paste(auc_labels, collapse = "\n")

#pdf(file = "AL_ROC_validation.pdf", width = 6,height =4.5)
ggroc(roc, legacy.axes = TRUE,size =1)+
  geom_segment(aes(x = 0, xend = 1, y = 0,yend = 1),color= "#D3D3D3",linetype = 1,
               linewidth = 0.4)+
  ggtitle('')+
  ggsci::scale_color_lancet()+
  theme_test()+
  ggprism::theme_prism(border = TRUE)+
  annotate("text", x=0.8, y=0.25,label = subtitle_text)+
  theme(
    axis.title = element_text(face = "plain"),
    axis.text = element_text(face = "plain")
  )
#dev.off()

## ---- ANL panel: Normal (cols 1-5) + non-lesional AD (cols 6-11) ----
gse5667_count_ANL <- gse5667_count%>%
  dplyr::select(1:11)

# Final ANL feature genes
featureGene <- c("B3GAT3","NT5C")

# Response labels in the selected column order (5 Normal, then 6 ANL)
group = c(rep("Normal", 5), rep("ANL", 6))

dataROC <- as.data.frame(t(gse5667_count_ANL))%>%
  dplyr::select(all_of(featureGene))%>%
  mutate(Group = group)

roc <- roc(
  Group ~ B3GAT3 + NT5C,
  data = dataROC,
  percent = FALSE,
  ci = TRUE,
  smooth = FALSE,
  levels = c("ANL","Normal")
)

print(roc)

auc_labels <- sapply(names(roc), function(featureGene){
  sprintf("%s AUC = %.3f",featureGene, roc[[featureGene]]$auc )
})

subtitle_text <- paste(auc_labels, collapse = "\n")

#pdf(file = "ANL_ROC_validation.pdf", width = 6,height =4.5)
ggroc(roc, legacy.axes = TRUE,size =1)+
  geom_segment(aes(x = 0, xend = 1, y = 0,yend = 1),color= "#D3D3D3",linetype = 1,
               linewidth = 0.4)+
  ggtitle('')+
  ggsci::scale_color_lancet()+
  theme_test()+
  ggprism::theme_prism(border = TRUE)+
  annotate("text", x=0.8, y=0.25,label = subtitle_text)+
  theme(
    axis.title = element_text(face = "plain"),
    axis.text = element_text(face = "plain")
  )
#dev.off()
