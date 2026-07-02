
#-------------------------
#   01 LASSO
#-------------------------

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
  
  set.seed(seed)
  
  cat(paste0("正在准备 ", target_type, " 训练数据...\n"))
  
  # 筛选目标类型的基因
  if (target_type == "AL") {
    target_genes <- AL_genecard[[symbol_col]]
  } else if (target_type == "ANL") {
    target_genes <- ANL_genecard[[symbol_col]]
  } else {
    stop("target_type 必须是 'AL' 或 'ANL'")
  }

  train_data <- as.data.frame(t(count_data)) %>%
    dplyr::select(all_of(target_genes)) %>%
    rownames_to_column(var = 'geo_accession') %>%
    left_join(metadata, by = 'geo_accession') %>%
    dplyr::select(-batch) %>%
    column_to_rownames(var = 'geo_accession') %>%
    filter(type != cut_type)  # 移除测试类型
  
  save_file <- paste0(target_type, "_train.qs")
  qsave(train_data, file = save_file)
  cat(paste0("训练数据已保存至: ", save_file, "\n"))
  

  x <- as.matrix(train_data[, -ncol(train_data)])
  y <- ifelse(train_data$type == positive_label, 1, 0)
  
  cat(paste0("样本分布: Normal (", sum(y == 1), "), ", 
             negative_label, " (", sum(y == 0), ")\n"))

  cat("正在拟合LASSO模型...\n")
  fit <- glmnet(x = x, 
                y = y, 
                family = "binomial", 
                alpha = 1)
  
  cat("正在进行交叉验证...\n")
  cvfit <- cv.glmnet(x = x, 
                     y = y, 
                     nfolds = nfolds,
                     family = "binomial",
                     type.measure = 'class',
                     alpha = 1)
  
  lambda_min <- cvfit$lambda.min
  lambda_1se <- cvfit$lambda.1se
  
  cat(paste0("最优lambda (min): ", round(lambda_min, 5), "\n"))
  cat(paste0("1个标准误lambda (1se): ", round(lambda_1se, 5), "\n"))
  
  # 使用lambda.min选择基因
  coef_min <- coef(fit, s = lambda_min)
  selected_genes <- row.names(coef_min)[which(coef_min != 0)]
  selected_genes <- selected_genes[-1]  # 移除截距项
  
  # 使用lambda.1se选择基因（更稀疏）
  coef_1se <- coef(fit, s = lambda_1se)
  selected_genes_sparse <- row.names(coef_1se)[which(coef_1se != 0)]
  selected_genes_sparse <- selected_genes_sparse[-1]
  
  cat(paste0("使用lambda.min选择的基因数: ", length(selected_genes), "\n"))
  cat(paste0("使用lambda.1se选择的基因数: ", length(selected_genes_sparse), "\n"))
  
  # 绘制交叉验证曲线
  plot_file <- paste0(target_type, "_cv_plot.png")
  png(plot_file, width = 800, height = 600)
  plot(cvfit)
  dev.off()
  cat(paste0("交叉验证图已保存至: ", plot_file, "\n"))
  
  # 返回结果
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

# AL
AL_LASSO <- run_lasso_selection(count_data = count_combat,
                                target_type = "AL",cut_type = "ANL",
                                metadata = coldata)

# ANL
ANL_LASSO <- run_lasso_selection(count_data = count_combat,
                                 target_type = "ANL",
                                 cut_type = "AL",
                                 metadata = coldata)
    
#-------------------------
#   02 RF
#-------------------------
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
  
  sample_info <- metadata %>%
    dplyr::select('group' = "type") %>%
    rownames_to_column(var = 'sample') %>%
    filter(group != cut_type) 
  
  sample_info[, c('sample', 'group')] <- lapply(
    sample_info[, c('sample', 'group')], 
    as.factor
  )
  
  # 确保样本顺序一致
  common_samples <- intersect(rownames(train_data), sample_info$sample)
  train_data <- train_data[common_samples, ]
  sample_info <- sample_info[match(common_samples, sample_info$sample), ]
  
  # 获取响应变量
  group <- as.factor(sample_info$group)
  
  cat(paste0("Sample size: ", nrow(train_data), "\n"))
  cat(paste0("Class distribution:\n"))
  print(table(group))
  
  # 2. 训练随机森林模型
  cat("Training Random Forest model...\n")
  
  # 移除最后一列（如果是类型列）
  if (colnames(train_data)[ncol(train_data)] == "type") {
    x_data <- train_data[, -ncol(train_data)]
  } else {
    x_data <- train_data
  }
  
  # 训练模型
  rf_model <- randomForest(
    x = x_data,
    y = group,
    ntree = ntree,
    importance = TRUE,
    proximity = TRUE,
    keep.forest = TRUE
  )
  
  # 3. 提取重要性数据
  cat("Extracting feature importance...\n")
  
  imp_matrix <- importance(rf_model)
  
  importance_data <- data.frame(
    Gene = rownames(imp_matrix),
    MeanDecreaseAccuracy = imp_matrix[, "MeanDecreaseAccuracy"],
    MeanDecreaseGini = imp_matrix[, "MeanDecreaseGini"],
    row.names = NULL
  ) %>%
    arrange(desc(MeanDecreaseAccuracy))
  
  # 4. 模型性能评估
  cat("Evaluating model performance...\n")
  
  # 训练集预测
  train_pred <- predict(rf_model, x_data)
  train_confusion <- table(Predicted = train_pred, Actual = group)
  train_accuracy <- sum(diag(train_confusion)) / sum(train_confusion)
  
  # 计算OOB错误率
  oob_error <- rf_model$err.rate[ntree, "OOB"]
  
  # 5. 输出结果
  cat("\nModel Performance Summary:\n")
  cat(paste0("Training Accuracy: ", round(train_accuracy * 100, 2), "%\n"))
  cat(paste0("OOB Error Rate: ", round(oob_error * 100, 2), "%\n"))
  cat(paste0("Number of Trees: ", ntree, "\n"))
  cat(paste0("Number of Features: ", ncol(x_data), "\n"))
  
  # 6. 绘制图形（如果启用）
  if (plot_results) {
    cat("Generating plots...\n")
    
    # 6.1 错误率曲线
    p1 <- plot_error_curve(rf_model, target_type)
    
    # 6.2 变量重要性图
    p2 <- plot_importance(importance_data, target_type, top_n_genes, importance_metric)
    
    # 6.3 混淆矩阵热图
    p3 <- plot_confusion_matrix(train_confusion, target_type)
    
    # 6.4 MDS图（如果数据维度允许）
    if (nrow(rf_model$proximity) < 1000) {
      p4 <- plot_mds(rf_model, group, target_type)
      # 组合图形
      ggsave(file.path(output_dir, paste0(target_type, "_RF_all_plots.png")),
             grid.arrange(p1, p2, p3, p4, ncol = 2),
             width = 16, height = 12, dpi = 300)
    } else {
      # 组合图形（无MDS）
      ggsave(file.path(output_dir, paste0(target_type, "_RF_plots.png")),
             grid.arrange(p1, p2, p3, ncol = 2),
             width = 16, height = 10, dpi = 300)
    }
  }
  
  # 7. 保存结果
  cat("Saving results...\n")
  
  # 保存重要性数据
  write.csv(importance_data, 
            file.path(output_dir, paste0(target_type, "_RF_importance.csv")),
            row.names = FALSE)
  
  # 保存模型摘要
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
  
  # 8. 返回结果列表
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

#' 绘制错误率曲线
plot_error_curve <- function(rf_model, target_type) {
  err_data <- data.frame(
    Trees = 1:nrow(rf_model$err.rate),
    OOB = rf_model$err.rate[, "OOB"]
  )
  
  # 为每个类别添加错误率（如果存在）
  class_cols <- setdiff(colnames(rf_model$err.rate), "OOB")
  if (length(class_cols) > 0) {
    for (class in class_cols) {
      err_data[[class]] <- rf_model$err.rate[, class]
    }
  }
  
  p <- ggplot(err_data, aes(x = Trees)) +
    geom_line(aes(y = OOB, color = "OOB"), size = 1) +
    labs(title = paste0(target_type, " - Random Forest Error Rate"),
         x = "Number of Trees",
         y = "Error Rate",
         color = "Type") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "top")
  
  # 添加类别错误率
  if (length(class_cols) > 0) {
    for (i in seq_along(class_cols)) {
      p <- p + geom_line(aes_string(y = class_cols[i], 
                                     color = shQuote(class_cols[i])), 
                         size = 0.5, alpha = 0.7)
    }
  }
  
  return(p)
}

#' 绘制变量重要性图
plot_importance <- function(importance_data, target_type, top_n = 20, metric = "both") {
  
  # 选择要显示的基因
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
    # 返回组合图形
    return(grid.arrange(p1, p2, ncol = 2))
  } else if (metric == "accuracy") {
    return(p1)
  } else {
    return(p2)
  }
}

#' 绘制混淆矩阵热图
plot_confusion_matrix <- function(conf_matrix, target_type) {
  conf_df <- as.data.frame(as.table(conf_matrix))
  colnames(conf_df) <- c("Predicted", "Actual", "Count")
  
  # 计算百分比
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

#' 绘制MDS图
plot_mds <- function(rf_model, groups, target_type) {
  # 计算MDS
  mds_data <- cmdscale(1 - rf_model$proximity, eig = TRUE, k = 2)
  mds_points <- as.data.frame(mds_data$points)
  colnames(mds_points) <- c("Dim1", "Dim2")
  mds_points$Group <- groups
  
  # 计算方差解释比例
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

#-------------------------
#   03 SVM-RFE
#-------------------------

library(e1071)
library(kernlab)
library(caret)
library(ggplot2)
library(BiocParallel)
library(doParallel)

set.seed(2026)

# multicore
core <- makeCluster(60)
registerDoParallel(core)

# feature size
feature_sizes <- c(seq(1,10,by=1))

AL_sample_info <- coldata%>%
  dplyr::select('group'="type")%>%
  rownames_to_column(var='sample')%>%
  filter(group != 'ANL')
  
AL_sample_info[,c('sample','group')] <- lapply(AL_sample_info[,c('sample','group')], as.factor)

# group
group <- as.factor(AL_sample_info$group)

# pre SVM-REF
AL_Profile <- rfe(
  x = AL_train[,-ncol(AL_train)],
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

# ANL
ANL_sample_info <- coldata%>%
  dplyr::select('group'="type")%>%
  rownames_to_column(var='sample')%>%
  filter(group != 'AL')
  
ANL_sample_info[,c('sample','group')] <- lapply(ANL_sample_info[,c('sample','group')], as.factor)

# group
group <- as.factor(ANL_sample_info$group)

ANL_Profile <- rfe(
  x = ANL_train[,-ncol(ANL_train)],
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

#-------------------------
#   04 Veen Plot
#-------------------------

library(VennDiagram)

# AL
gene_list <- list(
  A = c("KIF14", "SVIP", "ADAM19", "FGR", "CYP2J2", "EZH2"),
  B = c("WIF1", "ADAM19", "SVIP", "SNX18", "JAK3","KIF14","FOXM1","CYP2J2","EZH2","FAM20A"),
  C = c("SVIP", "SNX18", "KIF14", "ADAM19", "WIF1", "CYP2J2", "FOXM1","EZH2")
)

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


#-------------------------
#   05 ROC
#-------------------------

library(ggplot2)
library(ggprism)
library(pROC)
library(qs)

#qread(file = "AL_train.qs")

# gene
featureGene <- c("KIF14", "SVIP", "ADAM19", "CYP2J2", "EZH2")
# ANL features: B4GALT1 KRT9 MYC CD55

# ROC data
dataROC <- AL_train%>%
  dplyr::select(all_of(featureGene),Group = type)
  
# ROC
roc_formula <- paste("Group ~",paste(featureGene, collapse = "+")) %>%
  as.formula()

roc <- roc(
  roc_formula,
  data = dataROC,
  percent = F,
  ci = TRUE,
  smooth = F,
  levels = c("Normal","AL")
)

print(roc)

# data
auc_labels <- sapply(names(roc), function(featureGene){
  sprintf("%s AUC = %.3f",featureGene, roc[[featureGene]]$auc )
})

subtitle_text <- paste(auc_labels, collapse = "\n")

#pdf(file = "AL_ROC.pdf", width = 6,height =4.5)
ggroc(roc, legacy.axes = TRUE,size =1)+
  geom_segment(aes(x = 0, xend = 1, y = 0,yend = 1),color= "#D3D3D3",linetype = 1,
               linewidth = 0.4)+
  ggtitle('')+
  ggsci::scale_color_lancet()+
  theme_test()+
  ggprism::theme_prism(border = T)+
  annotate("text", x=0.8, y=0.25,label = subtitle_text)+
  theme(
    axis.title = element_text(face = "plain"),
    axis.text = element_text(face = "plain")
  )