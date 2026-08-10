# ==============================================================================
# T1D 疾病全周期评估流水线 (Diagnostic & Predictive Models 解耦架构)
# 机制: 针对现患与新发队列分别独立执行 -> 并行前向选择 -> OOF 10-Fold 验证
# 输出: 跨层全景 ROC / 跨层 Boxplot / SHAP 蜂群图 / 全套数据表
# ==============================================================================
library(data.table)
library(lightgbm)
library(caret)
library(pROC)
library(ggplot2)
library(dplyr)
library(shapviz)
library(doParallel)
library(foreach)
setwd("D:/00_全力推进课题/01_血浆蛋白+PRS课题/04分层分析/gezi_sig")
cat("🚀 启动 T1D 诊断/预测双轨独立评估与全景绘图流水线...\n")

# ------------------------------------------------------------------------------
# 1. 路径设置与数据读取
# ------------------------------------------------------------------------------
cov_inc_path <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/06_processed_data/03-cleaned/cleaned_T1D.csv"
cov_pre_path <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/06_processed_data/03-Prevalent/processed_prevalent_T1D_cov.csv"
protein_path <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/00_UKBdata/Pr_data/olink_instance_1_imputed_mean_scaled.csv"
shared_protein_path <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/03成稿画图/03现患新发T1D交互项分析/both_Prevalent_Incident.csv"

cat("正在读取海量数据，请稍候...\n")
dt_cov_inc <- fread(cov_inc_path)
dt_cov_pre <- fread(cov_pre_path)
dt_prot <- fread(protein_path)

dt_shared_prot <- fread(shared_protein_path)
candidate_pool <- tolower(dt_shared_prot$Protein) 
valid_proteins <- intersect(candidate_pool, names(dt_prot))

cat(sprintf("✅ 成功锁定 %d 个在双队列共有的核心候选蛋白。\n", length(valid_proteins)))

# ------------------------------------------------------------------------------
# 2. 数据清洗、对齐与合并
# ------------------------------------------------------------------------------
demo_features <- c("Age", "Sex", "TDI", "BMI", "Smoking", "Alcohol")
prs_feature <- "PRS_T1D"
cat_features <- c("Sex", "Smoking", "Alcohol")

prep_cohort <- function(dt, outcome_col) {
  cols_to_keep <- c("FID", outcome_col, prs_feature, demo_features)
  dt_sub <- dt[!is.na(get(outcome_col)) & !is.na(get(prs_feature)), ..cols_to_keep]
  setnames(dt_sub, outcome_col, "target_y")
  
  prot_cols <- c("eid", valid_proteins)
  dt_prot_sub <- dt_prot[, ..prot_cols]
  
  df_merged <- merge(dt_sub, dt_prot_sub, by.x = "FID", by.y = "eid", all = FALSE)
  for (col in cat_features) {
    if (col %in% names(df_merged)) {
      df_merged[[col]] <- as.integer(as.factor(df_merged[[col]])) - 1
    }
  }
  return(df_merged)
}

df_diagnostic <- prep_cohort(dt_cov_pre, "status") 
df_predictive <- prep_cohort(dt_cov_inc, "status")
cat(sprintf("数据清洗完毕！诊断(现患) %d 人，预测(新发) %d 人。\n", nrow(df_diagnostic), nrow(df_predictive)))

# ------------------------------------------------------------------------------
# 3. 注册全局 Windows 并行集群
# ------------------------------------------------------------------------------
num_cores <- parallel::detectCores() - 2
cat(sprintf("\n⚡ 启动并行加速 注册 %d 个独立核心进程...\n", num_cores))
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# ==============================================================================
# 4. 最外层解耦循环: 独立遍历 Diagnostic (现患) 与 Predictive (新发)
# ==============================================================================
task_list <- list("Diagnostic_Prevalent" = df_diagnostic, "Predictive_Incident" = df_predictive)

for (task_name in names(task_list)) {
  current_df <- task_list[[task_name]]
  
  cat(sprintf("\n\n████████████████████████████████████████████████████████████████\n"))
  cat(sprintf("🚀 开始执行核心独立任务: [%s Model]\n", task_name))
  cat(sprintf("████████████████████████████████████████████████████████████████\n"))
  
  stratification_modes <- c(2, 3) 
  for (n_strata in stratification_modes) {
    cat(sprintf("\n>>> 启动 PRS 【%d 分类】 全景评估 <<<\n", n_strata))
    
    quantiles_prs <- quantile(current_df[[prs_feature]], probs = seq(0, 1, length.out = n_strata + 1), na.rm = TRUE)
    labels_strata <- if(n_strata == 2) c('Low', 'High') else c('Low', 'Intermediate', 'High')
    current_df$PRS_Strata <- cut(current_df[[prs_feature]], breaks = quantiles_prs, include.lowest = TRUE, labels = labels_strata)
    
    all_box_data <- list()
    all_roc_data <- list()
    roc_objects  <- list()
    delong_within <- list()
    included_prot_list <- list()
    
    # === 【内层循环：遍历每个风险组】 ===
    for (stratum in labels_strata) {
      cat(sprintf("\n======================================================\n"))
      cat(sprintf(" 正在分析 [%d分类 - %s 风险组]\n", n_strata, stratum))
      cat(sprintf("======================================================\n"))
      
      stratum_df <- current_df[PRS_Strata == stratum]
      if(sum(stratum_df$target_y == 1) < 15) {
        cat(sprintf("⚠️ 警告：正样本太少跳过此层级。\n"))
        included_prot_list[[stratum]] <- data.frame(Task = task_name, Tier = paste0(n_strata, "-Tier"), Strata = stratum, Num_Proteins = 0, Included_Proteins = "Skipped")
        next
      }
      
      # --------------------------------------------------------------------------
      # 阶段 1: 并行前向选择 (寻找 Positive Proteins)
      # --------------------------------------------------------------------------
      cat(" 执行阶段 1: 内部并行前向特征选择...\n")
      eval_cv_auc_parallel <- function(features_to_use, data_df, cat_vars) {
        library(lightgbm)
        X_mat <- apply(as.matrix(data_df[, ..features_to_use]), 2, as.numeric)
        y <- as.numeric(data_df$target_y)
        scale_weight <- ifelse(sum(y == 1) > 0, sum(y == 0) / sum(y == 1), 1.0)
        cats_in_use <- intersect(cat_vars, features_to_use)
        dtrain <- lgb.Dataset(data = X_mat, label = y, categorical_feature = cats_in_use)
        params <- list(objective = "binary", metric = "auc", scale_pos_weight = scale_weight, num_threads = 1, seed = 42, max_depth = 4, min_data_in_leaf = 5, learning_rate = 0.05)
        cv_res <- lgb.cv(params = params, data = dtrain, nrounds = 500, nfold = 10, early_stopping_rounds = 30, verbose = -1, stratified = TRUE)
        return(cv_res$best_score)
      }
      
      base_features <- demo_features
      best_auc <- eval_cv_auc_parallel(base_features, stratum_df, cat_features)
      
      traj_list <- list(data.frame(Step = 0, Added_Protein = "Baseline (Demo)", CV_AUC = best_auc, Gain = 0))
      positive_proteins <- c()
      candidate_proteins <- valid_proteins
      threshold <- 0.001
      step_count <- 1
      
      repeat {
        parallel_results <- foreach(prot = candidate_proteins, .packages = c("data.table", "lightgbm")) %dopar% {
          current_auc <- eval_cv_auc_parallel(c(base_features, positive_proteins, prot), stratum_df, cat_features)
          return(list(protein = prot, auc = current_auc))
        }
        best_candidate <- NULL
        best_candidate_auc <- best_auc
        for (res in parallel_results) {
          if (res$auc > best_candidate_auc) { best_candidate_auc <- res$auc; best_candidate <- res$protein }
        }
        
        if (!is.null(best_candidate) && (best_candidate_auc - best_auc >= threshold)) {
          delta_gain <- best_candidate_auc - best_auc
          positive_proteins <- c(positive_proteins, best_candidate)
          candidate_proteins <- setdiff(candidate_proteins, best_candidate)
          best_auc <- best_candidate_auc
          traj_list[[step_count + 1]] <- data.frame(Step = step_count, Added_Protein = best_candidate, CV_AUC = best_auc, Gain = delta_gain)
          cat(sprintf("  --> 命中增益蛋白 [%s] | CV AUC: %.4f (Gain: +%.4f)\n", best_candidate, best_auc, delta_gain))
          step_count <- step_count + 1
        } else { break }
      }
      fwrite(rbindlist(traj_list), sprintf("%s_Trajectory_%dStrata_%s.csv", task_name, n_strata, stratum), bom = TRUE)
      
      if(length(positive_proteins) == 0) {
        cat(sprintf("⚠️ [%s] 组未筛选出增益 >0.001 的蛋白，跳过后续画图。\n", stratum))
        included_prot_list[[stratum]] <- data.frame(Task = task_name, Tier = paste0(n_strata, "-Tier"), Strata = stratum, Num_Proteins = 0, Included_Proteins = "None")
        next
      }
      
      included_prot_list[[stratum]] <- data.frame(Task = task_name, Tier = paste0(n_strata, "-Tier"), Strata = stratum, Num_Proteins = length(positive_proteins), Included_Proteins = paste(positive_proteins, collapse = ", "))
      
      # 极简模型定义
      features_m1 <- demo_features
      features_m2 <- c(demo_features, positive_proteins) 
      
      # --------------------------------------------------------------------------
      # 阶段 2: 10-Fold OOF 内部严格评估与 SHAP 分析
      # --------------------------------------------------------------------------
      cat(" 执行阶段 2: Out-Of-Fold(OOF) 严格盲测评估与 SHAP 计算...\n")
      
      run_10fold_oof <- function(features_to_use, data_df) {
        X <- apply(as.matrix(data_df[, ..features_to_use]), 2, as.numeric)
        y <- as.numeric(data_df$target_y)
        scale_w <- ifelse(sum(y == 1) > 0, sum(y == 0) / sum(y == 1), 1.0)
        cats_in_use <- intersect(cat_features, features_to_use)
        
        set.seed(2026)
        folds <- createFolds(as.factor(y), k = 10, list = TRUE, returnTrain = FALSE)
        oof_preds <- numeric(nrow(X))
        fold_aucs <- numeric(10)
        params <- list(objective = "binary", metric = "auc", scale_pos_weight = scale_w, num_threads = -1, seed = 42, max_depth = 4, min_data_in_leaf = 5)
        
        for (i in seq_along(folds)) {
          val_idx <- folds[[i]]
          train_idx <- setdiff(seq_len(nrow(X)), val_idx)
          dtrain <- lgb.Dataset(data = X[train_idx, , drop=FALSE], label = y[train_idx], categorical_feature = cats_in_use)
          clf_cv <- lgb.train(params = params, data = dtrain, nrounds = 150, verbose = -1)
          preds <- predict(clf_cv, X[val_idx, , drop=FALSE])
          oof_preds[val_idx] <- preds
          fold_aucs[i] <- as.numeric(roc(y[val_idx], preds, quiet = TRUE, direction = "<")$auc)
        }
        return(list(oof_preds = oof_preds, fold_aucs = fold_aucs))
      }
      
      res_m1 <- run_10fold_oof(features_m1, stratum_df)
      res_m2 <- run_10fold_oof(features_m2, stratum_df)
      
      # 收集 10-Fold AUC 箱线图数据
      all_box_data[[stratum]] <- data.frame(
        Strata = stratum, Fold = 1:10, 
        Model = rep(c("M1 (Demo)", "M2 (Demo+Proteins)"), each = 10), 
        AUC = c(res_m1$fold_aucs, res_m2$fold_aucs)
      )
      
      # OOF ROC 计算与组内检验
      roc_m1 <- roc(stratum_df$target_y, res_m1$oof_preds, quiet = TRUE, ci = TRUE, direction = "<")
      roc_m2 <- roc(stratum_df$target_y, res_m2$oof_preds, quiet = TRUE, ci = TRUE, direction = "<")
      roc_objects[[paste0(stratum, "_M2")]] <- roc_m2
      
      p_within <- roc.test(roc_m1, roc_m2, method="delong", paired=TRUE)$p.value
      delong_within[[stratum]] <- data.frame(Task=task_name, Strata=stratum, Model_A="M1", Model_B="M2", AUC_A=roc_m1$auc, AUC_B=roc_m2$auc, P_Value=p_within)
      
      all_roc_data[[stratum]] <- data.frame(
        Specificity = c(roc_m1$specificities, roc_m2$specificities), Sensitivity = c(roc_m1$sensitivities, roc_m2$sensitivities),
        Model = factor(rep(c("M1 (Demo)", "M2 (Demo+Proteins)"), c(length(roc_m1$specificities), length(roc_m2$specificities))), levels=c("M1 (Demo)", "M2 (Demo+Proteins)")),
        Strata = stratum
      )
      
      # ---------------- 全量数据集提取 SHAP ----------------
      X_full <- apply(as.matrix(stratum_df[, ..features_m2]), 2, as.numeric)
      y_full <- as.numeric(stratum_df$target_y)
      scale_w_full <- ifelse(sum(y_full == 1) > 0, sum(y_full == 0) / sum(y_full == 1), 1.0)
      cats_in_m2 <- intersect(cat_features, features_m2)
      dtrain_full <- lgb.Dataset(data = X_full, label = y_full, categorical_feature = cats_in_m2)
      clf_m2_full <- lgb.train(params = list(objective="binary", metric="auc", scale_pos_weight=scale_w_full, num_threads=-1, seed=42, max_depth=4, min_data_in_leaf=5), data = dtrain_full, nrounds = 150, verbose = -1)
      
      shp <- shapviz(clf_m2_full, X_pred = X_full)
      p_shap <- sv_importance(shp, kind = "beeswarm", max_display = 15) + 
        theme_bw() + labs(title = sprintf("SHAP Values (M2: Demo+Proteins)\n%s - %d-Tier %s PRS", task_name, n_strata, stratum)) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14), axis.text.y = element_text(face = "bold", color = "black"))
      ggsave(sprintf("%s_SHAP_Beeswarm_M2_%dStrata_%s.pdf", task_name, n_strata, stratum), plot = p_shap, width = 8, height = 6)
      
      shap_mat <- shp$S
      colnames(shap_mat) <- paste0(colnames(shap_mat), "_SHAP")
      fwrite(cbind(stratum_df[, .(FID, target_y)], as.data.frame(shap_mat)), sprintf("%s_SHAP_Matrix_M2_%dStrata_%s.csv", task_name, n_strata, stratum), bom=TRUE)
      
    } # ======== 内层循环结束 ========
    
    # ==============================================================================
    # 模块 C: 跨层合并绘图与数据导出 (每种分类方式下执行)
    # ==============================================================================
    if (length(delong_within) == 0) next
    cat(sprintf(" 📈 正在生成 [%s] 任务的跨层合并图表与数据总表...\n", task_name))
    
    # 1. 纳入名单与组内 DeLong 导出
    fwrite(rbindlist(included_prot_list, fill=TRUE), sprintf("%s_Included_Proteins_%dStrata.csv", task_name, n_strata), bom=TRUE)
    fwrite(rbindlist(delong_within), sprintf("%s_WithinGroup_DeLong_%dStrata.csv", task_name, n_strata), bom=TRUE)
    
    # 2. 组间 DeLong (M2 在各组表现对比)
    delong_between <- list()
    combos <- combn(names(roc_objects), 2, simplify = FALSE)
    for(cmb in combos) {
      r1 <- roc_objects[[cmb[1]]]; r2 <- roc_objects[[cmb[2]]]
      p_btw <- roc.test(r1, r2, paired = FALSE)$p.value 
      delong_between[[paste(cmb[1], cmb[2])]] <- data.frame(Task = task_name, Target_Model = "M2 (Demo+Proteins)", Strata_A = gsub("_M2","",cmb[1]), Strata_B = gsub("_M2","",cmb[2]), AUC_A = r1$auc, AUC_B = r2$auc, P_Value = p_btw)
    }
    if(length(delong_between) > 0) fwrite(rbindlist(delong_between), sprintf("%s_BetweenGroup_DeLong_%dStrata.csv", task_name, n_strata), bom=TRUE)
    
    # 3. 跨层合并 Boxplot
    dt_box <- rbindlist(all_box_data)
    dt_box$Strata <- factor(dt_box$Strata, levels = labels_strata)
    fwrite(dt_box, sprintf("%s_Data_Boxplot_%dStrata.csv", task_name, n_strata), bom=TRUE)
    
    p_box <- ggplot(dt_box, aes(x = Strata, y = AUC, fill = Model)) +
      geom_boxplot(alpha = 0.4, outlier.shape = NA, width = 0.6, color = "gray50", position = position_dodge(0.75)) +
      geom_point(aes(color = Model), position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75), size = 2, alpha = 0.8) +
      scale_fill_manual(values = c("M1 (Demo)" = "#A6CEE3", "M2 (Demo+Proteins)" = "#FB9A99")) +
      scale_color_manual(values = c("M1 (Demo)" = "#1F78B4", "M2 (Demo+Proteins)" = "#E31A1C")) +
      theme_bw() + labs(title = sprintf("%s Cohort 10-Fold OOF AUC (%d-Tier)", task_name, n_strata), x = "PRS Strata", y = "Fold AUC") +
      theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold", size = 15), axis.text.x = element_text(face = "bold", size = 13, color = "black"))
    ggsave(sprintf("%s_Combined_Boxplot_%dStrata.pdf", task_name, n_strata), plot = p_box, width = 8, height = 6)
    
    # 4. 跨层合并 ROC (分面显示)
    dt_roc <- rbindlist(all_roc_data)
    dt_roc$Strata <- factor(dt_roc$Strata, levels = labels_strata)
    p_roc <- ggplot(dt_roc, aes(x = 1 - Specificity, y = Sensitivity, color = Model)) +
      geom_line(size = 1.2) + geom_abline(linetype = "dashed", color = "gray50") + facet_wrap(~ Strata, nrow = 1) + 
      scale_color_manual(values = c("M1 (Demo)" = "gray50", "M2 (Demo+Proteins)" = "#E64B35")) + theme_bw() +
      labs(title = sprintf("%s Cohort OOF ROC Across Strata (%d-Tier)", task_name, n_strata), x = "1 - Specificity", y = "Sensitivity") +
      theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold", size = 15), strip.text = element_text(face = "bold", size = 12, color = "white"), strip.background = element_rect(fill = "#333333"))
    ggsave(sprintf("%s_Combined_ROC_%dStrata.pdf", task_name, n_strata), plot = p_roc, width = 4 * n_strata, height = 5)
    
  } # ======== 结束分类策略循环 ========
} # ======== 结束 Task 循环 ========

stopCluster(cl)
cat("\n🎉 ======================================================\n")
cat("极简双轨诊断与预测流水线全量合并大圆满结束！\n")
cat("====================================================== 🎉\n")