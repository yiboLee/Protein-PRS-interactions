# --- 脚本开始 ---
suppressPackageStartupMessages({library(data.table);library(survival)}) # survival 包在这个逻辑回归版本中不再需要，但保留以防万一
library(dplyr) # for mutate, %>%
library(tidyr) # for unnest, drop_na
library(data.table)
# --- 配置 ---
# ------------------------------------------------------------
# !!! 重要配置，请根据你的实际情况修改 !!!
# ------------------------------------------------------------

# 存放所有 outcome 文件的目录
outcome_files_dir <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/06_processed_data/03-Prevalent"
outcome_files_dir <- "/gpfs/hpc/home/lijc/liyb/work/01PRS_Pr/01outcome_expo_cov/Prevalent_data/"
# 统一的蛋白文件路径
f_proteo  <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/00_UKBdata/Pr_data/olink_instance_1_imputed_mean.csv"
f_proteo  <- "/gpfs/hpc/home/lijc/liyb/work/01PRS_Pr/01outcome_expo_cov/Protein_data/olink_instance_1_imputed_mean.csv"
# 输出目录
out_dir_base <- "D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/06_processed_data/03-Prevalent/results_logistic"

out_dir_base <- "/gpfs/hpc/home/lijc/liyb/work/01PRS_Pr/01outcome_expo_cov/Prevalent_data//results_logistic"
dir.create(out_dir_base, showWarnings=FALSE, recursive=TRUE)

# ------------------------------------------------------------
# 自动配置：根据文件列表生成 disease_configs
# ------------------------------------------------------------

# 获取所有 .csv outcome 文件
# 你的文件名是 "processed_prevalent_AD_cov.csv"，所以匹配这个模式
all_outcome_files <- list.files(outcome_files_dir, pattern = "^processed_prevalent_.*_cov\\.csv$", full.names = FALSE)

# 检查是否有文件找到
if (length(all_outcome_files) == 0) {
  stop("Error: No outcome files found in the specified directory: ", outcome_files_dir,
       "\nEnsure files match the pattern 'processed_prevalent_DISEASENAME_cov.csv'")
}

# 生成 disease_configs 列表
disease_configs <- lapply(all_outcome_files, function(fname) {
  # 从文件名中提取疾病名称，例如 "processed_prevalent_AD_cov.csv" -> "AD"
  disease_name <- sub("^processed_prevalent_(.+?)_cov\\.csv$", "\\1", fname)
  # 假设 PRS 名称与疾病名称对应，例如 "AD" -> "PRS_AD"
  prs_name <- paste0("PRS_", disease_name)
  list(disease_name = disease_name, outcome_file = fname, prs_name = prs_name)
})

# ------------------------------------------------------------
# 预设参数
# ------------------------------------------------------------

# 预期的蛋白总数 (除去 eid/FID 列)
# 你的 str(protein) 显示 2921 列，减去 1 (eid) = 2920
N_PROTEINS <- 2920

# 预期的疾病数量 (从 disease_configs 自动计算)
N_DISEASES <- length(disease_configs)

# 总的检验次数 = N_PROTEINS * N_DISEASES * 3 (Protein main, PRS main, Interaction)
# 用于 Bonferroni 校正的保守阈值
N_TESTS_TOTAL <- N_PROTEINS * N_DISEASES * 3
thr_bonferroni <- 0.05 / N_TESTS_TOTAL
cat("Total number of diseases to process:", N_DISEASES, "\n")
cat("Estimated total number of tests for Bonferroni correction:", N_TESTS_TOTAL, "\n")
cat("Bonferroni significance threshold:", thr_bonferroni, "\n")

# ------------------------------------------------------------
# !!! 协变量和因子变量配置 !!!
# ------------------------------------------------------------

# 基础协变量列表 (确保这些列在你的 outcome 文件中存在且名称一致)
# 我根据你提供的 outcome 文件结构推测了这些，请仔细检查并修改
# 注意：PRS 变量会在每个疾病的处理中动态加入到协变量列表
covars_base <- c("Age", "Sex", "Ethnicity", "TDI", "Fasting_time", "BMI", "Smoking", "Alcohol", "Time_blood_sample_collected",
                 "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "PC7", "PC8", "PC9", "PC10")

# 因子变量列表 (需要被转换为因子类型)
# 我根据你提供的 outcome 文件结构推测了这些，请仔细检查并修改
cat_vars <- c("Sex", "Ethnicity", "Smoking", "Alcohol", "Time_blood_sample_collected")

# ------------------------------------------------------------
# !!! FID/EID 列名匹配配置 !!!
# ------------------------------------------------------------

# outcome 文件中用于匹配的 ID 列名
outcome_id_col <- "FID"

# protein 文件中用于匹配的 ID 列名
protein_id_col <- "eid"

# ------------------------------------------------------------
# 辅助函数
# ------------------------------------------------------------

# 查找系数索引的函数 (需要适配逻辑回归的项名)
# 逻辑回归项名格式:
# - 连续变量: "Variable"
# - 因子变量: "VariableLevel" (e.g., "Sex1" or "Sex.1")
# - 交互项: "Variable1:Variable2Level" or "Variable1Level:Variable2"
get_idx_logistic <- function(rn, pats) {
  for (p in pats) {
    # 尝试精确匹配 term name
    w <- which(rn == p)
    if (length(w)) {
      return(w[1])
    }
    # 尝试匹配，允许 term name 前后有其他字符（例如交互项 "Variable:PRS"）
    w_grepl <- which(grepl(p, rn, perl = TRUE))
    if (length(w_grepl)) {
      return(w_grepl[1])
    }
  }
  integer(0) # 如果没有找到，返回空整数向量
}

# 拟合单个模型的函数
fit_one_logistic <- function(dt_subset, protein_name, prs_name, outcome_var, covars_full, factor_vars_info) {
  # 构建模型公式
  # format: status ~ protein + PRS + protein:PRS + cov1 + cov2 + ...
  # 使用反引号 ` ` 包裹可能包含特殊字符的变量名，例如蛋白名称
  # 确保 protein_name 在这里不包含反引号，函数内部会添加
  fstr_components <- c(
    paste0("`", protein_name, "`"), # 蛋白变量
    prs_name,                       # PRS 变量
    paste0("`", protein_name, "`:", prs_name) # 交互项: protein:PRS
  )
  
  # 添加协变量
  fstr_components <- c(fstr_components, covars_full)
  fstr <- paste0(outcome_var, " ~ ", paste(fstr_components, collapse = " + "))
  
  # 尝试拟合 glm 模型
  fit <- try(
    glm(as.formula(fstr), data = dt_subset, family = binomial(link = "logit"), na.action = na.omit),
    silent = TRUE
  )
  
  if (inherits(fit, "try-error")) {
    cat("  Error fitting model for protein", protein_name, "in disease (PRS:", prs_name, "):", as.character(fit)[1], "\n")
    # 构建一个包含错误信息的空结果表
    return(data.table(protein = protein_name, prs_col = prs_name, n = nrow(dt_subset), events = NA_integer_,
                      p_protein = NA_real_, OR_protein = NA_real_, OR_protein_L = NA_real_, OR_protein_U = NA_real_,
                      p_prs = NA_real_, OR_prs = NA_real_, OR_prs_L = NA_real_, OR_prs_U = NA_real_,
                      p_interaction = NA_real_, OR_interaction = NA_real_, OR_interaction_L = NA_real_, OR_interaction_U = NA_real_,
                      error_message = as.character(fit)[1])) # 记录错误信息
  }
  
  sm <- summary(fit)
  coef_table <- as.data.table(sm$coefficients, keep.rownames = TRUE)
  setnames(coef_table, c("term", "estimate", "std_error", "z_value", "p_value"))
  
  # --- 查找系数 ---
  # 蛋白主效应 (例如 "`a1bg`")
  idx_protein <- get_idx_logistic(coef_table$term, c(paste0("^`?", protein_name, "`?$")))
  
  # PRS 主效应 (例如 "PRS_AD")
  idx_prs <- get_idx_logistic(coef_table$term, c(paste0("^", prs_name, "$")))
  
  # 交互效应 (例如 "PRS_AD:`a1bg`" 或 "`a1bg`:PRS_AD")
  # 考虑 PRS:Protein 和 Protein:PRS 的顺序
  idx_int <- get_idx_logistic(coef_table$term,
                              c(paste0("^", prs_name, ":`?", protein_name, "`?$"),
                                paste0("^`?", protein_name, "`?:", prs_name, "$")))
  
  # --- 提取结果 ---
  # 辅助函数，安全地提取 OR 和 CI
  extract_or_ci <- function(idx, coef_dt) {
    if (length(idx) > 0 && !is.na(idx)) {
      est <- coef_dt[idx, estimate]
      se <- coef_dt[idx, std_error]
      if (!is.na(est) && !is.na(se)) {
        or <- exp(est)
        or_l <- exp(est - 1.96 * se)
        or_u <- exp(est + 1.96 * se)
        return(list(p = coef_dt[idx, p_value], OR = or, OR_L = or_l, OR_U = or_u))
      }
    }
    return(list(p = NA_real_, OR = NA_real_, OR_L = NA_real_, OR_U = NA_real_))
  }
  
  res_protein <- extract_or_ci(idx_protein, coef_table)
  res_prs <- extract_or_ci(idx_prs, coef_table)
  res_interaction <- extract_or_ci(idx_int, coef_table)
  
  data.table(protein = protein_name,
             prs_col = prs_name,
             n = nrow(dt_subset),
             events = sum(dt_subset[[outcome_var]], na.rm = TRUE), # Sum of 'status' for logistic
             p_protein = res_protein$p, OR_protein = res_protein$OR, OR_protein_L = res_protein$OR_L, OR_protein_U = res_protein$OR_U,
             p_prs = res_prs$p, OR_prs = res_prs$OR, OR_prs_L = res_prs$OR_L, OR_prs_U = res_prs$OR_U,
             p_interaction = res_interaction$p, OR_interaction = res_interaction$OR, OR_interaction_L = res_interaction$OR_L, OR_interaction_U = res_interaction$OR_U)
}


# --- 主循环 ---
all_results_list <- list()

# 预读取一次蛋白数据，因为它是所有疾病共用的
cat("Reading protein data from:", f_proteo, "\n")
dt_proteo_all <- fread(f_proteo)

# 检查 protein ID 列名是否存在
if (!protein_id_col %in% names(dt_proteo_all)) {
  stop("Error: Protein ID column '", protein_id_col, "' not found in protein data. Please check 'protein_id_col' setting.")
}

# 检查蛋白列的总数是否符合预期
# 假设第一列是 ID，其余是蛋白
if (ncol(dt_proteo_all) != N_PROTEINS + 1) {
  cat("Warning: Number of columns in protein data (", ncol(dt_proteo_all), ") does not match expected (", N_PROTEINS + 1, "). Please check N_PROTEINS setting.\n")
}


# 循环处理每个疾病的 outcome 文件
for (config in disease_configs) {
  disease_name <- config$disease_name
  outcome_file <- config$outcome_file
  prs_name <- config$prs_name
  outcome_file_path <- file.path(outcome_files_dir, outcome_file)
  out_dir_current_disease <- file.path(out_dir_base, paste0("results_", disease_name))
  dir.create(out_dir_current_disease, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n--- Processing Disease:", disease_name, " (Outcome File:", outcome_file, ", PRS:", prs_name, ") ---\n")
  
  # --- 读取疾病数据 ---
  cat("Reading outcome data from:", outcome_file_path, "\n")
  dt_outcome <- fread(outcome_file_path)
  
  # 检查 outcome ID 列名是否存在
  if (!outcome_id_col %in% names(dt_outcome)) {
    cat("Error: Outcome ID column '", outcome_id_col, "' not found in outcome data for disease", disease_name, ". Skipping.\n")
    next
  }
  
  # --- 合并数据 ---
  # !!! 关键：处理 FID/EID 列名不一致的问题 !!!
  dt_proteo_current <- copy(dt_proteo_all)
  setnames(dt_proteo_current, protein_id_col, outcome_id_col) # 重命名 protein 文件的 ID 列名以匹配 outcome 文件
  
  # 使用 all=FALSE 确保只保留两个数据集中都存在的 FID (内连接)
  dt <- merge(dt_outcome, dt_proteo_current, by = outcome_id_col, all = FALSE)
  
  if (nrow(dt) == 0) {
    cat("  No common FID found between outcome and protein data for disease", disease_name, ". Skipping this disease.\n")
    next
  }
  cat("  Successfully merged outcome and protein data. Total rows after merge:", nrow(dt), "\n")
  
  # 保存合并后的数据 (可选)
  fwrite(dt, file.path(out_dir_current_disease, paste0("merged_", disease_name, "_proteins.csv")))
  
  # --- 数据预处理 ---
  cat("  Performing data preprocessing...\n")
  
  # 因子变量转换
  for (v in cat_vars) {
    if (v %in% names(dt)) {
      # 检查是否是数值型，如果是，则转换为因子
      if (is.numeric(dt[[v]])) {
        dt[[v]] <- as.factor(dt[[v]])
        cat("    Converted column '", v, "' to factor.\n", sep="")
      } else if (!is.factor(dt[[v]])) {
        # 如果不是数值型且不是因子，也尝试转换为因子 (以防万一)
        dt[[v]] <- as.factor(dt[[v]])
        cat("    Converted column '", v, "' to factor (was not numeric/factor).\n", sep="")
      }
    } else {
      cat("  Warning: Factor variable '", v, "' not found in outcome data for disease", disease_name, ". Skipping conversion.\n", sep="")
    }
  }
  
  # 定义当前疾病的所有协变量（基础协变量 + 当前疾病的 PRS）
  covars_current_disease <- c(covars_base, prs_name)
  
  # 确保所有协变量都存在于数据中
  covars_present <- covars_current_disease[covars_current_disease %in% names(dt)]
  if (length(covars_present) < length(covars_current_disease)) {
    missing_covars <- setdiff(covars_current_disease, covars_present)
    cat("  Warning: Missing covariates:", paste(missing_covars, collapse = ", "), "for disease", disease_name, ". These will be excluded from the model.\n")
  }
  covars_for_model <- covars_present # 使用实际存在的协变量
  cat("  Covariates used in the model:", paste(covars_for_model, collapse = ", "), "\n")
  
  # 确定目标变量 (status) 和 PRS 变量
  outcome_var <- "status"
  if (!outcome_var %in% names(dt)) {
    cat("  Error: Outcome variable '", outcome_var, "' not found for disease", disease_name, ". Skipping.\n")
    next
  }
  if (!prs_name %in% names(dt)) {
    cat("  Error: PRS variable '", prs_name, "' not found for disease", disease_name, ". Skipping.\n")
    next
  }
  
  # --- 精确识别蛋白列 ---
  # 排除 ID 列, outcome_var, follow_up, 以及所有协变量
  # 并且只选择数值型列作为蛋白
  cols_to_exclude <- c(outcome_id_col, outcome_var, "follow_up", covars_for_model)
  potential_protein_cols <- setdiff(names(dt), cols_to_exclude)
  
  # 再次检查 `potential_protein_cols` 中是否包含了非数值型的列，如果包含则移除
  # 这一步是为了避免像 "Ethnicity" 这样被转换为 factor 的变量被误选
  protein_cols <- character(0)
  for (col in potential_protein_cols) {
    # 只有当列是数值型 (numeric, integer) 并且不是前面排除的任何列时，才被认为是蛋白
    if (is.numeric(dt[[col]])) {
      protein_cols <- c(protein_cols, col)
    } else {
      cat("  Note: Excluding non-numeric column '", col, "' from potential protein list.\n", sep="")
    }
  }
  
  if (length(protein_cols) == 0) {
    cat("  No numeric protein columns found for disease", disease_name, ". Skipping.\n")
    next
  }
  cat("  Found", length(protein_cols), "numeric protein columns to analyze.\n")
  
  # --- 准备 fit_one_logistic 函数所需信息 ---
  # 因子变量及其可能的水平（用于 get_idx_logistic）
  # 确保只包含当前数据集中存在的因子变量
  factor_vars_levels_info <- list()
  for (v in cat_vars) {
    if (v %in% names(dt) && is.factor(dt[[v]])) {
      factor_vars_levels_info[[v]] <- levels(dt[[v]])
    }
  }
  
  # --- 批量执行回归 ---
  # 使用 lapply 嵌套 fit_one_logistic 函数
  # 传入 factor_vars_levels_info 以便 get_idx_logistic 函数能更好地处理因子变量项名
  # 这里的 `dt` 包含了所有需要的数据
  results_list <- lapply(protein_cols, function(p) {
    fit_one_logistic(dt, p, prs_name, outcome_var, covars_for_model, factor_vars_levels_info)
  })
  
  # 合并所有结果
  res_disease <- rbindlist(results_list, fill = TRUE)
  res_disease[, disease := disease_name] # 添加疾病名称列
  
  # --- 多重检验校正 ---
  # 使用预先计算的 Bonferroni 阈值
  cat("  Applying Bonferroni correction using threshold:", thr_bonferroni, "\n")
  res_disease[, sig_protein := !is.na(p_protein) & p_protein < thr_bonferroni]
  res_disease[, sig_prs := !is.na(p_prs) & p_prs < thr_bonferroni]
  res_disease[, sig_interaction := !is.na(p_interaction) & p_interaction < thr_bonferroni]
  
  # --- 保存结果 ---
  fwrite(res_disease, file.path(out_dir_current_disease, paste0("logistic_PRSxProtein_all_results_", disease_name, ".csv")))
  
  # 保存显著结果
  # 确保列名在保存时是正确的
  res_sig_disease <- res_disease[sig_protein | sig_prs | sig_interaction, .(protein, prs_col, disease, n, events,
                                                                            p_protein, OR_protein, OR_protein_L, OR_protein_U,
                                                                            p_prs, OR_prs, OR_prs_L, OR_prs_U,
                                                                            p_interaction, OR_interaction, OR_interaction_L, OR_interaction_U,
                                                                            sig_protein, sig_prs, sig_interaction)]
  fwrite(res_sig_disease, file.path(out_dir_current_disease, paste0("logistic_PRSxProtein_significant_results_", disease_name, ".csv")))
  
  # 添加当前疾病的结果到总列表中
  all_results_list[[disease_name]] <- res_disease
  
} # End of disease loop

# --- 合并所有疾病的结果 ---
cat("\n--- Combining results from all diseases ---\n")
final_results_all_diseases <- rbindlist(all_results_list, fill = TRUE)

# 保存所有疾病的汇总结果
fwrite(final_results_all_diseases, file.path(out_dir_base, "logistic_PRSxProtein_all_diseases_combined.csv"))

cat("\n--- Logistic Regression Analysis Completed ---\n")
cat("All results for each disease are saved in:", out_dir_base, "\n")
cat("Combined results for all diseases are saved in:", file.path(out_dir_base, "logistic_PRSxProtein_all_diseases_combined.csv"), "\n")