# 加载必要的包
library(survival) # 用于Cox回归
library(tidyverse) # 用于数据处理和可视化
library(data.table) # 用于高效数据处理
library(broom) # 用于整理模型结果
library(qvalue) # 用于FDR校正
library(foreach) # 用于并行计算
library(doParallel) # 用于并行计算
library(ggpubr) # 用于美化图形
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("qvalue")
# 设置工作路径
setwd("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/outcome/05_summarydata/enhanced_white_followup_data")

# 读取蛋白数据
protein_data <- fread("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/00_UKBdata/Pr_data/proteomics_data_imputed_k10_scaled.csv") # 请替换为实际路径
setnames(protein_data, "eid", "FID") # 将eid重命名为FID以便合并

# 获取所有疾病文件列表
setwd("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/outcome/06_processed_data/cleaned")
# 获取所有疾病文件名
disease_files <- dir(pattern = "^cleaned_.*\\.csv$")
disease_names <- gsub("^cleaned_(.*)\\.csv$", "\\1", disease_files)


# 创建结果存储目录
if(!dir.exists("interaction_results")) dir.create("interaction_results")
if(!dir.exists("interaction_plots")) dir.create("interaction_plots")

# 设置并行计算
num_cores <- detectCores() - 2 # 保留2个核心给系统
cl <- makeCluster(num_cores)
registerDoParallel(cl)

foreach(i = 1:length(disease_files), .packages = c("survival", "tidyverse", "data.table", "broom", "qvalue", "ggpubr")) %dopar% {
  
  # 获取当前疾病文件名和名称
  disease_file <- disease_files[i]
  disease_name <- gsub("enhanced_|_white_followup_data\\.csv", "", disease_file)
  
  # 读取疾病数据
  disease_data <- fread(disease_file)
  
  # 合并疾病数据和蛋白数据
  merged_data <- merge(disease_data, protein_data, by = "FID", all.x = TRUE)
  
  # 获取PRS列名（假设格式为PRS_疾病缩写）
  prs_col <- paste0("PRS_", disease_name)
  
  # 检查PRS列是否存在
  if(!prs_col %in% names(merged_data)) {
    return(paste("Skipped", disease_name, ": PRS column not found"))
  }
  
  # 获取所有蛋白列名（排除非蛋白列）
  protein_cols <- setdiff(names(protein_data), c("FID", "V1"))
  
  # 创建空数据框存储结果
  results <- data.frame(
    protein = character(),
    beta_interaction = numeric(),
    se_interaction = numeric(),
    z_interaction = numeric(),
    p_interaction = numeric(),
    stringsAsFactors = FALSE
  )
  
  # 循环遍历所有蛋白
  for (protein in protein_cols) {
    # 检查蛋白列是否有足够非缺失值
    if (sum(!is.na(merged_data[[protein]])) < 100) next # 跳过缺失值太多的蛋白
    
    # 构建模型公式
    formula <- as.formula(paste(
      "Surv(follow_up, status) ~", protein, "+", prs_col, "+", protein, ":", prs_col, "+",
      "Age + Sex + TDI + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +",
      "Fasting_time + Time_blood_collected_season + BMI + Smoking + Alcohol"
    ))
    
    # 拟合Cox模型
    model <- tryCatch(
      coxph(formula, data = merged_data),
      error = function(e) NULL
    )
    
    # 如果模型拟合成功，提取交互项结果
    if (!is.null(model)) {
      # 获取模型摘要
      model_summary <- summary(model)
      
      # 提取交互项的结果
      interaction_term <- paste0(protein, ":", prs_col)
      if (interaction_term %in% rownames(model_summary$coefficients)) {
        interaction_result <- model_summary$coefficients[interaction_term, ]
        
        # 将结果添加到数据框
        results <- rbind(results, data.frame(
          protein = protein,
          beta_interaction = interaction_result["coef"],
          se_interaction = interaction_result["se(coef)"],
          z_interaction = interaction_result["z"],
          p_interaction = interaction_result["Pr(>|z|)"],
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  # 多重检验校正
  if (nrow(results) > 0) {
    results$p_adj_bonferroni <- p.adjust(results$p_interaction, method = "bonferroni")
    results$p_adj_fdr <- p.adjust(results$p_interaction, method = "fdr")
    
    # 使用更稳健的方法计算qvalue
    results$qvalue <- NA
    valid_p <- results$p_interaction[!is.na(results$p_interaction) & results$p_interaction > 0 & results$p_interaction <= 1]
    
    if(length(valid_p) > 10) { # 确保有足够的p值进行计算
      tryCatch({
        # 使用更稳健的pi0估计方法
        qobj <- qvalue(p = valid_p, lambda = seq(0.05, 0.95, 0.05), pi0.method = "bootstrap")
        # 将q值匹配回原结果
        results$qvalue[!is.na(results$p_interaction) & results$p_interaction > 0 & results$p_interaction <= 1] <- qobj$qvalues
      }, error = function(e) {
        message("Qvalue calculation failed for ", disease_name, ": ", e$message)
        # 如果qvalue失败，使用常规FDR
        results$qvalue[!is.na(results$p_interaction)] <- p.adjust(results$p_interaction[!is.na(results$p_interaction)], method = "fdr")
      })
    } else {
      # 如果p值太少，直接使用常规FDR
      results$qvalue <- results$p_adj_fdr
    }
    
    # 按p值排序结果
    results <- results[order(results$p_interaction), ]
    
    # 保存结果
    result_file <- paste0("interaction_results/", disease_name, "_interaction_results.csv")
    write.csv(results, result_file, row.names = FALSE)
    
    # 可视化最显著的交互作用（如果有显著结果）
    if (min(results$p_adj_fdr, na.rm = TRUE) < 0.1) {
      # 选择最显著的蛋白
      top_protein <- results$protein[1]
      
      # 准备可视化数据
      plot_data <- merged_data %>%
        select(follow_up, status, all_of(prs_col), all_of(top_protein), 
               Age, Sex, TDI, PC1:PC10, Fasting_time, Time_blood_collected_season, 
               BMI, Smoking, Alcohol) %>%
        na.omit()
      
      # 检查数据是否足够
      if(nrow(plot_data) > 100) {
        plot_data <- plot_data %>%
          mutate(PRS_group = cut(.data[[prs_col]], 
                                 breaks = quantile(.data[[prs_col]], probs = c(0, 0.33, 0.66, 1), na.rm = TRUE),
                                 labels = c("Low", "Medium", "High"),
                                 include.lowest = TRUE))
        
        # 拟合模型用于预测
        formula_plot <- as.formula(paste(
          "Surv(follow_up, status) ~", top_protein, "+ PRS_group +", top_protein, ":PRS_group +",
          "Age + Sex + TDI + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 +",
          "Fasting_time + Time_blood_collected_season + BMI + Smoking + Alcohol"
        ))
        
        model_plot <- tryCatch(
          coxph(formula_plot, data = plot_data),
          error = function(e) NULL
        )
        
        if(!is.null(model_plot)) {
          # 创建预测数据框
          pred_data <- expand.grid(
            protein_level = seq(min(plot_data[[top_protein]], na.rm = TRUE), 
                                max(plot_data[[top_protein]], na.rm = TRUE), 
                                length.out = 100),
            PRS_group = c("Low", "Medium", "High")
          )
          
          # 添加协变量（设置为均值或参考类别）
          covariates <- data.frame(
            Age = mean(plot_data$Age, na.rm = TRUE),
            Sex = factor(0, levels = c(0, 1)),
            TDI = mean(plot_data$TDI, na.rm = TRUE),
            PC1 = mean(plot_data$PC1, na.rm = TRUE),
            PC2 = mean(plot_data$PC2, na.rm = TRUE),
            PC3 = mean(plot_data$PC3, na.rm = TRUE),
            PC4 = mean(plot_data$PC4, na.rm = TRUE),
            PC5 = mean(plot_data$PC5, na.rm = TRUE),
            PC6 = mean(plot_data$PC6, na.rm = TRUE),
            PC7 = mean(plot_data$PC7, na.rm = TRUE),
            PC8 = mean(plot_data$PC8, na.rm = TRUE),
            PC9 = mean(plot_data$PC9, na.rm = TRUE),
            PC10 = mean(plot_data$PC10, na.rm = TRUE),
            Fasting_time = mean(plot_data$Fasting_time, na.rm = TRUE),
            Time_blood_collected_season = factor(0, levels = c(0, 1)),
            BMI = mean(plot_data$BMI, na.rm = TRUE),
            Smoking = factor(0, levels = c(0, 1, 2)),
            Alcohol = factor(1, levels = c(1, 2, 3, 4))
          )
          
          pred_data <- cbind(pred_data, covariates)
          
          # 预测风险
          pred <- predict(model_plot, newdata = pred_data, type = "lp", se.fit = TRUE)
          
          pred_data$risk <- exp(pred$fit)
          pred_data$risk_lower <- exp(pred$fit - 1.96 * pred$se.fit)
          pred_data$risk_upper <- exp(pred$fit + 1.96 * pred$se.fit)
          
          # 绘制交互作用图
          p <- ggplot(pred_data, aes(x = protein_level, y = risk, color = PRS_group, fill = PRS_group)) +
            geom_line(size = 1.2) +
            geom_ribbon(aes(ymin = risk_lower, ymax = risk_upper), alpha = 0.2, color = NA) +
            labs(
              title = paste("Interaction between", top_protein, "and", prs_col, "on", disease_name, "Risk"),
              x = top_protein,
              y = "Hazard Ratio",
              color = "PRS Group",
              fill = "PRS Group"
            ) +
            theme_pubr() +
            theme(
              legend.position = "bottom",
              plot.title = element_text(hjust = 0.5)
            )
          
          # 保存图像
          plot_file <- paste0("interaction_plots/", disease_name, "_top_interaction_plot.png")
          ggsave(plot_file, plot = p, width = 8, height = 6, dpi = 300)
        }
      }
    }
  }
  
  # 返回进度信息
  return(paste("Completed", disease_name))
}

# 停止并行计算
stopCluster(cl)

# 汇总所有结果
all_results <- list.files("interaction_results", pattern = "\\.csv$", full.names = TRUE) %>%
  map_df(~read.csv(.x) %>% mutate(disease = gsub(".*/(.*)_interaction_results\\.csv", "\\1", .x)))

# 保存汇总结果
write.csv(all_results, "all_diseases_interaction_results.csv", row.names = FALSE)

# 创建曼哈顿图样式的交互作用结果汇总图
if (nrow(all_results) > 0) {
  # 准备绘图数据
  plot_data <- all_results %>%
    group_by(disease) %>%
    mutate(rank = row_number(),
           log_p = -log10(p_interaction)) %>%
    ungroup()
  
  # 创建曼哈顿图
  manhattan_plot <- ggplot(plot_data, aes(x = rank, y = log_p, color = disease)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = -log10(0.05/nrow(plot_data)), linetype = "dashed", color = "red") +
    labs(
      title = "Manhattan-style Plot of Protein-PRS Interaction Results",
      x = "Protein Rank",
      y = "-log10(P-value)",
      color = "Disease"
    ) +
    theme_pubr() +
    theme(legend.position = "right")
  
  # 保存曼哈顿图
  ggsave("interaction_plots/manhattan_plot.png", plot = manhattan_plot, width = 10, height = 6, dpi = 300)
}

# 打印完成信息
cat("Analysis completed! Results saved in 'interaction_results' and 'interaction_plots' directories.\n")



# 创建简要报告
report <- all_results %>%
  group_by(disease) %>%
  summarise(
    n_proteins_tested = n(),
    n_significant = sum(p_adj_fdr < 0.05, na.rm = TRUE),
    n_suggestive = sum(p_adj_fdr < 0.1, na.rm = TRUE),
    min_p = min(p_interaction, na.rm = TRUE),
    min_fdr = min(p_adj_fdr, na.rm = TRUE)
  ) %>%
  arrange(min_fdr)

print(report)

# 保存报告
write.csv(report, "interaction_results_summary_report.csv", row.names = FALSE)

# 读取汇总结果
all_results <- read.csv("all_diseases_interaction_results.csv")

# 计算HR和置信区间
all_results$HR <- exp(all_results$beta_interaction)
all_results$HR_lower <- exp(all_results$beta_interaction - 1.96 * all_results$se_interaction)
all_results$HR_upper <- exp(all_results$beta_interaction + 1.96 * all_results$se_interaction)

# 查看所有疾病中最显著的结果
all_results_sorted <- all_results[order(all_results$p_interaction), ]
head(all_results_sorted[, c("disease", "protein", "HR", "HR_lower", "HR_upper", "p_interaction", "p_adj_fdr")])

# 按疾病分组查看最显著的结果
top_results_by_disease <- all_results %>%
  group_by(disease) %>%
  slice_min(p_interaction, n = 5) %>% # 每个疾病取前5个最显著的结果
  ungroup()

View(top_results_by_disease[, c("disease", "protein", "HR", "HR_lower", "HR_upper", "p_interaction", "p_adj_fdr")])

write.csv(all_results_sorted, "all_diseases_interaction_results_HR.csv", row.names = FALSE)

0.05/2920/28



