#例子：
install.packages("mediation")
??mediate

total.fit <- glm(cong_mesg ~ treat + age + educ + gender + income,
                 data = framing, family = binomial("probit"))
summary(total.fit)

med.fit <- lm(emo ~ treat + age + educ + gender + income, data = framing)
summary(med.fit)


out.fit <- glm(cong_mesg ~ emo + treat + age + educ + gender + income,
               data = framing, family = binomial("probit"))
summary(out.fit)

med.out <- mediate(med.fit, out.fit, treat = "treat", mediator = "emo",
                   robustSE = TRUE, boot = TRUE,sims = 100)
summary(med.out)
plot(med.out)

#开始运行：
library(mediation)
library(data.table)
library(dplyr)

protein<-fread("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/00_UKBdata/Pr_data/olink_instance_1_imputed_mean.csv")
str(protein)
selected_protein <- protein[, c("eid","ces1","cpa1","cpb1","ctrb1","hgf","lepr","rbp5")]
colnames(selected_protein)[1]<-"FID"

T1D_data<-fread("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/06_processed_data/03-cleaned/cleaned_T1D.csv")
str(T1D_data)
data<-merge(T1D_data,selected_protein,by="FID")

QTs<-fread("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/07_QT_PRS/原始数据/HBA1C.txt")
colnames(QTs)[1]<-"FID"
dt<-merge(data,QTs,by="FID")
str(dt)
fwrite(dt,"all_data_mediation.csv")

dt$PRS_T1Dxces1<-dt$PRS_T1D * dt$ces1

#自变量PRS_T1D:ces1
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxces1 + PRS_T1D + ces1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxces1 + PRS_T1D + ces1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxces1 + PRS_T1D + ces1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxces1", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 100)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)
# 加载必要的包
library(openxlsx)
library(broom)

# 1. 提取并保存总效应模型结果
total_results <- tidy(total.fit)  # 使用broom包提取模型系数
total_summary <- glance(total.fit) # 提取模型整体统计量

# 添加模型信息
total_results$Model <- "Total Effect"
total_summary$Model <- "Total Effect"

# 2. 提取并保存中介模型结果
med_results <- tidy(med.fit)
med_summary <- glance(med.fit)
med_results$Model <- "Mediator Model"
med_summary$Model <- "Mediator Model"

# 3. 提取并保存结果模型结果
out_results <- tidy(out.fit)
out_summary <- glance(out.fit)
out_results$Model <- "Outcome Model"
out_summary$Model <- "Outcome Model"

# 4. 创建Excel工作簿
wb <- createWorkbook()

# 5. 添加系数表格
## 合并所有系数结果
all_coef <- rbind(total_results, med_results, out_results)

## 创建系数工作表
addWorksheet(wb, "Coefficients")
writeData(wb, sheet = "Coefficients", all_coef)

## 添加格式
coef_style <- createStyle(numFmt = "0.0000")
addStyle(wb, sheet = "Coefficients", coef_style, 
         rows = 2:(nrow(all_coef)+1), cols = 2:5, gridExpand = TRUE)

# 6. 添加模型摘要 - 修复合并问题
## 找出所有模型共有的列
common_cols <- Reduce(intersect, list(
  names(total_summary),
  names(med_summary),
  names(out_summary)
))

## 提取共有的列
total_summary_common <- total_summary[, common_cols]
med_summary_common <- med_summary[, common_cols]
out_summary_common <- out_summary[, common_cols]

## 合并所有模型摘要
all_summary <- rbind(total_summary_common, med_summary_common, out_summary_common)

## 创建摘要工作表
addWorksheet(wb, "Model Summaries")
writeData(wb, sheet = "Model Summaries", all_summary)

## 添加格式
summary_style <- createStyle(numFmt = "0.0000")
addStyle(wb, sheet = "Model Summaries", summary_style, 
         rows = 2:(nrow(all_summary)+1), cols = 2:ncol(all_summary), gridExpand = TRUE)

# 7. 添加完整模型输出
## 总效应模型
addWorksheet(wb, "Total Model Summary")
writeData(wb, sheet = "Total Model Summary", capture.output(summary(total.fit)))

## 中介模型
addWorksheet(wb, "Mediator Model Summary")
writeData(wb, sheet = "Mediator Model Summary", capture.output(summary(med.fit)))

## 结果模型
addWorksheet(wb, "Outcome Model Summary")
writeData(wb, sheet = "Outcome Model Summary", capture.output(summary(out.fit)))

# 8. 保存Excel文件
saveWorkbook(wb, "Mediation_Analysis_Results_ces1.xlsx", overwrite = TRUE)

cat("结果已保存至: Mediation_Analysis_Results_ces1.xlsx\n")



# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxces1",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxces1_HBA1c_T1D.csv")






dt$PRS_T1Dxcpa1<-dt$PRS_T1D * dt$cpa1

#自变量PRS_T1D:cpa1
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxcpa1 + PRS_T1D + cpa1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxcpa1 + PRS_T1D + cpa1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxcpa1 + PRS_T1D + cpa1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxcpa1", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 1000)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxcpa1",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxcpa1_HBA1c_T1D.csv")




dt$PRS_T1Dxcpb1<-dt$PRS_T1D * dt$cpb1

#自变量PRS_T1D:cpb1
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxcpb1 + PRS_T1D + cpb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxcpb1 + PRS_T1D + cpb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxcpb1 + PRS_T1D + cpb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxcpb1", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 1000)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxcpb1",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxcpb1_HBA1c_T1D.csv")



dt$PRS_T1Dxctrb1<-dt$PRS_T1D * dt$ctrb1

#自变量PRS_T1D:ctrb1
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxctrb1 + PRS_T1D + ctrb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxctrb1 + PRS_T1D + ctrb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxctrb1 + PRS_T1D + ctrb1 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxctrb1", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 1000)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxctrb1",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxctrb1_HBA1c_T1D.csv")











dt$PRS_T1Dxhgf<-dt$PRS_T1D * dt$hgf

#自变量PRS_T1D:hgf
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxhgf + PRS_T1D + hgf + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxhgf + PRS_T1D + hgf + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxhgf + PRS_T1D + hgf + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxhgf", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 1000)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxhgf",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxhgf_HBA1c_T1D.csv")





dt$PRS_T1Dxlepr<-dt$PRS_T1D * dt$lepr

#自变量PRS_T1D:lepr
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxlepr + PRS_T1D + lepr + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxlepr + PRS_T1D + lepr + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxlepr + PRS_T1D + lepr + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxlepr", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 1000)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxlepr",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxlepr_HBA1c_T1D.csv")




dt$PRS_T1Dxrbp5<-dt$PRS_T1D * dt$rbp5

#自变量PRS_T1D:rbp5
#因变量status
#第一步总效应量分析
total.fit <- glm(status ~  PRS_T1Dxrbp5 + PRS_T1D + rbp5 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
                 + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
                 data = dt, family = binomial("probit"))
summary(total.fit)


#第二步自变量需要对中介变量有影响
med.fit <- lm(HBA1C ~  PRS_T1Dxrbp5 + PRS_T1D + rbp5 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
              + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,data = dt)
summary(med.fit)


#第三步中介变量需对因变量有影响
out.fit <- glm(status ~ HBA1C + PRS_T1Dxrbp5 + PRS_T1D + rbp5 + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 
               + Age + Sex + TDI + Fasting_time + BMI + Smoking + Alcohol + Time_blood_collected_season,
               data = dt, family = binomial("probit"))
summary(out.fit)

#步骤 4，中介因果分析
med.out <- mediate(med.fit, out.fit, treat = "PRS_T1Dxrbp5", mediator = "HBA1C",
                   robustSE = TRUE, boot = TRUE,sims = 100)
summary(med.out)
plot(med.out)
# 检查模型诊断
#plot(med.out$model.m)
#plot(med.out$model.y)




# 提取中介分析结果并整理成表格
mediation_results <- data.frame(
  Predictor = "PRS_T1Dxrbp5",
  Outcome = "T1D_status",
  Mediator = "HBA1C",
  ACME_average = med.out$d.avg,
  ADE_average = med.out$z.avg,
  Total_Effect = med.out$tau.coef,
  Prop_Mediated_average = med.out$n.avg,
  ACME_pvalue = med.out$d.avg.p,
  ADE_pvalue = med.out$z.avg.p,
  Total_Effect_pvalue = med.out$tau.p,
  Prop_Mediated_pvalue = med.out$n.avg.p
)

# 直接从med.out对象提取置信区间
mediation_results$ACME_CI_lower <- quantile(med.out$d.avg.sims, 0.025)
mediation_results$ACME_CI_upper <- quantile(med.out$d.avg.sims, 0.975)
mediation_results$ADE_CI_lower <- quantile(med.out$z.avg.sims, 0.025)
mediation_results$ADE_CI_upper <- quantile(med.out$z.avg.sims, 0.975)
mediation_results$Total_Effect_CI_lower <- quantile(med.out$tau.sims, 0.025)
mediation_results$Total_Effect_CI_upper <- quantile(med.out$tau.sims, 0.975)
mediation_results$Prop_Mediated_CI_lower <- quantile(med.out$n.avg.sims, 0.025)
mediation_results$Prop_Mediated_CI_upper <- quantile(med.out$n.avg.sims, 0.975)

# 重新排列列顺序
mediation_results <- mediation_results[, c("Predictor", "Outcome", "Mediator",
                                           "ACME_average", "ACME_CI_lower", "ACME_CI_upper", "ACME_pvalue",
                                           "ADE_average", "ADE_CI_lower", "ADE_CI_upper", "ADE_pvalue",
                                           "Total_Effect", "Total_Effect_CI_lower", "Total_Effect_CI_upper", "Total_Effect_pvalue",
                                           "Prop_Mediated_average", "Prop_Mediated_CI_lower", "Prop_Mediated_CI_upper", "Prop_Mediated_pvalue")]

# 查看结果
print(mediation_results)

fwrite(mediation_results,"PRS_T1Dxrbp5_HBA1c_T1D.csv")





# 加载必要的包
library(openxlsx)
library(broom)

# 1. 提取并保存总效应模型结果
total_results <- tidy(total.fit)  # 使用broom包提取模型系数
total_summary <- glance(total.fit) # 提取模型整体统计量

# 添加模型信息
total_results$Model <- "Total Effect"
total_summary$Model <- "Total Effect"

# 2. 提取并保存中介模型结果
med_results <- tidy(med.fit)
med_summary <- glance(med.fit)
med_results$Model <- "Mediator Model"
med_summary$Model <- "Mediator Model"

# 3. 提取并保存结果模型结果
out_results <- tidy(out.fit)
out_summary <- glance(out.fit)
out_results$Model <- "Outcome Model"
out_summary$Model <- "Outcome Model"

# 4. 创建Excel工作簿
wb <- createWorkbook()

# 5. 添加系数表格
## 合并所有系数结果
all_coef <- rbind(total_results, med_results, out_results)

## 创建系数工作表
addWorksheet(wb, "Coefficients")
writeData(wb, sheet = "Coefficients", all_coef)

## 添加格式
coef_style <- createStyle(numFmt = "0.0000")
addStyle(wb, sheet = "Coefficients", coef_style, 
         rows = 2:(nrow(all_coef)+1), cols = 2:5, gridExpand = TRUE)

# 6. 添加模型摘要 - 修复合并问题
## 找出所有模型共有的列
common_cols <- Reduce(intersect, list(
  names(total_summary),
  names(med_summary),
  names(out_summary)
))

## 提取共有的列
total_summary_common <- total_summary[, common_cols]
med_summary_common <- med_summary[, common_cols]
out_summary_common <- out_summary[, common_cols]

## 合并所有模型摘要
all_summary <- rbind(total_summary_common, med_summary_common, out_summary_common)

## 创建摘要工作表
addWorksheet(wb, "Model Summaries")
writeData(wb, sheet = "Model Summaries", all_summary)

## 添加格式
summary_style <- createStyle(numFmt = "0.0000")
addStyle(wb, sheet = "Model Summaries", summary_style, 
         rows = 2:(nrow(all_summary)+1), cols = 2:ncol(all_summary), gridExpand = TRUE)

# 7. 添加完整模型输出
## 总效应模型
addWorksheet(wb, "Total Model Summary")
writeData(wb, sheet = "Total Model Summary", capture.output(summary(total.fit)))

## 中介模型
addWorksheet(wb, "Mediator Model Summary")
writeData(wb, sheet = "Mediator Model Summary", capture.output(summary(med.fit)))

## 结果模型
addWorksheet(wb, "Outcome Model Summary")
writeData(wb, sheet = "Outcome Model Summary", capture.output(summary(out.fit)))

# 8. 保存Excel文件
saveWorkbook(wb, "Mediation_Analysis_Results_rbp5.xlsx", overwrite = TRUE)

cat("结果已保存至: Mediation_Analysis_Results_rbp5.xlsx\n")





setwd("D:/00_全力推进课题/01_血浆蛋白+PRS课题/01data_collection/02outcome/10_Mediation")
df <- read_excel("PRS_T1DxProtein_HBA1c_T1D.xlsx")
str(df)

# 创建完整的效应量转化函数
transform_mediation_effects <- function(df, baseline_prob = 0.01) {
  
  # Probit到概率变化
  probit_to_prob_change <- function(coef, base_prob) {
    z_base <- qnorm(base_prob)
    z_treat <- z_base + coef
    prob_treat <- pnorm(z_treat)
    return((prob_treat - base_prob) * 100)  # 转化为百分比变化
  }
  
  # Probit到OR（近似）
  probit_to_or_approx <- function(coef) {
    return(exp(coef * pi/sqrt(3)))
  }
  
  # Probit到OR（精确，需要基线概率）
  probit_to_or_exact <- function(coef, base_prob) {
    z_base <- qnorm(base_prob)
    z_treat <- z_base + coef
    prob_treat <- pnorm(z_treat)
    odds_base <- base_prob / (1 - base_prob)
    odds_treat <- prob_treat / (1 - prob_treat)
    return(odds_treat / odds_base)
  }
  
  # 应用转化
  df_transformed <- df %>%
    mutate(
      # 概率变化（百分比）
      ACME_prob_change = sapply(ACME_average, probit_to_prob_change, 
                                base_prob = baseline_prob),
      ADE_prob_change = sapply(ADE_average, probit_to_prob_change, 
                               base_prob = baseline_prob),
      Total_prob_change = sapply(Total_Effect, probit_to_prob_change, 
                                 base_prob = baseline_prob),
      
      # 近似OR
      ACME_OR_approx = probit_to_or_approx(ACME_average),
      ADE_OR_approx = probit_to_or_approx(ADE_average),
      Total_OR_approx = probit_to_or_approx(Total_Effect),
      
      # 精确OR
      ACME_OR_exact = sapply(ACME_average, probit_to_or_exact, 
                             base_prob = baseline_prob),
      ADE_OR_exact = sapply(ADE_average, probit_to_or_exact, 
                            base_prob = baseline_prob),
      Total_OR_exact = sapply(Total_Effect, probit_to_or_exact, 
                              base_prob = baseline_prob),
      
      # 相对风险降低（RRR）
      ACME_RRR = (1 - ACME_OR_exact) * 100,
      ADE_RRR = (1 - ADE_OR_exact) * 100,
      Total_RRR = (1 - Total_OR_exact) * 100
    )
  
  return(df_transformed)
}

# 应用转化（假设T1D基线风险为1%）
df_transformed <- transform_mediation_effects(df, baseline_prob = 0.01)

# 创建简化报告表格
report_table <- df_transformed %>%
  select(Predictor, 
         ACME_average, ACME_pvalue, ACME_OR_exact, ACME_prob_change,
         ADE_average, ADE_pvalue, ADE_OR_exact, ADE_prob_change,
         Total_Effect, Total_Effect_pvalue, Total_OR_exact, Total_prob_change) %>%
  mutate(
    ACME_sig = ifelse(ACME_pvalue < 0.05, "*", ""),
    ADE_sig = ifelse(ADE_pvalue < 0.05, "*", ""),
    Total_sig = ifelse(Total_Effect_pvalue < 0.05, "*", "")
  )

# 查看结果
print(report_table)

fwrite(df_transformed,"df_transformed.csv")

# 推荐的三列式报告
final_table <- data.frame(
  Predictor = df$Predictor,
  
  # Probit系数列
  ACME_probit = sprintf("%.2e", df$ACME_average),
  ACME_probit_p = ifelse(df$ACME_pvalue < 0.001, "<0.001", 
                         sprintf("%.3f", df$ACME_pvalue)),
  
  # OR列
  ACME_OR = sprintf("%.5f", df_transformed$ACME_OR_exact),
  ADE_OR = sprintf("%.5f", df_transformed$ADE_OR_exact),
  
  # 概率变化列
  ACME_prob_change = sprintf("%.5f%%", df_transformed$ACME_prob_change),
  ADE_prob_change = sprintf("%.3f%%", df_transformed$ADE_prob_change)
)
