# =========================================================
# 1. 加载包
# =========================================================
library(dplyr)
library(readr)
library(survey)
library(broom)
library(ggplot2)
library(stringr)

# =========================================================
# 2. 设置工作目录并读取数据
# =========================================================
setwd("D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析")
df <- read_csv("KNHANES_2015_2018_FILTERED_eGDR_MetS.csv")

# =========================================================
# 3. 数据处理
# =========================================================
df <- df %>%
  filter(
    !is.na(MetS),
    !is.na(WT_ITVEX),
    !is.na(PSU),
    !is.na(KSTRATA),
    !is.na(EGDR),
    !is.na(AGE),
    !is.na(SEX),
    !is.na(REGION),
    !is.na(INCM),
    !is.na(EDU),
    !is.na(SM_PRESNT),
    !is.na(DR_MONTH),
    !is.na(PA_AEROBIC),
    !is.na(HE_BMI),
    !is.na(HE_GLU),
    !is.na(HE_HBA1C),
    !is.na(HTN)
  ) %>%
  mutate(
    # 结局
    MetS = ifelse(MetS == 1, 1, 0),
    
    # 基础协变量
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes")),
    HTN = factor(HTN, levels = c(0, 1), labels = c("No", "Yes")),
    
    # Diabetes
    DM = ifelse(HE_GLU >= 126 | HE_HBA1C >= 6.5, 1, 0),
    DM = factor(DM, levels = c(0, 1), labels = c("No", "Yes")),
    
    # 亚组变量
    AGE_GRP = ifelse(AGE < 60, "<60", ">=60"),
    AGE_GRP = factor(AGE_GRP, levels = c("<60", ">=60")),
    
    BMI_GRP = ifelse(HE_BMI < 25, "<25", ">=25"),
    BMI_GRP = factor(BMI_GRP, levels = c("<25", ">=25"))
  )

# =========================================================
# 4. 建立 survey design
# =========================================================
design <- svydesign(
  id = ~PSU,
  strata = ~KSTRATA,
  weights = ~WT_ITVEX,
  data = df,
  nest = TRUE
)

# =========================================================
# 5. 定义函数：提取单个暴露 OR
# =========================================================
extract_subgroup_or <- function(model, exposure_term, subgroup_name, subgroup_level) {
  td <- broom::tidy(model, conf.int = TRUE)
  row <- td[td$term == exposure_term, ]
  
  data.frame(
    Subgroup = subgroup_name,
    Level = subgroup_level,
    OR = exp(row$estimate),
    lower = exp(row$conf.low),
    upper = exp(row$conf.high),
    P_value = row$p.value,
    stringsAsFactors = FALSE
  )
}

# =========================================================
# 6. 定义函数：在某个亚组内跑 Model 3
#    主暴露：EGDR（连续）
# =========================================================
run_subgroup_model <- function(subgroup_var, subgroup_level) {
  sub_design <- subset(design, get(subgroup_var) == subgroup_level)
  
  # 根据亚组不同，避免把分层变量本身再放进模型
  rhs_covars <- c("AGE", "SEX", "REGION", "INCM", "EDU",
                  "SM_PRESNT", "DR_MONTH", "PA_AEROBIC")
  
  if (subgroup_var == "AGE_GRP") rhs_covars <- setdiff(rhs_covars, "AGE")
  if (subgroup_var == "SEX") rhs_covars <- setdiff(rhs_covars, "SEX")
  if (subgroup_var == "SM_PRESNT") rhs_covars <- setdiff(rhs_covars, "SM_PRESNT")
  
  formula_txt <- paste("MetS ~ EGDR +", paste(rhs_covars, collapse = " + "))
  formula_obj <- as.formula(formula_txt)
  
  fit <- svyglm(
    formula_obj,
    design = sub_design,
    family = quasibinomial()
  )
  
  extract_subgroup_or(fit, "EGDR", subgroup_var, subgroup_level)
}

# =========================================================
# 7. 逐个亚组跑分析
# =========================================================
subgroup_results <- bind_rows(
  run_subgroup_model("AGE_GRP", "<60"),
  run_subgroup_model("AGE_GRP", ">=60"),
  
  run_subgroup_model("SEX", "Male"),
  run_subgroup_model("SEX", "Female"),
  
  run_subgroup_model("BMI_GRP", "<25"),
  run_subgroup_model("BMI_GRP", ">=25"),
  
  run_subgroup_model("HTN", "No"),
  run_subgroup_model("HTN", "Yes"),
  
  run_subgroup_model("DM", "No"),
  run_subgroup_model("DM", "Yes"),
  
  run_subgroup_model("SM_PRESNT", "No"),
  run_subgroup_model("SM_PRESNT", "Yes")
)

# 格式化
subgroup_results <- subgroup_results %>%
  mutate(
    OR_CI = sprintf("%.3f (%.3f, %.3f)", OR, lower, upper),
    P_value_fmt = ifelse(P_value < 0.001, "<0.001", sprintf("%.3f", P_value))
  )

print(subgroup_results)

# =========================================================
# 8. Interaction P 值
# =========================================================
# 注意：interaction模型中保留主暴露 EGDR 和交互项
#       协变量仍按 Model 3 调整
# =========================================================
get_interaction_p <- function(formula_obj, pattern) {
  fit <- svyglm(formula_obj, design = design, family = quasibinomial())
  td <- broom::tidy(fit)
  pvals <- td %>%
    filter(str_detect(term, pattern)) %>%
    pull(p.value)
  
  if (length(pvals) == 0) return(NA_real_)
  max(pvals, na.rm = TRUE)
}

interaction_results <- data.frame(
  Subgroup = c("Age", "Sex", "BMI", "Hypertension", "Diabetes", "Smoking"),
  P_interaction = c(
    get_interaction_p(
      MetS ~ EGDR * AGE_GRP + SEX + REGION + INCM + EDU +
        SM_PRESNT + DR_MONTH + PA_AEROBIC,
      "EGDR:AGE_GRP"
    ),
    get_interaction_p(
      MetS ~ EGDR * SEX + AGE + REGION + INCM + EDU +
        SM_PRESNT + DR_MONTH + PA_AEROBIC,
      "EGDR:SEX"
    ),
    get_interaction_p(
      MetS ~ EGDR * BMI_GRP + AGE + SEX + REGION + INCM + EDU +
        SM_PRESNT + DR_MONTH + PA_AEROBIC,
      "EGDR:BMI_GRP"
    ),
    get_interaction_p(
      MetS ~ EGDR * HTN + AGE + SEX + REGION + INCM + EDU +
        SM_PRESNT + DR_MONTH + PA_AEROBIC,
      "EGDR:HTN"
    ),
    get_interaction_p(
      MetS ~ EGDR * DM + AGE + SEX + REGION + INCM + EDU +
        SM_PRESNT + DR_MONTH + PA_AEROBIC,
      "EGDR:DM"
    ),
    get_interaction_p(
      MetS ~ EGDR * SM_PRESNT + AGE + SEX + REGION + INCM + EDU +
        DR_MONTH + PA_AEROBIC,
      "EGDR:SM_PRESNT"
    )
  ),
  stringsAsFactors = FALSE
) %>%
  mutate(
    P_interaction_fmt = ifelse(
      is.na(P_interaction), NA,
      ifelse(P_interaction < 0.001, "<0.001", sprintf("%.3f", P_interaction))
    )
  )

print(interaction_results)

# =========================================================
# 9. 合并成发表用表格
# =========================================================
subgroup_results <- subgroup_results %>%
  mutate(
    Subgroup = recode(
      Subgroup,
      "AGE_GRP" = "Age",
      "SEX" = "Sex",
      "BMI_GRP" = "BMI",
      "HTN" = "Hypertension",
      "DM" = "Diabetes",
      "SM_PRESNT" = "Smoking"
    )
  ) %>%
  left_join(
    interaction_results %>% select(Subgroup, P_interaction_fmt),
    by = "Subgroup"
  ) %>%
  select(Subgroup, Level, OR_CI, P_value_fmt, P_interaction_fmt, OR, lower, upper)

print(subgroup_results)

# =========================================================
# 10. 导出表格
# =========================================================
write.csv(
  subgroup_results,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Subgroup_analysis_weighted.csv",
  row.names = FALSE
)

write.csv(
  interaction_results,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Interaction_results_weighted.csv",
  row.names = FALSE
)

# =========================================================
# 11. 画森林图
# =========================================================
forest_df <- subgroup_results %>%
  mutate(
    label = paste0(Subgroup, ": ", Level),
    label = factor(label, levels = rev(label))
  )

p_forest <- ggplot(forest_df, aes(x = OR, y = label)) +
  geom_point(size = 2) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +
  geom_vline(xintercept = 1, linetype = 2) +
  labs(
    x = "Odds Ratio (95% CI)",
    y = NULL,
    title = "Weighted subgroup analysis of eGDR and MetS"
  ) +
  theme_classic(base_size = 13)

print(p_forest)

ggsave(
  filename = "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Figure2_subgroup_forest_weighted.png",
  plot = p_forest,
  width = 8,
  height = 6,
  dpi = 300
)