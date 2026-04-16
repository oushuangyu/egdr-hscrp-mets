# =========================================================
# 1. 加载包
# =========================================================
library(dplyr)
library(readr)
library(survey)
library(broom)
library(stringr)
library(tidyr)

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
    !is.na(KSTRATA)
  ) %>%
  mutate(
    # 结局变量：建议保留 0/1 数值型，便于 svyglm
    MetS = ifelse(MetS == 1, 1, 0),
    
    # 协变量
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes")),
    
    # 重新生成四分位，避免原变量水平不一致
    EGDR_Q = ntile(EGDR, 4),
    EGDR_Q = factor(EGDR_Q, levels = 1:4, labels = c("Q1", "Q2", "Q3", "Q4")),
    EGDR_Q_num = as.numeric(EGDR_Q),
    
    hsCRP_Q = ntile(HE_HSCRP, 4),
    hsCRP_Q = factor(hsCRP_Q, levels = 1:4, labels = c("Q1", "Q2", "Q3", "Q4")),
    hsCRP_Q_num = as.numeric(hsCRP_Q),
    
    # hsCRP 连续变量取对数
    log_hsCRP = log(HE_HSCRP + 0.01)
  )

# 设参考组
df$EGDR_Q <- relevel(df$EGDR_Q, ref = "Q1")
df$hsCRP_Q <- relevel(df$hsCRP_Q, ref = "Q1")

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
# 5. 定义函数：提取 OR (95% CI) 和 P 值
# =========================================================
extract_or_svy <- function(model, exposure_prefix, model_name, exposure_name) {
  out <- broom::tidy(model, conf.int = TRUE) %>%
    filter(str_detect(term, exposure_prefix)) %>%
    mutate(
      Exposure = exposure_name,
      Model = model_name,
      estimate = exp(estimate),
      conf.low = exp(conf.low),
      conf.high = exp(conf.high),
      OR_CI = sprintf("%.3f (%.3f, %.3f)", estimate, conf.low, conf.high),
      P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(Exposure, term, Model, OR_CI, P_value)
  out
}

extract_continuous_svy <- function(model, exposure_term, model_name, exposure_name) {
  out <- broom::tidy(model, conf.int = TRUE) %>%
    filter(term == exposure_term) %>%
    mutate(
      Exposure = exposure_name,
      term = "Per 1-unit increase",
      Model = model_name,
      estimate = exp(estimate),
      conf.low = exp(conf.low),
      conf.high = exp(conf.high),
      OR_CI = sprintf("%.3f (%.3f, %.3f)", estimate, conf.low, conf.high),
      P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(Exposure, term, Model, OR_CI, P_value)
  out
}

extract_trend_svy <- function(model, trend_term, model_name, exposure_name) {
  sm <- summary(model)
  p <- sm$coefficients[trend_term, "Pr(>|t|)"]
  data.frame(
    Exposure = exposure_name,
    term = "P for trend",
    Model = model_name,
    OR_CI = "",
    P_value = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
    stringsAsFactors = FALSE
  )
}

# =========================================================
# 6. eGDR 连续变量模型
# =========================================================
m1_egdr_cont <- svyglm(MetS ~ EGDR, design = design, family = quasibinomial())
m2_egdr_cont <- svyglm(MetS ~ EGDR + AGE + SEX, design = design, family = quasibinomial())
m3_egdr_cont <- svyglm(
  MetS ~ EGDR + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

res_egdr_cont <- bind_rows(
  extract_continuous_svy(m1_egdr_cont, "EGDR", "Model 1", "eGDR"),
  extract_continuous_svy(m2_egdr_cont, "EGDR", "Model 2", "eGDR"),
  extract_continuous_svy(m3_egdr_cont, "EGDR", "Model 3", "eGDR")
)

# =========================================================
# 7. eGDR 四分位模型
# =========================================================
m1_egdr_q <- svyglm(MetS ~ EGDR_Q, design = design, family = quasibinomial())
m2_egdr_q <- svyglm(MetS ~ EGDR_Q + AGE + SEX, design = design, family = quasibinomial())
m3_egdr_q <- svyglm(
  MetS ~ EGDR_Q + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

res_egdr_q <- bind_rows(
  extract_or_svy(m1_egdr_q, "^EGDR_Q", "Model 1", "eGDR quartiles"),
  extract_or_svy(m2_egdr_q, "^EGDR_Q", "Model 2", "eGDR quartiles"),
  extract_or_svy(m3_egdr_q, "^EGDR_Q", "Model 3", "eGDR quartiles")
)

# 补参考组
ref_rows_egdr <- expand.grid(
  Exposure = "eGDR quartiles",
  term = "Q1 (ref)",
  Model = c("Model 1", "Model 2", "Model 3"),
  OR_CI = "Reference",
  P_value = "",
  stringsAsFactors = FALSE
)

# 趋势检验
m1_egdr_trend <- svyglm(MetS ~ EGDR_Q_num, design = design, family = quasibinomial())
m2_egdr_trend <- svyglm(MetS ~ EGDR_Q_num + AGE + SEX, design = design, family = quasibinomial())
m3_egdr_trend <- svyglm(
  MetS ~ EGDR_Q_num + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

trend_egdr <- bind_rows(
  extract_trend_svy(m1_egdr_trend, "EGDR_Q_num", "Model 1", "eGDR quartiles"),
  extract_trend_svy(m2_egdr_trend, "EGDR_Q_num", "Model 2", "eGDR quartiles"),
  extract_trend_svy(m3_egdr_trend, "EGDR_Q_num", "Model 3", "eGDR quartiles")
)

# 整理名称
res_egdr_q$term <- recode(
  res_egdr_q$term,
  "EGDR_QQ2" = "Q2",
  "EGDR_QQ3" = "Q3",
  "EGDR_QQ4" = "Q4"
)

res_egdr_q <- bind_rows(ref_rows_egdr, res_egdr_q, trend_egdr)

# =========================================================
# 8. hsCRP 连续变量模型
# =========================================================
m1_crp_cont <- svyglm(MetS ~ log_hsCRP, design = design, family = quasibinomial())
m2_crp_cont <- svyglm(MetS ~ log_hsCRP + AGE + SEX, design = design, family = quasibinomial())
m3_crp_cont <- svyglm(
  MetS ~ log_hsCRP + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

res_crp_cont <- bind_rows(
  extract_continuous_svy(m1_crp_cont, "log_hsCRP", "Model 1", "log hs-CRP"),
  extract_continuous_svy(m2_crp_cont, "log_hsCRP", "Model 2", "log hs-CRP"),
  extract_continuous_svy(m3_crp_cont, "log_hsCRP", "Model 3", "log hs-CRP")
)

# =========================================================
# 9. hsCRP 四分位模型
# =========================================================
m1_crp_q <- svyglm(MetS ~ hsCRP_Q, design = design, family = quasibinomial())
m2_crp_q <- svyglm(MetS ~ hsCRP_Q + AGE + SEX, design = design, family = quasibinomial())
m3_crp_q <- svyglm(
  MetS ~ hsCRP_Q + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

res_crp_q <- bind_rows(
  extract_or_svy(m1_crp_q, "^hsCRP_Q", "Model 1", "hs-CRP quartiles"),
  extract_or_svy(m2_crp_q, "^hsCRP_Q", "Model 2", "hs-CRP quartiles"),
  extract_or_svy(m3_crp_q, "^hsCRP_Q", "Model 3", "hs-CRP quartiles")
)

# 补参考组
ref_rows_crp <- expand.grid(
  Exposure = "hs-CRP quartiles",
  term = "Q1 (ref)",
  Model = c("Model 1", "Model 2", "Model 3"),
  OR_CI = "Reference",
  P_value = "",
  stringsAsFactors = FALSE
)

# 趋势检验
m1_crp_trend <- svyglm(MetS ~ hsCRP_Q_num, design = design, family = quasibinomial())
m2_crp_trend <- svyglm(MetS ~ hsCRP_Q_num + AGE + SEX, design = design, family = quasibinomial())
m3_crp_trend <- svyglm(
  MetS ~ hsCRP_Q_num + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

trend_crp <- bind_rows(
  extract_trend_svy(m1_crp_trend, "hsCRP_Q_num", "Model 1", "hs-CRP quartiles"),
  extract_trend_svy(m2_crp_trend, "hsCRP_Q_num", "Model 2", "hs-CRP quartiles"),
  extract_trend_svy(m3_crp_trend, "hsCRP_Q_num", "Model 3", "hs-CRP quartiles")
)

# 整理名称
res_crp_q$term <- recode(
  res_crp_q$term,
  "hsCRP_QQ2" = "Q2",
  "hsCRP_QQ3" = "Q3",
  "hsCRP_QQ4" = "Q4"
)

res_crp_q <- bind_rows(ref_rows_crp, res_crp_q, trend_crp)

# =========================================================
# 10. 合并为 Table 2
# =========================================================
table2_long <- bind_rows(
  res_egdr_cont,
  res_egdr_q,
  res_crp_cont,
  res_crp_q
)

table2_long$Exposure <- factor(
  table2_long$Exposure,
  levels = c("eGDR", "eGDR quartiles", "log hs-CRP", "hs-CRP quartiles")
)

table2_long$Model <- factor(
  table2_long$Model,
  levels = c("Model 1", "Model 2", "Model 3")
)

table2_long$term <- factor(
  table2_long$term,
  levels = c("Per 1-unit increase", "Q1 (ref)", "Q2", "Q3", "Q4", "P for trend")
)

table2_long <- table2_long %>%
  arrange(Exposure, term, Model)

print(table2_long)

# =========================================================
# 11. 转成宽表，更适合论文
# =========================================================
table2_wide <- table2_long %>%
  mutate(Result = ifelse(term == "P for trend", P_value, paste0(OR_CI, ", P=", P_value))) %>%
  select(Exposure, term, Model, Result) %>%
  pivot_wider(names_from = Model, values_from = Result)

print(table2_wide)

# =========================================================
# 12. 导出
# =========================================================
write.csv(
  table2_long,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table2_weighted_long.csv",
  row.names = FALSE
)

write.csv(
  table2_wide,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table2_weighted_wide.csv",
  row.names = FALSE
)