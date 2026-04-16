# =========================================================
# 1. 加载包
# =========================================================
library(dplyr)
library(readr)
library(survey)
library(gtsummary)
library(gt)

setwd("D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析")

# =========================================================
# 2. 读取数据
# =========================================================
df <- read_csv("D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/KNHANES_2015_2018_FILTERED_eGDR_MetS.csv")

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
    # 结局
    MetS = factor(MetS, levels = c(0, 1), labels = c("No", "Yes")),
    
    # 人口学
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    
    # 生活方式
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes")),
    
    # 共病
    HTN = factor(HTN, levels = c(0, 1), labels = c("No", "Yes")),
    
    DM = ifelse(HE_GLU >= 126 | HE_HBA1C >= 6.5, 1, 0),
    DM = factor(DM, levels = c(0, 1), labels = c("No", "Yes")),
    
    # hsCRP四分位
    hsCRP_Q = ntile(HE_HSCRP, 4),
    hsCRP_Q = factor(hsCRP_Q, levels = 1:4, labels = c("Q1", "Q2", "Q3", "Q4")),
    
    # eGDR四分位
    EGDR_Q = ntile(EGDR, 4),
    EGDR_Q = factor(EGDR_Q, levels = 1:4, labels = c("Q1", "Q2", "Q3", "Q4")),
    
    # eGFR
    k = ifelse(SEX == "Female", 0.7, 0.9),
    alpha = ifelse(SEX == "Female", -0.241, -0.302),
    
    eGFR = 142 *
      (pmin(HE_CREA / k, 1)^alpha) *
      (pmax(HE_CREA / k, 1)^(-1.200)) *
      (0.9938^AGE) *
      ifelse(SEX == "Female", 1.012, 1)
  ) %>%
  select(-k, -alpha)

# =========================================================
# 4. survey design
# =========================================================
design <- svydesign(
  id = ~PSU,
  strata = ~KSTRATA,
  weights = ~WT_ITVEX,
  data = df,
  nest = TRUE
)

# =========================================================
# 5. 加权 Table 1
# 关键：强制这些变量按 categorical 展开显示
# =========================================================
tbl1_wt <- tbl_svysummary(
  data = design,
  by = MetS,
  include = c(
    AGE,
    SEX,
    REGION,
    INCM,
    EDU,
    SM_PRESNT,
    DR_MONTH,
    PA_AEROBIC,
    HTN,
    DM,
    EGDR,
    EGDR_Q,
    HE_HSCRP,
    hsCRP_Q,
    HE_BMI,
    HE_WC,
    HE_GLU,
    HE_HBA1C,
    HE_CHOL,
    HE_HDL_ST2,
    HE_LDL_DRCT,
    HE_TG,
    eGFR
  ),
  type = list(
    c(SM_PRESNT, DR_MONTH, PA_AEROBIC, HTN, DM) ~ "categorical"
  ),
  statistic = list(
    all_continuous() ~ "{mean} ± {sd}",
    all_categorical() ~ "{n} ({p}%)"
  ),
  digits = list(
    all_continuous() ~ 2,
    all_categorical() ~ c(0, 1)
  ),
  label = list(
    AGE ~ "Age, years",
    SEX ~ "Sex",
    REGION ~ "Region",
    INCM ~ "Income level",
    EDU ~ "Education level",
    SM_PRESNT ~ "Smoking status",
    DR_MONTH ~ "Alcohol consumption",
    PA_AEROBIC ~ "Aerobic physical activity",
    HTN ~ "Hypertension",
    DM ~ "Diabetes",
    EGDR ~ "eGDR",
    EGDR_Q ~ "eGDR quartiles",
    HE_HSCRP ~ "hs-CRP, mg/L",
    hsCRP_Q ~ "hs-CRP quartiles",
    HE_BMI ~ "Body mass index, kg/m²",
    HE_WC ~ "Waist circumference, cm",
    HE_GLU ~ "Fasting glucose, mg/dL",
    HE_HBA1C ~ "HbA1c, %",
    HE_CHOL ~ "Total cholesterol, mg/dL",
    HE_HDL_ST2 ~ "HDL-C, mg/dL",
    HE_LDL_DRCT ~ "LDL-C, mg/dL",
    HE_TG ~ "Triglycerides, mg/dL",
    eGFR ~ "eGFR, mL/min/1.73m²"
  ),
  missing = "no"
) %>%
  add_overall() %>%
  add_p() %>%
  bold_labels()

# =========================================================
# 6. 显示
# =========================================================
tbl1_wt

# =========================================================
# 7. 导出
# =========================================================
gtsave(
  as_gt(tbl1_wt),
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table1_weighted_final.html"
)

write.csv(
  as_tibble(tbl1_wt, col_labels = TRUE),
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table1_weighted_final.csv",
  row.names = FALSE
)