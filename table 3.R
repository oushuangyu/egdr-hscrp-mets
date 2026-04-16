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
    !is.na(KSTRATA),
    !is.na(EGDR),
    !is.na(HE_HSCRP)
  ) %>%
  mutate(
    # 结局变量
    MetS = ifelse(MetS == 1, 1, 0),
    
    # 协变量
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes")),
    
    # 重新生成四分位
    EGDR_Q = ntile(EGDR, 4),
    hsCRP_Q = ntile(HE_HSCRP, 4),
    
    # 二分法：Q1-Q2 = low, Q3-Q4 = high
    EGDR_group = ifelse(EGDR_Q %in% c(3, 4), "High eGDR", "Low eGDR"),
    hsCRP_group = ifelse(hsCRP_Q %in% c(1, 2), "Low hsCRP", "High hsCRP"),
    
    # 联合分组
    joint_group = case_when(
      EGDR_group == "High eGDR" & hsCRP_group == "Low hsCRP" ~ "High eGDR + Low hsCRP",
      EGDR_group == "High eGDR" & hsCRP_group == "High hsCRP" ~ "High eGDR + High hsCRP",
      EGDR_group == "Low eGDR"  & hsCRP_group == "Low hsCRP" ~ "Low eGDR + Low hsCRP",
      EGDR_group == "Low eGDR"  & hsCRP_group == "High hsCRP" ~ "Low eGDR + High hsCRP"
    ),
    
    joint_group = factor(
      joint_group,
      levels = c(
        "High eGDR + Low hsCRP",
        "High eGDR + High hsCRP",
        "Low eGDR + Low hsCRP",
        "Low eGDR + High hsCRP"
      )
    )
  )

# 检查分组
table(df$joint_group, useNA = "ifany")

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
extract_joint_or <- function(model, model_name) {
  out <- broom::tidy(model, conf.int = TRUE) %>%
    filter(str_detect(term, "^joint_group")) %>%
    mutate(
      Exposure = "Joint analysis of eGDR and hs-CRP",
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

# =========================================================
# 6. 三个模型
# =========================================================
m1_joint <- svyglm(
  MetS ~ joint_group,
  design = design,
  family = quasibinomial()
)

m2_joint <- svyglm(
  MetS ~ joint_group + AGE + SEX,
  design = design,
  family = quasibinomial()
)

m3_joint <- svyglm(
  MetS ~ joint_group + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

# =========================================================
# 7. 提取结果
# =========================================================
res_joint <- bind_rows(
  extract_joint_or(m1_joint, "Model 1"),
  extract_joint_or(m2_joint, "Model 2"),
  extract_joint_or(m3_joint, "Model 3")
)

# 补参考组
ref_rows_joint <- expand.grid(
  Exposure = "Joint analysis of eGDR and hs-CRP",
  term = "High eGDR + Low hsCRP (ref)",
  Model = c("Model 1", "Model 2", "Model 3"),
  OR_CI = "Reference",
  P_value = "",
  stringsAsFactors = FALSE
)

# 整理名称
res_joint$term <- recode(
  res_joint$term,
  "joint_groupHigh eGDR + High hsCRP" = "High eGDR + High hsCRP",
  "joint_groupLow eGDR + Low hsCRP"   = "Low eGDR + Low hsCRP",
  "joint_groupLow eGDR + High hsCRP"  = "Low eGDR + High hsCRP"
)

table3_long <- bind_rows(ref_rows_joint, res_joint)

# 排序
table3_long$Model <- factor(
  table3_long$Model,
  levels = c("Model 1", "Model 2", "Model 3")
)

table3_long$term <- factor(
  table3_long$term,
  levels = c(
    "High eGDR + Low hsCRP (ref)",
    "High eGDR + High hsCRP",
    "Low eGDR + Low hsCRP",
    "Low eGDR + High hsCRP"
  )
)

table3_long <- table3_long %>%
  arrange(term, Model)

print(table3_long)

# =========================================================
# 8. 转成宽表
# =========================================================
table3_wide <- table3_long %>%
  mutate(Result = ifelse(OR_CI == "Reference", "Reference", paste0(OR_CI, ", P=", P_value))) %>%
  select(Exposure, term, Model, Result) %>%
  pivot_wider(names_from = Model, values_from = Result)

print(table3_wide)

# =========================================================
# 9. 导出
# =========================================================
write.csv(
  table3_long,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table3_joint_weighted_long.csv",
  row.names = FALSE
)

write.csv(
  table3_wide,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table3_joint_weighted_wide.csv",
  row.names = FALSE
)