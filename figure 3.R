# =========================================================
# 1. 加载包
# =========================================================
library(dplyr)
library(readr)
library(survey)
library(broom)
library(ggplot2)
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
    !is.na(HE_HSCRP),
    !is.na(AGE),
    !is.na(SEX),
    !is.na(REGION),
    !is.na(INCM),
    !is.na(EDU),
    !is.na(SM_PRESNT),
    !is.na(DR_MONTH),
    !is.na(PA_AEROBIC)
  ) %>%
  mutate(
    # 结局
    MetS = ifelse(MetS == 1, 1, 0),
    
    # 协变量
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes")),
    
    # hsCRP对数转换（用于正式交互检验时可备用）
    log_hsCRP = log(HE_HSCRP + 0.01),
    
    # 重新生成四分位
    EGDR_Q = ntile(EGDR, 4),
    hsCRP_Q = ntile(HE_HSCRP, 4),
    
    # 二分组：Q1-2 vs Q3-4
    EGDR_group = ifelse(EGDR_Q %in% c(3, 4), "High eGDR", "Low eGDR"),
    hsCRP_group = ifelse(hsCRP_Q %in% c(1, 2), "Low hsCRP", "High hsCRP"),
    
    EGDR_group = factor(EGDR_group, levels = c("High eGDR", "Low eGDR")),
    hsCRP_group = factor(hsCRP_group, levels = c("Low hsCRP", "High hsCRP")),
    
    # 4组联合变量
    joint_group = case_when(
      EGDR_group == "High eGDR" & hsCRP_group == "Low hsCRP"  ~ "High eGDR + Low hsCRP",
      EGDR_group == "High eGDR" & hsCRP_group == "High hsCRP" ~ "High eGDR + High hsCRP",
      EGDR_group == "Low eGDR"  & hsCRP_group == "Low hsCRP"  ~ "Low eGDR + Low hsCRP",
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

# 查看分组人数
table(df$joint_group, useNA = "ifany")

# =========================================================
# 4. 建立survey设计
# =========================================================
design <- svydesign(
  id = ~PSU,
  strata = ~KSTRATA,
  weights = ~WT_ITVEX,
  data = df,
  nest = TRUE
)

# =========================================================
# 5. 联合分析 Table 4
# =========================================================
extract_joint_or <- function(model, model_name) {
  broom::tidy(model, conf.int = TRUE) %>%
    filter(str_detect(term, "^joint_group")) %>%
    mutate(
      Model = model_name,
      estimate = exp(estimate),
      conf.low = exp(conf.low),
      conf.high = exp(conf.high),
      OR_CI = sprintf("%.3f (%.3f, %.3f)", estimate, conf.low, conf.high),
      P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(term, Model, OR_CI, P_value, estimate, conf.low, conf.high)
}

# 三个模型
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

res_joint <- bind_rows(
  extract_joint_or(m1_joint, "Model 1"),
  extract_joint_or(m2_joint, "Model 2"),
  extract_joint_or(m3_joint, "Model 3")
)

# 参考组
ref_rows <- expand.grid(
  term = "High eGDR + Low hsCRP (ref)",
  Model = c("Model 1", "Model 2", "Model 3"),
  OR_CI = "Reference",
  P_value = "",
  estimate = NA_real_,
  conf.low = NA_real_,
  conf.high = NA_real_,
  stringsAsFactors = FALSE
)

# 整理名称
res_joint$term <- recode(
  res_joint$term,
  "joint_groupHigh eGDR + High hsCRP" = "High eGDR + High hsCRP",
  "joint_groupLow eGDR + Low hsCRP"   = "Low eGDR + Low hsCRP",
  "joint_groupLow eGDR + High hsCRP"  = "Low eGDR + High hsCRP"
)

table4_long <- bind_rows(ref_rows, res_joint)

table4_long$Model <- factor(
  table4_long$Model,
  levels = c("Model 1", "Model 2", "Model 3")
)

table4_long$term <- factor(
  table4_long$term,
  levels = c(
    "High eGDR + Low hsCRP (ref)",
    "High eGDR + High hsCRP",
    "Low eGDR + Low hsCRP",
    "Low eGDR + High hsCRP"
  )
)

table4_long <- table4_long %>%
  arrange(term, Model)

print(table4_long)

# 宽表
table4_wide <- table4_long %>%
  mutate(Result = ifelse(OR_CI == "Reference", "Reference", paste0(OR_CI, ", P=", P_value))) %>%
  select(term, Model, Result) %>%
  pivot_wider(names_from = Model, values_from = Result)

print(table4_wide)

# 导出 Table 4
write.csv(
  table4_long,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table4_joint_weighted_long.csv",
  row.names = FALSE
)

write.csv(
  table4_wide,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Table4_joint_weighted_wide.csv",
  row.names = FALSE
)

# =========================================================
# 6. 正式交互检验（乘法交互）
#    用连续 eGDR × 二分 hsCRP_group
# =========================================================
interaction_model <- svyglm(
  MetS ~ EGDR * hsCRP_group + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design,
  family = quasibinomial()
)

interaction_tidy <- broom::tidy(interaction_model, conf.int = TRUE)
print(interaction_tidy)

interaction_p <- interaction_tidy %>%
  filter(str_detect(term, "EGDR:hsCRP_group")) %>%
  pull(p.value)

interaction_p_fmt <- ifelse(
  length(interaction_p) == 0,
  NA,
  ifelse(interaction_p < 0.001, "<0.001", sprintf("%.3f", interaction_p))
)

cat("P for interaction =", interaction_p_fmt, "\n")

write.csv(
  interaction_tidy,
  "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Interaction_model_weighted.csv",
  row.names = FALSE
)

# =========================================================
# 7. 联合分析森林图（Model 3，投稿版）
# =========================================================
forest_df <- table4_long %>%
  filter(Model == "Model 3", term != "High eGDR + Low hsCRP (ref)") %>%
  mutate(
    term = factor(
      term,
      levels = rev(c(
        "High eGDR + High hsCRP",
        "Low eGDR + Low hsCRP",
        "Low eGDR + High hsCRP"
      ))
    ),
    label_text = paste0(sprintf("%.3f", estimate), " (",
                        sprintf("%.3f", conf.low), ", ",
                        sprintf("%.3f", conf.high), ")")
  )

p_joint_forest <- ggplot(forest_df, aes(x = estimate, y = term)) +
  geom_point(size = 2.4) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.18) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_text(aes(label = label_text, x = pmax(conf.high, estimate) + 0.08),
            hjust = 0, size = 4) +
  labs(
    x = "Odds Ratio (95% CI)",
    y = NULL,
    title = "Joint association of eGDR and hs-CRP with MetS"
  ) +
  coord_cartesian(xlim = c(0, max(forest_df$conf.high) + 0.7)) +
  theme_classic(base_size = 13)

print(p_joint_forest)

ggsave(
  filename = "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Figure3_joint_forest_weighted.png",
  plot = p_joint_forest,
  width = 8.5,
  height = 4.8,
  dpi = 300
)

# =========================================================
# 8. 交互图：不同 hsCRP 组中，eGDR 与 MetS 预测概率曲线
# =========================================================
# 构建预测数据
egdr_seq <- seq(
  quantile(df$EGDR, 0.05, na.rm = TRUE),
  quantile(df$EGDR, 0.95, na.rm = TRUE),
  length.out = 200
)

pred_data <- expand.grid(
  EGDR = egdr_seq,
  hsCRP_group = factor(c("Low hsCRP", "High hsCRP"),
                       levels = levels(df$hsCRP_group))
)

pred_data$AGE <- median(df$AGE, na.rm = TRUE)
pred_data$SEX <- factor("Male", levels = levels(df$SEX))
pred_data$REGION <- factor(levels(df$REGION)[1], levels = levels(df$REGION))
pred_data$INCM <- factor(levels(df$INCM)[1], levels = levels(df$INCM))
pred_data$EDU <- factor(levels(df$EDU)[1], levels = levels(df$EDU))
pred_data$SM_PRESNT <- factor("No", levels = levels(df$SM_PRESNT))
pred_data$DR_MONTH <- factor("No", levels = levels(df$DR_MONTH))
pred_data$PA_AEROBIC <- factor("No", levels = levels(df$PA_AEROBIC))

# 用模型矩阵手动预测（稳定）
X_pred <- model.matrix(
  ~ EGDR * hsCRP_group + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  data = pred_data
)

beta <- coef(interaction_model)
V <- vcov(interaction_model)

lp <- as.vector(X_pred %*% beta)
se_lp <- sqrt(diag(X_pred %*% V %*% t(X_pred)))

pred_data <- pred_data %>%
  mutate(
    prob = plogis(lp),
    lower = plogis(lp - 1.96 * se_lp),
    upper = plogis(lp + 1.96 * se_lp)
  )

# 交互图
p_interaction <- ggplot(pred_data, aes(x = EGDR, y = prob, linetype = hsCRP_group)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = hsCRP_group), alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  labs(
    x = "eGDR",
    y = "Predicted probability of MetS",
    title = "Interaction between eGDR and hs-CRP on MetS risk",
    subtitle = paste0("P for interaction = ", interaction_p_fmt)
  ) +
  theme_classic(base_size = 13)

print(p_interaction)

ggsave(
  filename = "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Figure4_interaction_plot_weighted.png",
  plot = p_interaction,
  width = 7.5,
  height = 5.2,
  dpi = 300
)