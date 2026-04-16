# =========================================================
# 1. 加载包
# =========================================================
library(dplyr)
library(readr)
library(survey)
library(splines)
library(ggplot2)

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
    !is.na(HE_CREA)
  ) %>%
  mutate(
    MetS = ifelse(MetS == 1, 1, 0),
    
    SEX = factor(SEX, levels = c(1, 2), labels = c("Male", "Female")),
    REGION = factor(REGION),
    INCM = factor(INCM),
    EDU = factor(EDU),
    SM_PRESNT = factor(SM_PRESNT, levels = c(0, 1), labels = c("No", "Yes")),
    DR_MONTH = factor(DR_MONTH, levels = c(0, 1), labels = c("No", "Yes")),
    PA_AEROBIC = factor(PA_AEROBIC, levels = c(0, 1), labels = c("No", "Yes"))
  )

# =========================================================
# 4. 截断 eGDR 极端值（1%~99%）
# =========================================================
egdr_lower <- quantile(df$EGDR, 0.01, na.rm = TRUE)
egdr_upper <- quantile(df$EGDR, 0.99, na.rm = TRUE)

df_egdr <- df %>%
  filter(EGDR >= egdr_lower, EGDR <= egdr_upper)

summary(df_egdr$EGDR)

# =========================================================
# 5. survey 设计
# =========================================================
design_egdr <- svydesign(
  id = ~PSU,
  strata = ~KSTRATA,
  weights = ~WT_ITVEX,
  data = df_egdr,
  nest = TRUE
)

# =========================================================
# 6. 建立模型
# =========================================================
fit_egdr_spline <- svyglm(
  MetS ~ ns(EGDR, df = 2) + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design_egdr,
  family = quasibinomial()
)

fit_egdr_linear <- svyglm(
  MetS ~ EGDR + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  design = design_egdr,
  family = quasibinomial()
)

# =========================================================
# 7. 构建预测数据
# =========================================================
egdr_seq <- seq(
  from = quantile(df_egdr$EGDR, 0.05, na.rm = TRUE),
  to = quantile(df_egdr$EGDR, 0.95, na.rm = TRUE),
  length.out = 200
)

ref_egdr <- median(df_egdr$EGDR, na.rm = TRUE)

newdata_egdr <- data.frame(
  EGDR = egdr_seq,
  AGE = median(df_egdr$AGE, na.rm = TRUE),
  SEX = factor("Male", levels = levels(df_egdr$SEX)),
  REGION = factor(levels(df_egdr$REGION)[1], levels = levels(df_egdr$REGION)),
  INCM = factor(levels(df_egdr$INCM)[1], levels = levels(df_egdr$INCM)),
  EDU = factor(levels(df_egdr$EDU)[1], levels = levels(df_egdr$EDU)),
  SM_PRESNT = factor("No", levels = levels(df_egdr$SM_PRESNT)),
  DR_MONTH = factor("No", levels = levels(df_egdr$DR_MONTH)),
  PA_AEROBIC = factor("No", levels = levels(df_egdr$PA_AEROBIC))
)

refdata_egdr <- data.frame(
  EGDR = ref_egdr,
  AGE = median(df_egdr$AGE, na.rm = TRUE),
  SEX = factor("Male", levels = levels(df_egdr$SEX)),
  REGION = factor(levels(df_egdr$REGION)[1], levels = levels(df_egdr$REGION)),
  INCM = factor(levels(df_egdr$INCM)[1], levels = levels(df_egdr$INCM)),
  EDU = factor(levels(df_egdr$EDU)[1], levels = levels(df_egdr$EDU)),
  SM_PRESNT = factor("No", levels = levels(df_egdr$SM_PRESNT)),
  DR_MONTH = factor("No", levels = levels(df_egdr$DR_MONTH)),
  PA_AEROBIC = factor("No", levels = levels(df_egdr$PA_AEROBIC))
)

# =========================================================
# 8. 手动计算预测值和标准误
# =========================================================
X_egdr <- model.matrix(
  ~ ns(EGDR, df = 2) + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  data = newdata_egdr
)

Xref_egdr <- model.matrix(
  ~ ns(EGDR, df = 2) + AGE + SEX + REGION + INCM + EDU +
    SM_PRESNT + DR_MONTH + PA_AEROBIC,
  data = refdata_egdr
)

beta_egdr <- coef(fit_egdr_spline)
V_egdr <- vcov(fit_egdr_spline)

lp_egdr <- as.vector(X_egdr %*% beta_egdr)
lp_ref_egdr <- as.vector(Xref_egdr %*% beta_egdr)

lp_diff_egdr <- lp_egdr - as.numeric(lp_ref_egdr)

Xdiff_egdr <- sweep(X_egdr, 2, Xref_egdr[1, ], "-")
se_diff_egdr <- sqrt(diag(Xdiff_egdr %*% V_egdr %*% t(Xdiff_egdr)))

egdr_plot <- data.frame(
  EGDR = egdr_seq,
  fit = lp_diff_egdr,
  se = se_diff_egdr
) %>%
  mutate(
    OR = exp(fit),
    lower = exp(fit - 1.96 * se),
    upper = exp(fit + 1.96 * se)
  ) %>%
  mutate(
    lower_plot = pmax(lower, 0.3),
    upper_plot = pmin(upper, 2.5)
  )

# =========================================================
# 9. 画图（优化版）
# =========================================================
p_egdr_final <- ggplot(egdr_plot, aes(x = EGDR, y = OR)) +
  geom_ribbon(aes(ymin = lower_plot, ymax = upper_plot), alpha = 0.18) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2) +
  labs(
    x = "eGDR",
    y = "Odds Ratio for MetS",
    title = "Weighted spline association between eGDR and MetS"
  ) +
  coord_cartesian(
    xlim = c(6.5, 11),
    ylim = c(0.3, 2.5)
  ) +
  theme_classic(base_size = 14)

print(p_egdr_final)

ggsave(
  filename = "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/Figure1A_weighted_RCS_eGDR_optimized.png",
  plot = p_egdr_final,
  width = 7,
  height = 5,
  dpi = 300
)

# =========================================================
# 10. 模型比较：线性 vs 样条
# =========================================================
egdr_anova <- anova(fit_egdr_linear, fit_egdr_spline)
print(egdr_anova)

capture.output(
  egdr_anova,
  file = "D:/桌面临时文件/在做课题/Knhanes/edfr-crp/分析/RCS_eGDR_model_comparison_optimized.txt"
)