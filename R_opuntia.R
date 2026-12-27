# ==============================================================================
# COMPLETE PHYTOPATHOLOGICAL AND STATISTICAL ANALYSIS SCRIPT IN R (Opuntia spp.)
# ==============================================================================

# 1. LOAD LIBRARIES
# ------------------------------------------------------------------------------
packages <- c(
  "readxl", "tidyverse", "agricolae", "lme4", "lmerTest",
  "emmeans", "car", "ggplot2", "ggpubr", "patchwork", "corrplot",
  "rstatix", "FSA", "rcompanion", "scales"
)

new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)
lapply(packages, library, character.only = TRUE)


if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_version("rcompanion", version = "2.4.36", repos = "https://cloud.r-project.org")

invisible(lapply(packages, library, character.only = TRUE))
# 2. DATA LOADING AND CLEANING
# ------------------------------------------------------------------------------
df_raw <- read_excel("data_bb.xlsx", sheet = "Hoja1")
names(df_raw)


# Official Table 2 chronology (baseline = 21 Mar, no disease rating)
first_app_date <- as.Date("2026-03-21") # Ajustar año si data_bb.xlsx usa otro año

table2_ref <- tibble(
  Evaluation_no = 1:9,
  Ref_Date      = as.Date(c(
    "2026-03-28", "2026-04-14", "2026-04-30",
    "2026-05-15", "2026-05-30", "2026-06-11",
    "2026-06-28", "2026-07-18", "2026-08-13"
  )),
  Days_ti       = c(0, 17, 33, 48, 63, 75, 92, 112, 138),
  Interval_dt   = c(7, 17, 16, 15, 15, 12, 17, 20, 26),
  Application   = c(
    "Assessment 1",
    "Assessment 2",
    "Assessment 3 / Second treatment application",
    "Assessment 4",
    "Assessment 5 / Third treatment application",
    "Assessment 6",
    "Assessment 7 / Fourth treatment application (26 Jun)",
    "Assessment 8",
    "Final assessment"
  )
)
#############
df <- df_raw %>%
  mutate(
    Date           = as.Date(Evaluation_date),
    Evaluation_num = suppressWarnings(as.numeric(as.character(Evaluation_no))),
    Evaluation     = factor(Evaluation_num, levels = 1:9),
    Treatment      = as.factor(Groups),
    Subtreatment   = as.factor(Treatment),
    Cladode_ID     = as.factor(paste(Groups, Cladode_no, sep = "_")),
    Severity       = as.numeric(Total_severity_pct),
    Lesions        = as.numeric(Total_lesions_no),
    Avg_Growth     = as.numeric(gsub("[^0-9.]", "", as.character(Mean_growth_mm))),
    Precip         = as.numeric(Cumulative_rainfall_mm),
    T_Max          = as.numeric(Mean_max_temp_C),
    T_Min          = as.numeric(Mean_min_temp_C),
    RH             = as.numeric(Mean_RH_pct)
  ) %>%
  # Remove any baseline rows without disease reading (e.g., 21 Mar) if present
  filter(!is.na(Evaluation_num), Date > first_app_date)
# Audit: verify no duplicated dates within the same Evaluation (e.g., 15 vs 16 May)
dup_check <- df %>%
  distinct(Evaluation_num, Date) %>%
  count(Evaluation_num, name = "n_dates") %>%
  filter(n_dates > 1)

if (nrow(dup_check) > 0) {
  warning("Se detectaron múltiples fechas en la misma Evaluation_no. Revisar data_bb.xlsx:")
  print(df %>% distinct(Evaluation_num, Date) %>% arrange(Evaluation_num, Date))
}

# Assign elapsed Days from Assessment 1 (t_i = 0 on 28 Mar; total span = 138 days)
df <- df %>%
  left_join(table2_ref %>% select(Evaluation_no, Days_ti), by = c("Evaluation_num" = "Evaluation_no")) %>%
  mutate(Days = Days_ti) %>%
  select(-Days_ti) %>%
  arrange(Cladode_ID, Days)

# Export exact Table 2 including baseline row (21 Mar)
table2_export <- bind_rows(
  tibble(
    Assessment_No = "–",
    Date          = format(first_app_date, "%d %b"),
    Days_from_A1  = "–",
    Interval_days = "–",
    Application   = "First treatment application (baseline; 7 days prior to Assessment 1)"
  ),
  table2_ref %>%
    mutate(
      Assessment_No = as.character(Evaluation_no),
      Date          = format(Ref_Date, "%d %b"),
      Days_from_A1  = as.character(Days_ti),
      Interval_days = ifelse(Evaluation_no == 1, "7 (from 1st app.)", as.character(Interval_dt))
    ) %>%
    select(Assessment_No, Date, Days_from_A1, Interval_days, Application)
)

cat("\n=================== TABLE 2: EVALUATION SCHEDULE ===================\n")
print(table2_export)
write.csv(table2_export, "Table_2_Evaluation_Intervals.csv", row.names = FALSE)

# 3. AUDPC CALCULATION (Trapezoidal rule using actual elapsed days)
# ------------------------------------------------------------------------------
audpc_df <- df %>%
  group_by(Cladode_ID, Treatment) %>%
  arrange(Date) %>%
  reframe(
    AUDPC_Severity = audpc(Severity, Days),
    AUDPC_Lesions  = audpc(Lesions, Days),
    Final_Severity = last(Severity),
    Final_Lesions  = last(Lesions)
  ) %>%
  distinct(Cladode_ID, .keep_all = TRUE)

cat("\n=================== AUDPC SUMMARY BY TREATMENT ===================\n")
audpc_summary <- audpc_df %>%
  group_by(Treatment) %>%
  summarise(
    n_cladodes     = n(),
    Mean_AUDPC     = mean(AUDPC_Severity, na.rm = TRUE),
    SD_AUDPC       = sd(AUDPC_Severity, na.rm = TRUE),
    Mean_FinalSev  = mean(Final_Severity, na.rm = TRUE),
    Mean_FinalLes  = mean(Final_Lesions, na.rm = TRUE),
    .groups = "drop"
  )
print(audpc_summary)

# 4. AUDPC INFERENCE, ASSUMPTION CHECKS & PRE-SPECIFIED POST-HOC (Obs. 7)
# ------------------------------------------------------------------------------
library(FSA)
library(rcompanion)

fit_audpc <- lm(AUDPC_Severity ~ Treatment, data = audpc_df)
residuals_audpc <- residuals(fit_audpc)

test_shapiro_audpc <- shapiro.test(residuals_audpc)
test_levene_audpc  <- leveneTest(AUDPC_Severity ~ Treatment, data = audpc_df)

cat("\n--- AUDPC ASSUMPTION DIAGNOSTICS ---\n")
cat("Shapiro-Wilk p-value:", test_shapiro_audpc$p.value, "\n")
cat("Levene p-value:", test_levene_audpc$`Pr(>F)`[1], "\n")

if (test_shapiro_audpc$p.value > 0.05 && test_levene_audpc$`Pr(>F)`[1] > 0.05) {
  cat("\n---> Parametric ANOVA + Tukey HSD (pre-specified)\n")
  anova_res <- anova(fit_audpc)
  print(anova_res)
  
  tukey_res <- HSD.test(fit_audpc, "Treatment", group = TRUE, console = FALSE)
  letters_df <- tukey_res$groups %>%
    rownames_to_column("Treatment") %>%
    rename(Letter = groups) %>%
    select(Treatment, Letter)
} else {
  cat("\n---> Kruskal-Wallis + Dunn post-hoc with Holm-Bonferroni adjustment (pre-specified)\n")
  kw_res <- kruskal.test(AUDPC_Severity ~ Treatment, data = audpc_df)
  print(kw_res)
  
  dunn_res <- dunnTest(AUDPC_Severity ~ Treatment, data = audpc_df, method = "holm")
  dunn_table <- dunn_res$res
  print(dunn_table)
  write.csv(dunn_table, "Table_S1_AUDPC_Dunn_Holm.csv", row.names = FALSE)
  
  # Compact letter display from Dunn + Holm comparisons
  cld_raw <- cldList(P.adj ~ Comparison, data = dunn_table, threshold = 0.05)
  letters_df <- cld_raw %>%
    rename(Treatment = Group, Letter = Letter) %>%
    select(Treatment, Letter)
  
  # Fallback check if factor labels differ in spacing/case
  if (!all(levels(audpc_df$Treatment) %in% letters_df$Treatment)) {
    warning("Check Treatment label matching between audpc_df and cldList output.")
    print(letters_df)
  }
}

# 5. LONGITUDINAL MODELS, DIAGNOSTICS & TIME-SPECIFIC CONTRASTS (Obs. 8 & 9)
# ------------------------------------------------------------------------------
cat("\n================ LMM (Categorical Evaluation) ================\n")
lmm_model <- lmer(Severity ~ Treatment * Evaluation + (1 | Cladode_ID), data = df)
print(anova(lmm_model))

# Sensitivity model 1: Continuous time (Days since first evaluation)
lmm_days <- lmer(Severity ~ Treatment * Days + (1 | Cladode_ID), data = df)
cat("\n--- Sensitivity LMM (Continuous Days) ---\n")
print(anova(lmm_days))

# Sensitivity model 2: Logit-transformed proportion (Smithson & Verkuilen adjustment)
n_total <- nrow(df)
df <- df %>%
  mutate(
    Sev_prop     = pmin(pmax(Severity / 100, 0), 1),
    Sev_prop_adj = (Sev_prop * (n_total - 1) + 0.5) / n_total,
    Sev_logit    = qlogis(Sev_prop_adj)
  )

lmm_logit <- lmer(Sev_logit ~ Treatment * Evaluation + (1 | Cladode_ID), data = df)
cat("\n--- Sensitivity LMM (Logit-transformed Severity) ---\n")
print(anova(lmm_logit))

cat("\n--- AIC Comparison (Gaussian vs. Logit LMM) ---\n")
print(AIC(lmm_model, lmm_logit))

# Diagnostics of the SEVERITY LMM itself (Obs. 8)
lmm_diag_df <- data.frame(
  Fitted    = fitted(lmm_model),
  Residuals = residuals(lmm_model)
)
cat("Severity LMM residuals Shapiro-Wilk (sample <=5000):\n")
res_sample <- if (nrow(lmm_diag_df) > 5000) sample(lmm_diag_df$Residuals, 5000) else lmm_diag_df$Residuals
print(shapiro.test(res_sample))

# Obs. 9: Time-specific pairwise contrasts within each evaluation (Holm-adjusted)
emm_sub <- emmeans(lmm_model, ~ Treatment | Evaluation)
contrasts_by_eval <- pairs(emm_sub, adjust = "holm") %>%
  as.data.frame()

write.csv(contrasts_by_eval, "Table_S2_LMM_Contrasts_by_Evaluation.csv", row.names = FALSE)

first_sig_eval <- contrasts_by_eval %>%
  filter(p.value < 0.05) %>%
  arrange(as.numeric(as.character(Evaluation))) %>%
  slice_head(n = 1)

cat("\n--- First evaluation with adjusted pairwise difference (p < 0.05) ---\n")
print(first_sig_eval)
 # all evaluation
all_sig <- contrasts_by_eval %>%
  filter(p.value < 0.05) %>%
  arrange(as.numeric(as.character(Evaluation)), p.value)
print(all_sig)

###
library(dplyr)
library(emmeans)


emm_sub <- emmeans(lmm_model, ~ Treatment | Evaluation)

# Todos los contrastes (significativos y no significativos)
all_contrasts_df <- pairs(emm_sub, adjust = "holm") %>%
  as.data.frame() %>%
  mutate(
    eval_num = as.numeric(as.character(Evaluation)),
    sig_code = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  arrange(eval_num, contrast)

print(all_contrasts_df, n = Inf)
write.csv(all_contrasts_df, "Table_S2_LMM_All_Contrasts_by_Evaluation.csv", row.names = FALSE)


# 6. CLIMATE-DISEASE CORRELATION AT INTERVAL LEVEL (Obs. 10 - avoids pseudoreplication)
# ------------------------------------------------------------------------------
df_cor_interval <- df %>%
  group_by(Evaluation, Date) %>%
  summarise(
    `Severity (%)`       = mean(Severity, na.rm = TRUE),
    `No. of lesions`     = mean(Lesions, na.rm = TRUE),
    `Growth (mm)`        = mean(Avg_Growth, na.rm = TRUE),
    `Precipitation (mm)` = first(Precip),
    `Max. temp. (°C)`    = first(T_Max),
    `Min. temp. (°C)`    = first(T_Min),
    `Rel. humidity (%)`  = first(RH),
    .groups = "drop"
  ) %>%
  select(-Evaluation, -Date) %>%
  drop_na()

n_eff_cor <- nrow(df_cor_interval)
cat("\nEffective sample size (n = evaluation intervals) for Spearman correlation:", n_eff_cor, "\n")

cor_matrix <- cor(df_cor_interval, method = "spearman")
p_matrix   <- cor.mtest(df_cor_interval, method = "spearman")$p

# Mixed-effects sensitivity check using cladode-level data with random effects
lmm_climate <- lmer(
  Severity ~ T_Max + T_Min + RH + Precip + (1 | Cladode_ID) + (1 | Evaluation),
  data = df
)
cat("\n--- Mixed-effects climate sensitivity model ---\n")
print(summary(lmm_climate)$coefficients)

# ==============================================================================
# 7. PUBLICATION-READY PLOTS (ggplot2)
# ==============================================================================

# PLOT A: Boxplot of AUDPC by Treatment with Significance Letters
audpc_pos_text <- audpc_df %>%
  group_by(Treatment) %>%
  summarise(Max_Y = max(AUDPC_Severity, na.rm = TRUE), .groups = "drop") %>%
  left_join(letters_df, by = "Treatment")

plot_audpc <- ggplot(
  audpc_df,
  aes(x = reorder(Treatment, AUDPC_Severity, FUN = median), y = AUDPC_Severity, fill = Treatment)
) +
  geom_boxplot(alpha = 0.75, outlier.shape = 21, outlier.fill = "red", color = "black") +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5, color = "darkblue") +
  geom_text(
    data = audpc_pos_text,
    aes(x = Treatment, y = Max_Y + 0.05 * max(audpc_df$AUDPC_Severity, na.rm = TRUE), label = Letter),
    size = 5, fontface = "bold", color = "black"
  ) +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 12) +
  labs(
    title = "",
    subtitle = "",
    x = "Treatment",
    y = "AUDPC (%·days)"
  ) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# PLOT B: Disease Progress Curves Over Time
df_progress <- df %>%
  group_by(Date, Treatment) %>%
  summarise(
    Mean_Sev = mean(Severity, na.rm = TRUE),
    SE_Sev   = sd(Severity, na.rm = TRUE) / sqrt(n()),
    .groups  = "drop"
  )

plot_progress <- ggplot(df_progress, aes(x = Date, y = Mean_Sev, color = Treatment, group = Treatment)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = pmax(0, Mean_Sev - SE_Sev), ymax = Mean_Sev + SE_Sev), width = 2, alpha = 0.7) +
  scale_color_brewer(palette = "Set1") +
  theme_bw(base_size = 12) +
  labs(
    title = "",
    subtitle = "",
    x = "Evaluation Date",
    y = "Mean Severity (%)",
    color = "Treatment"
  ) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "grey75", linewidth = 0.3),
    legend.key.height = unit(0.4, "cm")
  )

# PLOT C: Diagnostics of the SEVERITY LMM (Obs. 8)
p_qq_lmm <- ggplot(lmm_diag_df, aes(sample = Residuals)) +
  stat_qq(color = "steelblue") +
  stat_qq_line(color = "red", linetype = "dashed") +
  theme_bw(base_size = 10) +
  labs(title = "LMM Q-Q Plot of Residuals (Severity)", x = "Theoretical Quantiles", y = "Sample Quantiles")

p_res_lmm <- ggplot(lmm_diag_df, aes(x = Fitted, y = Residuals)) +
  geom_point(alpha = 0.6, color = "darkgreen") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", se = FALSE, color = "orange") +
  theme_bw(base_size = 10) +
  labs(title = "LMM Residuals vs. Fitted Values", x = "Fitted Values", y = "Residuals")

plot_diagnostics_lmm <- p_qq_lmm + p_res_lmm

# PLOT D: LMM Interaction (Treatment x Time)
df_emm <- as.data.frame(emm_sub)
vline_eval <- if (nrow(first_sig_eval) > 0) as.numeric(as.character(first_sig_eval$Evaluation[1])) else 5
vline_label <- if (nrow(first_sig_eval) > 0) {
  paste0("First Holm-adj. p < 0.05\nat Evaluation ", vline_eval)
} else {
  "Visual inflection (no post-hoc\nEvaluation contrast < 0.05)"
}

plot_lmm <- ggplot(df_emm, aes(x = Evaluation, y = emmean, color = Treatment, group = Treatment)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE), width = 0.2, alpha = 0.8) +
  geom_vline(xintercept = vline_eval, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  annotate(
    "text",
    x = vline_eval + 0.2,
    y = max(df_emm$emmean + df_emm$SE, na.rm = TRUE) * 0.8,
    label = vline_label,
    hjust = 0, size = 3.5, fontface = "italic"
  ) +
  scale_color_brewer(palette = "Set1") +
  theme_bw(base_size = 12) +
  labs(
    title = "Treatment × Time Interaction (Linear Mixed Model - LMM)",
    x = "Evaluation Number",
    y = "Adjusted Severity - EMMeans (%)",
    color = "Treatment"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "grey75", linewidth = 0.3),
    legend.key.height = unit(0.4, "cm")
  )

ggsave("Figure_Linear_Mixed_Model_LMM.png", plot_lmm, width = 9, height = 5.5, dpi = 300)
# ==============================================================================
# FIGURE 4. SPEARMAN CORRELATION MATRIX (Dynamic from interval-level matrix)
# ==============================================================================
variables <- colnames(cor_matrix)

df_plot <- as.data.frame(as.table(cor_matrix)) %>%
  rename(Variable_Y = Var1, Variable_X = Var2, rho = Freq) %>%
  mutate(
    i = match(Variable_Y, variables),
    j = match(Variable_X, variables)
  ) %>%
  filter(j >= i) %>%
  mutate(
    Variable_X = factor(Variable_X, levels = variables),
    Variable_Y = factor(Variable_Y, levels = rev(variables)),
    label_txt  = sprintf("%.2f", rho),
    text_color = ifelse(abs(rho) >= 0.60, "white", "#202020")
  )

palette_colors <- c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B")

figure4 <- ggplot(df_plot, aes(x = Variable_X, y = Variable_Y, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.8, width = 0.99, height = 0.99) +
  geom_text(aes(label = label_txt, color = text_color), family = "sans", size = 3.2) +
  scale_color_identity() +
  scale_fill_gradientn(
    colours = palette_colors,
    values = rescale(c(-1, -0.67, -0.33, 0, 0.33, 0.67, 1)),
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    oob = squish,
    name = expression(Spearman~rho)
  ) +
  scale_x_discrete(position = "top", limits = variables, labels = variables, expand = expansion(add = 0)) +
  scale_y_discrete(limits = rev(variables), labels = rev(variables), expand = expansion(add = 0)) +
  coord_fixed(clip = "off") +
  labs(
    x = NULL,
    y = NULL,
    caption = paste0("Interval-level Spearman correlations (effective n = ", n_eff_cor, " evaluations).")
  ) +
  theme_minimal(base_size = 9, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 8, colour = "#202020", angle = 42, hjust = 0, vjust = 0),
    axis.text.y = element_text(size = 8, colour = "#202020", margin = margin(r = 5)),
    axis.ticks = element_blank(),
    legend.position = "right",
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(t = 16, r = 12, b = 10, l = 12)
  )

print(figure4)
ggsave("Figure4_Spearman_Correlation.png", figure4, width = 17, height = 14, units = "cm", dpi = 600, bg = "white")
ggsave("Figure4_Spearman_Correlation.pdf", figure4, width = 17, height = 14, units = "cm", device = grDevices::cairo_pdf, bg = "white")

# ==============================================================================
# 8. EXPORT OUTPUT FILES
# ==============================================================================
png("climate_correlation_matrix.png", width = 850, height = 750, res = 120)
corrplot(
  cor_matrix, p.mat = p_matrix, method = "color", type = "upper",
  sig.level = 0.05, insig = "blank", addCoef.col = "black",
  tl.col = "black", tl.srt = 45,
  title = paste0("\nSpearman Correlation (n = ", n_eff_cor, " intervals)"),
  mar = c(0, 0, 2, 0)
)
dev.off()

final_figure <- (plot_audpc / plot_progress) + plot_layout(heights = c(1, 1.2))
ggsave("Figure_Epidemiology_Opuntia.png", final_figure, width = 10, height = 10, dpi = 300)
ggsave("Figure_Diagnostics_LMM_Severity.png", plot_diagnostics_lmm, width = 8.5, height = 4, dpi = 300)

message("\nPROCESS COMPLETED SUCCESSFULLY!")