# ==============================================================================
# COMPLETE PHYTOPATHOLOGICAL AND STATISTICAL ANALYSIS SCRIPT IN R (Opuntia spp.)
# ==============================================================================

# 1. LOAD LIBRARIES
# ------------------------------------------------------------------------------
packages <- c("readxl", "tidyverse", "agricolae", "lme4", "lmerTest", 
              "emmeans", "car", "ggplot2", "ggpubr", "patchwork", "corrplot", "rstatix")

new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]
if (length(new_packages)) install.packages(new_packages)
lapply(packages, library, character.only = TRUE)

# 2. DATA LOADING AND CLEANING
# ------------------------------------------------------------------------------
df_raw <- read_excel("data_bb.xlsx", sheet = "Hoja1")

names(df_raw)

# Cleaning and structuring variables (preserving original Excel column names)
df <- df_raw %>%
  mutate(
    Date = as.Date(Evaluation_date),
    Evaluation = as.factor(Evaluation_no),
    Evaluation_num = suppressWarnings(as.numeric(as.character(Evaluation_no))),
    Treatment = as.factor(Groups),
    Subtreatment = as.factor(Treatment),
    Cladode_ID = as.factor(paste(Groups, Cladode_no, sep = "_")),
    Severity = as.numeric(Total_severity_pct),
    Lesions = as.numeric(Total_lesions_no),
    Avg_Growth = as.numeric(gsub("[^0-9.]", "", as.character(Mean_growth_mm))),
    Precip = as.numeric(Cumulative_rainfall_mm),
    T_Max = as.numeric(Mean_max_temp_C),
    T_Min = as.numeric(Mean_min_temp_C),
    RH = as.numeric(Mean_RH_pct)
  )

# 3. TOPIC 1 & 2: AUDPC CALCULATION (Cumulative Severity and Incidence)
# ------------------------------------------------------------------------------
# Using reframe instead of summarise to avoid dplyr deprecation warnings
audpc_df <- df %>%
  group_by(Cladode_ID, Treatment) %>%
  arrange(Date) %>%
  reframe(
    Days = as.numeric(Date - min(Date)),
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
    Mean_AUDPC     = mean(AUDPC_Severity, na.rm = TRUE),
    SD_AUDPC       = sd(AUDPC_Severity, na.rm = TRUE),
    Mean_FinalSev  = mean(Final_Severity, na.rm = TRUE),
    Mean_FinalLes  = mean(Final_Lesions, na.rm = TRUE)
  )
print(audpc_summary)

# 4. TOPIC 3: STATISTICAL TESTS AND ASSUMPTION CHECKS
# ------------------------------------------------------------------------------
# A. Fit base linear model
fit_audpc <- lm(AUDPC_Severity ~ Treatment, data = audpc_df)
residuals_vec <- residuals(fit_audpc)

# B. Diagnostic tests
test_shapiro <- shapiro.test(residuals_vec)
test_levene  <- leveneTest(AUDPC_Severity ~ Treatment, data = audpc_df)

cat("\n--- STATISTICAL ASSUMPTION DIAGNOSTICS ---\n")
cat("Shapiro-Wilk (Normality) p-value:", test_shapiro$p.value, "\n")
cat("Levene (Homoscedasticity) p-value:", test_levene$`Pr(>F)`[1], "\n")

# C. Selection and execution of inferential test (creates 'letters_df')
if (test_shapiro$p.value > 0.05 && test_levene$`Pr(>F)`[1] > 0.05) {
  cat("\n---> Running Parametric ANOVA and Tukey HSD Post-Hoc Test\n")
  anova_res <- anova(fit_audpc)
  print(anova_res)
  
  tukey_res <- HSD.test(fit_audpc, "Treatment", group = TRUE, console = FALSE)
  letters_df <- tukey_res$groups %>% 
    rownames_to_column("Treatment") %>% 
    rename(Letter = groups) %>% 
    select(Treatment, Letter)
} else {
  cat("\n---> Running Kruskal-Wallis and Non-Parametric Post-Hoc Test\n")
  kw_res <- kruskal.test(AUDPC_Severity ~ Treatment, data = audpc_df)
  print(kw_res)
  
  # Agricolae post-hoc test to generate significance grouping letters
  kw_post <- kruskal(audpc_df$AUDPC_Severity, audpc_df$Treatment, group = TRUE, console = FALSE)
  letters_df <- kw_post$groups %>% 
    rownames_to_column("Treatment") %>% 
    rename(Letter = groups) %>% 
    select(Treatment, Letter)
}

# 5. LINEAR MIXED MODEL (LMM) FOR LONGITUDINAL EVALUATION
# ------------------------------------------------------------------------------
cat("\n================ LINEAR MIXED MODEL (Treatment x Time) ================\n")
lmm_model <- lmer(Severity ~ Treatment * Evaluation + (1 | Cladode_ID), data = df)
print(anova(lmm_model))

# Estimated Marginal Means (EMMeans)
emm_sub <- emmeans(lmm_model, ~ Treatment | Evaluation)

# 6. TOPIC 4: CLIMATIC CORRELATION ANALYSIS (Spearman)
# ------------------------------------------------------------------------------
df_climate_cor <- df %>%
  select(
    `Severity (%)`       = Severity,
    `No. of Lesions`     = Lesions,
    `Growth (mm)`        = Avg_Growth,
    `Precipitation (mm)` = Precip,
    `Max. Temp. (°C)`    = T_Max,
    `Min. Temp. (°C)`    = T_Min,
    `Rel. Humidity (%)`  = RH
  ) %>%
  drop_na()

cor_matrix <- cor(df_climate_cor, method = "spearman")
p_matrix   <- cor.mtest(df_climate_cor, method = "spearman")$p

# ==============================================================================
# 7. PUBLICATION-READY PLOTS (ggplot2)
# ==============================================================================

# PLOT A: Boxplot of AUDPC by Treatment with Significance Letters
# ------------------------------------------------------------------------------
audpc_pos_text <- audpc_df %>%
  group_by(Treatment) %>%
  summarise(Max_Y = max(AUDPC_Severity, na.rm = TRUE), .groups = "drop") %>%
  left_join(letters_df, by = "Treatment")

plot_audpc <- ggplot(audpc_df, aes(x = reorder(Treatment, AUDPC_Severity, FUN = median), 
                                   y = AUDPC_Severity, fill = Treatment)) +
  geom_boxplot(alpha = 0.75, outlier.shape = 21, outlier.fill = "red", color = "black") +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 3.5, color = "darkblue") +
  geom_text(data = audpc_pos_text, 
            aes(x = Treatment, y = Max_Y + 180, label = Letter), 
            size = 5, fontface = "bold", color = "black") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 12) +
  labs(
    title = "",
    subtitle = "",
    x = "Treatment",
    y = "Cumulative AUDPC (% Severity × Days)"
  ) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

# PLOT B: Disease Progress Curves Over Time
# ------------------------------------------------------------------------------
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
    title = " ",
    subtitle = " ",
    x = "Evaluation Date",
    y = "Mean Severity (%)",
    color = "Treatment"
  ) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

# PLOT C: Assumption Diagnostics Panel
# ------------------------------------------------------------------------------
df_diag <- data.frame(Fitted = fitted(fit_audpc), Residuals = residuals_vec)

p_qq <- ggplot(df_diag, aes(sample = Residuals)) +
  stat_qq(color = "steelblue") + stat_qq_line(color = "red", linetype = "dashed") +
  theme_bw(base_size = 10) +
  labs(title = "Normal Q-Q Plot of Residuals", x = "Theoretical Quantiles", y = "Sample Quantiles")

p_res <- ggplot(df_diag, aes(x = Fitted, y = Residuals)) +
  geom_point(alpha = 0.6, color = "darkgreen") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_smooth(method = "loess", se = FALSE, color = "orange") +
  theme_bw(base_size = 10) +
  labs(title = "Residuals vs. Fitted Values", x = "Fitted Values", y = "Residuals")

plot_diagnostics <- (p_qq + p_res) + 
  plot_annotation(title = "",
                  theme = theme(plot.title = element_text(face = "bold", size = 13)))

# PLOT D: Linear Mixed Model Interaction (Treatment x Time)
# ------------------------------------------------------------------------------
# Convert emmeans object to dataframe
df_emm <- as.data.frame(emm_sub)

plot_lmm <- ggplot(df_emm, aes(x = Evaluation, y = emmean, color = Treatment, group = Treatment)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE), width = 0.2, alpha = 0.8) +
  geom_vline(xintercept = 5, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  annotate("text", x = 5.2, y = 20, label = "Significant divergence\n(Treatment x Time interaction\nF = 10.318, p < 0.001)", 
           hjust = 0, size = 3.5, fontface = "italic") +
  scale_color_brewer(palette = "Set1") +
  theme_bw(base_size = 12) +
  labs(
    title = "Treatment × Time Interaction (Linear Mixed Model - LMM)",
    x = "Evaluation Number (1 to 9)",
    y = "Adjusted Severity - EMMeans (%)",
    color = "Treatment"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    legend.position = "bottom"
  )

# Save high-resolution figure
ggsave("Figure_Linear_Mixed_Model_LMM.png", plot_lmm, width = 9, height = 5.5, dpi = 300)

# ==============================================================================
# FIGURE 4. SPEARMAN CORRELATION MATRIX (Nature / Science Style)
# Formats: PNG (600 dpi) and Vector PDF
# ==============================================================================

# 1. Install and load packages ---------------------------------
packages_fig <- c("ggplot2", "dplyr", "tidyr", "scales")

missing <- packages_fig[
  !vapply(packages_fig, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing) > 0) {
  install.packages(missing)
}

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

# 2. Define correlation matrix ---------------------------------
variables <- c(
  "Severity (%)",
  "No. of lesions",
  "Growth (mm)",
  "Precipitation (mm)",
  "Max. temp. (°C)",
  "Min. temp. (°C)",
  "Rel. humidity (%)"
)

cor_matrix_fig4 <- matrix(
  c(
    1.000000000,  0.854882708,  0.464080180,  0.222992306,
    -0.247097279, -0.588876262, -0.513381506,
    
    0.854882708,  1.000000000,  0.395003639,  0.123651737,
    -0.247824082, -0.430027614, -0.388651554,
    
    0.464080180,  0.395003639,  1.000000000,  0.077870813,
    -0.143978234, -0.309716900, -0.255471651,
    
    0.222992306,  0.123651737,  0.077870813,  1.000000000,
    -0.369472342,  0.228407398,  0.092062285,
    
    -0.247097279, -0.247824082, -0.143978234, -0.369472342,
    1.000000000,  0.219134898,  0.160011773,
    
    -0.588876262, -0.430027614, -0.309716900,  0.228407398,
    0.219134898,  1.000000000,  0.890381201,
    
    -0.513381506, -0.388651554, -0.255471651,  0.092062285,
    0.160011773,  0.890381201,  1.000000000
  ),
  nrow = 7,
  byrow = TRUE,
  dimnames = list(variables, variables)
)

# 3. Convert matrix to long format -----------------------------
df_plot <- as.data.frame(as.table(cor_matrix_fig4)) %>%
  rename(
    Variable_Y = Var1,
    Variable_X = Var2,
    rho = Freq
  ) %>%
  mutate(
    i = match(Variable_Y, variables),
    j = match(Variable_X, variables)
  ) %>%
  # Display upper triangle including diagonal
  filter(j >= i) %>%
  mutate(
    Variable_X = factor(Variable_X, levels = variables),
    Variable_Y = factor(Variable_Y, levels = rev(variables)),
    label_txt  = sprintf("%.2f", rho),
    text_color = ifelse(abs(rho) >= 0.60, "white", "#202020")
  )

# 4. Diverging color palette -----------------------------------
palette_colors <- c(
  "#2166AC",
  "#67A9CF",
  "#D1E5F0",
  "#F7F7F7",
  "#FDDBC7",
  "#EF8A62",
  "#B2182B"
)

# 5. Build figure ----------------------------------------------
figure4 <- ggplot(
  df_plot,
  aes(x = Variable_X, y = Variable_Y, fill = rho)
) +
  geom_tile(
    color = "white",
    linewidth = 0.8,
    width = 0.99,
    height = 0.99
  ) +
  geom_text(
    aes(label = label_txt, color = text_color),
    family = "sans",
    size = 3.2,
    fontface = "plain"
  ) +
  scale_color_identity() +
  scale_fill_gradientn(
    colours = palette_colors,
    values = scales::rescale(
      c(-1, -0.67, -0.33, 0, 0.33, 0.67, 1)
    ),
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    oob = scales::squish,
    name = expression(Spearman~rho)
  ) +
  scale_x_discrete(
    position = "top",
    limits = variables,
    labels = variables,
    expand = expansion(add = 0)
  ) +
  scale_y_discrete(
    limits = rev(variables),
    labels = rev(variables),
    expand = expansion(add = 0)
  ) +
  coord_fixed(clip = "off") +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 9, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      size = 8,
      colour = "#202020",
      angle = 42,
      hjust = 0,
      vjust = 0
    ),
    axis.text.y = element_text(
      size = 8,
      colour = "#202020",
      margin = margin(r = 5)
    ),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    legend.key.height = grid::unit(22, "pt"),
    legend.key.width = grid::unit(8, "pt"),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(t = 16, r = 12, b = 10, l = 12)
  )

# 6. Print figure ----------------------------------------------
print(figure4)

# 7. Export files ----------------------------------------------
ggsave(
  filename = "Figure4_Spearman_Correlation.png",
  plot = figure4,
  width = 17,
  height = 14,
  units = "cm",
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "Figure4_Spearman_Correlation.pdf",
  plot = figure4,
  width = 17,
  height = 14,
  units = "cm",
  device = grDevices::cairo_pdf,
  bg = "white"
)

message("Figure exported successfully.")
message("PNG file: Figure4_Spearman_Correlation.png")
message("PDF file: Figure4_Spearman_Correlation.pdf")

# ==============================================================================
# 8. EXPORT OUTPUT FILES
# ==============================================================================

# Save correlation matrix as PNG
png("climate_correlation_matrix.png", width = 850, height = 750, res = 120)
corrplot(cor_matrix, p.mat = p_matrix, method = "color", type = "upper", 
         sig.level = 0.05, insig = "blank", addCoef.col = "black", 
         tl.col = "black", tl.srt = 45, 
         title = "\nSpearman Correlation: Disease Severity vs. Climatic Variables",
         mar = c(0, 0, 2, 0))
dev.off()

# Export combined figures A and B
final_figure <- (plot_audpc / plot_progress) + plot_layout(heights = c(1, 1.2))
ggsave("Figure_Epidemiology_Opuntia.png", final_figure, width = 10, height = 10, dpi = 300)
ggsave("Figure_Diagnostics_AUDPC.png", plot_diagnostics, width = 8.5, height = 4, dpi = 300)

message("\n----------------------------------------------------------------------")
message("PROCESS COMPLETED SUCCESSFULLY!")
message("The following files were generated and saved in your working directory:")
message(" 1. Figure_Epidemiology_Opuntia.png (AUDPC Boxplot + Disease Progress Curves)")
message(" 2. Figure_Diagnostics_AUDPC.png (Q-Q Plot and Residuals)")
message(" 3. Figure_Linear_Mixed_Model_LMM.png (Treatment x Time Interaction)")
message(" 4. Figure4_Spearman_Correlation.png / .pdf (Publication Heatmap)")
message(" 5. climate_correlation_matrix.png (Spearman Correlation Matrix)")
message("----------------------------------------------------------------------\n")

getwd()
list.files()
Sys.which("git")