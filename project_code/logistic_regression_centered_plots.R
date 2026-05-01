library(data.table)
library(ggplot2)
library(pROC)

# Load data
df <- fread('analysis_data_with_dm_death.csv')
df_model <- df[!is.na(covid2020) & !is.na(delta_dm_death) & 
               !is.na(base_dm_death) & !is.na(lowT2DM_growth)]

# Center covid2020 and create squared term
covid_mean <- mean(df_model$covid2020)
df_model$covid2020_c <- df_model$covid2020 - covid_mean
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# Save centered data
centered_cols <- c('location_name', 'covid2020', 'covid2020_c', 'covid2020_c_sq',
                   't1dm2020', 't1dm2021', 't2dm2020', 't2dm2021',
                   't1dm_change', 't2dm_change', 'pop_est', 'lowT2DM_growth',
                   'base_dm_death', 'delta_dm_death')
fwrite(df_model[, ..centered_cols], 'analysis_data_centered.csv')
cat('Saved analysis_data_centered.csv\n')

# Fit centered model
model_centered <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death,
                      family = binomial(link = 'logit'),
                      data = df_model)

df_model$predicted_prob <- predict(model_centered, type = 'response')

# ========================================
# Plot 1: ROC Curve
# ========================================
roc_obj <- roc(df_model$lowT2DM_growth, df_model$predicted_prob)
roc_data <- data.frame(
  specificity = rev(roc_obj$specificities),
  sensitivity = rev(roc_obj$sensitivities)
)

p_roc <- ggplot(roc_data, aes(x = 1 - specificity, y = sensitivity)) +
  geom_line(color = '#2E86AB', linewidth = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed', color = 'grey60') +
  annotate('text', x = 0.6, y = 0.2,
           label = paste0('AUC = ', round(auc(roc_obj), 4)),
           size = 5, fontface = 'bold', color = '#2E86AB') +
  labs(
    title = 'ROC Curve: Centered Logistic Regression',
    subtitle = paste0('N = ', nrow(df_model), ' | Low growth = ', sum(df_model$lowT2DM_growth == 1)),
    x = '1 - Specificity (False Positive Rate)',
    y = 'Sensitivity (True Positive Rate)'
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_logistic_centered_roc.png', p_roc, width = 7, height = 7, dpi = 300)
cat('Saved fig_logistic_centered_roc.png\n')

# ========================================
# Plot 2: Forest Plot of Odds Ratios
# ========================================
coefs <- coef(summary(model_centered))
or_vals <- exp(coefs[, 1])
se_vals <- coefs[, 2]
ci_lower <- exp(coefs[, 1] - 1.96 * se_vals)
ci_upper <- exp(coefs[, 1] + 1.96 * se_vals)

forest_df <- data.frame(
  variable = c('COVID-19 Rate (centered)', 'COVID-19 Rate² (centered)', 
               'Delta DM Death', 'Base DM Death'),
  or = or_vals[-1],
  ci_lower = ci_lower[-1],
  ci_upper = ci_upper[-1],
  pval = coefs[-1, 4]
)
forest_df$significance <- ifelse(forest_df$pval < 0.05, 'Significant', 'Not significant')

p_forest <- ggplot(forest_df, aes(x = or, y = reorder(variable, or))) +
  geom_vline(xintercept = 1, linetype = 'dashed', color = 'grey60') +
  geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper),
                 height = 0.2, linewidth = 0.8, color = '#333333') +
  geom_point(aes(color = significance), size = 3.5) +
  scale_color_manual(values = c('Significant' = '#E94F37', 'Not significant' = '#2E86AB')) +
  scale_x_continuous(trans = 'log10',
                     breaks = c(0.8, 0.9, 1.0, 1.1, 1.2),
                     labels = c('0.8', '0.9', '1.0', '1.1', '1.2')) +
  labs(
    title = 'Odds Ratios: Centered Logistic Regression',
    subtitle = 'Centered covid2020 reduces multicollinearity (VIF < 2)',
    x = 'Odds Ratio (log scale)',
    y = NULL,
    color = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_logistic_centered_forest.png', p_forest, width = 8, height = 5, dpi = 300)
cat('Saved fig_logistic_centered_forest.png\n')

# ========================================
# Plot 3: Predicted Probability Distribution
# ========================================
df_model$lowT2DM_growth_label <- factor(df_model$lowT2DM_growth,
                                        levels = c(0, 1),
                                        labels = c('Normal growth (0)', 'Low growth (1)'))

p_dist <- ggplot(df_model, aes(x = predicted_prob, fill = lowT2DM_growth_label)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = 0.5, linetype = 'dashed', color = 'grey40') +
  scale_fill_manual(values = c('Normal growth (0)' = '#2E86AB', 'Low growth (1)' = '#E94F37')) +
  labs(
    title = 'Predicted Probability Distribution (Centered Model)',
    subtitle = 'Centered logistic regression predicted probabilities by observed group',
    x = 'Predicted Probability of Low T2DM Growth',
    y = 'Density',
    fill = 'Observed Group'
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_logistic_centered_prob_dist.png', p_dist, width = 8, height = 5, dpi = 300)
cat('Saved fig_logistic_centered_prob_dist.png\n')

# ========================================
# Plot 4: Calibration Plot (Deciles)
# ========================================
df_model$prob_decile <- dplyr::ntile(df_model$predicted_prob, 10)
cal_df <- df_model[, .(
  mean_pred = mean(predicted_prob),
  mean_obs = mean(lowT2DM_growth),
  n = .N
), by = prob_decile]

p_cal <- ggplot(cal_df, aes(x = mean_pred, y = mean_obs)) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed', color = 'grey60') +
  geom_point(size = 3, color = '#2E86AB') +
  geom_line(color = '#2E86AB', alpha = 0.5) +
  labs(
    title = 'Calibration Plot (Deciles) - Centered Model',
    subtitle = 'Mean predicted vs. observed probability of low T2DM growth',
    x = 'Mean Predicted Probability',
    y = 'Mean Observed Probability'
  ) +
  coord_equal() +
  xlim(0, 1) + ylim(0, 1) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_logistic_centered_calibration.png', p_cal, width = 7, height = 7, dpi = 300)
cat('Saved fig_logistic_centered_calibration.png\n')

# ========================================
# Plot 5: Predicted Probability vs Centered COVID-19 Rate
# ========================================
p_scatter <- ggplot(df_model, aes(x = covid2020_c, y = predicted_prob)) +
  geom_point(aes(color = lowT2DM_growth_label, shape = lowT2DM_growth_label),
             size = 2.5, alpha = 0.7) +
  geom_smooth(method = 'glm', method.args = list(family = binomial), se = TRUE, color = 'grey40') +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey60') +
  scale_color_manual(values = c('Normal growth (0)' = '#2E86AB', 'Low growth (1)' = '#E94F37')) +
  scale_shape_manual(values = c('Normal growth (0)' = 16, 'Low growth (1)' = 17)) +
  labs(
    title = 'Predicted Probability vs Centered COVID-19 Rate',
    subtitle = 'Fitted logistic curve with 95% CI (dashed line at mean = 0)',
    x = 'Centered COVID-19 Incidence Rate (2020, per 100,000)',
    y = 'Predicted Probability of Low T2DM Growth',
    color = 'Observed Group',
    shape = 'Observed Group'
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_logistic_centered_prob_scatter.png', p_scatter, width = 8, height = 6, dpi = 300)
cat('Saved fig_logistic_centered_prob_scatter.png\n')

cat('\nAll centered logistic regression plots and data generated.\n')
