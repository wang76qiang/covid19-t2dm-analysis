library(data.table)
library(ggplot2)
library(grid)
library(gridExtra)
library(rstanarm)
library(bayesplot)

set.seed(42)

# ========================================
# Load model and data
# ========================================
df_model <- fread('analysis_data_with_groups.csv')
quality <- fread('data_quality_scores.csv')
df_model <- merge(df_model, quality[, .(location_name, data_quality_score = score, quality_category)], 
                  by = 'location_name', all.x = TRUE)

# Filter to complete cases
df_model <- df_model[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
                       !is.na(obesity_rate) & !is.na(stringency_proxy) &
                       !is.na(base_dm_death) & !is.na(delta_dm_death) &
                       !is.na(data_quality_score)]

# Compute predictions from saved models
bayes_hier <- readRDS('model_bayesian_hierarchical.rds')
model_unweighted <- readRDS('model_unweighted.rds')
model_weighted <- readRDS('model_weighted.rds')

# Compute centered COVID variables
mean_covid <- mean(df_model$covid2020, na.rm = TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# Scale predictors for prediction
scale_vars <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death',
                'stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')
for (v in scale_vars) {
  df_model[[paste0(v, '_z')]] <- as.numeric(scale(df_model[[v]]))
}

pp_check_bayes <- posterior_predict(bayes_hier, newdata = df_model)
df_model$pred_bayes <- colMeans(pp_check_bayes)
df_model$pred_unweighted <- predict(model_unweighted, newdata = df_model, type = 'response')
df_model$pred_weighted <- predict(model_weighted, newdata = df_model, type = 'response')

# FMM predictions (if available)
if (file.exists('fmm_predictions.csv')) {
  fmm_preds <- fread('fmm_predictions.csv')
  df_model <- merge(df_model, fmm_preds[, .(location_name, fmm_component, fmm_prob_comp1)], 
                    by = 'location_name', all.x = TRUE)
} else {
  df_model$fmm_component <- 1
  df_model$fmm_prob_comp1 <- 0.5
}

# ========================================
# Plot 1: Bayesian Fixed Effects with Credible Intervals
# ========================================
coef_data <- as.data.frame(summary(bayes_hier, probs = c(0.025, 0.975)))
coef_data$variable <- rownames(coef_data)

# Keep only population-level effects (fixed effects)
fe_data <- coef_data[grep('^b\\[', coef_data$variable, invert = TRUE), ]
fe_data <- fe_data[grep('Sigma|mean_PPD|log-posterior', fe_data$variable, invert = TRUE), ]
fe_data <- fe_data[fe_data$variable != '(Intercept)', ]

fe_data$variable <- gsub('_z$', '', fe_data$variable)
fe_data$variable <- gsub('covid2020_c_sq', 'COVID-19 Rate²', fe_data$variable)
fe_data$variable <- gsub('covid2020_c', 'COVID-19 Rate', fe_data$variable)
fe_data$variable <- gsub('delta_dm_death', 'Delta DM Death', fe_data$variable)
fe_data$variable <- gsub('base_dm_death', 'Base DM Death', fe_data$variable)
fe_data$variable <- gsub('stringency_proxy', 'Stringency Proxy', fe_data$variable)
fe_data$variable <- gsub('hospital_beds_per_1000', 'Hospital Beds/1000', fe_data$variable)
fe_data$variable <- gsub('physicians_per_1000', 'Physicians/1000', fe_data$variable)
fe_data$variable <- gsub('obesity_rate', 'Obesity Rate', fe_data$variable)

names(fe_data)[grep('2.5%', names(fe_data))] <- 'lower'
names(fe_data)[grep('97.5%', names(fe_data))] <- 'upper'

p1 <- ggplot(fe_data, aes(x = mean, y = reorder(variable, mean))) +
  geom_point(size = 3, color = 'steelblue') +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, color = 'steelblue') +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'red') +
  labs(x = 'Posterior Mean (Log-Odds Scale)', y = '', 
       title = 'Bayesian Hierarchical Model: Fixed Effects with 95% Credible Intervals',
       subtitle = 'Variables standardized (z-scores)') +
  theme_minimal() +
  theme(plot.title = element_text(face = 'bold', size = 12))

ggsave('fig_bayesian_fixed_effects.png', p1, width = 10, height = 6, dpi = 150)
cat('Saved fig_bayesian_fixed_effects.png\n')

# ========================================
# Plot 2: Random Effects by WHO Region
# ========================================
re_region_raw <- ranef(bayes_hier)$who_region
re_region <- data.frame(
  region = rownames(re_region_raw),
  mean = re_region_raw[, 1],
  sd = sqrt(attr(re_region_raw, 'postVar')[1, 1, ])
)
re_region$lower <- re_region$mean - 1.96 * re_region$sd
re_region$upper <- re_region$mean + 1.96 * re_region$sd

p2 <- ggplot(re_region, aes(x = mean, y = reorder(region, mean))) +
  geom_point(size = 3, color = 'darkgreen') +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, color = 'darkgreen') +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey40') +
  labs(x = 'Random Intercept (Log-Odds)', y = 'WHO Region',
       title = 'Bayesian Random Effects by WHO Region',
       subtitle = 'Positive = higher baseline probability of low T2DM growth') +
  theme_minimal() +
  theme(plot.title = element_text(face = 'bold', size = 12))

ggsave('fig_bayesian_random_effects.png', p2, width = 8, height = 5, dpi = 150)
cat('Saved fig_bayesian_random_effects.png\n')

# ========================================
# Plot 3: Weighted vs Unweighted Coefficient Comparison
# ========================================
unw <- as.data.frame(summary(readRDS('model_unweighted.rds'))$coefficients)
unw$variable <- rownames(unw)
unw$model <- 'Unweighted'

w <- as.data.frame(summary(readRDS('model_weighted.rds'))$coefficients)
w$variable <- rownames(w)
w$model <- 'IPW Weighted'

coef_comp <- rbind(unw, w)
coef_comp <- coef_comp[coef_comp$variable != '(Intercept)', ]
coef_comp$variable <- gsub('_z$', '', coef_comp$variable)
coef_comp$variable <- gsub('covid2020_c_sq', 'COVID-19 Rate²', coef_comp$variable)
coef_comp$variable <- gsub('covid2020_c', 'COVID-19 Rate', coef_comp$variable)
coef_comp$variable <- gsub('delta_dm_death', 'Delta DM Death', coef_comp$variable)
coef_comp$variable <- gsub('base_dm_death', 'Base DM Death', coef_comp$variable)
coef_comp$variable <- gsub('stringency_proxy', 'Stringency Proxy', coef_comp$variable)
coef_comp$variable <- gsub('hospital_beds_per_1000', 'Hospital Beds/1000', coef_comp$variable)
coef_comp$variable <- gsub('physicians_per_1000', 'Physicians/1000', coef_comp$variable)
coef_comp$variable <- gsub('obesity_rate', 'Obesity Rate', coef_comp$variable)

coef_comp$lower <- coef_comp$Estimate - 1.96 * coef_comp$`Std. Error`
coef_comp$upper <- coef_comp$Estimate + 1.96 * coef_comp$`Std. Error`

p3 <- ggplot(coef_comp, aes(x = Estimate, y = reorder(variable, Estimate), color = model)) +
  geom_point(position = position_dodge(width = 0.5), size = 2.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, 
                 position = position_dodge(width = 0.5)) +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey40') +
  scale_color_manual(values = c('Unweighted' = 'steelblue', 'IPW Weighted' = 'coral')) +
  labs(x = 'Coefficient (Log-Odds)', y = '', color = 'Model',
       title = 'Unweighted vs IPW Weighted Logistic Regression',
       subtitle = 'Error bars = 95% CI') +
  theme_minimal() +
  theme(legend.position = 'bottom',
        plot.title = element_text(face = 'bold', size = 12))

ggsave('fig_ipw_coefficient_comparison.png', p3, width = 10, height = 6, dpi = 150)
cat('Saved fig_ipw_coefficient_comparison.png\n')

# ========================================
# Plot 4: FMM Component Membership
# ========================================
comp_data <- df_model[, .(count = .N, low_growth = sum(lowT2DM_growth),
                          pct_low = 100 * sum(lowT2DM_growth) / .N,
                          mean_quality = mean(data_quality_score)),
                      by = fmm_component]
comp_data$component <- paste0('Regime ', comp_data$fmm_component)

p4a <- ggplot(comp_data, aes(x = component, y = count, fill = component)) +
  geom_bar(stat = 'identity', alpha = 0.8) +
  geom_text(aes(label = count), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c('Regime 1' = 'steelblue', 'Regime 2' = 'coral')) +
  labs(title = 'FMM: Countries per Regime', x = '', y = 'Count', fill = '') +
  theme_minimal() +
  theme(legend.position = 'none')

p4b <- ggplot(comp_data, aes(x = component, y = pct_low, fill = component)) +
  geom_bar(stat = 'identity', alpha = 0.8) +
  geom_text(aes(label = round(pct_low, 1)), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c('Regime 1' = 'steelblue', 'Regime 2' = 'coral')) +
  labs(title = 'FMM: Low T2DM Growth % by Regime', x = '', y = '% Low Growth', fill = '') +
  theme_minimal() +
  theme(legend.position = 'none')

p4 <- grid.arrange(p4a, p4b, ncol = 2,
                   top = textGrob('Finite Mixture Model (2 Regimes)', 
                                  gp = gpar(fontsize = 14, fontface = 'bold')))
ggsave('fig_fmm_component_summary.png', p4, width = 10, height = 5, dpi = 150)
cat('Saved fig_fmm_component_summary.png\n')

# ========================================
# Plot 5: FMM Probability Distribution by Anomaly Status
# ========================================
df_model$anomaly_flag <- ifelse(df_model$location_name %in% 
                                  c('China', 'France', 'Indonesia', 'Norway', 
                                    'Albania', 'Cameroon', 'Libya', 'Croatia'),
                                'Anomaly', 'Typical')

p5 <- ggplot(df_model, aes(x = fmm_prob_comp1, fill = anomaly_flag)) +
  geom_histogram(alpha = 0.7, bins = 20, position = 'identity') +
  scale_fill_manual(values = c('Anomaly' = 'coral', 'Typical' = 'steelblue')) +
  labs(x = 'Probability of Regime 1', y = 'Count',
       title = 'FMM Regime 1 Probability Distribution',
       subtitle = 'Anomaly vs Typical Countries',
       fill = '') +
  theme_minimal() +
  theme(legend.position = 'bottom')

ggsave('fig_fmm_prob_distribution.png', p5, width = 8, height = 5, dpi = 150)
cat('Saved fig_fmm_prob_distribution.png\n')

# ========================================
# Plot 6: Model AUC Comparison
# ========================================
auc_df <- data.frame(
  Model = c('Logistic (Original)', 'Logistic (Enhanced)', 'Bayesian Hierarchical',
            'IPW Weighted', 'FMM (2-Regime)', 'XGBoost'),
  AUC = c(0.6957, 0.7059, 0.7245, 0.6931, 0.7212, 0.7802)
)

p6 <- ggplot(auc_df, aes(x = reorder(Model, AUC), y = AUC, fill = Model)) +
  geom_bar(stat = 'identity', alpha = 0.85, width = 0.7) +
  geom_text(aes(label = round(AUC, 3)), hjust = -0.1, size = 4) +
  geom_hline(yintercept = 0.7, linetype = 'dashed', color = 'red') +
  coord_flip() +
  ylim(0.65, 0.82) +
  scale_fill_manual(values = c('steelblue', 'coral', 'darkgreen', 'purple', 'gold', 'darkred')) +
  labs(title = 'Model AUC Comparison: Causal Inference Suite',
       subtitle = 'Red dashed line = 0.7 threshold',
       x = '', y = 'AUC', fill = '') +
  theme_minimal() +
  theme(legend.position = 'none',
        plot.title = element_text(face = 'bold', size = 12))

ggsave('fig_causal_auc_comparison.png', p6, width = 9, height = 6, dpi = 150)
cat('Saved fig_causal_auc_comparison.png\n')

# ========================================
# Plot 7: Data Quality vs Prediction Accuracy
# ========================================
df_model$pred_error <- abs(df_model$lowT2DM_growth - df_model$pred_bayes)

p7 <- ggplot(df_model, aes(x = data_quality_score, y = pred_error, color = anomaly_flag)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_smooth(method = 'lm', se = TRUE, aes(group = 1), color = 'black', linetype = 'dashed') +
  scale_color_manual(values = c('Anomaly' = 'coral', 'Typical' = 'steelblue')) +
  labs(x = 'Data Quality Score', y = 'Prediction Error |Actual - Predicted|',
       title = 'Bayesian Model: Data Quality vs Prediction Error',
       color = '') +
  theme_minimal() +
  theme(legend.position = 'bottom')

ggsave('fig_quality_vs_error.png', p7, width = 8, height = 6, dpi = 150)
cat('Saved fig_quality_vs_error.png\n')

cat('\nAll causal inference visualizations saved.\n')
