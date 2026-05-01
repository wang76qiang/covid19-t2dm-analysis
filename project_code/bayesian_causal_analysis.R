library(data.table)
library(ggplot2)
library(rstanarm)
library(flexmix)
library(pROC)
library(gridExtra)

options(mc.cores = min(2, parallel::detectCores()))
set.seed(42)

# ========================================
# Load prepared data
# ========================================
df <- fread('analysis_data_with_groups.csv')
quality <- fread('data_quality_scores.csv')
df <- merge(df, quality[, .(location_name, data_quality_score = score)], by = 'location_name', all.x = TRUE)

# Filter to complete cases
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death) &
               !is.na(data_quality_score)]

mean_covid <- mean(df_model$covid2020, na.rm = TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

cat('========================================\n')
cat('Bayesian Causal Inference Analysis\n')
cat('Complete cases:', nrow(df_model), '\n')
cat('========================================\n')

# ========================================
# CRITICAL: Scale all continuous predictors
# ========================================
scale_vars <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death',
                'stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')

for (v in scale_vars) {
  df_model[[paste0(v, '_z')]] <- as.numeric(scale(df_model[[v]]))
}

# ========================================
# Model 1: Bayesian Hierarchical Logistic Regression
# ========================================
cat('\n========================================\n')
cat('Model 1: Bayesian Hierarchical Logistic\n')
cat('========================================\n')

bayes_hier <- stan_glmer(
  lowT2DM_growth ~ covid2020_c_z + covid2020_c_sq_z + delta_dm_death_z + base_dm_death_z +
    stringency_proxy_z + hospital_beds_per_1000_z + physicians_per_1000_z + obesity_rate_z +
    (1 | who_region),
  family = binomial(link = 'logit'),
  data = df_model,
  prior = normal(0, 1),
  prior_intercept = normal(0, 2.5),
  prior_covariance = decov(regularization = 2, concentration = 1, shape = 1, scale = 1),
  chains = 2,
  iter = 2000,
  warmup = 1000,
  seed = 42,
  adapt_delta = 0.95,
  init_r = 0.5
)

cat('\nBayesian Hierarchical Model Summary:\n')
print(summary(bayes_hier, probs = c(0.025, 0.975)))

# Posterior predictive check
pp_check_bayes <- posterior_predict(bayes_hier)
pp_prob <- colMeans(pp_check_bayes)
auc_bayes <- as.numeric(auc(roc(df_model$lowT2DM_growth, pp_prob)))
cat('\nBayesian Hierarchical AUC:', round(auc_bayes, 4), '\n')

# Extract random effects
re_region <- ranef(bayes_hier)$who_region
cat('\nRandom Effects by WHO Region:\n')
print(re_region)

saveRDS(bayes_hier, 'model_bayesian_hierarchical.rds')

# ========================================
# Model 2: IPW Weighted Logistic Regression
# ========================================
cat('\n========================================\n')
cat('Model 2: IPW Weighted Logistic\n')
cat('========================================\n')

model_unweighted <- glm(
  lowT2DM_growth ~ covid2020_c_z + covid2020_c_sq_z + delta_dm_death_z + base_dm_death_z +
    stringency_proxy_z + hospital_beds_per_1000_z + physicians_per_1000_z + obesity_rate_z,
  family = binomial,
  data = df_model
)

model_weighted <- glm(
  lowT2DM_growth ~ covid2020_c_z + covid2020_c_sq_z + delta_dm_death_z + base_dm_death_z +
    stringency_proxy_z + hospital_beds_per_1000_z + physicians_per_1000_z + obesity_rate_z,
  family = binomial,
  data = df_model,
  weights = data_quality_score
)

cat('\n--- Unweighted Model Coefficients ---\n')
print(round(summary(model_unweighted)$coefficients, 4))

cat('\n--- IPW Weighted Model Coefficients ---\n')
print(round(summary(model_weighted)$coefficients, 4))

auc_unw <- as.numeric(auc(roc(df_model$lowT2DM_growth, fitted(model_unweighted))))
auc_w <- as.numeric(auc(roc(df_model$lowT2DM_growth, fitted(model_weighted))))
cat('\nUnweighted AUC:', round(auc_unw, 4), '\n')
cat('IPW Weighted AUC:', round(auc_w, 4), '\n')

saveRDS(model_unweighted, 'model_unweighted.rds')
saveRDS(model_weighted, 'model_weighted.rds')

# ========================================
# Model 3: Finite Mixture Model (FMM)
# ========================================
cat('\n========================================\n')
cat('Model 3: Finite Mixture Model\n')
cat('========================================\n')

fmm_data <- df_model[, .(lowT2DM_growth, covid2020_c_z, covid2020_c_sq_z, delta_dm_death_z,
                         base_dm_death_z, stringency_proxy_z, hospital_beds_per_1000_z,
                         physicians_per_1000_z, obesity_rate_z)]

# For binary flexmix, create success/failure matrix as columns in data
fmm_data$y_success <- fmm_data$lowT2DM_growth
fmm_data$y_failure <- 1 - fmm_data$lowT2DM_growth

set.seed(42)
fmm2 <- flexmix(cbind(y_success, y_failure) ~ covid2020_c_z + covid2020_c_sq_z + delta_dm_death_z + base_dm_death_z +
                  stringency_proxy_z + hospital_beds_per_1000_z + physicians_per_1000_z + obesity_rate_z,
                data = fmm_data, k = 2, model = FLXMRglm(family = 'binomial'))

set.seed(42)
fmm3 <- flexmix(cbind(y_success, y_failure) ~ covid2020_c_z + covid2020_c_sq_z + delta_dm_death_z + base_dm_death_z +
                  stringency_proxy_z + hospital_beds_per_1000_z + physicians_per_1000_z + obesity_rate_z,
                data = fmm_data, k = 3, model = FLXMRglm(family = 'binomial'))

cat('\nFMM with 2 components - BIC:', round(BIC(fmm2), 2), '\n')
cat('FMM with 3 components - BIC:', round(BIC(fmm3), 2), '\n')

best_fmm <- if (BIC(fmm2) < BIC(fmm3)) fmm2 else fmm3
best_k <- if (BIC(fmm2) < BIC(fmm3)) 2 else 3
cat('Best FMM:', best_k, 'components\n')

posterior_probs <- posterior(best_fmm)
df_model$fmm_component <- clusters(best_fmm)
df_model$fmm_prob_comp1 <- posterior_probs[, 1]
if (ncol(posterior_probs) >= 2) df_model$fmm_prob_comp2 <- posterior_probs[, 2]
if (ncol(posterior_probs) >= 3) df_model$fmm_prob_comp3 <- posterior_probs[, 3]

comp_coefs <- parameters(best_fmm)
cat('\nComponent-specific coefficients (log-odds scale):\n')
print(round(comp_coefs, 4))

# Component summary
cat('\nComponent membership by WHO Region:\n')
print(table(df_model$who_region, df_model$fmm_component))

cat('\nComponent membership by Income Group:\n')
print(table(df_model$income_group, df_model$fmm_component))

# ========================================
# Model 4: DiD - Diabetes Registry Effect
# ========================================
cat('\n========================================\n')
cat('Model 4: DiD - Registry Effect\n')
cat('========================================\n')

panel <- fread('panel_long_balanced.csv')
panel <- merge(panel, df[, .(location_name, has_diabetes_registry, who_region, income_group)],
               by = 'location_name', all.x = TRUE)

panel_did <- panel[!is.na(has_diabetes_registry)]

did_model <- lm(t2dm_rate ~ has_diabetes_registry + post_2021 + 
                  has_diabetes_registry:post_2021 + covid_rate,
                data = panel_did)

cat('\nDiD Model (Registry Effect on T2DM Rate):\n')
print(summary(did_model))

# Event study (skip if only one year level)
panel_did$year_factor <- factor(panel_did$year)
if (length(levels(panel_did$year_factor)) >= 2) {
  es_model <- lm(t2dm_rate ~ has_diabetes_registry * year_factor + covid_rate,
                 data = panel_did)
  cat('\nEvent Study Model:\n')
  print(summary(es_model))
} else {
  cat('\nEvent Study skipped: only one year level present (', 
      levels(panel_did$year_factor)[1], ')\n')
}

# ========================================
# Save predictions
# ========================================
df_model$pred_bayes <- pp_prob
df_model$pred_unweighted <- fitted(model_unweighted)
df_model$pred_weighted <- fitted(model_weighted)

fwrite(df_model[, .(location_name, who_region, income_group, lowT2DM_growth, data_quality_score,
                    fmm_component, pred_bayes, pred_unweighted, pred_weighted)],
       'causal_model_predictions.csv')

cat('\n========================================\n')
cat('All models complete.\n')
cat('========================================\n')
