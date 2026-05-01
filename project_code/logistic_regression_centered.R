library(data.table)

# Load data
df <- fread('analysis_data_with_dm_death.csv')

# Remove rows with missing values in key variables
df_model <- df[!is.na(covid2020) & !is.na(delta_dm_death) & 
               !is.na(base_dm_death) & !is.na(lowT2DM_growth)]

cat('=== Model sample size ===\n')
cat('Original N:', nrow(df), '\n')
cat('Model N:', nrow(df_model), '\n')
cat('Low T2DM growth (1):', sum(df_model$lowT2DM_growth == 1), '\n')
cat('Normal T2DM growth (0):', sum(df_model$lowT2DM_growth == 0), '\n')

# ========================================
# Center covid2020 and create squared term
# ========================================
covid_mean <- mean(df_model$covid2020)
cat('\n=== Centering ===\n')
cat('Mean of covid2020:', round(covid_mean, 2), '\n')

df_model$covid2020_c <- df_model$covid2020 - covid_mean
df_model$covid2020_c_sq <- df_model$covid2020_c^2

cat('Mean of centered covid2020:', round(mean(df_model$covid2020_c), 6), '\n')
cat('SD of centered covid2020:', round(sd(df_model$covid2020_c), 2), '\n')
cat('Range of centered covid2020:', 
    round(min(df_model$covid2020_c), 2), 'to', round(max(df_model$covid2020_c), 2), '\n')

# ========================================
# Fit centered logistic regression model
# ========================================
cat('\n========================================\n')
cat('=== Centered Logistic Regression ===\n')
cat('========================================\n')

model_centered <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death,
                      family = binomial(link = 'logit'),
                      data = df_model)

cat('\n--- Model Summary ---\n')
print(summary(model_centered))

# Odds Ratios and 95% Confidence Intervals
cat('\n--- Odds Ratios (OR) and 95% CI ---\n')
or_table <- exp(cbind(coef(model_centered), confint(model_centered)))
colnames(or_table) <- c('OR', 'CI_lower', 'CI_upper')
print(or_table)

# Pseudo R-squared (McFadden)
cat('\n--- Pseudo R-squared (McFadden) ---\n')
null_model <- glm(lowT2DM_growth ~ 1, family = binomial(link = 'logit'), data = df_model)
mcFadden <- 1 - logLik(model_centered)/logLik(null_model)
cat('McFadden R2:', round(as.numeric(mcFadden), 4), '\n')

# Likelihood Ratio Test
cat('\n--- Likelihood Ratio Test ---\n')
lrt <- anova(null_model, model_centered, test = 'Chisq')
print(lrt)

# AIC and BIC
cat('\n--- Model Fit Indices ---\n')
cat('AIC:', AIC(model_centered), '\n')
cat('BIC:', BIC(model_centered), '\n')

# Check multicollinearity with VIF
cat('\n--- Multicollinearity Check (VIF) ---\n')
if (requireNamespace('car', quietly = TRUE)) {
  vif_vals <- car::vif(model_centered)
  print(vif_vals)
} else {
  cat('car package not available; computing approximation...\n')
  vars <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death')
  vif_approx <- sapply(vars, function(v) {
    others <- setdiff(vars, v)
    f <- as.formula(paste(v, '~', paste(others, collapse = ' + ')))
    r2 <- summary(lm(f, data = df_model))$r.squared
    1 / (1 - r2)
  })
  print(vif_approx)
}

# Compare VIF before and after centering
cat('\n--- VIF Comparison: Original vs Centered ---\n')
model_original <- glm(lowT2DM_growth ~ covid2020 + covid_rate_2020_sq + delta_dm_death + base_dm_death,
                      family = binomial(link = 'logit'),
                      data = df_model)
if (requireNamespace('car', quietly = TRUE)) {
  vif_orig <- car::vif(model_original)
  vif_cent <- car::vif(model_centered)
  comparison <- data.frame(
    Variable = c('covid2020', 'covid2020_sq', 'covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death'),
    Model = c('Original', 'Original', 'Centered', 'Centered', 'Original/Centered', 'Original/Centered'),
    VIF = c(vif_orig[1], vif_orig[2], vif_cent[1], vif_cent[2], vif_orig[3], vif_orig[4])
  )
  print(comparison)
}

# Predicted probabilities and classification performance
cat('\n--- Classification Performance ---\n')
df_model$predicted_prob_c <- predict(model_centered, type = 'response')
df_model$predicted_class_c <- ifelse(df_model$predicted_prob_c > 0.5, 1, 0)

conf_matrix <- table(Observed = df_model$lowT2DM_growth, Predicted = df_model$predicted_class_c)
cat('Confusion Matrix:\n')
print(conf_matrix)

accuracy <- sum(diag(conf_matrix)) / sum(conf_matrix)
sensitivity <- conf_matrix[2, 2] / sum(conf_matrix[2, ])
specificity <- conf_matrix[1, 1] / sum(conf_matrix[1, ])

cat('\nAccuracy:', round(accuracy, 4), '\n')
cat('Sensitivity (Recall for Low Growth):', round(sensitivity, 4), '\n')
cat('Specificity (Recall for Normal Growth):', round(specificity, 4), '\n')

# ROC and AUC
cat('\n--- ROC Analysis ---\n')
if (requireNamespace('pROC', quietly = TRUE)) {
  roc_obj <- pROC::roc(df_model$lowT2DM_growth, df_model$predicted_prob_c)
  cat('AUC:', round(pROC::auc(roc_obj), 4), '\n')
} else {
  cat('pROC package not available.\n')
}

# Model comparison: Original vs Centered
cat('\n========================================\n')
cat('=== Model Comparison: Original vs Centered ===\n')
cat('========================================\n')

cat('\n--- Original Model (with covid2020 + covid_rate_2020_sq) ---\n')
cat('AIC:', AIC(model_original), '\n')
cat('BIC:', BIC(model_original), '\n')

cat('\n--- Centered Model (with covid2020_c + covid2020_c_sq) ---\n')
cat('AIC:', AIC(model_centered), '\n')
cat('BIC:', BIC(model_centered), '\n')

cat('\nNote: Centering a linear term and its polynomial term reduces multicollinearity\n')
cat('but does NOT change model fit (log-likelihood, AIC, BIC, predictions).\n')

cat('\n========================================\n')
cat('Centered logistic regression complete.\n')
