library(data.table)

# Load data
df <- fread('analysis_data_with_dm_death.csv')

# Check for missing values in key variables
cat('=== Missing values check ===\n')
cat('covid2020:', sum(is.na(df$covid2020)), '\n')
cat('covid_rate_2020_sq:', sum(is.na(df$covid_rate_2020_sq)), '\n')
cat('delta_dm_death:', sum(is.na(df$delta_dm_death)), '\n')
cat('base_dm_death:', sum(is.na(df$base_dm_death)), '\n')
cat('lowT2DM_growth:', sum(is.na(df$lowT2DM_growth)), '\n')

# Remove rows with missing values in key variables
df_model <- df[!is.na(covid2020) & !is.na(covid_rate_2020_sq) & 
               !is.na(delta_dm_death) & !is.na(base_dm_death) & 
               !is.na(lowT2DM_growth)]

cat('\n=== Model sample size ===\n')
cat('Original N:', nrow(df), '\n')
cat('Model N:', nrow(df_model), '\n')
cat('Low T2DM growth (1):', sum(df_model$lowT2DM_growth == 1), '\n')
cat('Normal T2DM growth (0):', sum(df_model$lowT2DM_growth == 0), '\n')

# Fit main logistic regression model
cat('\n========================================\n')
cat('=== Main Logistic Regression Model ===\n')
cat('========================================\n')

model <- glm(lowT2DM_growth ~ covid2020 + covid_rate_2020_sq + delta_dm_death + base_dm_death,
             family = binomial(link = 'logit'),
             data = df_model)

cat('\n--- Model Summary ---\n')
print(summary(model))

# Odds Ratios and 95% Confidence Intervals
cat('\n--- Odds Ratios (OR) and 95% CI ---\n')
or_table <- exp(cbind(coef(model), confint(model)))
colnames(or_table) <- c('OR', 'CI_lower', 'CI_upper')
print(or_table)

# Pseudo R-squared (McFadden)
cat('\n--- Pseudo R-squared (McFadden) ---\n')
null_model <- glm(lowT2DM_growth ~ 1, family = binomial(link = 'logit'), data = df_model)
mcFadden <- 1 - logLik(model)/logLik(null_model)
cat('McFadden R2:', round(as.numeric(mcFadden), 4), '\n')

# Cox & Snell and Nagelkerke R2 (approximation)
cat('\n--- Likelihood Ratio Test ---\n')
lrt <- anova(null_model, model, test = 'Chisq')
print(lrt)

# AIC and BIC
cat('\n--- Model Fit Indices ---\n')
cat('AIC:', AIC(model), '\n')
cat('BIC:', BIC(model), '\n')

# Check multicollinearity with VIF (if car package available)
cat('\n--- Multicollinearity Check (VIF) ---\n')
if (requireNamespace('car', quietly = TRUE)) {
  print(car::vif(model))
} else {
  cat('car package not available; computing approximation...\n')
  # Manual GVIF-like approximation for single-term variables
  vif_approx <- sapply(names(coef(model))[-1], function(v) {
    f <- as.formula(paste(v, '~', paste(setdiff(names(coef(model))[-1], v), collapse = ' + ')))
    r2 <- summary(lm(f, data = df_model))$r.squared
    1 / (1 - r2)
  })
  print(vif_approx)
}

# Predicted probabilities and classification accuracy
cat('\n--- Classification Performance ---\n')
df_model$predicted_prob <- predict(model, type = 'response')
df_model$predicted_class <- ifelse(df_model$predicted_prob > 0.5, 1, 0)

conf_matrix <- table(Observed = df_model$lowT2DM_growth, Predicted = df_model$predicted_class)
cat('Confusion Matrix:\n')
print(conf_matrix)

accuracy <- sum(diag(conf_matrix)) / sum(conf_matrix)
sensitivity <- conf_matrix[2, 2] / sum(conf_matrix[2, ])  # True positive rate
specificity <- conf_matrix[1, 1] / sum(conf_matrix[1, ])  # True negative rate

cat('\nAccuracy:', round(accuracy, 4), '\n')
cat('Sensitivity (Recall for Low Growth):', round(sensitivity, 4), '\n')
cat('Specificity (Recall for Normal Growth):', round(specificity, 4), '\n')

# ROC and AUC (if pROC available)
cat('\n--- ROC Analysis ---\n')
if (requireNamespace('pROC', quietly = TRUE)) {
  roc_obj <- pROC::roc(df_model$lowT2DM_growth, df_model$predicted_prob)
  cat('AUC:', round(pROC::auc(roc_obj), 4), '\n')
} else {
  cat('pROC package not available; skipping AUC computation.\n')
}

cat('\n========================================\n')
cat('Analysis complete.\n')
