library(data.table)
library(ggplot2)
library(pROC)
library(randomForest)
library(xgboost)
library(smotefamily)
library(gridExtra)

set.seed(42)

# ========================================
# Load and prepare data
# ========================================
df <- fread('analysis_data_with_dm_death.csv')
df_model <- df[!is.na(covid2020) & !is.na(delta_dm_death) & 
               !is.na(base_dm_death) & !is.na(lowT2DM_growth)]

covid_mean <- mean(df_model$covid2020)
df_model$covid2020_c <- df_model$covid2020 - covid_mean
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# Features and target
features <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death')
target <- 'lowT2DM_growth'

# Stratified train-test split (70/30)
n <- nrow(df_model)
n_train <- round(n * 0.7)
idx_class0 <- which(df_model[[target]] == 0)
idx_class1 <- which(df_model[[target]] == 1)

train_idx0 <- sample(idx_class0, round(length(idx_class0) * 0.7))
train_idx1 <- sample(idx_class1, round(length(idx_class1) * 0.7))
train_idx <- c(train_idx0, train_idx1)
test_idx <- setdiff(1:n, train_idx)

train_data <- df_model[train_idx]
test_data <- df_model[test_idx]

cat('=== Train/Test Split ===\n')
cat('Train N:', nrow(train_data), '| Low growth:', sum(train_data[[target]] == 1), '| Normal:', sum(train_data[[target]] == 0), '\n')
cat('Test N:', nrow(test_data), '| Low growth:', sum(test_data[[target]] == 1), '| Normal:', sum(test_data[[target]] == 0), '\n')

# ========================================
# Helper: compute metrics
# ========================================
compute_metrics <- function(y_true, y_prob, threshold = 0.5) {
  y_pred <- ifelse(y_prob > threshold, 1, 0)
  cm <- table(factor(y_true, levels = c(0, 1)), factor(y_pred, levels = c(0, 1)))
  
  # Ensure 2x2
  full_cm <- matrix(0, nrow = 2, ncol = 2, dimnames = list(c('0', '1'), c('0', '1')))
  for (i in rownames(cm)) {
    for (j in colnames(cm)) {
      full_cm[i, j] <- cm[i, j]
    }
  }
  cm <- full_cm
  
  sens <- ifelse(sum(cm[2, ]) > 0, cm[2, 2] / sum(cm[2, ]), NA)
  spec <- ifelse(sum(cm[1, ]) > 0, cm[1, 1] / sum(cm[1, ]), NA)
  ppv <- ifelse(sum(cm[, 2]) > 0, cm[2, 2] / sum(cm[, 2]), NA)
  npv <- ifelse(sum(cm[, 1]) > 0, cm[1, 1] / sum(cm[, 1]), NA)
  acc <- sum(diag(cm)) / sum(cm)
  
  roc_obj <- roc(y_true, y_prob, quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  
  # Find threshold for sensitivity >= 0.5
  coords_df <- coords(roc_obj, "all", ret = c("threshold", "sensitivity", "specificity"))
  coords_df <- as.data.frame(coords_df)
  coords_df <- coords_df[is.finite(coords_df$threshold), ]
  sens50_df <- coords_df[coords_df$sensitivity >= 0.50, ]
  if (nrow(sens50_df) > 0) {
    best_sens50 <- sens50_df[which.max(sens50_df$specificity), ]
    thresh_sens50 <- best_sens50$threshold
    sens_at_sens50 <- best_sens50$sensitivity
    spec_at_sens50 <- best_sens50$specificity
  } else {
    thresh_sens50 <- threshold
    sens_at_sens50 <- sens
    spec_at_sens50 <- spec
  }
  
  list(
    cm = cm, sensitivity = sens, specificity = spec, ppv = ppv, npv = npv, accuracy = acc,
    auc = auc_val, threshold_sens50 = thresh_sens50, 
    sens_at_sens50 = sens_at_sens50, spec_at_sens50 = spec_at_sens50,
    y_true = y_true, y_prob = y_prob
  )
}

results_list <- list()

# ========================================
# Model 1: Weighted Logistic Regression
# ========================================
cat('\n========================================\n')
cat('=== Model 1: Weighted Logistic Regression ===\n')
cat('========================================\n')

# Use inverse class frequency weights
weights <- ifelse(train_data[[target]] == 1, 
                  sum(train_data[[target]] == 0) / sum(train_data[[target]] == 1),
                  1)

model_weighted <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                      family = binomial(link = 'logit'),
                      data = train_data,
                      weights = weights)

prob_train_w <- predict(model_weighted, newdata = train_data, type = 'response')
prob_test_w <- predict(model_weighted, newdata = test_data, type = 'response')

metrics_w_test <- compute_metrics(test_data[[target]], prob_test_w)
cat('Test AUC:', round(metrics_w_test$auc, 4), '\n')
cat('Test Sensitivity (default 0.5):', round(metrics_w_test$sensitivity, 4), '\n')
cat('Test Specificity (default 0.5):', round(metrics_w_test$specificity, 4), '\n')
cat('Test Sensitivity (Sens>=50% thresh):', round(metrics_w_test$sens_at_sens50, 4), '\n')
cat('Test Specificity (Sens>=50% thresh):', round(metrics_w_test$spec_at_sens50, 4), '\n')

results_list[['Weighted Logistic']] <- metrics_w_test

# ========================================
# Model 2: SMOTE + Logistic Regression
# ========================================
cat('\n========================================\n')
cat('=== Model 2: SMOTE + Logistic Regression ===\n')
cat('========================================\n')

X_train <- as.data.frame(train_data[, ..features])
y_train <- train_data[[target]]

smote_result <- SMOTE(X_train, y_train, K = 5, dup_size = 0)
X_smote <- smote_result$data[, 1:ncol(X_train)]
y_smote <- smote_result$data[, ncol(X_train) + 1]

cat('SMOTE train N:', nrow(X_smote), '| Low growth:', sum(y_smote == 1), '| Normal:', sum(y_smote == 0), '\n')

train_smote <- as.data.frame(X_smote)
colnames(train_smote) <- features
train_smote[[target]] <- as.numeric(as.character(y_smote))

model_smote <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                   family = binomial(link = 'logit'),
                   data = train_smote)

prob_train_s <- predict(model_smote, newdata = train_data, type = 'response')
prob_test_s <- predict(model_smote, newdata = test_data, type = 'response')

metrics_s_test <- compute_metrics(test_data[[target]], prob_test_s)
cat('Test AUC:', round(metrics_s_test$auc, 4), '\n')
cat('Test Sensitivity (default 0.5):', round(metrics_s_test$sensitivity, 4), '\n')
cat('Test Specificity (default 0.5):', round(metrics_s_test$specificity, 4), '\n')
cat('Test Sensitivity (Sens>=50% thresh):', round(metrics_s_test$sens_at_sens50, 4), '\n')
cat('Test Specificity (Sens>=50% thresh):', round(metrics_s_test$spec_at_sens50, 4), '\n')

results_list[['SMOTE + Logistic']] <- metrics_s_test

# ========================================
# Model 3: Random Forest
# ========================================
cat('\n========================================\n')
cat('=== Model 3: Random Forest ===\n')
cat('========================================\n')

# Create balanced train data for RF by downsampling majority class
# (Alternatively use classwt, but downsampling often works better for RF)
train_rf <- rbind(
  train_data[train_data[[target]] == 1],
  train_data[sample(which(train_data[[target]] == 0), sum(train_data[[target]] == 1) * 3, replace = FALSE)]
)

model_rf <- randomForest(
  x = train_rf[, ..features],
  y = as.factor(train_rf[[target]]),
  ntree = 500,
  mtry = 2,
  importance = TRUE
)

prob_test_rf <- predict(model_rf, newdata = test_data[, ..features], type = 'prob')[, 2]

metrics_rf_test <- compute_metrics(test_data[[target]], prob_test_rf)
cat('Test AUC:', round(metrics_rf_test$auc, 4), '\n')
cat('Test Sensitivity (default 0.5):', round(metrics_rf_test$sensitivity, 4), '\n')
cat('Test Specificity (default 0.5):', round(metrics_rf_test$specificity, 4), '\n')
cat('Test Sensitivity (Sens>=50% thresh):', round(metrics_rf_test$sens_at_sens50, 4), '\n')
cat('Test Specificity (Sens>=50% thresh):', round(metrics_rf_test$spec_at_sens50, 4), '\n')

cat('\nVariable Importance (Random Forest):\n')
print(importance(model_rf))

results_list[['Random Forest']] <- metrics_rf_test

# ========================================
# Model 4: XGBoost
# ========================================
cat('\n========================================\n')
cat('=== Model 4: XGBoost ===\n')
cat('========================================\n')

dtrain <- xgb.DMatrix(data = as.matrix(train_data[, ..features]), label = train_data[[target]])
dtest <- xgb.DMatrix(data = as.matrix(test_data[, ..features]), label = test_data[[target]])

# Compute scale_pos_weight for imbalance
scale_pos_weight <- sum(train_data[[target]] == 0) / sum(train_data[[target]] == 1)
cat('scale_pos_weight:', round(scale_pos_weight, 2), '\n')

params <- list(
  objective = 'binary:logistic',
  eval_metric = 'auc',
  max_depth = 4,
  eta = 0.1,
  subsample = 0.8,
  colsample_bytree = 0.8,
  scale_pos_weight = scale_pos_weight
)

model_xgb <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 200,
  watchlist = list(test = dtest),
  early_stopping_rounds = 20,
  verbose = 0
)

prob_test_xgb <- predict(model_xgb, newdata = dtest)

metrics_xgb_test <- compute_metrics(test_data[[target]], prob_test_xgb)
cat('Test AUC:', round(metrics_xgb_test$auc, 4), '\n')
cat('Test Sensitivity (default 0.5):', round(metrics_xgb_test$sensitivity, 4), '\n')
cat('Test Specificity (default 0.5):', round(metrics_xgb_test$specificity, 4), '\n')
cat('Test Sensitivity (Sens>=50% thresh):', round(metrics_xgb_test$sens_at_sens50, 4), '\n')
cat('Test Specificity (Sens>=50% thresh):', round(metrics_xgb_test$spec_at_sens50, 4), '\n')

# Feature importance
importance_xgb <- xgb.importance(model = model_xgb)
cat('\nXGBoost Feature Importance:\n')
print(importance_xgb)

results_list[['XGBoost']] <- metrics_xgb_test

# ========================================
# Model 5: Baseline (Unweighted Logistic) on test set
# ========================================
model_baseline <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                      family = binomial(link = 'logit'),
                      data = train_data)
prob_test_base <- predict(model_baseline, newdata = test_data, type = 'response')
metrics_base_test <- compute_metrics(test_data[[target]], prob_test_base)
results_list[['Baseline Logistic']] <- metrics_base_test

# ========================================
# Summary Comparison Table
# ========================================
cat('\n========================================\n')
cat('=== Model Comparison (Test Set) ===\n')
cat('========================================\n')

comparison <- data.frame(
  Model = c('Baseline Logistic', 'Weighted Logistic', 'SMOTE + Logistic', 'Random Forest', 'XGBoost'),
  AUC = sapply(results_list, function(m) round(m$auc, 4)),
  Sens_0.5 = sapply(results_list, function(m) round(m$sensitivity, 4)),
  Spec_0.5 = sapply(results_list, function(m) round(m$specificity, 4)),
  Acc_0.5 = sapply(results_list, function(m) round(m$accuracy, 4)),
  Thresh_Sens50 = sapply(results_list, function(m) round(m$threshold_sens50, 4)),
  Sens_Sens50 = sapply(results_list, function(m) round(m$sens_at_sens50, 4)),
  Spec_Sens50 = sapply(results_list, function(m) round(m$spec_at_sens50, 4))
)

rownames(comparison) <- NULL
print(comparison)

# ========================================
# Plot 1: ROC Curves Comparison
# ========================================
roc_base <- roc(results_list[['Baseline Logistic']]$y_true, results_list[['Baseline Logistic']]$y_prob, quiet = TRUE)
roc_w <- roc(results_list[['Weighted Logistic']]$y_true, results_list[['Weighted Logistic']]$y_prob, quiet = TRUE)
roc_s <- roc(results_list[['SMOTE + Logistic']]$y_true, results_list[['SMOTE + Logistic']]$y_prob, quiet = TRUE)
roc_rf <- roc(results_list[['Random Forest']]$y_true, results_list[['Random Forest']]$y_prob, quiet = TRUE)
roc_xgb <- roc(results_list[['XGBoost']]$y_true, results_list[['XGBoost']]$y_prob, quiet = TRUE)

roc_data <- rbind(
  data.frame(Specificity = rev(roc_base$specificities), Sensitivity = rev(roc_base$sensitivities), Model = paste0('Baseline Logistic (AUC=', round(auc(roc_base), 3), ')')),
  data.frame(Specificity = rev(roc_w$specificities), Sensitivity = rev(roc_w$sensitivities), Model = paste0('Weighted Logistic (AUC=', round(auc(roc_w), 3), ')')),
  data.frame(Specificity = rev(roc_s$specificities), Sensitivity = rev(roc_s$sensitivities), Model = paste0('SMOTE + Logistic (AUC=', round(auc(roc_s), 3), ')')),
  data.frame(Specificity = rev(roc_rf$specificities), Sensitivity = rev(roc_rf$sensitivities), Model = paste0('Random Forest (AUC=', round(auc(roc_rf), 3), ')')),
  data.frame(Specificity = rev(roc_xgb$specificities), Sensitivity = rev(roc_xgb$sensitivities), Model = paste0('XGBoost (AUC=', round(auc(roc_xgb), 3), ')'))
)

p_roc <- ggplot(roc_data, aes(x = 1 - Specificity, y = Sensitivity, color = Model)) +
  geom_line(linewidth = 1) +
  geom_abline(intercept = 0, slope = 1, linetype = 'dashed', color = 'grey60') +
  scale_color_manual(values = c('#999999', '#E94F37', '#2E86AB', '#6B5B95', '#F18F01')) +
  labs(
    title = 'ROC Curves: Model Comparison (Test Set)',
    subtitle = paste0('N test = ', nrow(test_data), ' | Low growth = ', sum(test_data[[target]] == 1)),
    x = '1 - Specificity (False Positive Rate)',
    y = 'Sensitivity (True Positive Rate)',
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

ggsave('fig_model_comparison_roc.png', p_roc, width = 8, height = 7, dpi = 300)
cat('\nSaved fig_model_comparison_roc.png\n')

# ========================================
# Plot 2: Barplot of AUC and Sensitivity
# ========================================
metrics_long <- data.frame(
  Model = rep(comparison$Model, 3),
  Metric = rep(c('AUC', 'Sensitivity (default)', 'Sensitivity (Sens>=50%)'), each = 5),
  Value = c(comparison$AUC, comparison$Sens_0.5, comparison$Sens_Sens50)
)

p_bar <- ggplot(metrics_long, aes(x = reorder(Model, -Value), y = Value, fill = Metric)) +
  geom_bar(stat = 'identity', position = 'dodge', width = 0.7) +
  geom_hline(yintercept = 0.5, linetype = 'dashed', color = 'grey40') +
  scale_fill_manual(values = c('AUC' = '#2E86AB', 'Sensitivity (default)' = '#E94F37', 'Sensitivity (Sens>=50%)' = '#6B5B95')) +
  coord_flip() +
  labs(
    title = 'Model Performance Comparison (Test Set)',
    subtitle = 'Higher is better; dashed line = 50% sensitivity benchmark',
    x = NULL,
    y = 'Value',
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_model_comparison_bar.png', p_bar, width = 9, height = 6, dpi = 300)
cat('Saved fig_model_comparison_bar.png\n')

# ========================================
# Plot 3: Confusion Matrices for Best Models
# ========================================
cm_plot <- function(cm, title, subtitle) {
  cm_df <- expand.grid(Observed = c('Low growth (1)', 'Normal growth (0)'),
                       Predicted = c('Predicted: Low', 'Predicted: Normal'))
  cm_df$Count <- c(cm[2, 2], cm[1, 2], cm[2, 1], cm[1, 1])
  
  ggplot(cm_df, aes(x = Predicted, y = Observed, fill = Count)) +
    geom_tile(color = 'white', linewidth = 1) +
    geom_text(aes(label = Count), size = 7, fontface = 'bold', color = 'white') +
    scale_fill_gradient(low = '#8FBDD3', high = '#2E86AB') +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = 'bold', size = 12),
      plot.subtitle = element_text(size = 9, color = 'grey30'),
      legend.position = 'none',
      panel.grid = element_blank(),
      axis.text = element_text(size = 10, face = 'bold')
    )
}

p_cm_base <- cm_plot(results_list[['Baseline Logistic']]$cm,
                     'Baseline Logistic', paste('Sens =', round(results_list[['Baseline Logistic']]$sensitivity, 3)))
p_cm_xgb <- cm_plot(results_list[['XGBoost']]$cm,
                    'XGBoost', paste('Sens =', round(results_list[['XGBoost']]$sensitivity, 3)))
p_cm_rf <- cm_plot(results_list[['Random Forest']]$cm,
                   'Random Forest', paste('Sens =', round(results_list[['Random Forest']]$sensitivity, 3)))

p_cm_best <- grid.arrange(p_cm_base, p_cm_xgb, p_cm_rf, ncol = 3,
                          top = grid::textGrob('Confusion Matrices: Top Models (Default Threshold 0.5)', 
                                               gp = grid::gpar(fontsize = 15, fontface = 'bold')))

ggsave('fig_confusion_best_models.png', p_cm_best, width = 12, height = 4.5, dpi = 300)
cat('Saved fig_confusion_best_models.png\n')

cat('\n========================================\n')
cat('Advanced model comparison complete.\n')
