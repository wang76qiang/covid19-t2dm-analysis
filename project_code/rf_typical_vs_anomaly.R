library(data.table)
library(randomForest)
library(pROC)
library(ggplot2)
library(gridExtra)

set.seed(42)

# ========================================
# Load data and define groups
# ========================================
df <- fread('analysis_data_enhanced.csv')
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death)]

mean_covid <- mean(df_model$covid2020, na.rm=TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

m4 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death + 
            stringency_proxy + hospital_beds_per_1000 + physicians_per_1000 + obesity_rate,
          family=binomial, data=df_model)
df_model$pred_m4 <- predict(m4, type='response')

# Anomaly: hard misclassifications
anomaly <- df_model[(lowT2DM_growth == 1 & pred_m4 < 0.2) | (lowT2DM_growth == 0 & pred_m4 > 0.5)]
typical <- df_model[!location_name %in% anomaly$location_name]

cat('========================================\n')
cat('=== Group Definitions ===\n')
cat('========================================\n')
cat('Anomaly group:', nrow(anomaly), 'countries\n')
cat('  - False negatives (actual=1, pred<0.2):', nrow(anomaly[lowT2DM_growth==1]), '\n')
cat('  - False positives (actual=0, pred>0.5):', nrow(anomaly[lowT2DM_growth==0]), '\n')
print(anomaly[, .(location_name, lowT2DM_growth, pred_m4)])
cat('\nTypical group:', nrow(typical), 'countries\n')
cat('  - Low growth:', sum(typical$lowT2DM_growth==1), '\n')
cat('  - Normal growth:', sum(typical$lowT2DM_growth==0), '\n')

# ========================================
# Helper: compute AUC and metrics
# ========================================
compute_metrics <- function(y_true, y_prob) {
  roc_obj <- roc(y_true, y_prob, quiet = TRUE)
  auc_val <- as.numeric(auc(roc_obj))
  y_pred <- ifelse(y_prob > 0.5, 1, 0)
  cm <- table(factor(y_true, levels=c(0,1)), factor(y_pred, levels=c(0,1)))
  full_cm <- matrix(0, nrow=2, ncol=2, dimnames=list(c('0','1'), c('0','1')))
  for (i in rownames(cm)) for (j in colnames(cm)) full_cm[i,j] <- cm[i,j]
  sens <- ifelse(sum(full_cm[2,])>0, full_cm[2,2]/sum(full_cm[2,]), NA)
  spec <- ifelse(sum(full_cm[1,])>0, full_cm[1,1]/sum(full_cm[1,]), NA)
  acc <- sum(diag(full_cm))/sum(full_cm)
  list(auc=auc_val, sensitivity=sens, specificity=spec, accuracy=acc, roc=roc_obj, cm=full_cm)
}

# ========================================
# Train-Test Split within Typical Group
# ========================================
target <- 'lowT2DM_growth'
idx_class0 <- which(typical[[target]] == 0)
idx_class1 <- which(typical[[target]] == 1)

train_idx0 <- sample(idx_class0, round(length(idx_class0) * 0.7))
train_idx1 <- sample(idx_class1, round(length(idx_class1) * 0.7))
train_idx <- c(train_idx0, train_idx1)
test_idx <- setdiff(1:nrow(typical), train_idx)

train_typical <- typical[train_idx]
test_typical <- typical[test_idx]

cat('\n========================================\n')
cat('=== Typical Group Train/Test Split ===\n')
cat('========================================\n')
cat('Train N:', nrow(train_typical), '| Low:', sum(train_typical[[target]]==1), '| Normal:', sum(train_typical[[target]]==0), '\n')
cat('Test N:', nrow(test_typical), '| Low:', sum(test_typical[[target]]==1), '| Normal:', sum(test_typical[[target]]==0), '\n')

# ========================================
# Model A: RF on Typical Group (Original 4 Features)
# ========================================
features_orig <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death')

train_rf_orig <- rbind(
  train_typical[train_typical[[target]] == 1],
  train_typical[sample(which(train_typical[[target]] == 0), sum(train_typical[[target]] == 1) * 3, replace = FALSE)]
)

rf_typical_orig <- randomForest(
  x = train_rf_orig[, ..features_orig],
  y = as.factor(train_rf_orig[[target]]),
  ntree = 500, mtry = 2, importance = TRUE
)

# Test on typical test set
prob_test_typical_orig <- predict(rf_typical_orig, newdata = test_typical[, ..features_orig], type = 'prob')[, 2]
metrics_typical_orig <- compute_metrics(test_typical[[target]], prob_test_typical_orig)

# Test on anomaly group
prob_anomaly_orig <- predict(rf_typical_orig, newdata = anomaly[, ..features_orig], type = 'prob')[, 2]
metrics_anomaly_orig <- compute_metrics(anomaly[[target]], prob_anomaly_orig)

# Test on full dataset (typical + anomaly)
prob_full_orig <- predict(rf_typical_orig, newdata = df_model[, ..features_orig], type = 'prob')[, 2]
metrics_full_orig <- compute_metrics(df_model[[target]], prob_full_orig)

cat('\n========================================\n')
cat('=== RF Typical (Original Features) ===\n')
cat('========================================\n')
cat('Test on Typical: AUC =', round(metrics_typical_orig$auc, 4), 
    '| Sens =', round(metrics_typical_orig$sensitivity, 4),
    '| Spec =', round(metrics_typical_orig$specificity, 4), '\n')
cat('Test on Anomaly: AUC =', round(metrics_anomaly_orig$auc, 4),
    '| Sens =', round(metrics_anomaly_orig$sensitivity, 4),
    '| Spec =', round(metrics_anomaly_orig$specificity, 4), '\n')
cat('Test on Full:    AUC =', round(metrics_full_orig$auc, 4),
    '| Sens =', round(metrics_full_orig$sensitivity, 4),
    '| Spec =', round(metrics_full_orig$specificity, 4), '\n')

# ========================================
# Model B: RF on Typical Group (Enhanced 8 Features)
# ========================================
features_enh <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death',
                  'stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')

train_rf_enh <- rbind(
  train_typical[train_typical[[target]] == 1],
  train_typical[sample(which(train_typical[[target]] == 0), sum(train_typical[[target]] == 1) * 3, replace = FALSE)]
)

rf_typical_enh <- randomForest(
  x = train_rf_enh[, ..features_enh],
  y = as.factor(train_rf_enh[[target]]),
  ntree = 500, mtry = 3, importance = TRUE
)

prob_test_typical_enh <- predict(rf_typical_enh, newdata = test_typical[, ..features_enh], type = 'prob')[, 2]
metrics_typical_enh <- compute_metrics(test_typical[[target]], prob_test_typical_enh)

prob_anomaly_enh <- predict(rf_typical_enh, newdata = anomaly[, ..features_enh], type = 'prob')[, 2]
metrics_anomaly_enh <- compute_metrics(anomaly[[target]], prob_anomaly_enh)

prob_full_enh <- predict(rf_typical_enh, newdata = df_model[, ..features_enh], type = 'prob')[, 2]
metrics_full_enh <- compute_metrics(df_model[[target]], prob_full_enh)

cat('\n========================================\n')
cat('=== RF Typical (Enhanced Features) ===\n')
cat('========================================\n')
cat('Test on Typical: AUC =', round(metrics_typical_enh$auc, 4), 
    '| Sens =', round(metrics_typical_enh$sensitivity, 4),
    '| Spec =', round(metrics_typical_enh$specificity, 4), '\n')
cat('Test on Anomaly: AUC =', round(metrics_anomaly_enh$auc, 4),
    '| Sens =', round(metrics_anomaly_enh$sensitivity, 4),
    '| Spec =', round(metrics_anomaly_enh$specificity, 4), '\n')
cat('Test on Full:    AUC =', round(metrics_full_enh$auc, 4),
    '| Sens =', round(metrics_full_enh$sensitivity, 4),
    '| Spec =', round(metrics_full_enh$specificity, 4), '\n')

# ========================================
# Model C: RF on Full Dataset (Baseline for comparison)
# ========================================
# Use same split but on full data
n_full <- nrow(df_model)
idx0_full <- which(df_model[[target]] == 0)
idx1_full <- which(df_model[[target]] == 1)
train_idx0_full <- sample(idx0_full, round(length(idx0_full) * 0.7))
train_idx1_full <- sample(idx1_full, round(length(idx1_full) * 0.7))
train_idx_full <- c(train_idx0_full, train_idx1_full)
test_idx_full <- setdiff(1:n_full, train_idx_full)

train_full <- df_model[train_idx_full]
test_full <- df_model[test_idx_full]

train_rf_full <- rbind(
  train_full[train_full[[target]] == 1],
  train_full[sample(which(train_full[[target]] == 0), sum(train_full[[target]] == 1) * 3, replace = FALSE)]
)

rf_full_orig <- randomForest(
  x = train_rf_full[, ..features_orig],
  y = as.factor(train_rf_full[[target]]),
  ntree = 500, mtry = 2, importance = TRUE
)

prob_test_full_orig <- predict(rf_full_orig, newdata = test_full[, ..features_orig], type = 'prob')[, 2]
metrics_full_baseline <- compute_metrics(test_full[[target]], prob_test_full_orig)

rf_full_enh <- randomForest(
  x = train_rf_full[, ..features_enh],
  y = as.factor(train_rf_full[[target]]),
  ntree = 500, mtry = 3, importance = TRUE
)

prob_test_full_enh <- predict(rf_full_enh, newdata = test_full[, ..features_enh], type = 'prob')[, 2]
metrics_full_baseline_enh <- compute_metrics(test_full[[target]], prob_test_full_enh)

cat('\n========================================\n')
cat('=== RF Full Dataset (Baseline) ===\n')
cat('========================================\n')
cat('Original Features: AUC =', round(metrics_full_baseline$auc, 4),
    '| Sens =', round(metrics_full_baseline$sensitivity, 4),
    '| Spec =', round(metrics_full_baseline$specificity, 4), '\n')
cat('Enhanced Features: AUC =', round(metrics_full_baseline_enh$auc, 4),
    '| Sens =', round(metrics_full_baseline_enh$sensitivity, 4),
    '| Spec =', round(metrics_full_baseline_enh$specificity, 4), '\n')

# ========================================
# Summary Comparison Table
# ========================================
comparison <- data.frame(
  Model = c('Full-Original', 'Full-Enhanced', 'Typical-Original', 'Typical-Enhanced'),
  TrainSet = c('Full', 'Full', 'Typical', 'Typical'),
  Features = c('Original(4)', 'Enhanced(8)', 'Original(4)', 'Enhanced(8)'),
  TestTypical_AUC = c(NA, NA, round(metrics_typical_orig$auc, 4), round(metrics_typical_enh$auc, 4)),
  TestAnomaly_AUC = c(NA, NA, round(metrics_anomaly_orig$auc, 4), round(metrics_anomaly_enh$auc, 4)),
  TestFull_AUC = c(round(metrics_full_baseline$auc, 4), round(metrics_full_baseline_enh$auc, 4),
                   round(metrics_full_orig$auc, 4), round(metrics_full_enh$auc, 4)),
  TestTypical_Sens = c(NA, NA, round(metrics_typical_orig$sensitivity, 4), round(metrics_typical_enh$sensitivity, 4)),
  TestAnomaly_Sens = c(NA, NA, round(metrics_anomaly_orig$sensitivity, 4), round(metrics_anomaly_enh$sensitivity, 4))
)

cat('\n========================================\n')
cat('=== Summary Comparison ===\n')
cat('========================================\n')
print(comparison)

# ========================================
# Save predictions
# ========================================
pred_summary <- data.table(
  location_name = df_model$location_name,
  actual = df_model$lowT2DM_growth,
  group = ifelse(df_model$location_name %in% anomaly$location_name, 'anomaly', 'typical'),
  pred_logistic = df_model$pred_m4,
  pred_rf_typical_orig = prob_full_orig,
  pred_rf_typical_enh = prob_full_enh
)
fwrite(pred_summary, 'rf_typical_predictions.csv')

# ========================================
# Plot 1: AUC Comparison Bar Chart
# ========================================
auc_df <- data.frame(
  Model = c('Full-Orig', 'Full-Enh', 'Typical-Orig', 'Typical-Enh'),
  AUC = c(metrics_full_baseline$auc, metrics_full_baseline_enh$auc,
          metrics_full_orig$auc, metrics_full_enh$auc),
  FeatureSet = c('Original(4)', 'Enhanced(8)', 'Original(4)', 'Enhanced(8)'),
  TrainSet = c('Full', 'Full', 'Typical', 'Typical')
)

p1 <- ggplot(auc_df, aes(x=reorder(Model, -AUC), y=AUC, fill=FeatureSet)) +
  geom_bar(stat='identity', alpha=0.85, width=0.6) +
  geom_text(aes(label=round(AUC, 3)), vjust=-0.5, size=4.5) +
  geom_hline(yintercept=0.5, linetype='dashed', color='red') +
  ylim(0, 1) +
  labs(title='RF AUC Comparison: Full vs Typical Group Training',
       subtitle='Tested on full dataset (126 countries)',
       x='', y='AUC', fill='Features') +
  theme_minimal() +
  theme(legend.position='bottom')
ggsave('fig_rf_typical_auc_comparison.png', p1, width=9, height=6, dpi=150)

# ========================================
# Plot 2: ROC Curves
# ========================================
roc_full_orig <- roc(test_full[[target]], prob_test_full_orig, quiet=TRUE)
roc_full_enh <- roc(test_full[[target]], prob_test_full_enh, quiet=TRUE)
roc_typ_orig <- roc(df_model[[target]], prob_full_orig, quiet=TRUE)
roc_typ_enh <- roc(df_model[[target]], prob_full_enh, quiet=TRUE)

roc_data <- rbind(
  data.frame(Specificity=rev(roc_full_orig$specificities), Sensitivity=rev(roc_full_orig$sensitivities),
             Model=paste0('Full-Original (AUC=', round(auc(roc_full_orig), 3), ')')),
  data.frame(Specificity=rev(roc_full_enh$specificities), Sensitivity=rev(roc_full_enh$sensitivities),
             Model=paste0('Full-Enhanced (AUC=', round(auc(roc_full_enh), 3), ')')),
  data.frame(Specificity=rev(roc_typ_orig$specificities), Sensitivity=rev(roc_typ_orig$sensitivities),
             Model=paste0('Typical-Original (AUC=', round(auc(roc_typ_orig), 3), ')')),
  data.frame(Specificity=rev(roc_typ_enh$specificities), Sensitivity=rev(roc_typ_enh$sensitivities),
             Model=paste0('Typical-Enhanced (AUC=', round(auc(roc_typ_enh), 3), ')'))
)

p2 <- ggplot(roc_data, aes(x=1-Specificity, y=Sensitivity, color=Model)) +
  geom_line(linewidth=1) +
  geom_abline(intercept=0, slope=1, linetype='dashed', color='grey60') +
  scale_color_manual(values=c('#999999', '#2E86AB', '#E94F37', '#6B5B95')) +
  labs(title='ROC Curves: RF Trained on Full vs Typical Group',
       x='1 - Specificity', y='Sensitivity', color=NULL) +
  theme_minimal() +
  theme(legend.position='bottom')
ggsave('fig_rf_typical_roc_comparison.png', p2, width=9, height=7, dpi=150)

# ========================================
# Plot 3: Predictions on Anomaly Countries
# ========================================
anom_pred <- data.table(
  location_name = anomaly$location_name,
  actual = anomaly$lowT2DM_growth,
  logistic = anomaly$pred_m4,
  rf_typical_orig = prob_anomaly_orig,
  rf_typical_enh = prob_anomaly_enh
)
anom_long <- melt(anom_pred, id.vars=c('location_name', 'actual'),
                  measure.vars=c('logistic', 'rf_typical_orig', 'rf_typical_enh'),
                  variable.name='model', value.name='probability')
anom_long$model <- factor(anom_long$model, 
                          levels=c('logistic', 'rf_typical_orig', 'rf_typical_enh'),
                          labels=c('Logistic', 'RF-Typical-Orig', 'RF-Typical-Enh'))

p3 <- ggplot(anom_long, aes(x=location_name, y=probability, fill=model)) +
  geom_bar(stat='identity', position='dodge', alpha=0.85, width=0.75) +
  geom_hline(yintercept=0.5, linetype='dashed', color='red') +
  scale_fill_manual(values=c('Logistic'='steelblue', 'RF-Typical-Orig'='coral', 'RF-Typical-Enh'='darkgreen')) +
  labs(title='Anomaly Countries: Predicted Probabilities by Model',
       x='', y='Predicted Probability', fill='Model') +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=30, hjust=1), legend.position='bottom')
ggsave('fig_rf_anomaly_predictions.png', p3, width=11, height=6, dpi=150)

cat('\nSaved all plots and predictions.\n')
