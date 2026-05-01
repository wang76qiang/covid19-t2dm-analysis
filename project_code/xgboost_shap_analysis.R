library(data.table)
library(xgboost)
library(pROC)
library(shapviz)
library(ggplot2)

set.seed(42)

# ========================================
# Load and prepare data
# ========================================
df <- fread('analysis_data_enhanced.csv')
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death)]

mean_covid <- mean(df_model$covid2020, na.rm=TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# 8 features (excluding redundant retail_recreation_mean)
features <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death',
              'stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')
target <- 'lowT2DM_growth'

# Load anomaly group definitions
groups <- fread('country_groups.csv')
df_model <- merge(df_model, groups[, .(location_name, group)], by='location_name', all.x=TRUE)

X_all <- as.matrix(df_model[, ..features])
y_all <- df_model[[target]]

cat('Dataset:', nrow(df_model), 'countries | Low growth:', sum(y_all==1), '| Normal:', sum(y_all==0), '\n')

# ========================================
# Helper: compute metrics
# ========================================
compute_metrics <- function(y_true, y_prob) {
  roc_obj <- roc(y_true, y_prob, quiet=TRUE)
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
# Create stratified folds for CV
# ========================================
create_folds <- function(y, nfolds=5) {
  idx0 <- which(y == 0)
  idx1 <- which(y == 1)
  folds0 <- sample(rep(1:nfolds, length.out=length(idx0)))
  folds1 <- sample(rep(1:nfolds, length.out=length(idx1)))
  fold_vec <- integer(length(y))
  fold_vec[idx0] <- folds0
  fold_vec[idx1] <- folds1
  folds <- lapply(1:nfolds, function(k) which(fold_vec == k))
  return(folds)
}

# ========================================
# Hyperparameter Tuning via 5-Fold CV
# ========================================
cat('\n========================================\n')
cat('=== XGBoost Hyperparameter Tuning ===\n')
cat('========================================\n')

folds <- create_folds(y_all, 5)

best_auc <- 0
best_params <- list()

# Grid search over key parameters
for (md in c(2, 3, 4)) {
  for (eta_val in c(0.01, 0.03, 0.05, 0.1)) {
    for (mcw in c(1, 3, 5)) {
      for (lam in c(0, 1, 2)) {
        params <- list(
          objective = 'binary:logistic',
          eval_metric = 'auc',
          max_depth = md,
          eta = eta_val,
          subsample = 0.8,
          colsample_bytree = 0.8,
          min_child_weight = mcw,
          lambda = lam,
          alpha = 0
        )
        
        cv_result <- xgb.cv(
          params = params,
          data = xgb.DMatrix(data = X_all, label = y_all),
          nrounds = 300,
          folds = folds,
          early_stopping_rounds = 30,
          verbose = 0,
          showsd = FALSE
        )
        
        best_iter <- cv_result$early_stop$best_iteration
        if (is.null(best_iter) || length(best_iter) == 0) {
          best_iter <- which.max(cv_result$evaluation_log$test_auc_mean)
        }
        mean_auc <- cv_result$evaluation_log$test_auc_mean[best_iter]
        
        if (mean_auc > best_auc) {
          best_auc <- mean_auc
          best_params <- list(max_depth=md, eta=eta_val, min_child_weight=mcw, lambda=lam,
                              subsample=0.8, colsample_bytree=0.8, nrounds=best_iter)
        }
      }
    }
  }
}

cat('Best CV AUC:', round(best_auc, 4), '\n')
cat('Best params: max_depth=', best_params$max_depth, ', eta=', best_params$eta,
    ', min_child_weight=', best_params$min_child_weight, ', lambda=', best_params$lambda,
    ', nrounds=', best_params$nrounds, '\n')

# Fine-tune subsample and colsample
best_auc2 <- best_auc
for (ss in c(0.7, 0.8, 0.9)) {
  for (cs in c(0.7, 0.8, 0.9)) {
    params <- list(
      objective = 'binary:logistic',
      eval_metric = 'auc',
      max_depth = best_params$max_depth,
      eta = best_params$eta,
      subsample = ss,
      colsample_bytree = cs,
      min_child_weight = best_params$min_child_weight,
      lambda = best_params$lambda,
      alpha = 0
    )
    
    cv_result <- xgb.cv(
      params = params,
      data = xgb.DMatrix(data = X_all, label = y_all),
      nrounds = 300,
      folds = folds,
      early_stopping_rounds = 30,
      verbose = 0,
      showsd = FALSE
    )
    
    best_iter <- cv_result$early_stop$best_iteration
    if (is.null(best_iter) || length(best_iter) == 0) {
      best_iter <- which.max(cv_result$evaluation_log$test_auc_mean)
    }
    mean_auc <- cv_result$evaluation_log$test_auc_mean[best_iter]
    
    if (mean_auc > best_auc2) {
      best_auc2 <- mean_auc
      best_params$subsample <- ss
      best_params$colsample_bytree <- cs
      best_params$nrounds <- best_iter
    }
  }
}

cat('Final CV AUC:', round(best_auc2, 4), '\n')
cat('Final params: max_depth=', best_params$max_depth, ', eta=', best_params$eta,
    ', min_child_weight=', best_params$min_child_weight, ', lambda=', best_params$lambda,
    ', subsample=', best_params$subsample, ', colsample_bytree=', best_params$colsample_bytree,
    ', nrounds=', best_params$nrounds, '\n')

# ========================================
# Train Final Model on Full Data
# ========================================
final_params <- list(
  objective = 'binary:logistic',
  eval_metric = 'auc',
  max_depth = best_params$max_depth,
  eta = best_params$eta,
  subsample = best_params$subsample,
  colsample_bytree = best_params$colsample_bytree,
  min_child_weight = best_params$min_child_weight,
  lambda = best_params$lambda,
  alpha = 0
)

model_xgb <- xgb.train(
  params = final_params,
  data = xgb.DMatrix(data = X_all, label = y_all),
  nrounds = best_params$nrounds
)

prob_xgb <- predict(model_xgb, newdata = X_all)
metrics_xgb <- compute_metrics(y_all, prob_xgb)

cat('\n========================================\n')
cat('=== Final XGBoost Performance ===\n')
cat('========================================\n')
cat('AUC:', round(metrics_xgb$auc, 4), '\n')
cat('Sensitivity:', round(metrics_xgb$sensitivity, 4), '\n')
cat('Specificity:', round(metrics_xgb$specificity, 4), '\n')
cat('Accuracy:', round(metrics_xgb$accuracy, 4), '\n')

# Feature importance
importance_xgb <- xgb.importance(model = model_xgb)
cat('\nXGBoost Feature Importance:\n')
print(importance_xgb)

# Save predictions
df_model$pred_xgb <- prob_xgb
fwrite(df_model[, c('location_name', 'lowT2DM_growth', 'group', 'pred_xgb', features), with=FALSE], 'xgboost_predictions.csv')

# ========================================
# SHAP Values Computation
# ========================================
cat('\n========================================\n')
cat('=== Computing SHAP Values ===\n')
cat('========================================\n')

shap_values <- shapviz(model_xgb, X_pred = X_all, X = df_model[, ..features])

# ========================================
# SHAP Plot 1: Summary beeswarm
# ========================================
p_shap_summary <- sv_importance(shap_values, kind = 'beeswarm', show_numbers = TRUE) +
  ggtitle('SHAP Summary: Feature Impact on T2DM Low Growth Prediction') +
  theme(plot.title = element_text(face='bold', size=12))
ggsave('fig_xgboost_shap_summary.png', p_shap_summary, width=10, height=7, dpi=150)
cat('Saved fig_xgboost_shap_summary.png\n')

# ========================================
# SHAP Plot 2: Bar importance
# ========================================
p_shap_bar <- sv_importance(shap_values, kind = 'bar', show_numbers = TRUE) +
  ggtitle('SHAP Mean Absolute Importance') +
  theme(plot.title = element_text(face='bold', size=12))
ggsave('fig_xgboost_shap_bar.png', p_shap_bar, width=8, height=6, dpi=150)
cat('Saved fig_xgboost_shap_bar.png\n')

# ========================================
# SHAP Plot 3: Waterfall plots for anomaly countries
# ========================================
anomaly_countries <- df_model[group == 'anomaly', location_name]

for (country in anomaly_countries) {
  idx <- which(df_model$location_name == country)
  actual_label <- df_model$lowT2DM_growth[idx]
  pred_prob <- round(df_model$pred_xgb[idx], 3)
  
  p_waterfall <- sv_waterfall(shap_values, row_id = idx) +
    ggtitle(paste0(country, ' | Actual=', actual_label, ' | XGBoost Pred=', pred_prob)) +
    theme(plot.title = element_text(face='bold', size=11))
  
  fname <- paste0('fig_shap_waterfall_', gsub(' ', '_', country), '.png')
  ggsave(fname, p_waterfall, width=10, height=6, dpi=150)
  cat('Saved', fname, '\n')
}

# ========================================
# SHAP Plot 4: Dependence plots for top features
# ========================================
top_features <- importance_xgb$Feature[1:min(4, nrow(importance_xgb))]
for (f in top_features) {
  p_dep <- sv_dependence(shap_values, v = f, color_var = 'auto') +
    ggtitle(paste('SHAP Dependence:', f)) +
    theme(plot.title = element_text(face='bold', size=12))
  fname <- paste0('fig_shap_dependence_', f, '.png')
  ggsave(fname, p_dep, width=8, height=6, dpi=150)
  cat('Saved', fname, '\n')
}

# ========================================
# SHAP Plot 5: Anomaly vs Typical SHAP distribution
# ========================================
shap_dt <- as.data.table(shap_values$S)
shap_dt$location_name <- df_model$location_name
shap_dt$group <- df_model$group
shap_dt$actual <- df_model$lowT2DM_growth
shap_dt$pred <- df_model$pred_xgb

shap_long <- melt(shap_dt, id.vars=c('location_name', 'group', 'actual', 'pred'),
                  variable.name='feature', value.name='shap_value')

shap_long_top4 <- shap_long[feature %in% top_features]
shap_long_top4$feature <- factor(shap_long_top4$feature, levels=top_features)

p_comp <- ggplot(shap_long_top4, aes(x=group, y=shap_value, fill=group)) +
  geom_boxplot(alpha=0.7, outlier.shape=NA) +
  geom_jitter(width=0.2, alpha=0.5, size=1.5) +
  facet_wrap(~feature, scales='free_y', ncol=2) +
  scale_fill_manual(values=c('anomaly'='coral', 'typical'='steelblue')) +
  labs(title='SHAP Value Distribution: Anomaly vs Typical Countries',
       subtitle='Top 4 most important features',
       x='', y='SHAP Value', fill='Group') +
  theme_minimal() +
  theme(legend.position='bottom',
        axis.text.x=element_text(angle=30, hjust=1))
ggsave('fig_shap_anomaly_vs_typical.png', p_comp, width=10, height=8, dpi=150)
cat('Saved fig_shap_anomaly_vs_typical.png\n')

# ========================================
# SHAP Plot 6: Anomaly country feature contribution heatmap
# ========================================
anom_shap <- shap_dt[group == 'anomaly', c('location_name', 'actual', 'pred', top_features), with=FALSE]
anom_shap_long <- melt(anom_shap, id.vars=c('location_name', 'actual', 'pred'),
                       variable.name='feature', value.name='shap_value')

p_heat <- ggplot(anom_shap_long, aes(x=feature, y=reorder(location_name, pred), fill=shap_value)) +
  geom_tile(color='white', linewidth=0.5) +
  scale_fill_gradient2(low='blue', mid='white', high='red', midpoint=0) +
  geom_text(aes(label=round(shap_value, 2)), size=3) +
  labs(title='Anomaly Countries: SHAP Contribution Heatmap',
       subtitle='Red = pushes toward low growth (1), Blue = pushes toward normal growth (0)',
       x='', y='', fill='SHAP') +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=45, hjust=1),
        legend.position='right')
ggsave('fig_shap_anomaly_heatmap.png', p_heat, width=10, height=6, dpi=150)
cat('Saved fig_shap_anomaly_heatmap.png\n')

# ========================================
# SHAP Plot 7: Force plot comparison (anomaly vs typical examples)
# ========================================
# Pick a typical low-growth country with highest prediction for contrast
typical_low <- df_model[group == 'typical' & lowT2DM_growth == 1][order(-pred_xgb)]
if (nrow(typical_low) > 0) {
  typical_best_idx <- which(df_model$location_name == typical_low$location_name[1])
  p_force_typical <- sv_force(shap_values, row_id = typical_best_idx) +
    ggtitle(paste0('Typical Low-Growth: ', typical_low$location_name[1], 
                   ' | Actual=1 | Pred=', round(typical_low$pred_xgb[1], 3))) +
    theme(plot.title = element_text(face='bold', size=11))
  ggsave('fig_shap_force_typical_best.png', p_force_typical, width=10, height=4, dpi=150)
  cat('Saved fig_shap_force_typical_best.png\n')
}

# Force plot for worst anomaly (China)
china_idx <- which(df_model$location_name == 'China')
p_force_china <- sv_force(shap_values, row_id = china_idx) +
  ggtitle(paste0('Anomaly: China | Actual=1 | Pred=', round(df_model$pred_xgb[china_idx], 3))) +
  theme(plot.title = element_text(face='bold', size=11))
ggsave('fig_shap_force_china.png', p_force_china, width=10, height=4, dpi=150)
cat('Saved fig_shap_force_china.png\n')

# ========================================
# Detailed SHAP table for anomaly countries
# ========================================
cat('\n========================================\n')
cat('=== Anomaly Countries SHAP Breakdown ===\n')
cat('========================================\n')

for (country in anomaly_countries) {
  idx <- which(df_model$location_name == country)
  cat('\n---', country, '---\n')
  cat('Actual:', y_all[idx], '| XGBoost Pred:', round(prob_xgb[idx], 4), '\n')
  for (f in features) {
    shap_val <- shap_values$S[idx, f]
    feat_val <- df_model[[f]][idx]
    direction <- ifelse(shap_val > 0, '→ LOW', '→ NORMAL')
    cat(f, ': value=', round(feat_val, 3), '| SHAP=', round(shap_val, 4), direction, '\n')
  }
}

cat('\n========================================\n')
cat('XGBoost + SHAP analysis complete.\n')
cat('========================================\n')
