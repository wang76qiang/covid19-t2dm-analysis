library(data.table)
library(randomForest)
library(xgboost)
library(smotefamily)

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

features <- c('covid2020_c', 'covid2020_c_sq', 'delta_dm_death', 'base_dm_death')
target <- 'lowT2DM_growth'

# Stratified train-test split (70/30)
n <- nrow(df_model)
idx_class0 <- which(df_model[[target]] == 0)
idx_class1 <- which(df_model[[target]] == 1)

train_idx0 <- sample(idx_class0, round(length(idx_class0) * 0.7))
train_idx1 <- sample(idx_class1, round(length(idx_class1) * 0.7))
train_idx <- c(train_idx0, train_idx1)
test_idx <- setdiff(1:n, train_idx)

train_data <- df_model[train_idx]
test_data <- df_model[test_idx]

cat('Train N:', nrow(train_data), '| Low growth:', sum(train_data[[target]] == 1), '\n')
cat('Test N:', nrow(test_data), '| Low growth:', sum(test_data[[target]] == 1), '\n')
cat('\nTest countries:\n')
print(test_data$location_name)

# ========================================
# Train all models
# ========================================

# 1. Baseline Logistic
model_base <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                  family = binomial(link = 'logit'), data = train_data)

# 2. Weighted Logistic
weights <- ifelse(train_data[[target]] == 1, 
                  sum(train_data[[target]] == 0) / sum(train_data[[target]] == 1), 1)
model_weighted <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                      family = binomial(link = 'logit'), data = train_data, weights = weights)

# 3. SMOTE + Logistic
X_train <- as.data.frame(train_data[, ..features])
y_train <- train_data[[target]]
smote_result <- SMOTE(X_train, y_train, K = 5, dup_size = 0)
train_smote <- as.data.frame(smote_result$data[, 1:length(features)])
colnames(train_smote) <- features
train_smote[[target]] <- as.numeric(as.character(smote_result$data[, length(features) + 1]))
model_smote <- glm(as.formula(paste(target, '~', paste(features, collapse = ' + '))),
                   family = binomial(link = 'logit'), data = train_smote)

# 4. Random Forest (balanced)
train_rf <- rbind(
  train_data[train_data[[target]] == 1],
  train_data[sample(which(train_data[[target]] == 0), sum(train_data[[target]] == 1) * 3, replace = FALSE)]
)
model_rf <- randomForest(x = train_rf[, ..features], y = as.factor(train_rf[[target]]),
                         ntree = 500, mtry = 2)

# 5. XGBoost
dtrain <- xgb.DMatrix(data = as.matrix(train_data[, ..features]), label = train_data[[target]])
params <- list(objective = 'binary:logistic', eval_metric = 'auc', max_depth = 4,
               eta = 0.1, subsample = 0.8, colsample_bytree = 0.8,
               scale_pos_weight = sum(train_data[[target]] == 0) / sum(train_data[[target]] == 1))
model_xgb <- xgb.train(params = params, data = dtrain, nrounds = 200, verbose = 0)

# ========================================
# Predictions on test set (default threshold 0.5)
# ========================================
test_preds <- data.table(
  location_name = test_data$location_name,
  actual = test_data[[target]],
  covid2020 = test_data$covid2020,
  covid2020_c = test_data$covid2020_c,
  t2dm_change = test_data$t2dm_change,
  base_dm_death = test_data$base_dm_death,
  delta_dm_death = test_data$delta_dm_death,
  pred_base = ifelse(predict(model_base, newdata = test_data, type = 'response') > 0.5, 1, 0),
  pred_weighted = ifelse(predict(model_weighted, newdata = test_data, type = 'response') > 0.5, 1, 0),
  pred_smote = ifelse(predict(model_smote, newdata = test_data, type = 'response') > 0.5, 1, 0),
  pred_rf = ifelse(predict(model_rf, newdata = test_data[, ..features], type = 'prob')[, 2] > 0.5, 1, 0),
  pred_xgb = ifelse(predict(model_xgb, newdata = xgb.DMatrix(data = as.matrix(test_data[, ..features]))) > 0.5, 1, 0)
)

# Add probability scores
test_preds$prob_base <- predict(model_base, newdata = test_data, type = 'response')
test_preds$prob_weighted <- predict(model_weighted, newdata = test_data, type = 'response')
test_preds$prob_smote <- predict(model_smote, newdata = test_data, type = 'response')
test_preds$prob_rf <- predict(model_rf, newdata = test_data[, ..features], type = 'prob')[, 2]
test_preds$prob_xgb <- predict(model_xgb, newdata = xgb.DMatrix(data = as.matrix(test_data[, ..features])))

fwrite(test_preds, 'test_predictions_all_models.csv')

# ========================================
# Category 1: All models misclassified (actual=1, all pred=0)
# ========================================
cat('\n========================================\n')
cat('=== Category 1: All Models Misclassified (False Negatives) ===\n')
cat('========================================\n')

all_wrong <- test_preds[actual == 1 & pred_base == 0 & pred_weighted == 0 & 
                         pred_smote == 0 & pred_rf == 0 & pred_xgb == 0]
cat('Count:', nrow(all_wrong), '\n')
if (nrow(all_wrong) > 0) {
  print(all_wrong[, .(location_name, actual, prob_base, prob_weighted, prob_smote, prob_rf, prob_xgb,
                      covid2020, t2dm_change, base_dm_death, delta_dm_death)])
} else {
  cat('No country was misclassified by ALL models.\n')
}

# ========================================
# Category 2: RF/XGBoost correct, Logistic wrong (actual=1, rf=1 & xgb=1, logistic=0)
# ========================================
cat('\n========================================\n')
cat('=== Category 2: RF/XGBoost Correct, Logistic Failed ===\n')
cat('========================================\n')

rf_xgb_correct <- test_preds[actual == 1 & pred_rf == 1 & pred_xgb == 1 & 
                              pred_base == 0 & pred_weighted == 0 & pred_smote == 0]
cat('Count:', nrow(rf_xgb_correct), '\n')
if (nrow(rf_xgb_correct) > 0) {
  print(rf_xgb_correct[, .(location_name, actual, prob_base, prob_weighted, prob_smote, prob_rf, prob_xgb,
                           covid2020, t2dm_change, base_dm_death, delta_dm_death)])
} else {
  cat('No country fits this pattern with default threshold 0.5.\n')
  cat('Checking with adjusted thresholds...\n')
  
  # Try with thresholds that give RF/XGBoost better sensitivity
  test_preds$pred_rf_adj <- ifelse(test_preds$prob_rf > 0.3, 1, 0)
  test_preds$pred_xgb_adj <- ifelse(test_preds$prob_xgb > 0.3, 1, 0)
  test_preds$pred_base_adj <- ifelse(test_preds$prob_base > 0.3, 1, 0)
  test_preds$pred_weighted_adj <- ifelse(test_preds$prob_weighted > 0.3, 1, 0)
  test_preds$pred_smote_adj <- ifelse(test_preds$prob_smote > 0.3, 1, 0)
  
  rf_xgb_correct_adj <- test_preds[actual == 1 & pred_rf_adj == 1 & pred_xgb_adj == 1 & 
                                    pred_base_adj == 0 & pred_weighted_adj == 0 & pred_smote_adj == 0]
  cat('Count (threshold=0.3):', nrow(rf_xgb_correct_adj), '\n')
  if (nrow(rf_xgb_correct_adj) > 0) {
    print(rf_xgb_correct_adj[, .(location_name, actual, prob_base, prob_weighted, prob_smote, prob_rf, prob_xgb,
                                 covid2020, t2dm_change, base_dm_death, delta_dm_death)])
  }
}

# ========================================
# Category 3: All models correct (actual=1, all pred=1) - for reference
# ========================================
cat('\n========================================\n')
cat('=== Category 3: All Models Correct (True Positives) ===\n')
cat('========================================\n')

all_correct <- test_preds[actual == 1 & pred_base == 1 & pred_weighted == 1 & 
                           pred_smote == 1 & pred_rf == 1 & pred_xgb == 1]
cat('Count:', nrow(all_correct), '\n')
if (nrow(all_correct) > 0) {
  print(all_correct[, .(location_name, actual, prob_base, prob_weighted, prob_smote, prob_rf, prob_xgb,
                        covid2020, t2dm_change, base_dm_death, delta_dm_death)])
}

# ========================================
# Category 4: False Positives (actual=0, but predicted=1 by some models)
# ========================================
cat('\n========================================\n')
cat('=== Category 4: False Positives by Model ===\n')
cat('========================================\n')

for (model_name in c('base', 'weighted', 'smote', 'rf', 'xgb')) {
  col_name <- paste0('pred_', model_name)
  fp <- test_preds[actual == 0 & get(col_name) == 1]
  cat('\n', toupper(model_name), 'False Positives:', nrow(fp), '\n')
  if (nrow(fp) > 0) {
    print(fp[, .(location_name, covid2020, t2dm_change, base_dm_death, delta_dm_death)])
  }
}

# ========================================
# Save full test predictions
# ========================================
fwrite(test_preds, 'test_predictions_detailed.csv')
cat('\nSaved test_predictions_detailed.csv\n')
cat('Saved test_predictions_all_models.csv\n')
