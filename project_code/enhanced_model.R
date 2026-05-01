library(data.table)
library(pROC)

# Read enhanced data (already contains base_dm_death and delta_dm_death)
df <- fread('analysis_data_enhanced.csv')

# Prepare modeling dataset with complete cases
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death)]
print(paste('Modeling dataset rows:', nrow(df_model)))
print(paste('Complete cases:', nrow(df_model), 'of', nrow(df)))

# Center covid2020
mean_covid <- mean(df_model$covid2020, na.rm=TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# Model 1: Original variables only
m1 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death,
          family=binomial, data=df_model)
auc1 <- auc(roc(df_model$lowT2DM_growth, predict(m1, type='response')))

# Model 2: Add stringency proxy
m2 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death + stringency_proxy,
          family=binomial, data=df_model)
auc2 <- auc(roc(df_model$lowT2DM_growth, predict(m2, type='response')))

# Model 3: Add healthcare capacity
m3 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death + 
            hospital_beds_per_1000 + physicians_per_1000,
          family=binomial, data=df_model)
auc3 <- auc(roc(df_model$lowT2DM_growth, predict(m3, type='response')))

# Model 4: Add all new variables
m4 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death + 
            stringency_proxy + hospital_beds_per_1000 + physicians_per_1000 + obesity_rate,
          family=binomial, data=df_model)
auc4 <- auc(roc(df_model$lowT2DM_growth, predict(m4, type='response')))

print('=== Model Comparison ===')
print(paste('Model 1 (Original): AUC =', round(auc1, 4)))
print(paste('Model 2 (+Stringency): AUC =', round(auc2, 4)))
print(paste('Model 3 (+Healthcare): AUC =', round(auc3, 4)))
print(paste('Model 4 (All new): AUC =', round(auc4, 4)))

print('=== Model 4 Summary ===')
print(summary(m4))

# Check predictions for anomaly countries
anomalies <- c('China', 'France', 'Indonesia', 'Spain', 'Sweden')
anom <- df_model[location_name %in% anomalies]
anom$pred_m1 <- predict(m1, newdata=anom, type='response')
anom$pred_m4 <- predict(m4, newdata=anom, type='response')

print('=== Anomaly Country Predictions ===')
print(anom[, .(location_name, lowT2DM_growth, pred_m1, pred_m4)])

# Save model results
fwrite(anom[, .(location_name, lowT2DM_growth, pred_m1, pred_m4)], 'anomaly_predictions_enhanced.csv')
