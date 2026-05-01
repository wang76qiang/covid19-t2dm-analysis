library(data.table)
library(ggplot2)
library(pROC)
library(gridExtra)

df <- fread('analysis_data_enhanced.csv')

# Complete cases
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death)]

mean_covid <- mean(df_model$covid2020, na.rm=TRUE)
df_model$covid2020_c <- df_model$covid2020 - mean_covid
df_model$covid2020_c_sq <- df_model$covid2020_c^2

# Fit models
m1 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death,
          family=binomial, data=df_model)
m4 <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death + 
            stringency_proxy + hospital_beds_per_1000 + physicians_per_1000 + obesity_rate,
          family=binomial, data=df_model)

# Predictions
df_model$pred_m1 <- predict(m1, type='response')
df_model$pred_m4 <- predict(m4, type='response')

auc1 <- auc(roc(df_model$lowT2DM_growth, df_model$pred_m1))
auc4 <- auc(roc(df_model$lowT2DM_growth, df_model$pred_m4))

anomalies <- c('China', 'France', 'Indonesia', 'Spain', 'Sweden')

# Plot 1: AUC comparison bar chart
auc_df <- data.frame(
  Model = c('Original (4 vars)', 'Enhanced (8 vars)'),
  AUC = c(as.numeric(auc1), as.numeric(auc4))
)
p1 <- ggplot(auc_df, aes(x=Model, y=AUC, fill=Model)) +
  geom_bar(stat='identity', alpha=0.8, width=0.6) +
  geom_text(aes(label=round(AUC, 4)), vjust=-0.5, size=5) +
  scale_fill_manual(values=c('Original (4 vars)'='steelblue', 'Enhanced (8 vars)'='darkgreen')) +
  ylim(0, 1) +
  labs(title='Model AUC Comparison', y='AUC', x='') +
  theme_minimal() +
  theme(legend.position='none')
ggsave('fig_enhanced_auc_comparison.png', p1, width=8, height=6, dpi=150)
print('Saved fig_enhanced_auc_comparison.png')

# Plot 2: Prediction comparison scatter (m1 vs m4)
df_model$anomaly_flag <- ifelse(df_model$location_name %in% anomalies, 'Anomaly', 'Other')
p2 <- ggplot(df_model, aes(x=pred_m1, y=pred_m4, color=anomaly_flag, shape=factor(lowT2DM_growth))) +
  geom_point(size=2.5, alpha=0.7) +
  geom_abline(slope=1, intercept=0, linetype='dashed', color='grey40') +
  geom_text(data=df_model[location_name %in% anomalies], 
            aes(label=location_name), vjust=-1, size=3, color='black') +
  scale_color_manual(values=c('Anomaly'='red', 'Other'='grey60')) +
  scale_shape_manual(values=c('0'=16, '1'=17), labels=c('Normal', 'Low Growth')) +
  labs(x='Original Model Predicted Probability',
       y='Enhanced Model Predicted Probability',
       color='Country Type', shape='True Label',
       title='Original vs Enhanced Model Predictions') +
  theme_minimal()
ggsave('fig_enhanced_pred_comparison.png', p2, width=10, height=8, dpi=150)
print('Saved fig_enhanced_pred_comparison.png')

# Plot 3: Coefficient comparison
coef_m1 <- data.frame(
  var = c('COVID-19 Rate (c)', 'COVID-19 Rate² (c)', 'Delta DM Death', 'Base DM Death'),
  estimate = coef(m1)[-1],
  se = summary(m1)$coefficients[-1, 2],
  model = 'Original'
)
coef_m4 <- data.frame(
  var = c('COVID-19 Rate (c)', 'COVID-19 Rate² (c)', 'Delta DM Death', 'Base DM Death',
          'Stringency Proxy', 'Hospital Beds/1000', 'Physicians/1000', 'Obesity Rate'),
  estimate = coef(m4)[-1],
  se = summary(m4)$coefficients[-1, 2],
  model = 'Enhanced'
)
coef_all <- rbind(coef_m1, coef_m4)
coef_all$lower <- coef_all$estimate - 1.96 * coef_all$se
coef_all$upper <- coef_all$estimate + 1.96 * coef_all$se

p3 <- ggplot(coef_all, aes(x=estimate, y=var, color=model)) +
  geom_point(position=position_dodge(width=0.5), size=3) +
  geom_errorbar(aes(xmin=lower, xmax=upper), width=0.2, orientation='y', position=position_dodge(width=0.5)) +
  geom_vline(xintercept=0, linetype='dashed', color='grey40') +
  scale_color_manual(values=c('Original'='steelblue', 'Enhanced'='darkgreen')) +
  labs(x='Coefficient Estimate', y='', color='Model',
       title='Coefficient Comparison: Original vs Enhanced Model') +
  theme_minimal()
ggsave('fig_enhanced_coef_comparison.png', p3, width=10, height=7, dpi=150)
print('Saved fig_enhanced_coef_comparison.png')

# Plot 4: Anomaly country prediction comparison
anom <- df_model[location_name %in% anomalies]
anom_long <- melt(anom[, .(location_name, lowT2DM_growth, pred_m1, pred_m4)],
                  id.vars=c('location_name', 'lowT2DM_growth'),
                  measure.vars=c('pred_m1', 'pred_m4'),
                  variable.name='model', value.name='probability')
anom_long$model <- ifelse(anom_long$model=='pred_m1', 'Original', 'Enhanced')

p4 <- ggplot(anom_long, aes(x=location_name, y=probability, fill=model)) +
  geom_bar(stat='identity', position='dodge', alpha=0.8, width=0.7) +
  geom_hline(yintercept=0.5, linetype='dashed', color='red') +
  scale_fill_manual(values=c('Original'='steelblue', 'Enhanced'='darkgreen')) +
  labs(x='', y='Predicted Probability', fill='Model',
       title='Anomaly Countries: Original vs Enhanced Model Predictions') +
  theme_minimal() +
  theme(axis.text.x=element_text(angle=30, hjust=1))
ggsave('fig_enhanced_anomaly_comparison.png', p4, width=10, height=6, dpi=150)
print('Saved fig_enhanced_anomaly_comparison.png')

# Save full predictions
fwrite(df_model[, .(location_name, lowT2DM_growth, pred_m1, pred_m4)], 'enhanced_predictions_all.csv')
print('Saved enhanced_predictions_all.csv')
