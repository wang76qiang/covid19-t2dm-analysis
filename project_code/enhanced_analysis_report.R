library(data.table)
library(ggplot2)

df <- fread('analysis_data_enhanced.csv')

# Complete cases
df_model <- df[!is.na(hospital_beds_per_1000) & !is.na(physicians_per_1000) & 
               !is.na(obesity_rate) & !is.na(stringency_proxy) &
               !is.na(base_dm_death) & !is.na(delta_dm_death)]

anomalies <- c('China', 'France', 'Indonesia', 'Spain', 'Sweden')

# Plot 1: Anomaly countries profile radar-like comparison
anom <- df_model[location_name %in% anomalies]
anom_long <- melt(anom, id.vars='location_name', 
                  measure.vars=c('covid2020', 'stringency_proxy', 'hospital_beds_per_1000', 
                                'physicians_per_1000', 'obesity_rate', 'base_dm_death'))
if ('value' %in% names(anom_long) && is.list(anom_long$value)) {
  anom_long[, value := as.numeric(value)]
}

# Normalize for comparison
anom_long[, value_norm := scale(value), by=variable]

p <- ggplot(anom_long, aes(x=variable, y=value_norm, fill=location_name)) +
  geom_bar(stat='identity', position='dodge', alpha=0.8) +
  labs(x='', y='Normalized Value (Z-score)', fill='Country',
       title='Anomaly Countries: External Health Indicators Profile') +
  theme_minimal() +
  theme(axis.text.x = element_text(angle=45, hjust=1))
ggsave('fig_anomaly_profile.png', p, width=12, height=7, dpi=150)
print('Saved fig_anomaly_profile.png')

# Plot 2: Scatter matrix of new variables
new_vars <- c('stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')

for (v in new_vars) {
  xv <- sym(v)
  p <- ggplot(df_model, aes(x=!!xv, y=t2dm_change, color=factor(lowT2DM_growth))) +
    geom_point(size=2, alpha=0.6) +
    geom_point(data=anom, aes(x=!!xv, y=t2dm_change), color='black', size=4, shape=21, fill='yellow', inherit.aes=FALSE) +
    geom_text(data=anom, aes(x=!!xv, y=t2dm_change, label=location_name), 
              vjust=-1, size=3, color='black', inherit.aes=FALSE) +
    scale_color_manual(values=c('0'='steelblue', '1'='coral')) +
    labs(x=v, y='T2DM Change', color='Low Growth',
         title=paste(v, 'vs T2DM Change')) +
    theme_minimal()
  fname <- paste0('fig_scatter_', v, '.png')
  ggsave(fname, p, width=9, height=6, dpi=150)
  print(paste('Saved', fname))
}

# Save final enhanced dataset with all variables
fwrite(df, 'analysis_data_enhanced.csv')
print('Saved final analysis_data_enhanced.csv')

