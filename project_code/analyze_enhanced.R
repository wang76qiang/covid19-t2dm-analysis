library(data.table)
library(ggplot2)

df <- fread('analysis_data_enhanced.csv')

print('=== New Variable Summary ===')
print(summary(df[, .(stringency_proxy, hospital_beds_per_1000, physicians_per_1000, obesity_rate)]))

print('=== Correlations with lowT2DM_growth ===')
vars <- c('covid2020', 'covid2021', 'delta_dm_death', 'base_dm_death', 
          'stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')
for (v in vars) {
  if (v %in% names(df)) {
    r <- cor(df[[v]], df$lowT2DM_growth, use='pairwise.complete.obs')
    print(paste(v, ':', round(r, 4)))
  }
}

# Check anomaly countries in detail
anomalies <- c('China', 'France', 'Indonesia', 'Spain', 'Sweden')
print('=== Anomaly Countries Detail ===')
print(df[location_name %in% anomalies, .(location_name, lowT2DM_growth, covid2020, 
    stringency_proxy, hospital_beds_per_1000, physicians_per_1000, obesity_rate)])

# Simple boxplots for key variables by lowT2DM_growth
plot_list <- list()
for (v in c('stringency_proxy', 'hospital_beds_per_1000', 'physicians_per_1000', 'obesity_rate')) {
  p <- ggplot(df, aes_string(x='factor(lowT2DM_growth)', y=v, fill='factor(lowT2DM_growth)')) +
    geom_boxplot(alpha=0.7) +
    labs(x='Low T2DM Growth', y=v, title=paste(v, 'by T2DM Growth')) +
    theme_minimal() +
    theme(legend.position='none')
  ggsave(paste0('fig_enhanced_', v, '.png'), p, width=8, height=6, dpi=150)
  print(paste('Saved', paste0('fig_enhanced_', v, '.png')))
}

# Scatter plot: stringency vs covid2020, colored by lowT2DM_growth
p <- ggplot(df, aes(x=covid2020, y=stringency_proxy, color=factor(lowT2DM_growth))) +
  geom_point(size=2, alpha=0.7) +
  geom_text(data=df[location_name %in% anomalies], aes(label=location_name), 
            vjust=-1, size=3, color='black') +
  scale_color_manual(values=c('0'='steelblue', '1'='coral'), labels=c('Normal', 'Low')) +
  labs(x='COVID-19 Rate 2020', y='Stringency Proxy', color='T2DM Growth',
       title='Stringency Proxy vs COVID-19 Rate') +
  theme_minimal()
ggsave('fig_stringency_vs_covid.png', p, width=10, height=7, dpi=150)
print('Saved fig_stringency_vs_covid.png')

