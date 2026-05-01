library(data.table)
library(ggplot2)

# Load data
df <- fread('analysis_data_with_dm_death.csv')

# Remove rows with missing delta_dm_death
df <- df[!is.na(delta_dm_death)]

# Convert lowT2DM_growth to factor with descriptive labels
df$lowT2DM_growth <- factor(df$lowT2DM_growth,
                            levels = c(0, 1),
                            labels = c('Normal growth (0)', 'Low growth (1)'))

# Statistical test (Wilcoxon rank-sum / Mann-Whitney U)
# Because delta_dm_death may not be normally distributed
group0 <- df[lowT2DM_growth == 'Normal growth (0)']$delta_dm_death
group1 <- df[lowT2DM_growth == 'Low growth (1)']$delta_dm_death

wilcox_result <- wilcox.test(group0, group1, exact = FALSE)
cat('Wilcoxon rank-sum test p-value:', wilcox_result$p.value, '\n')

# Also report means and medians
cat('Normal growth (0) - Mean:', round(mean(group0), 3), 
    'Median:', round(median(group0), 3), 'SD:', round(sd(group0), 3), '\n')
cat('Low growth (1)    - Mean:', round(mean(group1), 3), 
    'Median:', round(median(group1), 3), 'SD:', round(sd(group1), 3), '\n')

# Create boxplot with jittered points
p <- ggplot(df, aes(x = lowT2DM_growth, y = delta_dm_death, fill = lowT2DM_growth)) +
  # Boxplot
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  # Jittered raw points
  geom_jitter(aes(color = lowT2DM_growth, shape = lowT2DM_growth),
              width = 0.15, alpha = 0.6, size = 2) +
  # Mean marker
  stat_summary(fun = mean, geom = 'point', shape = 23, size = 3, 
               fill = 'white', color = 'black', stroke = 0.8) +
  # Color scales
  scale_fill_manual(values = c('Normal growth (0)' = '#2E86AB',
                               'Low growth (1)' = '#E94F37')) +
  scale_color_manual(values = c('Normal growth (0)' = '#2E86AB',
                                'Low growth (1)' = '#E94F37')) +
  scale_shape_manual(values = c('Normal growth (0)' = 16,
                                'Low growth (1)' = 17)) +
  # Labels
  labs(
    title = 'Boxplot: Diabetes Mortality Change by T2DM Growth Group',
    subtitle = paste0('Wilcoxon rank-sum test p = ', 
                      format(wilcox_result$p.value, digits = 3, scientific = TRUE)),
    x = 'T2DM Growth Group',
    y = expression(Delta * ' Diabetes Mortality (2021 - 2020, per 100,000)'),
    caption = paste0('n(Normal)=', length(group0), '; n(Low)=', length(group1),
                     '\nWhite diamonds indicate group means')
  ) +
  # Theme
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'none',
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3),
    axis.text.x = element_text(face = 'bold')
  )

# Save plot
ggsave('fig_dm_death_boxplot.png', p, width = 8, height = 7, dpi = 300)
cat('Saved fig_dm_death_boxplot.png\n')
