library(data.table)
library(ggplot2)

# Load data
df <- fread('analysis_data_with_lowT2DM.csv')

# Convert lowT2DM_growth to factor for coloring
df$lowT2DM_growth <- factor(df$lowT2DM_growth, 
                            levels = c(0, 1),
                            labels = c('Normal growth (0)', 'Low growth (1)'))

# Define threshold
threshold_x <- 35592

# Create plot
p <- ggplot(df, aes(x = covid2020, y = t2dm_change)) +
  # Background shading for two phases
  annotate('rect', xmin = -Inf, xmax = threshold_x, ymin = -Inf, ymax = Inf,
           fill = '#E8F4F8', alpha = 0.5) +
  annotate('rect', xmin = threshold_x, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = '#FFF0E8', alpha = 0.5) +
  # Vertical dashed line at threshold
  geom_vline(xintercept = threshold_x, linetype = 'dashed', 
             color = '#D9534F', linewidth = 0.8) +
  # Scatter points colored by lowT2DM_growth
  geom_point(aes(color = lowT2DM_growth, shape = lowT2DM_growth), 
             size = 2.5, alpha = 0.75, stroke = 0.8) +
  # Color scale
  scale_color_manual(values = c('Normal growth (0)' = '#2E86AB', 
                                'Low growth (1)' = '#E94F37'),
                     name = 'T2DM Growth Group') +
  scale_shape_manual(values = c('Normal growth (0)' = 16, 
                                'Low growth (1)' = 17),
                     name = 'T2DM Growth Group') +
  # Labels for phases
  annotate('text', x = threshold_x / 2, y = max(df$t2dm_change) * 0.95,
           label = 'Pressure Phase', fontface = 'bold', 
           color = '#2E86AB', size = 4.5) +
  annotate('text', x = threshold_x + (max(df$covid2020) - threshold_x) / 2, 
           y = max(df$t2dm_change) * 0.95,
           label = 'Saturation Phase', fontface = 'bold', 
           color = '#E94F37', size = 4.5) +
  # Axis labels and title
  labs(
    title = 'Dual-Phase Scatter: COVID-19 Rate vs T2DM Change Rate',
    subtitle = paste0('Vertical dashed line at COVID-19 rate = ', 
                      format(threshold_x, big.mark = ','), 
                      ' (per 100,000)'),
    x = 'COVID-19 Incidence Rate (2020, per 100,000)',
    y = 'T2DM Rate Change (2021 - 2020)'
  ) +
  # Theme
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    legend.title = element_text(face = 'bold'),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

# Save plot
ggsave('fig_dual_phase_scatter.png', p, width = 10, height = 7, dpi = 300)
cat('Saved fig_dual_phase_scatter.png\n')
"
