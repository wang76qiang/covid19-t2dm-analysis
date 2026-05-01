library(data.table)
library(ggplot2)

# Load data
df <- fread('analysis_data_with_lowT2DM.csv')

# Convert lowT2DM_growth to factor
df$lowT2DM_growth <- factor(df$lowT2DM_growth,
                            levels = c(0, 1),
                            labels = c('Normal growth (0)', 'Low growth (1)'))

# Define representative countries and their public health annotations
annotate_countries <- data.frame(
  location_name = c('China', 'New Zealand', 'Brunei Darussalam',
                    'United Kingdom', 'Saudi Arabia', 'Oman',
                    'Jordan', 'Brazil', 'Iraq', 'Libya', 'India'),
  annotation = c(
    'China: Zero-COVID\nstable diabetes registry',
    'NZ: Island containment\nmoderate T2DM rise',
    'Brunei: Low COVID\nbut T2DM surged',
    'UK: High COVID + T2DM\nlockdown metabolic impact',
    'Saudi Arabia: Obesity epidemic\nT2DM spiked post-COVID',
    'Oman: Highest T2DM rise\nGulf diabetes burden',
    'Jordan: Refugee influx\nT2DM registry collapsed',
    'Brazil: COVID catastrophe\ndeath underreporting?',
    'Iraq: Conflict + pandemic\nlimited screening',
    'Libya: Civil war\nhealth system disruption',
    'India: Delta wave\nlarge diabetic population'
  ),
  stringsAsFactors = FALSE
)

# Merge annotation data
ann <- merge(df, annotate_countries, by = 'location_name', all.x = TRUE)
ann$has_annotation <- !is.na(ann$annotation)

# Threshold
threshold_x <- 35592

# Split annotations: right side for most, left side for far-right points (e.g. Iraq)
ann_right <- ann[ann$has_annotation & ann$covid2020 <= 55000]
ann_left  <- ann[ann$has_annotation & ann$covid2020 > 55000]

# Create plot
p <- ggplot(ann, aes(x = covid2020, y = t2dm_change)) +
  # Background shading for two phases
  annotate('rect', xmin = -Inf, xmax = threshold_x, ymin = -Inf, ymax = Inf,
           fill = '#E8F4F8', alpha = 0.5) +
  annotate('rect', xmin = threshold_x, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = '#FFF0E8', alpha = 0.5) +
  # Vertical dashed line
  geom_vline(xintercept = threshold_x, linetype = 'dashed',
             color = '#D9534F', linewidth = 0.8) +
  # All points (faint)
  geom_point(data = ann[!ann$has_annotation],
             aes(color = lowT2DM_growth, shape = lowT2DM_growth),
             size = 2, alpha = 0.35) +
  # Annotated points (bold)
  geom_point(data = ann[ann$has_annotation],
             aes(color = lowT2DM_growth, shape = lowT2DM_growth),
             size = 3.5, alpha = 0.9, stroke = 1) +
  # Labels with segment lines
  geom_label(data = ann_right,
             aes(label = annotation),
             size = 2.8, fill = 'white', color = '#333333',
             label.size = 0.2, alpha = 0.92,
             hjust = 0, nudge_x = 1200, nudge_y = 1.5,
             lineheight = 0.85) +
  geom_segment(data = ann_right,
               aes(x = covid2020, y = t2dm_change,
                   xend = covid2020 + 1000, yend = t2dm_change + 1.5),
               color = 'grey50', linewidth = 0.3, linetype = 'solid') +
  geom_label(data = ann_left,
             aes(label = annotation),
             size = 2.8, fill = 'white', color = '#333333',
             label.size = 0.2, alpha = 0.92,
             hjust = 1, nudge_x = -1200, nudge_y = 1.5,
             lineheight = 0.85) +
  geom_segment(data = ann_left,
               aes(x = covid2020, y = t2dm_change,
                   xend = covid2020 - 1000, yend = t2dm_change + 1.5),
               color = 'grey50', linewidth = 0.3, linetype = 'solid') +
  # Color scales
  scale_color_manual(values = c('Normal growth (0)' = '#2E86AB',
                                'Low growth (1)' = '#E94F37'),
                     name = 'T2DM Growth Group') +
  scale_shape_manual(values = c('Normal growth (0)' = 16,
                                'Low growth (1)' = 17),
                     name = 'T2DM Growth Group') +
  # Phase labels
  annotate('text', x = threshold_x / 2, y = max(df$t2dm_change) * 0.98,
           label = 'Pressure Phase', fontface = 'bold',
           color = '#2E86AB', size = 4.5) +
  annotate('text', x = threshold_x + (max(df$covid2020) - threshold_x) / 2,
           y = max(df$t2dm_change) * 0.98,
           label = 'Saturation Phase', fontface = 'bold',
           color = '#E94F37', size = 4.5) +
  # Axis labels
  labs(
    title = 'Typical Countries Annotated: COVID-19 vs T2DM Change',
    subtitle = 'Public health context for representative nations',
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
ggsave('fig_annotated_scatter.png', p, width = 14, height = 10, dpi = 300)

cat('Saved fig_annotated_scatter.png\n')
