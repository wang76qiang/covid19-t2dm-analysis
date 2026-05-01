library(data.table)
library(ggplot2)
library(pROC)
library(gridExtra)

# Load data and fit centered model
df <- fread('analysis_data_with_dm_death.csv')
df_model <- df[!is.na(covid2020) & !is.na(delta_dm_death) & 
               !is.na(base_dm_death) & !is.na(lowT2DM_growth)]

covid_mean <- mean(df_model$covid2020)
df_model$covid2020_c <- df_model$covid2020 - covid_mean
df_model$covid2020_c_sq <- df_model$covid2020_c^2

model_centered <- glm(lowT2DM_growth ~ covid2020_c + covid2020_c_sq + delta_dm_death + base_dm_death,
                      family = binomial(link = 'logit'),
                      data = df_model)

df_model$predicted_prob <- predict(model_centered, type = 'response')

# ========================================
# Compute ROC and thresholds
# ========================================
roc_obj <- roc(df_model$lowT2DM_growth, df_model$predicted_prob, quiet = TRUE)

# Get all thresholds with coordinates
roc_coords <- coords(roc_obj, "all", ret = c("threshold", "sensitivity", "specificity", "youden"))
roc_coords <- as.data.frame(roc_coords)
roc_coords$youden <- roc_coords$sensitivity + roc_coords$specificity - 1

# Remove Inf thresholds
roc_coords <- roc_coords[is.finite(roc_coords$threshold), ]

# ========================================
# 1. Youden Index Optimal Threshold
# ========================================
max_youden_idx <- which.max(roc_coords$youden)
threshold_youden <- roc_coords$threshold[max_youden_idx]
sens_youden <- roc_coords$sensitivity[max_youden_idx]
spec_youden <- roc_coords$specificity[max_youden_idx]

cat('=== 1. Youden Index Optimal Threshold ===\n')
cat('Threshold:', round(threshold_youden, 4), '\n')
cat('Sensitivity:', round(sens_youden, 4), '\n')
cat('Specificity:', round(spec_youden, 4), '\n')
cat('Youden Index:', round(roc_coords$youden[max_youden_idx], 4), '\n')

# ========================================
# 2. Threshold with Sensitivity >= 50%
# ========================================
sens_50 <- roc_coords[roc_coords$sensitivity >= 0.50, ]
# Among those with sens >= 0.50, find the one with max specificity (most conservative)
if (nrow(sens_50) > 0) {
  max_spec_idx <- which.max(sens_50$specificity)
  threshold_sens50 <- sens_50$threshold[max_spec_idx]
  sens_sens50 <- sens_50$sensitivity[max_spec_idx]
  spec_sens50 <- sens_50$specificity[max_spec_idx]
} else {
  # If no threshold achieves 50% sensitivity, take the highest sensitivity available
  max_sens_idx <- which.max(roc_coords$sensitivity)
  threshold_sens50 <- roc_coords$threshold[max_sens_idx]
  sens_sens50 <- roc_coords$sensitivity[max_sens_idx]
  spec_sens50 <- roc_coords$specificity[max_sens_idx]
}

cat('\n=== 2. Threshold with Sensitivity >= 50% ===\n')
cat('Threshold:', round(threshold_sens50, 4), '\n')
cat('Sensitivity:', round(sens_sens50, 4), '\n')
cat('Specificity:', round(spec_sens50, 4), '\n')

# ========================================
# 3. Default threshold (0.5) for comparison
# ========================================
threshold_default <- 0.5
pred_default <- ifelse(df_model$predicted_prob > threshold_default, 1, 0)
cm_default <- table(Observed = df_model$lowT2DM_growth, Predicted = pred_default)
acc_default <- sum(diag(cm_default)) / sum(cm_default)
sens_default <- cm_default[2, 2] / sum(cm_default[2, ])
spec_default <- cm_default[1, 1] / sum(cm_default[1, ])

cat('\n=== 3. Default Threshold (0.5) ===\n')
cat('Threshold:', threshold_default, '\n')
cat('Sensitivity:', round(sens_default, 4), '\n')
cat('Specificity:', round(spec_default, 4), '\n')
cat('Accuracy:', round(acc_default, 4), '\n')

# ========================================
# Function to compute metrics
# ========================================
compute_metrics <- function(probs, obs, thresh) {
  pred <- ifelse(probs > thresh, 1, 0)
  cm <- table(Observed = obs, Predicted = pred)
  
  # Handle cases where prediction matrix is incomplete
  if (!all(c(0, 1) %in% rownames(cm))) {
    full_cm <- matrix(0, nrow = 2, ncol = 2, 
                      dimnames = list(c('0', '1'), c('0', '1')))
    for (i in rownames(cm)) {
      for (j in colnames(cm)) {
        full_cm[i, j] <- cm[i, j]
      }
    }
    cm <- full_cm
  }
  
  sens <- ifelse(sum(cm[2, ]) > 0, cm[2, 2] / sum(cm[2, ]), NA)
  spec <- ifelse(sum(cm[1, ]) > 0, cm[1, 1] / sum(cm[1, ]), NA)
  ppv <- ifelse(sum(cm[, 2]) > 0, cm[2, 2] / sum(cm[, 2]), NA)
  npv <- ifelse(sum(cm[, 1]) > 0, cm[1, 1] / sum(cm[, 1]), NA)
  acc <- sum(diag(cm)) / sum(cm)
  
  list(cm = cm, sensitivity = sens, specificity = spec, ppv = ppv, npv = npv, accuracy = acc)
}

# Compute for Youden
m_youden <- compute_metrics(df_model$predicted_prob, df_model$lowT2DM_growth, threshold_youden)

# Compute for Sens >= 50%
m_sens50 <- compute_metrics(df_model$predicted_prob, df_model$lowT2DM_growth, threshold_sens50)

# Print comparison
cat('\n========================================\n')
cat('=== Threshold Comparison ===\n')
cat('========================================\n')

comparison_df <- data.frame(
  Threshold = c('Default (0.5)', 'Youden Optimal', 'Sensitivity >= 50%'),
  Cutoff = c(0.5, round(threshold_youden, 4), round(threshold_sens50, 4)),
  Sensitivity = c(round(sens_default, 4), round(m_youden$sensitivity, 4), round(m_sens50$sensitivity, 4)),
  Specificity = c(round(spec_default, 4), round(m_youden$specificity, 4), round(m_sens50$specificity, 4)),
  PPV = c('N/A (no TP)', round(m_youden$ppv, 4), round(m_sens50$ppv, 4)),
  NPV = c(round(npv_default <- cm_default[1,1]/sum(cm_default[,1]), 4), round(m_youden$npv, 4), round(m_sens50$npv, 4)),
  Accuracy = c(round(acc_default, 4), round(m_youden$accuracy, 4), round(m_sens50$accuracy, 4))
)
print(comparison_df)

# ========================================
# Plot 1: Threshold-Sensitivity-Specificity Curve
# ========================================
roc_long <- data.frame(
  threshold = rep(roc_coords$threshold, 3),
  value = c(roc_coords$sensitivity, roc_coords$specificity, roc_coords$youden),
  metric = rep(c('Sensitivity', 'Specificity', 'Youden Index'), each = nrow(roc_coords))
)

p_curve <- ggplot(roc_long, aes(x = threshold, y = value, color = metric)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = threshold_youden, linetype = 'dashed', color = '#E94F37', alpha = 0.7) +
  geom_vline(xintercept = threshold_sens50, linetype = 'dashed', color = '#2E86AB', alpha = 0.7) +
  annotate('text', x = threshold_youden, y = 0.95, 
           label = paste('Youden =', round(threshold_youden, 3)),
           color = '#E94F37', hjust = -0.1, size = 3.5) +
  annotate('text', x = threshold_sens50, y = 0.90, 
           label = paste('Sens50 =', round(threshold_sens50, 3)),
           color = '#2E86AB', hjust = -0.1, size = 3.5) +
  scale_color_manual(values = c('Sensitivity' = '#E94F37', 'Specificity' = '#2E86AB', 'Youden Index' = '#6B5B95')) +
  coord_cartesian(xlim = c(0, 0.5)) +
  labs(
    title = 'Threshold Optimization: Sensitivity, Specificity & Youden Index',
    subtitle = 'Vertical dashed lines mark optimal thresholds',
    x = 'Classification Threshold',
    y = 'Value',
    color = 'Metric'
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = 'bold', size = 14),
    plot.subtitle = element_text(size = 11, color = 'grey30'),
    legend.position = 'bottom',
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = 'grey70', fill = NA, linewidth = 0.3)
  )

ggsave('fig_threshold_optimization.png', p_curve, width = 10, height = 6, dpi = 300)
cat('\nSaved fig_threshold_optimization.png\n')

# ========================================
# Plot 2: Confusion Matrix Comparison
# ========================================
# Function to create confusion matrix plot
cm_plot <- function(cm, title, subtitle) {
  cm_df <- as.data.frame(cm)
  colnames(cm_df) <- c('Observed', 'Predicted', 'Count')
  cm_df$Observed <- factor(cm_df$Observed, levels = c(1, 0), labels = c('Low growth (1)', 'Normal growth (0)'))
  cm_df$Predicted <- factor(cm_df$Predicted, levels = c(1, 0), labels = c('Predicted: Low', 'Predicted: Normal'))
  
  ggplot(cm_df, aes(x = Predicted, y = Observed, fill = Count)) +
    geom_tile(color = 'white', linewidth = 1) +
    geom_text(aes(label = Count), size = 8, fontface = 'bold', color = 'white') +
    scale_fill_gradient(low = '#8FBDD3', high = '#2E86AB') +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = 'bold', size = 13),
      plot.subtitle = element_text(size = 10, color = 'grey30'),
      legend.position = 'none',
      panel.grid = element_blank(),
      axis.text = element_text(size = 11, face = 'bold')
    )
}

p_cm_default <- cm_plot(cm_default, 'Default Threshold (0.5)', 
                        paste0('Sens = ', round(sens_default, 3), ' | Spec = ', round(spec_default, 3)))
p_cm_youden <- cm_plot(m_youden$cm, 
                       paste0('Youden Optimal (', round(threshold_youden, 3), ')'),
                       paste0('Sens = ', round(m_youden$sensitivity, 3), ' | Spec = ', round(m_youden$specificity, 3)))
p_cm_sens50 <- cm_plot(m_sens50$cm, 
                       paste0('Sensitivity >= 50% (', round(threshold_sens50, 3), ')'),
                       paste0('Sens = ', round(m_sens50$sensitivity, 3), ' | Spec = ', round(m_sens50$specificity, 3)))

p_cm_combined <- grid.arrange(p_cm_default, p_cm_youden, p_cm_sens50, ncol = 3,
                              top = grid::textGrob('Confusion Matrices: Threshold Comparison', 
                                                   gp = grid::gpar(fontsize = 16, fontface = 'bold')))

ggsave('fig_confusion_matrix_comparison.png', p_cm_combined, width = 12, height = 4.5, dpi = 300)
cat('Saved fig_confusion_matrix_comparison.png\n')

cat('\n========================================\n')
cat('Threshold optimization complete.\n')
