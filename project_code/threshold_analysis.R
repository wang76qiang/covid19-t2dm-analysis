#!/usr/bin/env Rscript
# ============================================================
# Threshold / Saturation Effect Analysis
# Examine whether there exists a "critical value" of COVID-19
# incidence rate beyond which diabetes change increases sharply.
# Methods: Segmented Regression & Generalized Additive Model (GAM)
# ============================================================

library(data.table)
library(ggplot2)
library(gridExtra)
library(segmented)
library(mgcv)

# ========== 1. LOAD & PREPARE DATA ==========
covid2020 <- fread('ASR-COVID-2020_data (1).csv')[metric_name == 'Rate' & location_name != 'Global',
                                                   .(location_name, covid2020 = val)]
covid2021 <- fread('ASR-COVID-2021.csv')[metric_name == 'Rate' & location_name != 'Global',
                                         .(location_name, covid2021 = val)]
t1dm2020 <- fread('ASR-T1DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global',
                                       .(location_name, t1dm2020 = val)]
t1dm2021 <- fread('ASR-T1DM-2021_data (1).csv')[metric_name == 'Rate' & location_name != 'Global',
                                                .(location_name, t1dm2021 = val)]
t2dm2020 <- fread('ASR-T2DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global',
                                       .(location_name, t2dm2020 = val)]
t2dm2021 <- fread('ASR-T2DM-2021.csv')[metric_name == 'Rate' & location_name != 'Global',
                                       .(location_name, t2dm2021 = val)]

df <- Reduce(function(x, y) merge(x, y, by = 'location_name', all = TRUE),
             list(covid2020, covid2021, t1dm2020, t1dm2021, t2dm2020, t2dm2021))

df[, t1dm_change := t1dm2021 - t1dm2020]
df[, t2dm_change := t2dm2021 - t2dm2020]

# Remove rows with missing key variables
df <- df[complete.cases(df[, .(covid2020, t1dm2020, t1dm2021, t2dm2020, t2dm2021)])]

# Export raw analysis data
fwrite(df, 'threshold_analysis_data.csv')
cat('Exported threshold_analysis_data.csv\n')

# Helper: fit segmented regression and return a list with model, breakpoint, summary, AIC
fit_segmented <- function(y, x, baseline = NULL, data, psi_init = NULL, n_boot = 50) {
  if (is.null(psi_init)) psi_init <- median(data[[x]], na.rm = TRUE)
  
  if (is.null(baseline)) {
    formula_lin <- as.formula(paste(y, '~', x))
  } else {
    formula_lin <- as.formula(paste(y, '~', x, '+', baseline))
  }
  
  lin_mod <- lm(formula_lin, data = data)
  
  seg_mod <- tryCatch(
    segmented(lin_mod, seg.Z = as.formula(paste('~', x)), psi = psi_init,
              control = seg.control(display = FALSE, n.boot = n_boot)),
    error = function(e) NULL
  )
  
  list(lin = lin_mod, seg = seg_mod)
}

# Helper: fit GAM with smooth term for x, optional baseline linear term
fit_gam <- function(y, x, baseline = NULL, data, k = 10) {
  if (is.null(baseline)) {
    formula_gam <- as.formula(paste(y, '~ s(', x, ', k =', k, ')'))
  } else {
    formula_gam <- as.formula(paste(y, '~ s(', x, ', k =', k, ') +', baseline))
  }
  gam(formula_gam, data = data, method = 'REML')
}

# ========== 2. MODEL FITTING ==========
outcomes <- list(
  list(name = 't1dm_change',  y = 't1dm_change',  baseline = 't1dm2020',  ylab = 'T1DM Change (2021-2020)',  color = 'steelblue'),
  list(name = 't2dm_change',  y = 't2dm_change',  baseline = 't2dm2020',  ylab = 'T2DM Change (2021-2020)',  color = 'darkgreen'),
  list(name = 't1dm2021',     y = 't1dm2021',     baseline = 't1dm2020',  ylab = 'T1DM Rate (2021)',         color = 'steelblue'),
  list(name = 't2dm2021',     y = 't2dm2021',     baseline = 't2dm2020',  ylab = 'T2DM Rate (2021)',         color = 'darkgreen')
)

results_text <- character()

seg_results <- list()
gam_results <- list()

for (o in outcomes) {
  cat('\n--- Analysing:', o$name, '---\n')
  
  # Segmented regression
  seg_fit <- fit_segmented(y = o$y, x = 'covid2020', baseline = o$baseline, data = df)
  seg_results[[o$name]] <- seg_fit
  
  # GAM
  gam_fit <- fit_gam(y = o$y, x = 'covid2020', baseline = o$baseline, data = df, k = 10)
  gam_results[[o$name]] <- gam_fit
  
  # Summaries
  lin_sum <- summary(seg_fit$lin)
  seg_sum <- if (!is.null(seg_fit$seg)) summary(seg_fit$seg) else NULL
  gam_sum <- summary(gam_fit)
  
  results_text <- c(results_text,
                    paste0('\n========== ', o$name, ' =========='),
                    '\n--- Linear Model ---',
                    capture.output(lin_sum),
                    '\n--- Segmented Regression ---',
                    if (!is.null(seg_sum)) capture.output(seg_sum) else 'Segmented model failed to converge.',
                    '\n--- GAM ---',
                    capture.output(gam_sum)
  )
  
  # Print breakpoint info if available
  if (!is.null(seg_fit$seg)) {
    bp <- seg_fit$seg$psi
    bp_est <- bp[, 'Est.']
    bp_se  <- bp[, 'St.Err']
    bp_ci_low <- bp_est - 1.96 * bp_se
    bp_ci_up  <- bp_est + 1.96 * bp_se
    cat('Estimated breakpoint:', bp_est, '\n')
    cat('95% CI:', bp_ci_low, '-', bp_ci_up, '\n')
  }
}

writeLines(results_text, 'threshold_analysis_results.txt')
cat('\nSaved threshold_analysis_results.txt\n')

# ========== 3. PLOT: SEGMENTED REGRESSION ==========
make_seg_plot <- function(o, seg_fit, data) {
  p <- ggplot(data, aes_string(x = 'covid2020', y = o$y)) +
    geom_point(alpha = 0.5, color = o$color, size = 2) +
    theme_minimal() +
    labs(x = 'COVID-19 Rate (2020)', y = o$ylab,
         title = paste(o$ylab, 'vs COVID-19'))
  
  if (!is.null(seg_fit$seg)) {
    # Add fitted segmented line
    pred <- data.frame(covid2020 = seq(min(data$covid2020), max(data$covid2020), length.out = 500))
    if (!is.null(o$baseline)) {
      # Hold baseline at its mean for prediction
      pred[[o$baseline]] <- mean(data[[o$baseline]], na.rm = TRUE)
    }
    pred$yhat <- predict(seg_fit$seg, newdata = pred)
    p <- p + geom_line(data = pred, aes(x = covid2020, y = yhat), color = 'red', linewidth = 1)
    
    # Add breakpoint line
    bp_est <- seg_fit$seg$psi[, 'Est.']
    p <- p + geom_vline(xintercept = bp_est, linetype = 'dashed', color = 'darkred', linewidth = 0.8) +
      annotate('text', x = bp_est, y = max(data[[o$y]], na.rm = TRUE),
               label = paste0('Breakpoint = ', round(bp_est, 1)),
               hjust = -0.05, vjust = 1, color = 'darkred', size = 3.5)
  } else {
    # Fallback to linear fit
    pred <- data.frame(covid2020 = seq(min(data$covid2020), max(data$covid2020), length.out = 500))
    if (!is.null(o$baseline)) pred[[o$baseline]] <- mean(data[[o$baseline]], na.rm = TRUE)
    pred$yhat <- predict(seg_fit$lin, newdata = pred)
    p <- p + geom_line(data = pred, aes(x = covid2020, y = yhat), color = 'red', linewidth = 1)
  }
  p
}

seg_plots <- lapply(outcomes, function(o) make_seg_plot(o, seg_results[[o$name]], df))
ggsave('fig_threshold_segmented.png',
       grid.arrange(grobs = seg_plots, ncol = 2),
       width = 14, height = 12, dpi = 150)
cat('Saved fig_threshold_segmented.png\n')

# ========== 4. PLOT: GAM SMOOTH CURVES ==========
make_gam_plot <- function(o, gam_fit, data) {
  # Prediction grid
  pred_grid <- data.frame(covid2020 = seq(min(data$covid2020), max(data$covid2020), length.out = 500))
  if (!is.null(o$baseline)) pred_grid[[o$baseline]] <- mean(data[[o$baseline]], na.rm = TRUE)
  
  pred <- predict(gam_fit, newdata = pred_grid, se.fit = TRUE)
  pred_grid$yhat <- pred$fit
  pred_grid$lower <- pred$fit - 1.96 * pred$se.fit
  pred_grid$upper <- pred$fit + 1.96 * pred$se.fit
  
  # Find point of steepest increase (approximate threshold from derivative)
  deriv_approx <- diff(pred_grid$yhat) / diff(pred_grid$covid2020)
  steepest_idx <- which.max(deriv_approx)
  steepest_x <- pred_grid$covid2020[steepest_idx]
  
  y_range <- range(data[[o$y]], na.rm = TRUE)
  y_pos <- y_range[2] - 0.05 * diff(y_range)
  
  p <- ggplot() +
    geom_point(data = data, aes_string(x = 'covid2020', y = o$y),
               alpha = 0.5, color = o$color, size = 2) +
    geom_line(data = pred_grid, aes(x = covid2020, y = yhat), color = 'red', linewidth = 1) +
    geom_ribbon(data = pred_grid, aes(x = covid2020, ymin = lower, ymax = upper),
                fill = 'red', alpha = 0.15) +
    geom_vline(xintercept = steepest_x, linetype = 'dashed', color = 'darkred', linewidth = 0.8) +
    annotate('text', x = steepest_x, y = y_pos,
             label = paste0('Steepest slope ≈ ', round(steepest_x, 1)),
             hjust = ifelse(steepest_x < mean(data$covid2020), 0, 1), 
             vjust = 1, color = 'darkred', size = 3.5) +
    theme_minimal() +
    labs(x = 'COVID-19 Rate (2020)', y = o$ylab,
         title = paste('GAM:', o$ylab, 'vs COVID-19')) +
    coord_cartesian(clip = 'off')
  p
}

gam_plots <- lapply(outcomes, function(o) make_gam_plot(o, gam_results[[o$name]], df))
ggsave('fig_threshold_gam.png',
       grid.arrange(grobs = gam_plots, ncol = 2),
       width = 14, height = 12, dpi = 150)
cat('Saved fig_threshold_gam.png\n')

# ========== 5. MODEL COMPARISON TABLE & PLOT ==========
comp_rows <- list()
for (o in outcomes) {
  lin <- seg_results[[o$name]]$lin
  seg <- seg_results[[o$name]]$seg
  g <- gam_results[[o$name]]
  
  r2_lin <- summary(lin)$r.squared
  aic_lin <- AIC(lin)
  bic_lin <- BIC(lin)
  
  if (!is.null(seg)) {
    r2_seg <- summary(seg)$r.squared
    aic_seg <- AIC(seg)
    bic_seg <- BIC(seg)
    bp <- seg$psi[, 'Est.']
    bp_se <- seg$psi[, 'St.Err']
    bp_ci_low <- bp - 1.96 * bp_se
    bp_ci_up  <- bp + 1.96 * bp_se
  } else {
    r2_seg <- aic_seg <- bic_seg <- bp <- bp_ci_low <- bp_ci_up <- NA
  }
  
  r2_gam <- summary(g)$r.sq
  aic_gam <- AIC(g)
  bic_gam <- BIC(g)
  
  comp_rows[[length(comp_rows) + 1]] <- data.frame(
    Outcome = o$name,
    Model = c('Linear', 'Segmented', 'GAM'),
    R2 = c(r2_lin, r2_seg, r2_gam),
    AIC = c(aic_lin, aic_seg, aic_gam),
    BIC = c(bic_lin, bic_seg, bic_gam),
    Breakpoint = c(NA, bp, NA),
    BP_CI_low = c(NA, bp_ci_low, NA),
    BP_CI_up = c(NA, bp_ci_up, NA)
  )
}

comp_df <- rbindlist(comp_rows)
fwrite(comp_df, 'threshold_model_comparison.csv')
cat('Saved threshold_model_comparison.csv\n')

# Comparison plot using delta-AIC/delta-BIC for clarity
comp_df[, delta_AIC := AIC - min(AIC), by = Outcome]
comp_df[, delta_BIC := BIC - min(BIC), by = Outcome]

comp_long <- melt(comp_df[, .(Outcome, Model, delta_AIC, delta_BIC)],
                  id.vars = c('Outcome', 'Model'),
                  variable.name = 'Criterion', value.name = 'Value')

p_comp <- ggplot(comp_long, aes(x = Model, y = Value, fill = Model)) +
  geom_bar(stat = 'identity', position = 'dodge') +
  facet_wrap(~ Outcome + Criterion, scales = 'free_y', ncol = 4) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = 'bottom') +
  labs(title = 'Model Comparison: Linear vs Segmented vs GAM (Delta Criterion)',
       subtitle = 'Lower delta = better fit; 0 = best model for that outcome',
       y = 'Delta Criterion (vs best)', x = '')

ggsave('fig_threshold_comparison.png', p_comp, width = 14, height = 10, dpi = 150)
cat('Saved fig_threshold_comparison.png\n')

# Additional detailed T2DM threshold analysis plot (most promising outcome)
t2dm_detail <- function() {
  o <- outcomes[[2]]  # t2dm_change
  seg_fit <- seg_results[['t2dm_change']]
  gam_fit <- gam_results[['t2dm_change']]
  data <- df
  
  # Segmented prediction
  pred_seg <- data.frame(covid2020 = seq(min(data$covid2020), max(data$covid2020), length.out = 500))
  pred_seg[[o$baseline]] <- mean(data[[o$baseline]], na.rm = TRUE)
  pred_seg$yhat_seg <- predict(seg_fit$seg, newdata = pred_seg)
  
  # GAM prediction
  pred_gam <- pred_seg
  pred_gam_pred <- predict(gam_fit, newdata = pred_gam, se.fit = TRUE)
  pred_gam$yhat_gam <- pred_gam_pred$fit
  pred_gam$lower <- pred_gam_pred$fit - 1.96 * pred_gam_pred$se.fit
  pred_gam$upper <- pred_gam_pred$fit + 1.96 * pred_gam_pred$se.fit
  
  bp_est <- seg_fit$seg$psi[, 'Est.']
  
  p <- ggplot(data, aes(x = covid2020, y = t2dm_change)) +
    geom_point(alpha = 0.5, color = 'darkgreen', size = 2) +
    geom_line(data = pred_seg, aes(x = covid2020, y = yhat_seg), color = 'red', linewidth = 1, linetype = 'dashed') +
    geom_line(data = pred_gam, aes(x = covid2020, y = yhat_gam), color = 'blue', linewidth = 1) +
    geom_ribbon(data = pred_gam, aes(x = covid2020, ymin = lower, ymax = upper), fill = 'blue', alpha = 0.12, inherit.aes = FALSE) +
    geom_vline(xintercept = bp_est, linetype = 'dotted', color = 'darkred', linewidth = 0.9) +
    annotate('text', x = bp_est, y = max(data$t2dm_change, na.rm = TRUE) * 0.95,
             label = paste0('Breakpoint = ', round(bp_est, 1), '\n(95% CI: ',
                            round(bp_est - 1.96 * seg_fit$seg$psi[, 'St.Err'], 0), ' - ',
                            round(bp_est + 1.96 * seg_fit$seg$psi[, 'St.Err'], 0), ')'),
             hjust = 0, vjust = 1, color = 'darkred', size = 3.8) +
    theme_minimal() +
    labs(title = 'T2DM Change: Segmented Regression vs GAM Threshold Analysis',
         subtitle = paste0('Red dashed = Segmented fit | Blue solid = GAM fit with 95% CI | R²(seg)=', round(summary(seg_fit$seg)$r.squared, 3),
                           ', R²(gam)=', round(summary(gam_fit)$r.sq, 3)),
         x = 'COVID-19 Rate (2020)', y = 'T2DM Rate Change (2021-2020)') +
    coord_cartesian(clip = 'off')
  p
}

ggsave('fig_threshold_t2dm_detail.png', t2dm_detail(), width = 10, height = 7, dpi = 150)
cat('Saved fig_threshold_t2dm_detail.png\n')

# ========== 6. DERIVATIVE-BASED THRESHOLD FROM GAM ==========
# Use finite differences on GAM predictions to find where slope changes most dramatically
deriv_results <- list()
for (o in outcomes) {
  g <- gam_results[[o$name]]
  x_seq <- seq(min(df$covid2020), max(df$covid2020), length.out = 1000)
  pred_grid <- data.frame(covid2020 = x_seq)
  if (!is.null(o$baseline)) pred_grid[[o$baseline]] <- mean(df[[o$baseline]], na.rm = TRUE)
  
  y_hat <- predict(g, newdata = pred_grid)
  dy <- diff(y_hat) / diff(x_seq)
  
  # Find threshold candidates: where derivative is maximum (steepest increase)
  max_slope_idx <- which.max(dy)
  max_slope_x <- x_seq[max_slope_idx]
  max_slope_val <- dy[max_slope_idx]
  
  # Also find where derivative crosses its median (inflection-like point)
  med_dy <- median(dy)
  cross_idx <- which.min(abs(dy - med_dy))
  cross_x <- x_seq[cross_idx]
  
  deriv_results[[o$name]] <- data.frame(
    Outcome = o$name,
    MaxSlope_X = max_slope_x,
    MaxSlope_Value = max_slope_val,
    MedianSlope_X = cross_x
  )
}

deriv_df <- rbindlist(deriv_results)
fwrite(deriv_df, 'threshold_gam_derivatives.csv')
cat('Saved threshold_gam_derivatives.csv\n')

# ========== 7. FINAL SUMMARY TO CONSOLE ==========
cat('\n============================================================\n')
cat('THRESHOLD / SATURATION EFFECT ANALYSIS SUMMARY\n')
cat('============================================================\n')
print(comp_df[, .(Outcome, Model, R2 = round(R2, 4), AIC = round(AIC, 1), Breakpoint = round(Breakpoint, 1))])
cat('\n--- GAM Derivative-based Threshold Candidates ---\n')
print(deriv_df)
cat('\nAll outputs saved.\n')
