#!/usr/bin/env Rscript
# ============================================================
# Geographically Weighted Regression (GWR) Analysis
# Explore local spatial heterogeneity in COVID-19 -> DM effects
# ============================================================

library(sf)
library(spgwr)
library(ggplot2)
library(gridExtra)
library(data.table)

# ========== 1. LOAD SPATIAL DATA ==========
merged_sf <- st_read('spatial_results.gpkg', quiet = TRUE)
merged_sf <- st_make_valid(merged_sf)

key_vars <- c('covid2020', 't1dm_change', 't2dm_change', 't1dm2020', 't2dm2020')
merged_sf <- merged_sf[complete.cases(st_drop_geometry(merged_sf)[, key_vars]), ]

pts <- st_centroid(merged_sf)
coords <- st_coordinates(pts)
merged_sf$coord_x <- coords[, 1]
merged_sf$coord_y <- coords[, 2]

valid_coords <- complete.cases(coords)
merged_sf <- merged_sf[valid_coords, ]
coords <- coords[valid_coords, , drop = FALSE]

gwr_df <- as.data.frame(st_drop_geometry(merged_sf))

cat('Sample size for GWR:', nrow(merged_sf), '\n')

# ========== 2. GWR FUNCTION ==========
run_gwr <- function(formula, data, coords) {
  cat('\n--- Bandwidth selection (AICc) ---\n')
  bw <- gwr.sel(formula, data = data, coords = coords,
                adapt = TRUE, gweight = gwr.Gauss, verbose = FALSE)
  cat('Adaptive bandwidth:', round(bw, 4), '\n')
  
  cat('Fitting GWR...\n')
  gwr_mod <- gwr(formula, data = data, coords = coords,
                 adapt = bw, gweight = gwr.Gauss, hatmatrix = TRUE, se.fit = TRUE)
  
  # Fit global OLS for reference R2
  ols_global <- lm(formula, data = data)
  r2 <- summary(ols_global)$r.squared
  r2adj <- summary(ols_global)$adj.r.squared
  
  list(model = gwr_mod, bw = bw, global_r2 = r2, global_adj_r2 = r2adj)
}

# ========== 3. RUN GWR ==========
# T1DM Change
gwr_t1dm <- run_gwr(t1dm_change ~ covid2020 + t1dm2020, data = gwr_df, coords = coords)

# T2DM Change
gwr_t2dm <- run_gwr(t2dm_change ~ covid2020 + t2dm2020, data = gwr_df, coords = coords)

# ========== 4. EXTRACT LOCAL RESULTS ==========
extract_attach <- function(gwr_obj, target_sf, base_var_name) {
  sdf <- gwr_obj$model$SDF
  df_local <- as.data.frame(sdf)
  
  target_sf$coef_intercept <- df_local[, 'X.Intercept.']
  target_sf$coef_covid     <- df_local[, 'covid2020']
  target_sf$coef_base      <- df_local[, base_var_name]
  target_sf$se_covid       <- df_local[, 'covid2020_se']
  target_sf$t_covid        <- df_local[, 'covid2020'] / df_local[, 'covid2020_se']
  target_sf$gwr_residual   <- df_local[, 'gwr.e']
  target_sf$localR2        <- df_local[, 'localR2']
  target_sf$pred           <- df_local[, 'pred']
  
  # Significance classification for covid coefficient
  target_sf$sig_covid <- ifelse(abs(target_sf$t_covid) > 1.96, 'Significant (|t|>1.96)',
                                ifelse(abs(target_sf$t_covid) > 1.0, 'Marginal (|t|>1.0)', 'Not significant'))
  target_sf
}

map_t1dm <- extract_attach(gwr_t1dm, merged_sf, 't1dm2020')
map_t2dm <- extract_attach(gwr_t2dm, merged_sf, 't2dm2020')

# Save local results
fwrite(as.data.frame(st_drop_geometry(map_t1dm)), 'gwr_t1dm_local_results.csv')
fwrite(as.data.frame(st_drop_geometry(map_t2dm)), 'gwr_t2dm_local_results.csv')
cat('Saved gwr_t1dm_local_results.csv and gwr_t2dm_local_results.csv\n')

# ========== 5. SUMMARY TEXT OUTPUT ==========
sink('gwr_analysis_results.txt')
cat('============================================================\n')
cat('GEOGRAPHICALLY WEIGHTED REGRESSION (GWR) RESULTS\n')
cat('============================================================\n\n')

cat('--- T1DM Change GWR ---\n')
cat('Adaptive bandwidth:', gwr_t1dm$bw, '\n')
cat('Global R2 (from OLS):', gwr_t1dm$global_r2, '\n')
cat('Global adjusted R2:', gwr_t1dm$global_adj_r2, '\n')
cat('Local R2 range:', round(range(map_t1dm$localR2, na.rm = TRUE), 4), '\n')
cat('COVID-19 coefficient range:', round(range(map_t1dm$coef_covid, na.rm = TRUE), 8), '\n')
cat('COVID-19 t-value range:', round(range(map_t1dm$t_covid, na.rm = TRUE), 3), '\n')
cat('Significant locations (|t|>1.96):', sum(abs(map_t1dm$t_covid) > 1.96, na.rm = TRUE), '/', nrow(map_t1dm), '\n\n')

cat('--- T2DM Change GWR ---\n')
cat('Adaptive bandwidth:', gwr_t2dm$bw, '\n')
cat('Global R2 (from OLS):', gwr_t2dm$global_r2, '\n')
cat('Global adjusted R2:', gwr_t2dm$global_adj_r2, '\n')
cat('Local R2 range:', round(range(map_t2dm$localR2, na.rm = TRUE), 4), '\n')
cat('COVID-19 coefficient range:', round(range(map_t2dm$coef_covid, na.rm = TRUE), 8), '\n')
cat('COVID-19 t-value range:', round(range(map_t2dm$t_covid, na.rm = TRUE), 3), '\n')
cat('Significant locations (|t|>1.96):', sum(abs(map_t2dm$t_covid) > 1.96, na.rm = TRUE), '/', nrow(map_t2dm), '\n\n')

sink()
cat('Saved gwr_analysis_results.txt\n')

# ========== 6. PLOT FUNCTIONS ==========
# Diverging color palette for coefficients
diverging_colors <- c('#2166ac', '#4393c3', '#92c5de', '#f7f7f7', '#f4a582', '#d6604d', '#b2182b')

plot_map <- function(sf_obj, var, title, subtitle = '', palette = 'RdBu', midpoint = 0) {
  ggplot() +
    geom_sf(data = sf_obj, aes_string(fill = var), color = 'grey60', size = 0.1) +
    scale_fill_gradient2(low = '#2166ac', mid = '#f7f7f7', high = '#b2182b', midpoint = midpoint,
                         name = var, na.value = 'grey50') +
    theme_minimal() +
    labs(title = title, subtitle = subtitle)
}

# ========== 7. LOCAL COEFFICIENT MAPS ==========
p1 <- plot_map(map_t1dm, 'coef_covid',
               'GWR: COVID-19 Coefficient on T1DM Change',
               paste0('Range: ', round(min(map_t1dm$coef_covid, na.rm = TRUE), 8), ' to ',
                      round(max(map_t1dm$coef_covid, na.rm = TRUE), 8)))

p2 <- plot_map(map_t2dm, 'coef_covid',
               'GWR: COVID-19 Coefficient on T2DM Change',
               paste0('Range: ', round(min(map_t2dm$coef_covid, na.rm = TRUE), 8), ' to ',
                      round(max(map_t2dm$coef_covid, na.rm = TRUE), 8)))

ggsave('fig_gwr_coef_maps.png', grid.arrange(p1, p2, ncol = 2), width = 16, height = 7, dpi = 150)
cat('Saved fig_gwr_coef_maps.png\n')

# ========== 8. LOCAL T-VALUE & SIGNIFICANCE MAPS ==========
p3 <- plot_map(map_t1dm, 't_covid',
               'GWR: t-value of COVID-19 Coefficient (T1DM Change)',
               paste0('Significant countries: ', sum(abs(map_t1dm$t_covid) > 1.96, na.rm = TRUE)))

p4 <- plot_map(map_t2dm, 't_covid',
               'GWR: t-value of COVID-19 Coefficient (T2DM Change)',
               paste0('Significant countries: ', sum(abs(map_t2dm$t_covid) > 1.96, na.rm = TRUE)))

ggsave('fig_gwr_tvalue_maps.png', grid.arrange(p3, p4, ncol = 2), width = 16, height = 7, dpi = 150)
cat('Saved fig_gwr_tvalue_maps.png\n')

# Significance as categorical
sig_colors <- c('Significant (|t|>1.96)' = '#b2182b',
                'Marginal (|t|>1.0)' = '#f4a582',
                'Not significant' = '#f7f7f7')

p5 <- ggplot() +
  geom_sf(data = map_t1dm, aes(fill = sig_covid), color = 'grey60', size = 0.1) +
  scale_fill_manual(values = sig_colors, name = 'Significance', na.value = 'grey50') +
  theme_minimal() +
  labs(title = 'GWR: Significance of COVID-19 Effect on T1DM Change')

p6 <- ggplot() +
  geom_sf(data = map_t2dm, aes(fill = sig_covid), color = 'grey60', size = 0.1) +
  scale_fill_manual(values = sig_colors, name = 'Significance', na.value = 'grey50') +
  theme_minimal() +
  labs(title = 'GWR: Significance of COVID-19 Effect on T2DM Change')

ggsave('fig_gwr_significance_maps.png', grid.arrange(p5, p6, ncol = 2), width = 16, height = 7, dpi = 150)
cat('Saved fig_gwr_significance_maps.png\n')

# ========== 9. LOCAL R² & RESIDUAL MAPS ==========
p7 <- ggplot() +
  geom_sf(data = map_t1dm, aes(fill = localR2), color = 'grey60', size = 0.1) +
  scale_fill_viridis_c(option = 'C', name = 'Local R²') +
  theme_minimal() +
  labs(title = 'GWR: Local R² (T1DM Change Model)')

p8 <- ggplot() +
  geom_sf(data = map_t2dm, aes(fill = localR2), color = 'grey60', size = 0.1) +
  scale_fill_viridis_c(option = 'C', name = 'Local R²') +
  theme_minimal() +
  labs(title = 'GWR: Local R² (T2DM Change Model)')

p9 <- ggplot() +
  geom_sf(data = map_t1dm, aes(fill = gwr_residual), color = 'grey60', size = 0.1) +
  scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red', midpoint = 0, name = 'Residual') +
  theme_minimal() +
  labs(title = 'GWR: Residuals (T1DM Change Model)')

p10 <- ggplot() +
  geom_sf(data = map_t2dm, aes(fill = gwr_residual), color = 'grey60', size = 0.1) +
  scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red', midpoint = 0, name = 'Residual') +
  theme_minimal() +
  labs(title = 'GWR: Residuals (T2DM Change Model)')

ggsave('fig_gwr_r2_residual_maps.png', grid.arrange(p7, p8, p9, p10, ncol = 2), width = 14, height = 12, dpi = 150)
cat('Saved fig_gwr_r2_residual_maps.png\n')

# ========== 10. COEFFICIENT DISTRIBUTION PLOTS ==========
coef_dist <- rbind(
  data.frame(Outcome = 'T1DM Change', coef = map_t1dm$coef_covid, t = map_t1dm$t_covid),
  data.frame(Outcome = 'T2DM Change', coef = map_t2dm$coef_covid, t = map_t2dm$t_covid)
)

p11 <- ggplot(coef_dist, aes(x = coef, fill = Outcome)) +
  geom_histogram(alpha = 0.6, position = 'identity', bins = 30, color = 'black', linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'darkred') +
  facet_wrap(~ Outcome, scales = 'free_x', ncol = 1) +
  theme_minimal() +
  labs(title = 'Distribution of Local COVID-19 Coefficients',
       x = 'Local COVID-19 Coefficient', y = 'Count')

p12 <- ggplot(coef_dist, aes(x = t, fill = Outcome)) +
  geom_histogram(alpha = 0.6, position = 'identity', bins = 30, color = 'black', linewidth = 0.2) +
  geom_vline(xintercept = -1.96, linetype = 'dashed', color = 'darkgreen') +
  geom_vline(xintercept = 0, linetype = 'solid', color = 'darkred') +
  geom_vline(xintercept = 1.96, linetype = 'dashed', color = 'darkgreen') +
  facet_wrap(~ Outcome, scales = 'free_x', ncol = 1) +
  theme_minimal() +
  labs(title = 'Distribution of Local t-values for COVID-19 Coefficient',
       x = 'Local t-value', y = 'Count')

ggsave('fig_gwr_coef_distributions.png', grid.arrange(p11, p12, ncol = 2), width = 14, height = 8, dpi = 150)
cat('Saved fig_gwr_coef_distributions.png\n')

# ========== 11. SCATTER: LOCAL COEFFICIENTS BY REGION (Longitude) ==========
# Use centroid longitude as proxy for region (East-West gradient)
map_t1dm$lon <- st_coordinates(st_centroid(map_t1dm))[, 1]
map_t2dm$lon <- st_coordinates(st_centroid(map_t2dm))[, 1]

lon_df <- rbind(
  data.frame(Outcome = 'T1DM Change', lon = map_t1dm$lon, coef = map_t1dm$coef_covid, t = map_t1dm$t_covid),
  data.frame(Outcome = 'T2DM Change', lon = map_t2dm$lon, coef = map_t2dm$coef_covid, t = map_t2dm$t_covid)
)

p13 <- ggplot(lon_df, aes(x = lon, y = coef, color = abs(t) > 1.96)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_smooth(method = 'loess', se = TRUE, color = 'red', fill = 'pink') +
  geom_hline(yintercept = 0, linetype = 'dashed') +
  scale_color_manual(values = c('TRUE' = '#b2182b', 'FALSE' = '#92c5de'), name = '|t| > 1.96') +
  facet_wrap(~ Outcome, scales = 'free_y', ncol = 1) +
  theme_minimal() +
  labs(title = 'Local COVID-19 Coefficient vs Longitude',
       x = 'Longitude', y = 'Local COVID-19 Coefficient')

ggsave('fig_gwr_coef_by_longitude.png', p13, width = 10, height = 8, dpi = 150)
cat('Saved fig_gwr_coef_by_longitude.png\n')

cat('\nAll GWR outputs saved successfully!\n')
