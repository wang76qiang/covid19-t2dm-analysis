library(data.table)
library(sf)
library(rnaturalearth)
library(spdep)
library(spatialreg)
library(ggplot2)
library(gridExtra)

# ========== LOAD & PREPARE DATA ==========
covid2020 <- fread('ASR-COVID-2020_data (1).csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, covid2020 = val)]
covid2021 <- fread('ASR-COVID-2021.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, covid2021 = val)]
t1dm2020 <- fread('ASR-T1DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t1dm2020 = val)]
t1dm2021 <- fread('ASR-T1DM-2021_data (1).csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t1dm2021 = val)]
t2dm2020 <- fread('ASR-T2DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t2dm2020 = val)]
t2dm2021 <- fread('ASR-T2DM-2021.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t2dm2021 = val)]

df <- Reduce(function(x,y) merge(x,y,by='location_name',all=TRUE), list(covid2020, covid2021, t1dm2020, t1dm2021, t2dm2020, t2dm2021))
df[, t1dm_change := t1dm2021 - t1dm2020]
df[, t2dm_change := t2dm2021 - t2dm2020]

name_map <- c(
  'Russian Federation' = 'Russia',
  'United States of America' = 'United States',
  'Viet Nam' = 'Vietnam',
  'Venezuela (Bolivarian Republic of)' = 'Venezuela',
  'Syrian Arab Republic' = 'Syria',
  'Lao People\'s Democratic Republic' = 'Laos',
  'Czechia' = 'Czech Republic',
  'Republic of Moldova' = 'Moldova',
  'North Macedonia' = 'Macedonia',
  'Eswatini' = 'Swaziland',
  'Cabo Verde' = 'Cape Verde',
  'Brunei Darussalam' = 'Brunei',
  'Guinea-Bissau' = 'Guinea Bissau',
  'Timor-Leste' = 'Timor Leste',
  'United Republic of Tanzania' = 'Tanzania',
  'Bolivia (Plurinational State of)' = 'Bolivia',
  'Iran (Islamic Republic of)' = 'Iran',
  'Micronesia (Federated States of)' = 'Federated States of Micronesia'
)
df[, name_match := location_name]
for (old in names(name_map)) df[name_match == old, name_match := name_map[old]]

world <- ne_countries(scale = 'medium', returnclass = 'sf')
world$name_match <- world$name
wsub <- world[, c('name_match', 'geometry', 'pop_est')]
merged <- merge(df, wsub, by = 'name_match', all.x = TRUE)
merged_sf <- st_as_sf(merged[!is.na(merged$geometry)])
is_null_geom <- sapply(st_geometry(merged_sf), function(g) is.null(g) || length(g) == 0)
merged_sf <- merged_sf[!is_null_geom, ]

pts <- st_centroid(merged_sf)
coords <- st_coordinates(pts)
k1 <- knn2nb(knearneigh(coords, k = 1))
d1 <- unlist(nbdists(k1, coords, longlat = TRUE))
max1 <- max(d1)
nb <- dnearneigh(coords, 0, max1 * 1.5, longlat = TRUE)
listw <- nb2listw(nb, style = 'W', zero.policy = TRUE)

# Hot spot analysis
gi_covid <- localG(merged_sf$covid2020, listw, zero.policy = TRUE)
gi_t1dm <- localG(merged_sf$t1dm2021, listw, zero.policy = TRUE)
gi_t2dm <- localG(merged_sf$t2dm2021, listw, zero.policy = TRUE)
merged_sf$gi_covid <- as.numeric(gi_covid)
merged_sf$gi_t1dm <- as.numeric(gi_t1dm)
merged_sf$gi_t2dm <- as.numeric(gi_t2dm)
classify_gi <- function(g) {
  ifelse(g > 1.96, 'Hotspot',
         ifelse(g < -1.96, 'Coldspot', 'Not significant'))
}
merged_sf$hot_covid <- classify_gi(merged_sf$gi_covid)
merged_sf$hot_t1dm <- classify_gi(merged_sf$gi_t1dm)
merged_sf$hot_t2dm <- classify_gi(merged_sf$gi_t2dm)

# Models
ols_t1dm <- lm(t1dm2021 ~ covid2020 + t1dm2020, data = merged_sf)
ols_t2dm <- lm(t2dm2021 ~ covid2020 + t2dm2020, data = merged_sf)
ols_t1dm_c <- lm(t1dm_change ~ covid2020 + t1dm2020, data = merged_sf)
ols_t2dm_c <- lm(t2dm_change ~ covid2020 + t2dm2020, data = merged_sf)
sem_t1dm <- errorsarlm(t1dm2021 ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t2dm <- errorsarlm(t2dm2021 ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t1dm_c <- errorsarlm(t1dm_change ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t2dm_c <- errorsarlm(t2dm_change ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
slm_t1dm <- lagsarlm(t1dm2021 ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
slm_t2dm <- lagsarlm(t2dm2021 ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)

# ========== PLOT 1: Disease Rate Distribution Maps ==========
p1 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = covid2020), color = NA) +
  scale_fill_viridis_c(option = 'C', trans = 'log1p', name = 'COVID-19\nRate (2020)') +
  theme_minimal() + ggtitle('COVID-19 Incidence Rate (2020)')

p2 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = t1dm2021), color = NA) +
  scale_fill_viridis_c(option = 'D', name = 'T1DM\nRate (2021)') +
  theme_minimal() + ggtitle('T1DM Incidence Rate (2021)')

p3 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = t2dm2021), color = NA) +
  scale_fill_viridis_c(option = 'E', name = 'T2DM\nRate (2021)') +
  theme_minimal() + ggtitle('T2DM Incidence Rate (2021)')

ggsave('fig1_rate_maps.png', grid.arrange(p1, p2, p3, ncol = 3), width = 18, height = 6, dpi = 150)
cat('Saved fig1_rate_maps.png\n')

# ========== PLOT 2: Scatter Plots ==========
p4 <- ggplot(merged_sf, aes(x = covid2020, y = t1dm2021)) +
  geom_point(alpha = 0.5, color = 'steelblue') +
  geom_smooth(method = 'lm', color = 'red', se = TRUE) +
  scale_x_log10() + theme_minimal() +
  labs(title = 'T1DM 2021 vs COVID-19 2020', x = 'COVID-19 Rate 2020 (log)', y = 'T1DM Rate 2021')

p5 <- ggplot(merged_sf, aes(x = covid2020, y = t2dm2021)) +
  geom_point(alpha = 0.5, color = 'darkgreen') +
  geom_smooth(method = 'lm', color = 'red', se = TRUE) +
  scale_x_log10() + theme_minimal() +
  labs(title = 'T2DM 2021 vs COVID-19 2020', x = 'COVID-19 Rate 2020 (log)', y = 'T2DM Rate 2021')

p6 <- ggplot(merged_sf, aes(x = covid2020, y = t1dm_change)) +
  geom_point(alpha = 0.5, color = 'steelblue') +
  geom_smooth(method = 'lm', color = 'red', se = TRUE) +
  scale_x_log10() + theme_minimal() +
  labs(title = 'T1DM Change vs COVID-19 2020', x = 'COVID-19 Rate 2020 (log)', y = 'T1DM Rate Change (2021-2020)')

p7 <- ggplot(merged_sf, aes(x = covid2020, y = t2dm_change)) +
  geom_point(alpha = 0.5, color = 'darkgreen') +
  geom_smooth(method = 'lm', color = 'red', se = TRUE) +
  scale_x_log10() + theme_minimal() +
  labs(title = 'T2DM Change vs COVID-19 2020', x = 'COVID-19 Rate 2020 (log)', y = 'T2DM Rate Change (2021-2020)')

ggsave('fig2_scatter.png', grid.arrange(p4, p5, p6, p7, ncol = 2), width = 12, height = 10, dpi = 150)
cat('Saved fig2_scatter.png\n')

# ========== PLOT 3: Hotspot Maps ==========
hot_colors <- c('Coldspot' = '#2166ac', 'Not significant' = '#f7f7f7', 'Hotspot' = '#b2182b')

p8 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = hot_covid), color = 'grey60', size = 0.1) +
  scale_fill_manual(values = hot_colors, name = 'Hotspot') +
  theme_minimal() + ggtitle('COVID-19 Rate Hotspots (2020)')

p9 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = hot_t1dm), color = 'grey60', size = 0.1) +
  scale_fill_manual(values = hot_colors, name = 'Hotspot') +
  theme_minimal() + ggtitle('T1DM Rate Hotspots (2021)')

p10 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = hot_t2dm), color = 'grey60', size = 0.1) +
  scale_fill_manual(values = hot_colors, name = 'Hotspot') +
  theme_minimal() + ggtitle('T2DM Rate Hotspots (2021)')

ggsave('fig3_hotspots.png', grid.arrange(p8, p9, p10, ncol = 3), width = 18, height = 6, dpi = 150)
cat('Saved fig3_hotspots.png\n')

# ========== PLOT 4: Coefficient Comparison ==========
coef_data <- data.frame(
  model = rep(c('T1DM 2021 OLS', 'T1DM 2021 SEM', 'T1DM 2021 SLM',
                'T2DM 2021 OLS', 'T2DM 2021 SEM', 'T2DM 2021 SLM'), each = 2),
  variable = rep(c('COVID2020', 'Baseline DM'), 6),
  estimate = c(
    coef(ols_t1dm)['covid2020'], coef(ols_t1dm)['t1dm2020'],
    coef(sem_t1dm)['covid2020'], coef(sem_t1dm)['t1dm2020'],
    coef(slm_t1dm)['covid2020'], coef(slm_t1dm)['t1dm2020'],
    coef(ols_t2dm)['covid2020'], coef(ols_t2dm)['t2dm2020'],
    coef(sem_t2dm)['covid2020'], coef(sem_t2dm)['t2dm2020'],
    coef(slm_t2dm)['covid2020'], coef(slm_t2dm)['t2dm2020']
  ),
  se = c(
    summary(ols_t1dm)$coef['covid2020', 2], summary(ols_t1dm)$coef['t1dm2020', 2],
    summary(sem_t1dm)$coef['covid2020', 2], summary(sem_t1dm)$coef['t1dm2020', 2],
    summary(slm_t1dm)$coef['covid2020', 2], summary(slm_t1dm)$coef['t1dm2020', 2],
    summary(ols_t2dm)$coef['covid2020', 2], summary(ols_t2dm)$coef['t2dm2020', 2],
    summary(sem_t2dm)$coef['covid2020', 2], summary(sem_t2dm)$coef['t2dm2020', 2],
    summary(slm_t2dm)$coef['covid2020', 2], summary(slm_t2dm)$coef['t2dm2020', 2]
  )
)
coef_data$lower <- coef_data$estimate - 1.96 * coef_data$se
coef_data$upper <- coef_data$estimate + 1.96 * coef_data$se

p11 <- ggplot(coef_data, aes(x = estimate, y = model, color = variable)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, position = position_dodge(width = 0.5)) +
  geom_vline(xintercept = 0, linetype = 'dashed', color = 'grey40') +
  facet_wrap(~variable, scales = 'free_x') +
  theme_minimal() + labs(title = 'Model Coefficients: COVID-19 -> DM Lagged Association',
                         x = 'Coefficient Estimate', y = '')

ggsave('fig4_coefficients.png', p11, width = 14, height = 8, dpi = 150)
cat('Saved fig4_coefficients.png\n')

# ========== PLOT 5: Residual Maps ==========
merged_sf$resid_t1dm <- residuals(ols_t1dm)
merged_sf$resid_t2dm <- residuals(ols_t2dm)

p12 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = resid_t1dm), color = NA) +
  scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red', midpoint = 0, name = 'Residual') +
  theme_minimal() + ggtitle('OLS Residuals: T1DM 2021 Model')

p13 <- ggplot() +
  geom_sf(data = merged_sf, aes(fill = resid_t2dm), color = NA) +
  scale_fill_gradient2(low = 'blue', mid = 'white', high = 'red', midpoint = 0, name = 'Residual') +
  theme_minimal() + ggtitle('OLS Residuals: T2DM 2021 Model')

ggsave('fig5_residuals.png', grid.arrange(p12, p13, ncol = 2), width = 14, height = 6, dpi = 150)
cat('Saved fig5_residuals.png\n')

cat('\nAll plots saved successfully!\n')
