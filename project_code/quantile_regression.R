library(data.table)
library(dplyr)
library(sf)
library(rnaturalearth)
library(quantreg)
library(ggplot2)
library(gridExtra)
library(tidyr)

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

# Remove any rows with NA
dat <- as.data.frame(merged_sf)
dat <- dat[complete.cases(dat[, c('covid2020', 't1dm2020', 't1dm2021', 't2dm2020', 't2dm2021', 't1dm_change', 't2dm_change')]), ]
cat('Final analysis sample N =', nrow(dat), '\n')

# ========== QUANTILE REGRESSION ==========
taus <- c(0.10, 0.25, 0.50, 0.75, 0.90)

# T1DM 2021 ~ COVID2020 + T1DM2020
qr_t1dm_2021 <- rq(t1dm2021 ~ covid2020 + t1dm2020, tau = taus, data = dat)
cat('\n=== QR: T1DM 2021 ~ COVID2020 + T1DM2020 ===\n')
print(summary(qr_t1dm_2021, se = 'boot'))

# T2DM 2021 ~ COVID2020 + T2DM2020
qr_t2dm_2021 <- rq(t2dm2021 ~ covid2020 + t2dm2020, tau = taus, data = dat)
cat('\n=== QR: T2DM 2021 ~ COVID2020 + T2DM2020 ===\n')
print(summary(qr_t2dm_2021, se = 'boot'))

# T1DM Change ~ COVID2020 + T1DM2020
qr_t1dm_chg <- rq(t1dm_change ~ covid2020 + t1dm2020, tau = taus, data = dat)
cat('\n=== QR: T1DM Change ~ COVID2020 + T1DM2020 ===\n')
print(summary(qr_t1dm_chg, se = 'boot'))

# T2DM Change ~ COVID2020 + T2DM2020
qr_t2dm_chg <- rq(t2dm_change ~ covid2020 + t2dm2020, tau = taus, data = dat)
cat('\n=== QR: T2DM Change ~ COVID2020 + T2DM2020 ===\n')
print(summary(qr_t2dm_chg, se = 'boot'))

# ========== EXTRACT COEFFICIENTS FOR PLOTTING ==========
extract_qr_coef <- function(qr_obj, varname) {
  s <- summary(qr_obj, se = 'boot')
  out <- data.frame(
    tau = taus,
    coef = sapply(s, function(x) x$coef[varname, 1]),
    lower = sapply(s, function(x) x$coef[varname, 1] - 1.96 * x$coef[varname, 2]),
    upper = sapply(s, function(x) x$coef[varname, 1] + 1.96 * x$coef[varname, 2])
  )
  return(out)
}

coef_t1dm_2021 <- extract_qr_coef(qr_t1dm_2021, 'covid2020')
coef_t2dm_2021 <- extract_qr_coef(qr_t2dm_2021, 'covid2020')
coef_t1dm_chg <- extract_qr_coef(qr_t1dm_chg, 'covid2020')
coef_t2dm_chg <- extract_qr_coef(qr_t2dm_chg, 'covid2020')

coef_t1dm_2021$model <- 'T1DM 2021'
coef_t2dm_2021$model <- 'T2DM 2021'
coef_t1dm_chg$model <- 'T1DM Change'
coef_t2dm_chg$model <- 'T2DM Change'

all_coef <- rbind(coef_t1dm_2021, coef_t2dm_2021, coef_t1dm_chg, coef_t2dm_chg)

# ========== PLOT 1: Quantile Coefficient Plot ==========
p1 <- ggplot(all_coef, aes(x = tau, y = coef, color = model, group = model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.15, color = NA) +
  geom_hline(yintercept = 0, linetype = 'dashed', color = 'grey40') +
  facet_wrap(~model, scales = 'free_y', ncol = 2) +
  scale_x_continuous(breaks = taus, labels = paste0(taus*100, '%')) +
  labs(title = 'Quantile Regression: COVID-19 Effect on DM across Quantiles',
       x = 'Quantile', y = 'Coefficient of COVID-2020') +
  theme_minimal() + theme(legend.position = 'none')

ggsave('fig_qr_coefficients.png', p1, width = 12, height = 10, dpi = 150)
cat('Saved fig_qr_coefficients.png\n')

# ========== PLOT 2: Quantile Fit Lines vs OLS ==========
# T1DM Change
nd_t1dm <- data.frame(
  covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100),
  t1dm2020 = median(dat$t1dm2020)
)
pred_mat <- predict(qr_t1dm_chg, newdata = nd_t1dm)
fit_t1dm <- cbind(nd_t1dm, as.data.frame(pred_mat))
fit_t1dm_long <- pivot_longer(fit_t1dm, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_t1dm_long$tau_lab <- gsub('tau= ', 'tau=', fit_t1dm_long$tau_lab)

p2a <- ggplot(dat, aes(x = covid2020, y = t1dm_change)) +
  geom_point(alpha = 0.3, color = 'steelblue') +
  geom_line(data = fit_t1dm_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T1DM Change: Quantile Regression Fit Lines',
       x = 'COVID-19 Rate 2020 (log)', y = 'T1DM Rate Change',
       color = 'Quantile') +
  theme_minimal()

# T2DM Change
nd_t2dm <- data.frame(
  covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100),
  t2dm2020 = median(dat$t2dm2020)
)
pred_mat2 <- predict(qr_t2dm_chg, newdata = nd_t2dm)
fit_t2dm <- cbind(nd_t2dm, as.data.frame(pred_mat2))
fit_t2dm_long <- pivot_longer(fit_t2dm, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_t2dm_long$tau_lab <- gsub('tau= ', 'tau=', fit_t2dm_long$tau_lab)

p2b <- ggplot(dat, aes(x = covid2020, y = t2dm_change)) +
  geom_point(alpha = 0.3, color = 'darkgreen') +
  geom_line(data = fit_t2dm_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T2DM Change: Quantile Regression Fit Lines',
       x = 'COVID-19 Rate 2020 (log)', y = 'T2DM Rate Change',
       color = 'Quantile') +
  theme_minimal()

ggsave('fig_qr_fitlines.png', grid.arrange(p2a, p2b, ncol = 1), width = 12, height = 12, dpi = 150)
cat('Saved fig_qr_fitlines.png\n')

# ========== PLOT 3: Coefficient Comparison Table-style Plot ==========
all_coef$sig <- ifelse(all_coef$lower > 0 | all_coef$upper < 0, 'Significant', 'Not significant')

p3 <- ggplot(all_coef, aes(x = factor(tau), y = coef, fill = sig)) +
  geom_bar(stat = 'identity', color = 'black', width = 0.6) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  geom_hline(yintercept = 0, linetype = 'dashed') +
  facet_wrap(~model, scales = 'free_y') +
  scale_fill_manual(values = c('Not significant' = 'grey70', 'Significant' = 'coral')) +
  labs(title = 'COVID-19 Coefficients across Quantiles (with 95% CI)',
       x = 'Quantile', y = 'Coefficient') +
  theme_minimal() + theme(legend.position = 'bottom')

ggsave('fig_qr_bars.png', p3, width = 12, height = 10, dpi = 150)
cat('Saved fig_qr_bars.png\n')

# ========== SAVE RESULTS ==========
write.csv(all_coef, 'quantile_regression_coefs.csv', row.names = FALSE)
cat('\nAll quantile regression results saved!\n')
