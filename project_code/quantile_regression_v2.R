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

# Delta (absolute change)
df[, t1dm_delta := t1dm2021 - t1dm2020]
df[, t2dm_delta := t2dm2021 - t2dm2020]
df[, covid_delta := covid2021 - covid2020]

# Growth rate (relative change %)
df[, t1dm_growth := (t1dm2021 - t1dm2020) / t1dm2020 * 100]
df[, t2dm_growth := (t2dm2021 - t2dm2020) / t2dm2020 * 100]
df[, covid_growth := (covid2021 - covid2020) / covid2020 * 100]

# Log ratio as alternative growth measure
df[, t1dm_logratio := log(t1dm2021 / t1dm2020)]
df[, t2dm_logratio := log(t2dm2021 / t2dm2020)]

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

# Remove rows with NA or infinite values
dat <- as.data.frame(merged_sf)
dat <- dat[complete.cases(dat[, c('covid2020', 't1dm2020', 't1dm2021', 't2dm2020', 't2dm2021', 't1dm_delta', 't2dm_delta', 't1dm_growth', 't2dm_growth')]), ]
# Remove infinite growth rates (where baseline was 0)
dat <- dat[is.finite(dat$t1dm_growth) & is.finite(dat$t2dm_growth) & is.finite(dat$t1dm_logratio) & is.finite(dat$t2dm_logratio), ]
cat('Final analysis sample N =', nrow(dat), '\n')

# Summary of outcomes
cat('\n=== Outcome Summary ===\n')
cat('T1DM Delta:   mean=', mean(dat$t1dm_delta), ' sd=', sd(dat$t1dm_delta), '\n')
cat('T1DM Growth:  mean=', mean(dat$t1dm_growth), ' sd=', sd(dat$t1dm_growth), '\n')
cat('T2DM Delta:   mean=', mean(dat$t2dm_delta), ' sd=', sd(dat$t2dm_delta), '\n')
cat('T2DM Growth:  mean=', mean(dat$t2dm_growth), ' sd=', sd(dat$t2dm_growth), '\n')

# ========== QUANTILE REGRESSION ==========
taus <- c(0.10, 0.25, 0.50, 0.75, 0.90)

# Model 1: T1DM Delta ~ COVID2020 + T1DM2020
qr_t1dm_d <- rq(t1dm_delta ~ covid2020 + t1dm2020, tau = taus, data = dat)
cat('\n=== QR: T1DM Delta ~ COVID2020 + T1DM2020 ===\n')
print(summary(qr_t1dm_d, se = 'boot'))

# Model 2: T2DM Delta ~ COVID2020 + T2DM2020
qr_t2dm_d <- rq(t2dm_delta ~ covid2020 + t2dm2020, tau = taus, data = dat)
cat('\n=== QR: T2DM Delta ~ COVID2020 + T2DM2020 ===\n')
print(summary(qr_t2dm_d, se = 'boot'))

# Model 3: T1DM Growth ~ COVID2020 + T1DM2020
qr_t1dm_g <- rq(t1dm_growth ~ covid2020 + t1dm2020, tau = taus, data = dat)
cat('\n=== QR: T1DM Growth ~ COVID2020 + T1DM2020 ===\n')
print(summary(qr_t1dm_g, se = 'boot'))

# Model 4: T2DM Growth ~ COVID2020 + T2DM2020
qr_t2dm_g <- rq(t2dm_growth ~ covid2020 + t2dm2020, tau = taus, data = dat)
cat('\n=== QR: T2DM Growth ~ COVID2020 + T2DM2020 ===\n')
print(summary(qr_t2dm_g, se = 'boot'))

# Model 5: T1DM LogRatio ~ COVID2020 + T1DM2020
qr_t1dm_lr <- rq(t1dm_logratio ~ covid2020 + t1dm2020, tau = taus, data = dat)
cat('\n=== QR: T1DM LogRatio ~ COVID2020 + T1DM2020 ===\n')
print(summary(qr_t1dm_lr, se = 'boot'))

# Model 6: T2DM LogRatio ~ COVID2020 + T2DM2020
qr_t2dm_lr <- rq(t2dm_logratio ~ covid2020 + t2dm2020, tau = taus, data = dat)
cat('\n=== QR: T2DM LogRatio ~ COVID2020 + T2DM2020 ===\n')
print(summary(qr_t2dm_lr, se = 'boot'))

# ========== EXTRACT COEFFICIENTS ==========
extract_qr_coef <- function(qr_obj, varname) {
  s <- summary(qr_obj, se = 'boot')
  out <- data.frame(
    tau = taus,
    coef = sapply(s, function(x) x$coef[varname, 1]),
    se = sapply(s, function(x) x$coef[varname, 2]),
    lower = sapply(s, function(x) x$coef[varname, 1] - 1.96 * x$coef[varname, 2]),
    upper = sapply(s, function(x) x$coef[varname, 1] + 1.96 * x$coef[varname, 2]),
    pval = sapply(s, function(x) x$coef[varname, 4])
  )
  return(out)
}

coef_t1dm_d <- extract_qr_coef(qr_t1dm_d, 'covid2020')
coef_t2dm_d <- extract_qr_coef(qr_t2dm_d, 'covid2020')
coef_t1dm_g <- extract_qr_coef(qr_t1dm_g, 'covid2020')
coef_t2dm_g <- extract_qr_coef(qr_t2dm_g, 'covid2020')
coef_t1dm_lr <- extract_qr_coef(qr_t1dm_lr, 'covid2020')
coef_t2dm_lr <- extract_qr_coef(qr_t2dm_lr, 'covid2020')

coef_t1dm_d$model <- 'T1DM Delta'
coef_t2dm_d$model <- 'T2DM Delta'
coef_t1dm_g$model <- 'T1DM Growth (%)'
coef_t2dm_g$model <- 'T2DM Growth (%)'
coef_t1dm_lr$model <- 'T1DM Log Ratio'
coef_t2dm_lr$model <- 'T2DM Log Ratio'

all_coef <- rbind(coef_t1dm_d, coef_t2dm_d, coef_t1dm_g, coef_t2dm_g, coef_t1dm_lr, coef_t2dm_lr)
all_coef$sig <- ifelse(all_coef$pval < 0.05, 'Significant', 'Not significant')

# ========== PLOT 1: Coefficient Lines across Quantiles ==========
p1 <- ggplot(all_coef, aes(x = tau, y = coef, color = model, group = model)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = model), alpha = 0.12, color = NA) +
  geom_hline(yintercept = 0, linetype = 'dashed', color = 'grey40') +
  facet_wrap(~model, scales = 'free_y', ncol = 2) +
  scale_x_continuous(breaks = taus, labels = paste0(taus*100, '%')) +
  labs(title = 'Quantile Regression: COVID-19 Effect on DM Change & Growth',
       x = 'Quantile', y = 'Coefficient of COVID-2020') +
  theme_minimal() + theme(legend.position = 'none')

ggsave('fig_qr_v2_coefficients.png', p1, width = 14, height = 16, dpi = 150)
cat('Saved fig_qr_v2_coefficients.png\n')

# ========== PLOT 2: Bar Plot with Error Bars ==========
p2 <- ggplot(all_coef, aes(x = factor(tau), y = coef, fill = sig)) +
  geom_bar(stat = 'identity', color = 'black', width = 0.6) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  geom_hline(yintercept = 0, linetype = 'dashed') +
  facet_wrap(~model, scales = 'free_y') +
  scale_fill_manual(values = c('Not significant' = 'grey70', 'Significant' = 'coral')) +
  labs(title = 'COVID-19 Coefficients across Quantiles (Delta & Growth)',
       x = 'Quantile', y = 'Coefficient') +
  theme_minimal() + theme(legend.position = 'bottom')

ggsave('fig_qr_v2_bars.png', p2, width = 14, height = 16, dpi = 150)
cat('Saved fig_qr_v2_bars.png\n')

# ========== PLOT 3: Scatter with Quantile Fit Lines ==========
# T1DM Delta
nd <- data.frame(covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100), t1dm2020 = median(dat$t1dm2020))
prd <- predict(qr_t1dm_d, newdata = nd)
fit <- cbind(nd, as.data.frame(prd))
fit_long <- pivot_longer(fit, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_long$tau_lab <- gsub('tau= ', 'tau=', fit_long$tau_lab)
p3a <- ggplot(dat, aes(x = covid2020, y = t1dm_delta)) +
  geom_point(alpha = 0.3, color = 'steelblue') +
  geom_line(data = fit_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T1DM Delta: QR Fit Lines', x = 'COVID-19 Rate 2020 (log)', y = 'T1DM Delta (2021-2020)', color = 'Quantile') +
  theme_minimal()

# T2DM Delta
nd <- data.frame(covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100), t2dm2020 = median(dat$t2dm2020))
prd <- predict(qr_t2dm_d, newdata = nd)
fit <- cbind(nd, as.data.frame(prd))
fit_long <- pivot_longer(fit, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_long$tau_lab <- gsub('tau= ', 'tau=', fit_long$tau_lab)
p3b <- ggplot(dat, aes(x = covid2020, y = t2dm_delta)) +
  geom_point(alpha = 0.3, color = 'darkgreen') +
  geom_line(data = fit_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T2DM Delta: QR Fit Lines', x = 'COVID-19 Rate 2020 (log)', y = 'T2DM Delta (2021-2020)', color = 'Quantile') +
  theme_minimal()

# T1DM Growth
nd <- data.frame(covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100), t1dm2020 = median(dat$t1dm2020))
prd <- predict(qr_t1dm_g, newdata = nd)
fit <- cbind(nd, as.data.frame(prd))
fit_long <- pivot_longer(fit, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_long$tau_lab <- gsub('tau= ', 'tau=', fit_long$tau_lab)
p3c <- ggplot(dat, aes(x = covid2020, y = t1dm_growth)) +
  geom_point(alpha = 0.3, color = 'steelblue') +
  geom_line(data = fit_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T1DM Growth (%): QR Fit Lines', x = 'COVID-19 Rate 2020 (log)', y = 'T1DM Growth (%)', color = 'Quantile') +
  theme_minimal()

# T2DM Growth
nd <- data.frame(covid2020 = seq(min(dat$covid2020), max(dat$covid2020), length.out = 100), t2dm2020 = median(dat$t2dm2020))
prd <- predict(qr_t2dm_g, newdata = nd)
fit <- cbind(nd, as.data.frame(prd))
fit_long <- pivot_longer(fit, cols = starts_with('tau='), names_to = 'tau_lab', values_to = 'pred')
fit_long$tau_lab <- gsub('tau= ', 'tau=', fit_long$tau_lab)
p3d <- ggplot(dat, aes(x = covid2020, y = t2dm_growth)) +
  geom_point(alpha = 0.3, color = 'darkgreen') +
  geom_line(data = fit_long, aes(x = covid2020, y = pred, color = tau_lab), linewidth = 1) +
  geom_smooth(method = 'lm', color = 'black', linetype = 'dashed', se = FALSE) +
  scale_x_log10() +
  labs(title = 'T2DM Growth (%): QR Fit Lines', x = 'COVID-19 Rate 2020 (log)', y = 'T2DM Growth (%)', color = 'Quantile') +
  theme_minimal()

ggsave('fig_qr_v2_fitlines.png', grid.arrange(p3a, p3b, p3c, p3d, ncol = 2), width = 16, height = 14, dpi = 150)
cat('Saved fig_qr_v2_fitlines.png\n')

# ========== SAVE RESULTS ==========
write.csv(all_coef, 'quantile_regression_v2_coefs.csv', row.names = FALSE)
cat('\nAll results saved!\n')
