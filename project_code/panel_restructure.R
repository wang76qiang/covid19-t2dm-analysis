library(data.table)

# ========================================
# Panel Restructure: Wide -> Long Format
# ========================================
# Creates a two-period panel (2020, 2021) for DiD and TSCS modeling
# N = 170 countries x 2 years = 340 observations
# ========================================

cat('========================================\n')
cat('=== Panel Restructure: Wide -> Long ===\n')
cat('========================================\n')

# ========================================
# Load base data
# ========================================
covid2020 <- fread('ASR-COVID-2020_data (1).csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, covid_rate = val, year = 2020)]
covid2021 <- fread('ASR-COVID-2021.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, covid_rate = val, year = 2021)]
t1dm2020 <- fread('ASR-T1DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t1dm_rate = val, year = 2020)]
t1dm2021 <- fread('ASR-T1DM-2021_data (1).csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t1dm_rate = val, year = 2021)]
t2dm2020 <- fread('ASR-T2DM-2020.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t2dm_rate = val, year = 2020)]
t2dm2021 <- fread('ASR-T2DM-2021.csv')[metric_name == 'Rate' & location_name != 'Global', .(location_name, t2dm_rate = val, year = 2021)]

# Merge into long panel
covid_long <- rbind(covid2020, covid2021)
t1dm_long <- rbind(t1dm2020, t1dm2021)
t2dm_long <- rbind(t2dm2020, t2dm2021)

panel <- Reduce(function(x,y) merge(x,y,by=c('location_name','year'),all=TRUE), 
                list(covid_long, t1dm_long, t2dm_long))

# ========================================
# Create lag and change variables
# ========================================
setorder(panel, location_name, year)

# Lag T2DM rate (previous year)
panel[, t2dm_rate_lag := shift(t2dm_rate, 1, type = 'lag'), by = location_name]

# Lag COVID rate (previous year)
panel[, covid_rate_lag := shift(covid_rate, 1, type = 'lag'), by = location_name]

# T2DM change from previous year
panel[, t2dm_change := t2dm_rate - t2dm_rate_lag]

# COVID change from previous year
panel[, covid_change := covid_rate - covid_rate_lag]

# ========================================
# Define treatment and post variables for DiD
# ========================================
# Treatment: High COVID-19 burden in 2020 (> median)
median_covid2020 <- panel[year == 2020, median(covid_rate, na.rm = TRUE)]
high_covid_countries <- panel[year == 2020 & covid_rate > median_covid2020, unique(location_name)]

panel$treatment_high_covid <- ifelse(panel$location_name %in% high_covid_countries, 1, 0)
panel$post_2021 <- ifelse(panel$year == 2021, 1, 0)

# DiD interaction term
panel$did_interaction <- panel$treatment_high_covid * panel$post_2021

cat('High COVID-19 burden countries (2020 > median =', round(median_covid2020, 0), '):', length(high_covid_countries), '\n')

# ========================================
# Add existing enhanced variables (merge by country, apply to both years)
# ========================================
enhanced <- fread('analysis_data_enhanced.csv')
enhanced_vars <- c('location_name', 'stringency_proxy', 'hospital_beds_per_1000', 
                   'physicians_per_1000', 'obesity_rate', 'base_dm_death', 'delta_dm_death',
                   'pop_est', 'lowT2DM_growth')
avail_vars <- enhanced_vars[enhanced_vars %in% names(enhanced)]

panel <- merge(panel, enhanced[, ..avail_vars], by = 'location_name', all.x = TRUE)

# ========================================
# Add data quality scores
# ========================================
if (file.exists('data_quality_scores.csv')) {
  quality <- fread('data_quality_scores.csv')
  panel <- merge(panel, quality[, .(location_name, data_quality_score = score, quality_category)], 
                 by = 'location_name', all.x = TRUE)
}

# ========================================
# Summary statistics by year
# ========================================
cat('\n========================================\n')
cat('=== Panel Summary ===\n')
cat('========================================\n')
cat('Total observations:', nrow(panel), '\n')
cat('Countries:', length(unique(panel$location_name)), '\n')
cat('Years:', paste(unique(panel$year), collapse = ', '), '\n')

cat('\n--- T2DM Rate by Year ---\n')
print(panel[, .(mean_t2dm = mean(t2dm_rate, na.rm = TRUE),
                sd_t2dm = sd(t2dm_rate, na.rm = TRUE),
                mean_change = mean(t2dm_change, na.rm = TRUE)), by = year])

cat('\n--- COVID Rate by Year ---\n')
print(panel[, .(mean_covid = mean(covid_rate, na.rm = TRUE),
                sd_covid = sd(covid_rate, na.rm = TRUE)), by = year])

# ========================================
# Save panel datasets
# ========================================
fwrite(panel, 'panel_long.csv')
cat('\nSaved panel_long.csv\n')

# Create a balanced panel (complete cases for main variables only)
# Do NOT require t2dm_change here because it's NA for 2020 (no lag available)
panel_balanced <- panel[!is.na(t2dm_rate) & !is.na(covid_rate)]
fwrite(panel_balanced, 'panel_long_balanced.csv')
cat('Saved panel_long_balanced.csv (complete cases:', nrow(panel_balanced), ')\n')

# ========================================
# Quick DiD regression (naive, for validation)
# ========================================
cat('\n========================================\n')
cat('=== Naive DiD Regression ===\n')
cat('========================================\n')
cat('Outcome: t2dm_rate\n')
cat('Treatment: High COVID-19 in 2020\n')
cat('Post: Year 2021\n\n')

did_data <- panel[!is.na(t2dm_rate) & !is.na(treatment_high_covid) & !is.na(post_2021)]
did_model <- lm(t2dm_rate ~ treatment_high_covid + post_2021 + did_interaction, data = did_data)
print(summary(did_model))

cat('\nPanel restructure complete.\n')
