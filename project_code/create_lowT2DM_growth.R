library(data.table)
library(sf)
library(rnaturalearth)

# ========== LOAD & PREPARE DATA (same as analysis.R) ==========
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

cat('Number of countries in analysis dataset:', nrow(merged_sf), '\n')

# ========== CREATE BINARY VARIABLE lowT2DM_growth ==========
# Calculate 20th percentile (bottom 20%) of T2DM growth rate
threshold_20pct <- quantile(merged_sf$t2dm_change, probs = 0.2, na.rm = TRUE)
cat('20th percentile threshold for t2dm_change:', threshold_20pct, '\n')

# Create binary variable: 1 if in bottom 20%, 0 otherwise
merged_sf$lowT2DM_growth <- ifelse(merged_sf$t2dm_change <= threshold_20pct, 1, 0)

cat('Number of countries with lowT2DM_growth = 1:', sum(merged_sf$lowT2DM_growth == 1, na.rm = TRUE), '\n')
cat('Number of countries with lowT2DM_growth = 0:', sum(merged_sf$lowT2DM_growth == 0, na.rm = TRUE), '\n')

# ========== SAVE THRESHOLD FOR SENSITIVITY ANALYSIS ==========
threshold_df <- data.frame(
  variable = 't2dm_change',
  percentile = 20,
  threshold_value = as.numeric(threshold_20pct),
  n_countries = nrow(merged_sf),
  n_low = sum(merged_sf$lowT2DM_growth == 1, na.rm = TRUE),
  n_high = sum(merged_sf$lowT2DM_growth == 0, na.rm = TRUE)
)
write.csv(threshold_df, 'lowT2DM_growth_threshold.csv', row.names = FALSE)
cat('Threshold saved to lowT2DM_growth_threshold.csv\n')

# ========== SAVE UPDATED DATASET ==========
# Convert sf back to data.frame for CSV output (drop geometry)
merged_df <- as.data.frame(merged_sf)
# Remove geometry column if present
if ('geometry' %in% names(merged_df)) {
  merged_df$geometry <- NULL
}
write.csv(merged_df, 'analysis_data_with_lowT2DM.csv', row.names = FALSE)
cat('Updated dataset saved to analysis_data_with_lowT2DM.csv\n')

cat('\nSummary of lowT2DM_growth by t2dm_change deciles:\n')
print(quantile(merged_sf$t2dm_change, probs = seq(0, 1, 0.1), na.rm = TRUE))
