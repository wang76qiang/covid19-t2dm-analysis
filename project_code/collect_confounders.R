library(data.table)
library(wbstats)

set.seed(42)

# ========================================
# Load existing country list
# ========================================
df <- fread('analysis_data_with_dm_death.csv')
countries <- unique(df$location_name)
cat('Total countries in dataset:', length(countries), '\n')

# Standardize country names for World Bank
std_name_wb <- function(x) {
  x <- gsub('Russian Federation', 'Russia', x, fixed = TRUE)
  x <- gsub('United States of America', 'United States', x, fixed = TRUE)
  x <- gsub('Viet Nam', 'Vietnam', x, fixed = TRUE)
  x <- gsub('Venezuela (Bolivarian Republic of)', 'Venezuela', x, fixed = TRUE)
  x <- gsub('Syrian Arab Republic', 'Syria', x, fixed = TRUE)
  x <- gsub("Lao People's Democratic Republic", 'Laos', x, fixed = TRUE)
  x <- gsub('Czechia', 'Czech Republic', x, fixed = TRUE)
  x <- gsub('Republic of Moldova', 'Moldova', x, fixed = TRUE)
  x <- gsub('North Macedonia', 'Macedonia', x, fixed = TRUE)
  x <- gsub('Eswatini', 'Swaziland', x, fixed = TRUE)
  x <- gsub('Cabo Verde', 'Cape Verde', x, fixed = TRUE)
  x <- gsub('Brunei Darussalam', 'Brunei', x, fixed = TRUE)
  x <- gsub('Guinea-Bissau', 'Guinea Bissau', x, fixed = TRUE)
  x <- gsub('Timor-Leste', 'Timor Leste', x, fixed = TRUE)
  x <- gsub('United Republic of Tanzania', 'Tanzania', x, fixed = TRUE)
  x <- gsub('Bolivia (Plurinational State of)', 'Bolivia', x, fixed = TRUE)
  x <- gsub('Iran (Islamic Republic of)', 'Iran', x, fixed = TRUE)
  x <- gsub('Micronesia (Federated States of)', 'Micronesia', x, fixed = TRUE)
  x <- gsub('Türkiye', 'Turkey', x, fixed = TRUE)
  x
}

# ========================================
# 1. World Bank: Key confounders
# ========================================
cat('\n========================================\n')
cat('=== 1. Downloading World Bank Confounders ===\n')
cat('========================================\n')

wb_indicators <- c(
  'SP.POP.65UP.TO.ZS' = 'pop_65_plus_pct',      # Population ages 65+ (%)
  'NY.GDP.PCAP.PP.KD' = 'gdp_per_capita_ppp',   # GDP per capita, PPP (constant 2017 international $)
  'SP.URB.TOTL.IN.ZS' = 'urbanization_pct',     # Urban population (%)
  'SH.XPD.CHEX.GD.ZS' = 'health_exp_pct_gdp',   # Current health expenditure (% of GDP)
  'SH.XPD.CHEX.PC.CD' = 'health_exp_per_capita' # Current health expenditure per capita (current US$)
)

tryCatch({
  wb_data <- wb_data(
    indicator = names(wb_indicators),
    start_date = 2019,
    end_date = 2021,
    return_wide = FALSE
  )
  
  wb_dt <- as.data.table(wb_data)
  wb_dt$country <- std_name_wb(wb_dt$country)
  wb_dt <- wb_dt[!is.na(value)]
  
  # Get latest available value per country per indicator
  wb_latest <- wb_dt[, .(
    value = value[which.max(date)],
    year = max(date)
  ), by = .(country, indicator)]
  
  # Reshape wide
  wb_wide <- dcast(wb_latest, country ~ indicator, value.var = 'value')
  setnames(wb_wide, names(wb_indicators), unname(wb_indicators), skip_absent = TRUE)
  
  cat('World Bank confounders downloaded. Countries:', nrow(wb_wide), '\n')
  print(head(wb_wide))
}, error = function(e) {
  cat('Error downloading World Bank confounders:', conditionMessage(e), '\n')
  wb_wide <<- data.table(country = character())
})

# ========================================
# 2. OWID: Excess mortality and actual COVID deaths
# ========================================
cat('\n========================================\n')
cat('=== 2. Downloading OWID COVID/Excess Mortality ===\n')
cat('========================================\n')

owid_url <- 'https://raw.githubusercontent.com/owid/covid-19-data/master/public/data/owid-covid-data.csv'

tryCatch({
  owid <- fread(owid_url, select = c('location', 'date', 'total_deaths_per_million', 
                                      'excess_mortality_cumulative_per_million',
                                      'excess_mortality', 'human_development_index'))
  owid$date <- as.Date(owid$date)
  owid <- owid[date >= '2020-01-01' & date <= '2021-12-31']
  owid$location <- std_name_wb(owid$location)
  
  # Calculate 2020-2021 means per country
  owid_mean <- owid[, .(
    covid_deaths_per_million_2020_2021 = mean(total_deaths_per_million, na.rm = TRUE),
    excess_mortality_per_million = mean(excess_mortality_cumulative_per_million, na.rm = TRUE),
    excess_mortality_pct = mean(excess_mortality, na.rm = TRUE),
    hdi = mean(human_development_index, na.rm = TRUE)
  ), by = location]
  
  # Replace NaN with NA
  for (col in names(owid_mean)) {
    if (col != 'location') {
      owid_mean[[col]] <- ifelse(is.nan(owid_mean[[col]]), NA, owid_mean[[col]])
    }
  }
  
  cat('OWID data downloaded. Countries:', nrow(owid_mean), '\n')
  print(head(owid_mean))
}, error = function(e) {
  cat('Error downloading OWID:', conditionMessage(e), '\n')
  owid_mean <<- data.table(location = character())
})

# ========================================
# 3. Merge all confounders
# ========================================
cat('\n========================================\n')
cat('=== 3. Merging Confounders ===\n')
cat('========================================\n')

confounders <- data.table(location_name = countries)
confounders$country_std <- std_name_wb(confounders$location_name)

# Merge WB
if (exists('wb_wide') && nrow(wb_wide) > 0) {
  confounders <- merge(confounders, wb_wide, by.x = 'country_std', by.y = 'country', all.x = TRUE)
} else {
  for (v in unname(wb_indicators)) confounders[[v]] <- NA
}

# Merge OWID
if (exists('owid_mean') && nrow(owid_mean) > 0) {
  confounders <- merge(confounders, owid_mean, by.x = 'country_std', by.y = 'location', all.x = TRUE)
} else {
  confounders$covid_deaths_per_million_2020_2021 <- NA
  confounders$excess_mortality_per_million <- NA
  confounders$excess_mortality_pct <- NA
  confounders$hdi <- NA
}

# Clean up
confounders$country_std <- NULL

# ========================================
# 4. Coverage summary
# ========================================
cat('\n========================================\n')
cat('=== Coverage Summary ===\n')
cat('========================================\n')

coverage <- data.table(
  Variable = c('Population 65+ (%)', 'GDP per capita PPP', 'Urbanization (%)',
               'Health exp (% GDP)', 'Health exp per capita', 
               'COVID deaths per million', 'Excess mortality (%)', 'HDI'),
  NonMissing = c(
    sum(!is.na(confounders$pop_65_plus_pct)),
    sum(!is.na(confounders$gdp_per_capita_ppp)),
    sum(!is.na(confounders$urbanization_pct)),
    sum(!is.na(confounders$health_exp_pct_gdp)),
    sum(!is.na(confounders$health_exp_per_capita)),
    sum(!is.na(confounders$covid_deaths_per_million_2020_2021)),
    sum(!is.na(confounders$excess_mortality_pct)),
    sum(!is.na(confounders$hdi))
  ),
  Total = nrow(confounders)
)
coverage$CoveragePct <- round(100 * coverage$NonMissing / coverage$Total, 1)
print(coverage)

# ========================================
# 5. Save
# ========================================
fwrite(confounders, 'confounders_data.csv')
cat('\nSaved confounders_data.csv\n')
cat('Rows:', nrow(confounders), '| Columns:', ncol(confounders), '\n')

# Show sample
show_cols <- c('location_name', 'pop_65_plus_pct', 'gdp_per_capita_ppp', 
               'urbanization_pct', 'covid_deaths_per_million_2020_2021', 
               'excess_mortality_pct', 'hdi')
avail_cols <- show_cols[show_cols %in% names(confounders)]
cat('\nSample data (first 10 rows):\n')
print(head(confounders[, ..avail_cols], 10))

cat('\nConfounder data collection complete.\n')
