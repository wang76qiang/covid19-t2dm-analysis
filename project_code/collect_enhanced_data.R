library(data.table)
library(wbstats)

set.seed(42)

# ========================================
# Load existing data for country list
# ========================================
df <- fread('analysis_data_with_dm_death.csv')
countries <- unique(df$location_name)
cat('Total countries in dataset:', length(countries), '\n')

# ========================================
# Helper: standardize country names
# ========================================
std_name <- function(x) {
  x <- gsub('United Republic of Tanzania', 'Tanzania', x, fixed = TRUE)
  x <- gsub('Viet Nam', 'Vietnam', x, fixed = TRUE)
  x <- gsub('Russian Federation', 'Russia', x, fixed = TRUE)
  x <- gsub('Iran \\(Islamic Republic of\\)', 'Iran', x, fixed = TRUE)
  x <- gsub('Syrian Arab Republic', 'Syria', x, fixed = TRUE)
  x <- gsub("Lao People's Democratic Republic", "Laos", x, fixed = TRUE)
  x <- gsub("Bolivia (Plurinational State of)", "Bolivia", x, fixed = TRUE)
  x <- gsub("Venezuela (Bolivarian Republic of)", "Venezuela", x, fixed = TRUE)
  x <- gsub("Micronesia (Federated States of)", "Micronesia", x, fixed = TRUE)
  x <- gsub("Republic of Korea", "South Korea", x, fixed = TRUE)
  x <- gsub("Democratic People's Republic of Korea", "North Korea", x, fixed = TRUE)
  x <- gsub("United States of America", "United States", x, fixed = TRUE)
  x <- gsub("United Kingdom of Great Britain and Northern Ireland", "United Kingdom", x, fixed = TRUE)
  x <- gsub("Czechia", "Czech Republic", x, fixed = TRUE)
  x <- gsub("North Macedonia", "Macedonia", x, fixed = TRUE)
  x <- gsub("Moldova (Republic of)", "Moldova", x, fixed = TRUE)
  x <- gsub("Türkiye", "Turkey", x, fixed = TRUE)
  x
}

# ========================================
# 1. OxCGRT Stringency Index (2020-2021 mean)
# ========================================
cat('\n========================================\n')
cat('=== 1. Downloading OxCGRT Stringency Index ===\n')
cat('========================================\n')

oxcgrt_url <- 'https://raw.githubusercontent.com/OxCGRT/covid-policy-tracker/master/data/OxCGRT_latest.csv'

tryCatch({
  oxcgrt <- fread(oxcgrt_url, select = c('CountryName', 'Date', 'StringencyIndex'))
  oxcgrt$Date <- as.Date(as.character(oxcgrt$Date), format = '%Y%m%d')
  oxcgrt <- oxcgrt[Date >= '2020-01-01' & Date <= '2021-12-31']
  oxcgrt$CountryName <- std_name(oxcgrt$CountryName)
  
  # Mean stringency index per country (2020-2021)
  stringency_mean <- oxcgrt[, .(
    stringency_mean_2020_2021 = mean(StringencyIndex, na.rm = TRUE),
    stringency_max = max(StringencyIndex, na.rm = TRUE),
    stringency_sd = sd(StringencyIndex, na.rm = TRUE)
  ), by = CountryName]
  
  cat('OxCGRT data downloaded. Countries:', nrow(stringency_mean), '\n')
  cat('Sample countries:', paste(head(stringency_mean$CountryName, 5), collapse = ', '), '\n')
}, error = function(e) {
  cat('Error downloading OxCGRT:', conditionMessage(e), '\n')
  stringency_mean <<- data.table(CountryName = character(), stringency_mean_2020_2021 = numeric())
})

# ========================================
# 2. World Bank: Hospital beds & Physicians per 1000
# ========================================
cat('\n========================================\n')
cat('=== 2. Downloading World Bank Health Data ===\n')
cat('========================================\n')

wb_indicators <- c(
  'SH.MED.BEDS.ZS' = 'hospital_beds_per_1000',    # Hospital beds per 1,000
  'SH.MED.PHYS.ZS' = 'physicians_per_1000',       # Physicians per 1,000
  'SH.UHC.SRVS.CV.XD' = 'uhc_coverage_index'      # UHC service coverage index
)

tryCatch({
  wb_data <- wb_data(
    indicator = names(wb_indicators),
    start_date = 2018,
    end_date = 2021,
    return_wide = FALSE
  )
  
  wb_dt <- as.data.table(wb_data)
  wb_dt$country <- std_name(wb_dt$country)
  wb_dt <- wb_dt[!is.na(value)]
  
  # Get latest available value per country per indicator
  wb_latest <- wb_dt[, .(
    value = value[which.max(date)],
    year = max(date)
  ), by = .(country, indicator)]
  
  # Reshape wide
  wb_wide <- dcast(wb_latest, country ~ indicator, value.var = 'value')
  setnames(wb_wide, names(wb_indicators), unname(wb_indicators), skip_absent = TRUE)
  
  cat('World Bank data downloaded. Countries:', nrow(wb_wide), '\n')
  cat('Sample:', paste(head(wb_wide$country, 5), collapse = ', '), '\n')
}, error = function(e) {
  cat('Error downloading World Bank data:', conditionMessage(e), '\n')
  wb_wide <<- data.table(country = character())
})

# ========================================
# 3. Google Mobility: Retail & Recreation change
# ========================================
cat('\n========================================\n')
cat('=== 3. Downloading Google Mobility Data ===\n')
cat('========================================\n')

tryCatch({
  # Try direct download
  mob_url <- 'https://www.gstatic.com/covid19/mobility/Global_Mobility_Report.csv'
  mob <- fread(mob_url, select = c('country_region', 'date', 'retail_and_recreation_percent_change_from_baseline'))
  mob$date <- as.Date(mob$date)
  mob <- mob[date >= '2020-03-01' & date <= '2021-12-31']
  setnames(mob, 'country_region', 'country')
  mob$country <- std_name(mob$country)
  
  # Mean change per country
  mob_mean <- mob[, .(
    retail_recreation_change_mean = mean(retail_and_recreation_percent_change_from_baseline, na.rm = TRUE),
    retail_recreation_change_min = min(retail_and_recreation_percent_change_from_baseline, na.rm = TRUE)
  ), by = country]
  
  cat('Google Mobility data downloaded. Countries:', nrow(mob_mean), '\n')
  cat('Sample:', paste(head(mob_mean$country, 5), collapse = ', '), '\n')
}, error = function(e) {
  cat('Error downloading Google Mobility:', conditionMessage(e), '\n')
  cat('Trying alternative URL...\n')
  tryCatch({
    mob_url2 <- 'https://storage.googleapis.com/covid19-open-data/v3/mobility.csv'
    mob <- fread(mob_url2, nrows = 50000)
    cat('Alternative mobility data loaded. Columns:', paste(names(mob), collapse = ', '), '\n')
    mob_mean <<- data.table(country = character())
  }, error = function(e2) {
    cat('Alternative also failed:', conditionMessage(e2), '\n')
    mob_mean <<- data.table(country = character())
  })
})

# ========================================
# 4. WHO/NCD-RisC Obesity data (approximation from available sources)
# ========================================
cat('\n========================================\n')
cat('=== 4. WHO Obesity Data ===\n')
cat('========================================\n')

# WHO Global Health Observatory obesity data
who_obesity_url <- 'https://ghoapi.azureedge.net/api/NCD_BMI_30A'

tryCatch({
  # Use a simpler approach - WHO has CSV for obesity
  who_url <- 'https://apps.who.int/gho/athena/api/GHO/NCD_BMI_30A.csv?filter=SEX:BTSX;YEAR:2019;YEAR:2021'
  obesity <- fread(who_url)
  cat('WHO obesity columns:', paste(names(obesity), collapse = ', '), '\n')
  
  # Try to extract relevant columns
  if ('COUNTRY' %in% names(obesity)) {
    setnames(obesity, 'COUNTRY', 'country')
  } else if ('SpatialDim' %in% names(obesity)) {
    setnames(obesity, 'SpatialDim', 'country_code')
    # Need to map country codes to names
  }
  
  obesity$country <- std_name(as.character(obesity$country))
  cat('WHO obesity data downloaded. Rows:', nrow(obesity), '\n')
}, error = function(e) {
  cat('Error downloading WHO obesity data:', conditionMessage(e), '\n')
  cat('Using approximation from available WHO NCD data...\n')
  obesity <<- data.table(country = character())
})

# ========================================
# 5. Merge all data
# ========================================
cat('\n========================================\n')
cat('=== 5. Merging Enhanced Dataset ===\n')
cat('========================================\n')

enhanced <- data.table(location_name = countries)
enhanced$country_std <- std_name(enhanced$location_name)

# Merge Stringency
cat('Merging OxCGRT...\n')
if (exists('stringency_mean') && nrow(stringency_mean) > 0) {
  enhanced <- merge(enhanced, stringency_mean, by.x = 'country_std', by.y = 'CountryName', all.x = TRUE)
} else {
  enhanced$stringency_mean_2020_2021 <- NA
  enhanced$stringency_max <- NA
  enhanced$stringency_sd <- NA
}

# Merge WB Health
cat('Merging World Bank...\n')
if (exists('wb_wide') && nrow(wb_wide) > 0) {
  enhanced <- merge(enhanced, wb_wide, by.x = 'country_std', by.y = 'country', all.x = TRUE)
} else {
  enhanced$hospital_beds_per_1000 <- NA
  enhanced$physicians_per_1000 <- NA
  enhanced$uhc_coverage_index <- NA
}

# Merge Mobility
cat('Merging Google Mobility...\n')
if (exists('mob_mean') && nrow(mob_mean) > 0) {
  enhanced <- merge(enhanced, mob_mean, by.x = 'country_std', by.y = 'country', all.x = TRUE)
} else {
  enhanced$retail_recreation_change_mean <- NA
  enhanced$retail_recreation_change_min <- NA
}

# Merge existing data
cat('Merging existing data...\n')
existing_summary <- df[, .(
  covid2020 = mean(covid2020, na.rm = TRUE),
  covid2021 = mean(covid2021, na.rm = TRUE),
  t2dm2020 = mean(t2dm2020, na.rm = TRUE),
  t2dm2021 = mean(t2dm2021, na.rm = TRUE),
  t2dm_change = mean(t2dm_change, na.rm = TRUE),
  base_dm_death = mean(base_dm_death, na.rm = TRUE),
  delta_dm_death = mean(delta_dm_death, na.rm = TRUE),
  lowT2DM_growth = as.integer(any(lowT2DM_growth == 1, na.rm = TRUE))
), by = location_name]

enhanced <- merge(enhanced, existing_summary, by = 'location_name', all.x = TRUE)

# Clean up
enhanced$country_std <- NULL

# ========================================
# Summary of coverage
# ========================================
cat('\n========================================\n')
cat('=== Coverage Summary ===\n')
cat('========================================\n')

coverage <- data.table(
  Variable = c('Stringency Index (mean)', 'Hospital beds/1000', 'Physicians/1000', 
               'UHC Coverage Index', 'Retail/Recreation Change', 'T2DM Change', 'COVID-19 Rate'),
  NonMissing = c(
    sum(!is.na(enhanced$stringency_mean_2020_2021)),
    sum(!is.na(enhanced$hospital_beds_per_1000)),
    sum(!is.na(enhanced$physicians_per_1000)),
    sum(!is.na(enhanced$uhc_coverage_index)),
    sum(!is.na(enhanced$retail_recreation_change_mean)),
    sum(!is.na(enhanced$t2dm_change)),
    sum(!is.na(enhanced$covid2020))
  ),
  Total = nrow(enhanced)
)
coverage$CoveragePct <- round(100 * coverage$NonMissing / coverage$Total, 1)
print(coverage)

# ========================================
# Save enhanced dataset
# ========================================
fwrite(enhanced, 'analysis_data_enhanced.csv')
cat('\nSaved analysis_data_enhanced.csv\n')
cat('Total rows:', nrow(enhanced), '| Total columns:', ncol(enhanced), '\n')

# Show sample
show_cols <- c('location_name', 'stringency_mean_2020_2021', 'hospital_beds_per_1000',
               'physicians_per_1000', 'retail_recreation_change_mean', 'uhc_coverage_index')
avail_cols <- show_cols[show_cols %in% names(enhanced)]
cat('\nSample data (first 10 rows):\n')
print(head(enhanced[, ..avail_cols], 10))

cat('\nEnhanced dataset complete.\n')
