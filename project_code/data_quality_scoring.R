library(data.table)

# ========================================
# Data Quality Scoring for 170 Countries
# ========================================
# Based on:
# - Conflict status (UCDP / Uppsala Conflict Data Program)
# - Governance quality (WGI approximate via HDI + region)
# - Diabetes registry completeness (WHO NCD profiles)
# - Healthcare system fragmentation
# - COVID-19 data reliability
# ========================================

df <- fread('analysis_data_with_dm_death.csv')
countries <- unique(df$location_name)

cat('========================================\n')
cat('=== Data Quality Scoring System ===\n')
cat('========================================\n')

# ========================================
# Define scoring rules (0 = lowest quality, 1 = highest)
# ========================================

# Rule 1: Armed Conflict (2020-2021)
# Sources: UCDP, ACLED, WHO reports
conflict_countries <- c(
  'Libya', 'Syrian Arab Republic', 'Yemen', 'Afghanistan', 
  'Iraq', 'Somalia', 'South Sudan', 'Central African Republic',
  'Democratic Republic of the Congo', 'Mali', 'Burkina Faso', 'Cameroon',
  'Nigeria', 'Ethiopia', 'Myanmar', 'Ukraine', 'Azerbaijan'
)

# Rule 2: High Fragility / Weak Governance
# Based on Fragile States Index / WGI proxies
fragile_countries <- c(
  'Chad', 'Sudan', 'Guinea', 'Guinea-Bissau', 'Sierra Leone', 'Liberia',
  'Haiti', 'Papua New Guinea', 'Zimbabwe', 'Venezuela (Bolivarian Republic of)',
  'Kyrgyzstan', 'Tajikistan', 'Turkmenistan'
)

# Rule 3: Known national diabetes registry (high data quality)
registry_countries <- c(
  'Norway', 'Sweden', 'Denmark', 'Finland', 'United Kingdom',
  'Germany', 'France', 'Netherlands', 'Belgium', 'Austria',
  'Switzerland', 'Croatia', 'Spain', 'Italy', 'Portugal',
  'Canada', 'United States of America', 'Australia', 'New Zealand',
  'Japan', 'Republic of Korea', 'Singapore', 'Israel'
)

# Rule 4: Small island states / microstates (data volatility)
microstates <- c(
  'Malta', 'Iceland', 'Luxembourg', 'Cyprus', 'Brunei Darussalam',
  'Bahrain', 'Qatar', 'Kuwait', 'United Arab Emirates', 'Maldives',
  'Seychelles', 'Mauritius', 'Barbados', 'Trinidad and Tobago',
  'Fiji', 'Samoa', 'Tonga', 'Vanuatu', 'Solomon Islands',
  'Micronesia (Federated States of)', 'Palau', 'Marshall Islands',
  'Kiribati', 'Nauru', 'Tuvalu', 'San Marino', 'Monaco', 'Liechtenstein',
  'Andorra', 'Antigua and Barbuda', 'Saint Lucia', 'Grenada',
  'Saint Vincent and the Grenadines', 'Dominica', 'Saint Kitts and Nevis'
)

# Rule 5: Countries with known COVID-19 data issues (underreporting)
covid_data_issues <- c(
  'China', 'Russian Federation', 'Iran (Islamic Republic of)',
  'Egypt', 'Bangladesh', 'Pakistan', 'Indonesia', 'Philippines',
  'Tanzania', 'Belarus', 'Nicaragua', 'Turkmenistan', 'North Korea'
)

# ========================================
# Calculate quality score
# ========================================
quality <- data.table(location_name = countries)

# Base score = 0.5
quality$score <- 0.5

# Conflict: –0.3
quality[location_name %in% conflict_countries, score := score - 0.3]

# Fragility: –0.15
quality[location_name %in% fragile_countries, score := score - 0.15]

# Known registry: +0.25
quality[location_name %in% registry_countries, score := score + 0.25]

# Microstate: –0.1 (small N volatility)
quality[location_name %in% microstates, score := score - 0.1]

# COVID data issues: –0.15
quality[location_name %in% covid_data_issues, score := score - 0.15]

# Clamp to [0, 1]
quality$score <- pmax(0, pmin(1, quality$score))

# Add category labels
quality$quality_category <- cut(quality$score, 
                                breaks = c(0, 0.3, 0.5, 0.7, 1.0),
                                labels = c('Very Low', 'Low', 'Moderate', 'High'),
                                include.lowest = TRUE)

# ========================================
# Summary
# ========================================
cat('\nQuality Score Distribution:\n')
print(table(quality$quality_category))

cat('\nTop 10 Highest Quality:\n')
print(head(quality[order(-score), .(location_name, score, quality_category)], 10))

cat('\nTop 10 Lowest Quality:\n')
print(head(quality[order(score), .(location_name, score, quality_category)], 10))

# ========================================
# Save
# ========================================
fwrite(quality, 'data_quality_scores.csv')
cat('\nSaved data_quality_scores.csv\n')

# ========================================
# Merge with anomaly group info for validation
# ========================================
if (file.exists('country_groups.csv')) {
  groups <- fread('country_groups.csv')
  quality <- merge(quality, groups[, .(location_name, group)], by = 'location_name', all.x = TRUE)
  
  cat('\n=== Anomaly Group Quality Scores ===\n')
  print(quality[!is.na(group), .(location_name, score, quality_category, group)][order(-score)])
}

cat('\nData quality scoring complete.\n')
