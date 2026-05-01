library(data.table)

# ========================================
# Assign WHO Regions and Income Groups
# ========================================
# Manual assignment based on WHO and World Bank classifications
# ========================================

df <- fread('analysis_data_enhanced.csv')

cat('========================================\n')
cat('=== Assigning Country Groups ===\n')
cat('========================================\n')

# WHO Regions
who_afr <- c('Algeria', 'Angola', 'Benin', 'Botswana', 'Burkina Faso', 'Burundi', 'Cabo Verde',
             'Cameroon', 'Central African Republic', 'Chad', 'Comoros', 'Congo', 
             'Democratic Republic of the Congo', 'Equatorial Guinea', 'Eritrea', 'Eswatini',
             'Ethiopia', 'Gabon', 'Gambia', 'Ghana', 'Guinea', 'Guinea-Bissau', 'Ivory Coast',
             'Kenya', 'Lesotho', 'Liberia', 'Madagascar', 'Malawi', 'Mali', 'Mauritania',
             'Mauritius', 'Mozambique', 'Namibia', 'Niger', 'Nigeria', 'Rwanda', 
             'Sao Tome and Principe', 'Senegal', 'Seychelles', 'Sierra Leone', 'Somalia',
             'South Africa', 'South Sudan', 'Togo', 'Uganda', 'United Republic of Tanzania',
             'Zambia', 'Zimbabwe')

who_amr <- c('Antigua and Barbuda', 'Argentina', 'Bahamas', 'Barbados', 'Belize', 'Bolivia (Plurinational State of)',
             'Brazil', 'Canada', 'Chile', 'Colombia', 'Costa Rica', 'Cuba', 'Dominica',
             'Dominican Republic', 'Ecuador', 'El Salvador', 'Grenada', 'Guatemala', 'Guyana',
             'Haiti', 'Honduras', 'Jamaica', 'Mexico', 'Nicaragua', 'Panama', 'Paraguay',
             'Peru', 'Saint Kitts and Nevis', 'Saint Lucia', 'Saint Vincent and the Grenadines',
             'Suriname', 'Trinidad and Tobago', 'United States of America', 'Uruguay',
             'Venezuela (Bolivarian Republic of)')

who_eur <- c('Albania', 'Andorra', 'Armenia', 'Austria', 'Azerbaijan', 'Belarus', 'Belgium',
             'Bosnia and Herzegovina', 'Bulgaria', 'Croatia', 'Cyprus', 'Czechia', 'Denmark',
             'Estonia', 'Finland', 'France', 'Georgia', 'Germany', 'Greece', 'Hungary',
             'Iceland', 'Ireland', 'Israel', 'Italy', 'Kazakhstan', 'Kyrgyzstan', 'Latvia',
             'Lithuania', 'Luxembourg', 'Malta', 'Monaco', 'Montenegro', 'Netherlands',
             'North Macedonia', 'Norway', 'Poland', 'Portugal', 'Republic of Moldova',
             'Romania', 'Russian Federation', 'San Marino', 'Serbia', 'Slovakia', 'Slovenia',
             'Spain', 'Sweden', 'Switzerland', 'Tajikistan', 'Turkey', 'Turkmenistan',
             'Ukraine', 'United Kingdom of Great Britain and Northern Ireland', 'Uzbekistan')

who_emr <- c('Afghanistan', 'Bahrain', 'Djibouti', 'Egypt', 'Iran (Islamic Republic of)',
             'Iraq', 'Jordan', 'Kuwait', 'Lebanon', 'Libya', 'Morocco', 'Oman', 'Pakistan',
             'Qatar', 'Saudi Arabia', 'Somalia', 'Sudan', 'Syrian Arab Republic', 'Tunisia',
             'United Arab Emirates', 'Yemen')

who_sear <- c('Bangladesh', 'Bhutan', 'Democratic People\'s Republic of Korea', 'India',
              'Indonesia', 'Maldives', 'Myanmar', 'Nepal', 'Sri Lanka', 'Thailand',
              'Timor-Leste')

who_wpr <- c('Australia', 'Brunei Darussalam', 'Cambodia', 'China', 'Cook Islands', 'Fiji',
             'Japan', 'Kiribati', 'Lao People\'s Democratic Republic', 'Malaysia',
             'Marshall Islands', 'Micronesia (Federated States of)', 'Mongolia', 'Nauru',
             'New Zealand', 'Niue', 'Palau', 'Papua New Guinea', 'Philippines',
             'Republic of Korea', 'Samoa', 'Singapore', 'Solomon Islands', 'Tonga',
             'Tuvalu', 'Vanuatu', 'Viet Nam')

# Income Groups (World Bank 2021-2022 classifications)
high_income <- c('Andorra', 'Australia', 'Austria', 'Bahamas', 'Bahrain', 'Barbados', 'Belgium',
                 'Brunei Darussalam', 'Canada', 'Chile', 'Croatia', 'Cyprus', 'Czechia',
                 'Denmark', 'Estonia', 'Finland', 'France', 'Germany', 'Greece', 'Hungary',
                 'Iceland', 'Ireland', 'Israel', 'Italy', 'Japan', 'Kuwait', 'Latvia',
                 'Lithuania', 'Luxembourg', 'Malta', 'Monaco', 'Netherlands', 'New Zealand',
                 'Norway', 'Oman', 'Panama', 'Poland', 'Portugal', 'Qatar', 'Republic of Korea',
                 'Romania', 'Saudi Arabia', 'Singapore', 'Slovakia', 'Slovenia', 'Spain',
                 'Sweden', 'Switzerland', 'Trinidad and Tobago', 'United Arab Emirates',
                 'United Kingdom of Great Britain and Northern Ireland', 'United States of America',
                 'Uruguay')

upper_middle <- c('Albania', 'Algeria', 'Argentina', 'Armenia', 'Azerbaijan', 'Belarus',
                  'Belize', 'Bosnia and Herzegovina', 'Botswana', 'Brazil', 'Bulgaria',
                  'China', 'Colombia', 'Costa Rica', 'Cuba', 'Dominica', 'Dominican Republic',
                  'Ecuador', 'Equatorial Guinea', 'Fiji', 'Gabon', 'Georgia', 'Grenada',
                  'Guatemala', 'Guyana', 'Iran (Islamic Republic of)', 'Iraq', 'Jamaica',
                  'Jordan', 'Kazakhstan', 'Lebanon', 'Libya', 'Malaysia', 'Maldives',
                  'Mauritius', 'Mexico', 'Montenegro', 'Namibia', 'North Macedonia',
                  'Paraguay', 'Peru', 'Russian Federation', 'Saint Lucia',
                  'Saint Vincent and the Grenadines', 'Serbia', 'South Africa', 'Suriname',
                  'Thailand', 'Tonga', 'Turkey', 'Turkmenistan')

lower_middle <- c('Angola', 'Bangladesh', 'Bhutan', 'Bolivia (Plurinational Republic of)',
                  'Cabo Verde', 'Cambodia', 'Cameroon', 'Comoros', 'Congo',
                  'Democratic Republic of the Congo', 'Djibouti', 'Egypt', 'El Salvador',
                  'Eswatini', 'Ghana', 'Honduras', 'India', 'Indonesia', 'Kenya', 'Kiribati',
                  'Kyrgyzstan', "Lao People's Democratic Republic", 'Lesotho', 'Mauritania',
                  'Micronesia (Federated States of)', 'Moldova', 'Mongolia', 'Morocco',
                  'Myanmar', 'Nicaragua', 'Nigeria', 'Pakistan', 'Papua New Guinea',
                  'Philippines', 'Samoa', 'Sao Tome and Principe', 'Senegal', 'Solomon Islands',
                  'Sri Lanka', 'Sudan', 'Tajikistan', 'Timor-Leste', 'Tunisia', 'Ukraine',
                  'Uzbekistan', 'Vanuatu', 'Viet Nam', 'Zambia', 'Zimbabwe')

low_income <- c('Afghanistan', 'Benin', 'Burkina Faso', 'Burundi', 'Central African Republic',
                'Chad', 'Eritrea', 'Ethiopia', 'Gambia', 'Guinea', 'Guinea-Bissau', 'Haiti',
                'Liberia', 'Madagascar', 'Malawi', 'Mali', 'Mozambique', 'Nepal', 'Niger',
                'Rwanda', 'Sierra Leone', 'Somalia', 'South Sudan', 'Syrian Arab Republic',
                'Togo', 'Uganda', 'United Republic of Tanzania', 'Yemen')

# Assign functions
assign_region <- function(name) {
  if (name %in% who_afr) return('AFR')
  if (name %in% who_amr) return('AMR')
  if (name %in% who_eur) return('EUR')
  if (name %in% who_emr) return('EMR')
  if (name %in% who_sear) return('SEAR')
  if (name %in% who_wpr) return('WPR')
  return('UNK')
}

assign_income <- function(name) {
  if (name %in% high_income) return('High')
  if (name %in% upper_middle) return('Upper-Middle')
  if (name %in% lower_middle) return('Lower-Middle')
  if (name %in% low_income) return('Low')
  return('UNK')
}

df$who_region <- sapply(df$location_name, assign_region)
df$income_group <- sapply(df$location_name, assign_income)

# ========================================
# Registry status (for DiD)
# ========================================
registry_countries <- c('Norway', 'Sweden', 'Denmark', 'Finland', 'United Kingdom of Great Britain and Northern Ireland',
                        'Germany', 'France', 'Netherlands', 'Belgium', 'Austria', 'Switzerland',
                        'Croatia', 'Spain', 'Italy', 'Portugal', 'Canada', 'United States of America',
                        'Australia', 'New Zealand', 'Japan', 'Republic of Korea', 'Singapore', 'Israel')

df$has_diabetes_registry <- ifelse(df$location_name %in% registry_countries, 1, 0)

# ========================================
# Summary
# ========================================
cat('\nWHO Region Distribution:\n')
print(table(df$who_region))

cat('\nIncome Group Distribution:\n')
print(table(df$income_group))

cat('\nRegistry Status:\n')
print(table(df$has_diabetes_registry))

cat('\nLow T2DM Growth by Group:\n')
print(df[, .(count = .N, low_growth = sum(lowT2DM_growth, na.rm = TRUE),
             pct = round(100 * sum(lowT2DM_growth, na.rm = TRUE) / .N, 1)), by = who_region])

# ========================================
# Save
# ========================================
fwrite(df, 'analysis_data_with_groups.csv')
cat('\nSaved analysis_data_with_groups.csv\n')
