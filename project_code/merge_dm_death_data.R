library(data.table)

# ========== READ MAIN DATASET ==========
main <- fread('analysis_data_with_lowT2DM.csv')
cat('Main dataset countries:', nrow(main), '\n')

# ========== READ WHO GHE DIABETES DEATH RATE DATA ==========
death <- fread('diabetes_death_rate_owid.csv')

# Exclude regional aggregates
regions <- c('Africa', 'Asia', 'Europe', 'North America', 'South America', 'Oceania', 
             'World', 'High-income countries', 'Upper-middle-income countries',
             'Lower-middle-income countries', 'Low-income countries',
             'European Union', 'OECD Countries')
death <- death[!Entity %in% regions]
cat('Death data countries (after excluding regions):', length(unique(death$Entity)), '\n')

# Extract 2020 and 2021
d2020 <- death[Year == 2020, .(Entity, base_dm_death = `Death rate from diabetes mellitus among both sexes`)]
d2021 <- death[Year == 2021, .(Entity, death_rate_2021 = `Death rate from diabetes mellitus among both sexes`)]
dm <- merge(d2020, d2021, by = 'Entity', all = TRUE)
dm[, delta_dm_death := death_rate_2021 - base_dm_death]

# ========== NAME MAPPING (OWID -> GBD location_name) ==========
name_map_owid_to_gbd <- c(
  'Russia' = 'Russian Federation',
  'United States' = 'United States of America',
  'Vietnam' = 'Viet Nam',
  'Venezuela' = 'Venezuela (Bolivarian Republic of)',
  'Syria' = 'Syrian Arab Republic',
  'Laos' = "Lao People's Democratic Republic",
  'Moldova' = 'Republic of Moldova',
  'Macedonia' = 'North Macedonia',
  'Swaziland' = 'Eswatini',
  'Cape Verde' = 'Cabo Verde',
  'Brunei' = 'Brunei Darussalam',
  'Guinea Bissau' = 'Guinea-Bissau',
  'Timor Leste' = 'Timor-Leste',
  'Tanzania' = 'United Republic of Tanzania',
  'Bolivia' = 'Bolivia (Plurinational State of)',
  'Iran' = 'Iran (Islamic Republic of)',
  'Micronesia (country)' = 'Micronesia (Federated States of)',
  'Cote d\'Ivoire' = "Côte d'Ivoire",
  'Czechia' = 'Czechia',
  'North Korea' = "Democratic People's Republic of Korea",
  'South Korea' = 'Republic of Korea',
  'Bahamas' = 'Bahamas',
  'Democratic Republic of Congo' = 'Democratic Republic of the Congo',
  'East Timor' = 'Timor-Leste'
)

dm[, location_name := Entity]
for (old in names(name_map_owid_to_gbd)) {
  dm[Entity == old, location_name := name_map_owid_to_gbd[old]]
}

# ========== MERGE WITH MAIN DATASET ==========
# Keep only necessary columns
dm_sub <- dm[, .(location_name, base_dm_death, delta_dm_death)]

main_merged <- merge(main, dm_sub, by = 'location_name', all.x = TRUE)

cat('Countries with base_dm_death:', sum(!is.na(main_merged$base_dm_death)), '/', nrow(main_merged), '\n')
cat('Countries missing base_dm_death:', sum(is.na(main_merged$base_dm_death)), '\n')

if (sum(is.na(main_merged$base_dm_death)) > 0) {
  missing_countries <- main_merged$location_name[is.na(main_merged$base_dm_death)]
  cat('Missing countries:', paste(missing_countries, collapse = '; '), '\n')
}

# ========== SAVE ==========
# Remove geometry if present
if ('geometry' %in% names(main_merged)) {
  main_merged[, geometry := NULL]
}

fwrite(main_merged, 'analysis_data_with_dm_death.csv')
cat('\nSaved merged dataset to: analysis_data_with_dm_death.csv\n')

# ========== SUMMARY STATISTICS ==========
cat('\n=== base_dm_death (2020 baseline diabetes death rate per 100,000) ===\n')
print(summary(main_merged$base_dm_death))

cat('\n=== delta_dm_death (2021-2020 change) ===\n')
print(summary(main_merged$delta_dm_death))

cat('\nCorrelation with t2dm_change:', cor(main_merged$delta_dm_death, main_merged$t2dm_change, use = 'complete.obs'), '\n')
