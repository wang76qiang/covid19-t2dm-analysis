#!/usr/bin/env Rscript
# ============================================================
# Model Summaries and Diagnostics
# Generate text output for OLS, SEM, SLM models with diagnostics
# ============================================================

library(sf)
library(spdep)
library(spatialreg)

# Load spatial data from gpkg
merged_sf <- st_read('spatial_results.gpkg', quiet = TRUE)
merged_sf <- st_make_valid(merged_sf)

# Reconstruct spatial weights
pts <- st_centroid(merged_sf)
coords <- st_coordinates(pts)
k1 <- knn2nb(knearneigh(coords, k = 1))
d1 <- unlist(nbdists(k1, coords, longlat = TRUE))
max1 <- max(d1)
nb <- dnearneigh(coords, 0, max1 * 1.5, longlat = TRUE)
listw <- nb2listw(nb, style = 'W', zero.policy = TRUE)

# ========== MODEL FITTING ==========
ols_t1dm   <- lm(t1dm2021   ~ covid2020 + t1dm2020, data = merged_sf)
ols_t2dm   <- lm(t2dm2021   ~ covid2020 + t2dm2020, data = merged_sf)
ols_t1dm_c <- lm(t1dm_change ~ covid2020 + t1dm2020, data = merged_sf)
ols_t2dm_c <- lm(t2dm_change ~ covid2020 + t2dm2020, data = merged_sf)

sem_t1dm   <- errorsarlm(t1dm2021   ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t2dm   <- errorsarlm(t2dm2021   ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t1dm_c <- errorsarlm(t1dm_change ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
sem_t2dm_c <- errorsarlm(t2dm_change ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)

slm_t1dm   <- lagsarlm(t1dm2021   ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
slm_t2dm   <- lagsarlm(t2dm2021   ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
slm_t1dm_c <- lagsarlm(t1dm_change ~ covid2020 + t1dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)
slm_t2dm_c <- lagsarlm(t2dm_change ~ covid2020 + t2dm2020, data = merged_sf, listw = listw, zero.policy = TRUE, tol.solve = 1e-20)

# ========== OUTPUT ==========
sink('model_summaries.txt')
cat('============================================================\n')
cat('OLS, SEM, and SLM MODEL SUMMARIES AND DIAGNOSTICS\n')
cat('============================================================\n\n')

models <- list(
  list(name = 'T1DM 2021',   ols = ols_t1dm,   sem = sem_t1dm,   slm = slm_t1dm),
  list(name = 'T2DM 2021',   ols = ols_t2dm,   sem = sem_t2dm,   slm = slm_t2dm),
  list(name = 'T1DM Change', ols = ols_t1dm_c, sem = sem_t1dm_c, slm = slm_t1dm_c),
  list(name = 'T2DM Change', ols = ols_t2dm_c, sem = sem_t2dm_c, slm = slm_t2dm_c)
)

for (m in models) {
  cat('==========', m$name, '==========\n\n')
  
  cat('--- OLS ---\n')
  print(summary(m$ols))
  
  cat('\n--- SEM ---\n')
  print(summary(m$sem, Nagelkerke = TRUE))
  
  cat('\n--- SLM ---\n')
  print(summary(m$slm, Nagelkerke = TRUE))
  
  cat('\n--- AIC / BIC / LogLik Comparison ---\n')
  comp <- data.frame(
    Model = c('OLS', 'SEM', 'SLM'),
    AIC = c(AIC(m$ols), AIC(m$sem), AIC(m$slm)),
    BIC = c(BIC(m$ols), BIC(m$sem), BIC(m$slm)),
    LogLik = c(as.numeric(logLik(m$ols)), as.numeric(logLik(m$sem)), as.numeric(logLik(m$slm)))
  )
  print(comp)
  
  cat('\n--- Moran\'s I Test (OLS residuals) ---\n')
  print(moran.test(residuals(m$ols), listw, zero.policy = TRUE))
  
  cat('\n--- LM Tests for Spatial Dependence ---\n')
  print(lm.LMtests(m$ols, listw, test = c('LMerr', 'LMlag', 'RLMerr', 'RLMlag', 'SARMA'), zero.policy = TRUE))
  
  cat('\n\n')
}

sink()
cat('Saved model_summaries.txt\n')
