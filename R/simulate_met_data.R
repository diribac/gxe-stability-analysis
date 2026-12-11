# =============================================================================
# Simulate a sorghum hybrid multi-environment trial (MET) with real G x E
# -----------------------------------------------------------------------------
# 30 hybrids x 6 Kansas locations x 2 years (12 environments) x 3 reps (RCBD)
#
# G x E is built from two environmental drivers, as in real sorghum trials:
#   - water availability (season rainfall): some hybrids respond strongly to
#     good moisture, others hold yield better under drought
#   - disease pressure (higher in humid, wet environments): susceptible hybrids
#     lose yield there
# plus random G x E "noise". This creates crossover interactions, so the best
# hybrid in the dry west is not the best hybrid in the humid east.
#
# All data are SIMULATED for teaching. Run from the project folder:
#   Rscript R/simulate_met_data.R
# =============================================================================

set.seed(20261210)
dir.create("data", showWarnings = FALSE)

n_hyb <- 30; n_rep <- 3
hybrids <- sprintf("H%02d", 1:n_hyb)

# ---- Environments -----------------------------------------------------------
loc <- data.frame(
  location   = c("Manhattan", "Hutchinson", "Hays", "Garden City", "Colby", "Tribune"),
  region     = c("East", "Central", "Central", "West", "West", "West"),
  rain_mean  = c(520, 430, 380, 300, 290, 260),        # typical season rainfall (mm)
  yield_base = c(7.4, 6.6, 6.0, 5.2, 5.3, 4.8)          # typical trial mean (t/ha)
)
year_rain <- c("2025" = 1.15, "2026" = 0.80)              # 2025 wetter, 2026 drier
env <- merge(loc, data.frame(year = names(year_rain), rain_factor = year_rain), by = NULL)
env$environment <- paste0(substr(gsub(" ", "", env$location), 1, 4), "_", env$year)
env$rainfall_mm <- round(env$rain_mean * env$rain_factor + rnorm(nrow(env), 0, 25))
env$disease_pressure <- round(pmax(0, (env$rainfall_mm - 300) / 150 + rnorm(nrow(env), 0, 0.15)), 2)
env$env_mean_true <- env$yield_base * (0.75 + 0.25 * env$rainfall_mm / env$rain_mean) +
  rnorm(nrow(env), 0, 0.2)
env <- env[order(-env$rain_mean, env$year), ]
n_env <- nrow(env)

w <- as.vector(scale(env$rainfall_mm))      # standardised water availability
d <- env$disease_pressure

# ---- Hybrid parameters --------------------------------------------------------
g_main    <- rnorm(n_hyb, 0, 0.45)          # average genetic merit
g_water   <- rnorm(n_hyb, 0, 0.35)          # >0: responsive to moisture; <0: drought tolerant
g_disease <- abs(rnorm(n_hyb, 0, 0.30))     # susceptibility (yield lost per unit pressure)
g_disease[order(g_water, decreasing = TRUE)[1:6]] <- g_disease[order(g_water, decreasing = TRUE)[1:6]] * 0.4

# ---- Plot data ------------------------------------------------------------------
rows <- list()
for (e in seq_len(n_env)) {
  ge_noise <- rnorm(n_hyb, 0, 0.20)
  rep_eff  <- rnorm(n_rep, 0, 0.15)
  for (r in seq_len(n_rep)) {
    ord <- sample(n_hyb)                     # randomisation within each block
    for (k in seq_len(n_hyb)) {
      h <- ord[k]
      y <- env$env_mean_true[e] + g_main[h] + g_water[h] * w[e] - g_disease[h] * d[e] +
        ge_noise[h] + rep_eff[r] + rnorm(1, 0, 0.45)
      rows[[length(rows) + 1]] <- data.frame(
        environment = env$environment[e], location = env$location[e], year = env$year[e],
        rep = r, plot = 100 * r + k, hybrid = hybrids[h], grain_yield_t_ha = round(y, 2))
    }
  }
}
met <- do.call(rbind, rows)
write.csv(met, "data/met_trial.csv", row.names = FALSE)
write.csv(env[, c("environment", "location", "region", "year", "rainfall_mm", "disease_pressure")],
          "data/environment_info.csv", row.names = FALSE)
cat("Wrote data/met_trial.csv:", nrow(met), "plots,", n_hyb, "hybrids,", n_env, "environments\n")
