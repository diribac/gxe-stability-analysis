# =============================================================================
# Genotype x environment (G x E) and stability analysis for a sorghum MET
# -----------------------------------------------------------------------------
#  1. Single-environment analyses: means, CV, heritability
#  2. Combined ANOVA with the G / E / G x E partition of variation
#  3. AMMI: interaction principal components, Gollob F-tests, AMMI1/AMMI2 biplots
#  4. GGE biplot: "which-won-where" and mega-environments
#  5. Stability statistics: Finlay-Wilkinson, Eberhart-Russell, Wricke's
#     ecovalence, AMMI stability value (ASV), WAAS and the WAASY index
#  6. Linear mixed model: variance components, heritability, hybrid BLUPs
#  7. Factor-analytic (FA) model: genetic correlations between environments and
#     FAST overall performance vs stability (Smith & Cullis 2018)
#  8. Linking G x E to environmental covariates (rainfall, disease pressure)
#
# All methods are written out in base R so every formula is visible.
# Data: data/*.csv (SIMULATED, made by R/simulate_met_data.R)
# Run from the project folder:   Rscript R/gxe_analysis.R
# Packages: ggplot2, lme4
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(lme4) })
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))
save_csv <- function(x, f) write.csv(x, file.path("results", f), row.names = FALSE)

met <- read.csv("data/met_trial.csv")
env_info <- read.csv("data/environment_info.csv")
met$environment <- factor(met$environment, levels = env_info$environment)
met$hybrid <- factor(met$hybrid)
met$rep <- factor(met$rep)
g <- nlevels(met$hybrid); e <- nlevels(met$environment); r <- nlevels(met$rep)
cat(sprintf("MET: %d hybrids x %d environments x %d reps = %d plots\n", g, e, r, nrow(met)))

# Hybrid x environment table of means (rows = hybrids, columns = environments)
Y <- tapply(met$grain_yield_t_ha, list(met$hybrid, met$environment), mean)
grand <- mean(Y)

# -----------------------------------------------------------------------------
# 1. Single-environment analyses (RCBD in each environment)
# -----------------------------------------------------------------------------
per_env <- do.call(rbind, lapply(levels(met$environment), function(en) {
  tab <- anova(lm(grain_yield_t_ha ~ rep + hybrid, data = subset(met, environment == en)))
  ms_g <- tab["hybrid", "Mean Sq"]; ms_e <- tab["Residuals", "Mean Sq"]
  m <- mean(Y[, en])
  data.frame(environment = en, mean_yield = round(m, 2),
             CV_percent = round(100 * sqrt(ms_e) / m, 1),
             heritability = round(max(ms_g - ms_e, 0) / ms_g, 2),   # entry-mean H2 = s2g / (s2g + s2e/r)
             p_hybrid = signif(tab["hybrid", "Pr(>F)"], 3),
             error_var_of_mean = ms_e / r,
             best_hybrid = rownames(Y)[which.max(Y[, en])])
}))
per_env <- merge(env_info, per_env, by = "environment", sort = FALSE)
cat("\nSingle-environment results:\n")
print(per_env[, c("environment", "rainfall_mm", "mean_yield", "CV_percent", "heritability", "best_hybrid")],
      row.names = FALSE)
save_csv(per_env[, names(per_env) != "error_var_of_mean"], "single_environment_results.csv")

# -----------------------------------------------------------------------------
# 2. Combined ANOVA (environments random: E tested against reps-within-E,
#    G tested against G x E)
# -----------------------------------------------------------------------------
fit <- lm(grain_yield_t_ha ~ environment + environment:rep + hybrid + hybrid:environment, data = met)
tab <- anova(fit)
ms <- setNames(tab[["Mean Sq"]], rownames(tab)); df <- setNames(tab[["Df"]], rownames(tab))
ftest <- function(term, against) {
  tab[term, "F value"] <<- ms[term] / ms[against]
  tab[term, "Pr(>F)"]  <<- pf(tab[term, "F value"], df[term], df[against], lower.tail = FALSE)
}
ftest("environment", "environment:rep")
ftest("hybrid", "environment:hybrid")
ms_error <- ms["Residuals"]; df_error <- df["Residuals"]
ss <- setNames(tab[["Sum Sq"]], rownames(tab))
ss_main <- ss[c("environment", "hybrid", "environment:hybrid")]
combined <- data.frame(source = rownames(tab), df = tab$Df, SS = round(tab[["Sum Sq"]], 2),
                       MS = round(tab[["Mean Sq"]], 3), F = round(tab[["F value"]], 2),
                       p = signif(tab[["Pr(>F)"]], 3))
cat("\nCombined ANOVA:\n"); print(combined, row.names = FALSE)
cat(sprintf("Share of (E + G + GxE) sum of squares: E = %.1f%%, G = %.1f%%, GxE = %.1f%%\n",
            100 * ss_main[1] / sum(ss_main), 100 * ss_main[2] / sum(ss_main), 100 * ss_main[3] / sum(ss_main)))
save_csv(combined, "combined_anova.csv")

# -----------------------------------------------------------------------------
# 3. AMMI (additive main effects and multiplicative interaction)
# -----------------------------------------------------------------------------
# Interaction residuals: GE_ij = Y_ij - hybrid mean - environment mean + grand mean
GE <- sweep(sweep(Y, 1, rowMeans(Y)), 2, colMeans(Y)) + grand
sv <- svd(GE)
K  <- min(g, e) - 1
ss_ipca <- r * sv$d[1:K]^2                        # on a plot basis (means of r reps)
df_ipca <- g + e - 1 - 2 * (1:K)                  # Gollob (1968) degrees of freedom
ammi_test <- data.frame(IPCA = paste0("IPCA", 1:K), df = df_ipca,
                        SS = round(ss_ipca, 2),
                        percent_of_GxE = round(100 * ss_ipca / sum(ss_ipca), 1),
                        cumulative_percent = round(cumsum(100 * ss_ipca / sum(ss_ipca)), 1),
                        F = round((ss_ipca / df_ipca) / ms_error, 2),
                        p = signif(pf((ss_ipca / df_ipca) / ms_error, df_ipca, df_error, lower.tail = FALSE), 3))
n_sig <- max(which(ammi_test$p < 0.05 & cumsum(ammi_test$p >= 0.05) == 0), 1)
cat("\nAMMI interaction principal components:\n"); print(ammi_test, row.names = FALSE)
cat("Significant IPCAs used for stability (consecutive, p < 0.05):", n_sig, "\n")
save_csv(ammi_test, "ammi_ipca_tests.csv")

# Symmetric scaling: scores = singular vectors x sqrt(singular value)
g_scores <- sv$u[, 1:K] %*% diag(sqrt(sv$d[1:K])); rownames(g_scores) <- rownames(Y)
e_scores <- sv$v[, 1:K] %*% diag(sqrt(sv$d[1:K])); rownames(e_scores) <- colnames(Y)

# -----------------------------------------------------------------------------
# 4. GGE biplot (genotype + G x E), environment-centred, symmetric scaling
# -----------------------------------------------------------------------------
GGE <- sweep(Y, 2, colMeans(Y))
svg <- svd(GGE)
gge_pct <- 100 * svg$d^2 / sum(svg$d^2)
G2 <- sweep(svg$u[, 1:2], 2, sqrt(svg$d[1:2]), "*"); rownames(G2) <- rownames(Y)
E2 <- sweep(svg$v[, 1:2], 2, sqrt(svg$d[1:2]), "*"); rownames(E2) <- colnames(Y)
# Winner in each environment according to the two-PC GGE model
gge_pred <- G2 %*% t(E2)
winner <- rownames(Y)[apply(gge_pred, 2, which.max)]
mega <- data.frame(environment = colnames(Y), gge_winner = winner,
                   observed_winner = rownames(Y)[apply(Y, 2, which.max)])
mega <- merge(env_info[, c("environment", "region", "rainfall_mm")], mega, by = "environment", sort = FALSE)
cat(sprintf("\nGGE biplot: PC1 = %.1f%%, PC2 = %.1f%% of G + GxE\n", gge_pct[1], gge_pct[2]))
cat("Which-won-where (winner per environment):\n"); print(mega, row.names = FALSE)
save_csv(mega, "gge_which_won_where.csv")

# -----------------------------------------------------------------------------
# 5. Stability statistics
# -----------------------------------------------------------------------------
env_index <- colMeans(Y) - grand                  # Finlay-Wilkinson environmental index
stab <- do.call(rbind, lapply(rownames(Y), function(h) {
  fw <- lm(Y[h, ] ~ env_index)
  data.frame(hybrid = h, mean_yield = mean(Y[h, ]),
             FW_slope = unname(coef(fw)[2]),                                   # b = 1 average response
             ER_deviation_S2d = sum(resid(fw)^2) / (e - 2) - ms_error / r,       # Eberhart-Russell
             FW_R2 = summary(fw)$r.squared)
}))
stab$ecovalence_pct <- 100 * rowSums(GE^2) / sum(GE^2)                          # Wricke's W (share)
stab$ASV <- sqrt((ss_ipca[1] / ss_ipca[2] * g_scores[, 1])^2 + g_scores[, 2]^2)  # Purchase et al. (2000)
# WAAS (Olivoto et al. 2019): weighted average of absolute IPCA scores, weights = % of GxE explained
pct <- ss_ipca[1:n_sig] / sum(ss_ipca[1:n_sig])
stab$WAAS <- as.vector(abs(g_scores[, 1:n_sig, drop = FALSE]) %*% pct)
# WAASY: 50% yield (rescaled 0-100, higher = better) + 50% stability (0-100, lower WAAS = better)
rescale <- function(x, high_good = TRUE) if (high_good) 100 * (x - min(x)) / diff(range(x)) else
  100 * (max(x) - x) / diff(range(x))
stab$WAASY <- 0.5 * rescale(stab$mean_yield) + 0.5 * rescale(stab$WAAS, FALSE)

# -----------------------------------------------------------------------------
# 6. Linear mixed model across environments (lme4)
# -----------------------------------------------------------------------------
mm <- lmer(grain_yield_t_ha ~ environment + (1 | environment:rep) + (1 | hybrid) + (1 | hybrid:environment),
           data = met)
vc <- as.data.frame(VarCorr(mm))
s2g <- vc$vcov[vc$grp == "hybrid"]; s2ge <- vc$vcov[vc$grp == "hybrid:environment"]
s2e <- vc$vcov[vc$grp == "Residual"]
H2 <- s2g / (s2g + s2ge / e + s2e / (e * r))
cat(sprintf("\nMixed model: var(G) = %.3f, var(GxE) = %.3f, var(error) = %.3f, H2 (across environments) = %.2f\n",
            s2g, s2ge, s2e, H2))
save_csv(data.frame(component = c("hybrid", "hybrid x environment", "rep within environment", "residual",
                                   "heritability (entry-mean, across environments)"),
                    estimate = round(c(s2g, s2ge, vc$vcov[vc$grp == "environment:rep"], s2e, H2), 4)),
         "mixed_model_variance_components.csv")
blup <- ranef(mm)$hybrid
stab$BLUP <- grand + blup[stab$hybrid, 1]

# -----------------------------------------------------------------------------
# 7. Factor-analytic (FA) model of the G x E covariance (two-stage)
# -----------------------------------------------------------------------------
# Stage 1 = hybrid means per environment (Y). Stage 2 = an FA(2) model of the
# covariance between environments:  Cov = Lambda Lambda' + Psi.
# Lambda (loadings) captures the G x E patterns shared across environments;
# Psi is environment-specific variance. The known stage-1 error variance of the
# means is removed from Psi so the correlations are genetic.
# (One-stage FA mixed models are usually fitted in ASReml-R; this two-stage
#  version shows the same ideas with base R only.)
k_fa <- 2
fa <- factanal(Y, factors = k_fa, rotation = "none")
sd_env <- apply(Y, 2, sd)
L <- unclass(fa$loadings) * sd_env                              # covariance scale
psi_total <- fa$uniquenesses * sd_env^2
err_mean <- per_env$error_var_of_mean[match(colnames(Y), per_env$environment)]
psi_gen <- pmax(psi_total - err_mean, 1e-4)
# Rotate to principal axes so factor 1 explains as much as possible; make mean loading positive
Vr <- svd(L)$v; L <- L %*% Vr
for (j in 1:k_fa) if (mean(L[, j]) < 0) L[, j] <- -L[, j]
colnames(L) <- paste0("Factor", 1:k_fa); rownames(L) <- colnames(Y)
G_fa <- L %*% t(L) + diag(psi_gen)
gen_cor <- cov2cor(G_fa)
pct_explained_fa <- 100 * sum(diag(L %*% t(L))) / sum(diag(G_fa))
cat(sprintf("\nFA(2) model explains %.1f%% of the genetic variance across environments\n", pct_explained_fa))
# Hybrid factor scores (regression method), then FAST (Smith & Cullis 2018):
#   overall performance  OP   = mean(loading 1) x score 1
#   stability            RMSD = root mean square of the deviations not explained by factor 1
Yc <- sweep(Y, 2, colMeans(Y))
Sigma <- L %*% t(L) + diag(psi_total)
f_scores <- Yc %*% solve(Sigma) %*% L
stab$FA_overall_performance <- mean(L[, 1]) * f_scores[stab$hybrid, 1]
stab$FA_stability_RMSD <- sqrt(rowMeans((f_scores[stab$hybrid, 2, drop = FALSE] %*% t(L[, 2]))^2))
save_csv(data.frame(environment = rownames(L), round(L, 3), specific_genetic_var = round(psi_gen, 3)),
         "fa_loadings.csv")

# Mega-environments: cluster environments by FA genetic correlation, then find
# the best hybrid in each group (the breeding recommendation)
env_tree <- hclust(as.dist(1 - gen_cor), method = "average")
env_group <- cutree(env_tree, k = 3)
grp_rain <- tapply(env_info$rainfall_mm[match(names(env_group), env_info$environment)], env_group, mean)
grp_label <- c("Dry", "Intermediate", "Wet")[rank(grp_rain)]
mega_env <- do.call(rbind, lapply(sort(unique(env_group)), function(k) {
  envs <- names(env_group)[env_group == k]
  m <- rowMeans(Y[, envs, drop = FALSE]); top <- order(-m)[1:3]
  data.frame(mega_environment = grp_label[k], n_env = length(envs),
             environments = paste(envs, collapse = ", "),
             mean_rainfall_mm = round(grp_rain[k]),
             best_hybrid = names(m)[top[1]], best_yield = round(m[top[1]], 2),
             runners_up = paste(names(m)[top[2:3]], collapse = ", "))
}))
mega_env <- mega_env[order(-mega_env$mean_rainfall_mm), ]
cat("\nMega-environments (FA genetic-correlation clusters) and their best hybrids:\n")
print(mega_env, row.names = FALSE)
save_csv(mega_env, "mega_environments.csv")
save_csv(data.frame(environment = rownames(gen_cor), round(gen_cor, 3), check.names = FALSE),
         "fa_genetic_correlations.csv")

# Stability table, ranked by WAASY
stab <- stab[order(-stab$WAASY), ]
stab$rank_WAASY <- seq_len(g)
stab_out <- data.frame(stab[, c("rank_WAASY", "hybrid")], round(stab[, c("mean_yield", "BLUP", "FW_slope",
  "ER_deviation_S2d", "ecovalence_pct", "ASV", "WAAS", "WAASY", "FA_overall_performance", "FA_stability_RMSD")], 3))
cat("\nStability ranking (top 10 by WAASY):\n"); print(head(stab_out, 10), row.names = FALSE)
save_csv(stab_out, "stability_statistics.csv")

# -----------------------------------------------------------------------------
# 8. What drives the G x E? Correlate environment scores with covariates
# -----------------------------------------------------------------------------
cov_links <- data.frame(
  axis = c("AMMI IPCA1", "AMMI IPCA2", "FA loading 2"),
  r_rainfall = round(c(cor(e_scores[, 1], env_info$rainfall_mm), cor(e_scores[, 2], env_info$rainfall_mm),
                       cor(L[, 2], env_info$rainfall_mm)), 3),
  r_disease_pressure = round(c(cor(e_scores[, 1], env_info$disease_pressure),
                               cor(e_scores[, 2], env_info$disease_pressure),
                               cor(L[, 2], env_info$disease_pressure)), 3))
cat("\nCorrelation of interaction axes with environmental covariates:\n"); print(cov_links, row.names = FALSE)
save_csv(cov_links, "gxe_covariate_correlations.csv")

# -----------------------------------------------------------------------------
# 9. Figures
# -----------------------------------------------------------------------------
env_df <- data.frame(environment = colnames(Y), mean = colMeans(Y), IPCA1 = e_scores[, 1],
                     IPCA2 = e_scores[, 2], region = env_info$region)
hyb_df <- data.frame(hybrid = rownames(Y), mean = rowMeans(Y), IPCA1 = g_scores[, 1], IPCA2 = g_scores[, 2])
reg_cols <- c(East = "#1B7837", Central = "#E08214", West = "#B2182B")

# 9a. AMMI1 biplot: mean yield vs IPCA1
p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = grand, colour = "grey60", linetype = "dashed") +
  geom_text(data = hyb_df, aes(mean, IPCA1, label = hybrid), size = 3, colour = "#2166AC") +
  geom_point(data = env_df, aes(mean, IPCA1, colour = region), size = 3, shape = 17) +
  geom_text(data = env_df, aes(mean, IPCA1, label = environment, colour = region), size = 3, vjust = -0.9,
            show.legend = FALSE) +
  scale_colour_manual(values = reg_cols) +
  labs(x = "Mean grain yield (t/ha)", y = sprintf("IPCA1 (%.1f%% of GxE)", ammi_test$percent_of_GxE[1]),
       colour = "Region", title = "AMMI1 biplot", subtitle = "Blue = hybrids, triangles = environments")
ggsave("figures/ammi1_biplot.png", p, width = 8, height = 6, dpi = 150)

# 9b. AMMI2 biplot: IPCA1 vs IPCA2
p <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_segment(data = env_df, aes(0, 0, xend = IPCA1, yend = IPCA2, colour = region),
               arrow = arrow(length = unit(0.15, "cm"))) +
  geom_text(data = env_df, aes(IPCA1, IPCA2, label = environment, colour = region), size = 3, vjust = -0.6,
            show.legend = FALSE) +
  geom_text(data = hyb_df, aes(IPCA1, IPCA2, label = hybrid), size = 3, colour = "#2166AC") +
  scale_colour_manual(values = reg_cols) + coord_equal() +
  labs(x = sprintf("IPCA1 (%.1f%%)", ammi_test$percent_of_GxE[1]),
       y = sprintf("IPCA2 (%.1f%%)", ammi_test$percent_of_GxE[2]), colour = "Region",
       title = "AMMI2 biplot", subtitle = "Hybrids near the origin are stable; hybrids point toward the environments they suit")
ggsave("figures/ammi2_biplot.png", p, width = 8, height = 7, dpi = 150)

# 9c. GGE which-won-where
hull <- chull(G2); hull_pts <- G2[c(hull, hull[1]), ]
rays <- do.call(rbind, lapply(seq_along(hull), function(i) {
  a <- G2[hull[i], ]; b <- G2[hull[if (i == length(hull)) 1 else i + 1], ]
  nvec <- c(-(b - a)[2], (b - a)[1]); if (sum(nvec * a) < 0) nvec <- -nvec
  nvec <- nvec / sqrt(sum(nvec^2)) * max(abs(rbind(G2, E2))) * 1.3
  data.frame(x = 0, y = 0, xend = nvec[1], yend = nvec[2])
}))
gge_h <- data.frame(hybrid = rownames(G2), PC1 = G2[, 1], PC2 = G2[, 2], vertex = seq_len(g) %in% hull)
gge_e <- data.frame(environment = rownames(E2), PC1 = E2[, 1], PC2 = E2[, 2], region = env_info$region)
lim <- max(abs(rbind(G2, E2))) * 1.15
p <- ggplot() +
  geom_segment(data = rays, aes(x, y, xend = xend, yend = yend), linetype = "dashed", colour = "grey40") +
  geom_path(data = data.frame(hull_pts), aes(X1, X2), colour = "grey30") +
  geom_text(data = gge_h, aes(PC1, PC2, label = hybrid, fontface = ifelse(vertex, "bold", "plain")),
            size = 3, colour = "#2166AC") +
  geom_point(data = gge_e, aes(PC1, PC2, colour = region), shape = 17, size = 3) +
  geom_text(data = gge_e, aes(PC1, PC2, label = environment, colour = region), size = 3, vjust = -0.9,
            show.legend = FALSE) +
  scale_colour_manual(values = reg_cols) + coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = sprintf("PC1 (%.1f%%)", gge_pct[1]), y = sprintf("PC2 (%.1f%%)", gge_pct[2]), colour = "Region",
       title = "GGE biplot: which won where",
       subtitle = "Hybrids at polygon corners (bold) win in the environments that fall in their sector")
ggsave("figures/gge_which_won_where.png", p, width = 8, height = 8, dpi = 150)

# 9d. Mean yield vs WAAS (quadrants)
p <- ggplot(stab, aes(WAAS, mean_yield, label = hybrid)) +
  annotate("rect", xmin = -Inf, xmax = mean(stab$WAAS), ymin = grand, ymax = Inf, fill = "#1B7837", alpha = 0.08) +
  geom_vline(xintercept = mean(stab$WAAS), linetype = "dashed") + geom_hline(yintercept = grand, linetype = "dashed") +
  geom_point(colour = "#2166AC", size = 2) + geom_text(vjust = -0.7, size = 3) +
  labs(x = "WAAS (lower = more stable)", y = "Mean grain yield (t/ha)",
       title = "Yield and stability together",
       subtitle = "Shaded quadrant: above-average yield AND above-average stability")
ggsave("figures/mean_vs_waas.png", p, width = 7.5, height = 6, dpi = 150)

# 9e. Finlay-Wilkinson regression lines for contrasting hybrids
# most responsive, least responsive, top WAASY hybrid, and the remaining hybrid with slope closest to 1
pick <- unique(c(stab$hybrid[which.max(stab$FW_slope)], stab$hybrid[which.min(stab$FW_slope)], stab$hybrid[1]))
rest <- stab[!stab$hybrid %in% pick, ]
pick <- c(pick, rest$hybrid[which.min(abs(rest$FW_slope - 1))])
fw_df <- data.frame(hybrid = rep(rownames(Y), e), env_index = rep(env_index, each = g),
                    env_mean = rep(colMeans(Y), each = g), yield = as.vector(Y))
fw_df$group <- ifelse(fw_df$hybrid %in% pick, fw_df$hybrid, "Other")
p <- ggplot(fw_df, aes(env_mean, yield, group = hybrid, colour = group)) +
  geom_smooth(data = subset(fw_df, group == "Other"), method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4) +
  geom_smooth(data = subset(fw_df, group != "Other"), method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.2) +
  geom_point(data = subset(fw_df, group != "Other"), size = 1.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  scale_colour_manual(values = c(setNames(c("#B2182B", "#E08214", "#1B7837", "#762A83"), unique(pick)), Other = "grey80"),
                      breaks = unique(pick)) +
  labs(x = "Environment mean yield (t/ha)", y = "Hybrid yield (t/ha)", colour = NULL,
       title = "Finlay-Wilkinson regression",
       subtitle = "Slope > 1: responsive to good environments; slope < 1: holds yield in poor ones")
ggsave("figures/finlay_wilkinson.png", p, width = 7.5, height = 5.5, dpi = 150)

# 9f. FA genetic correlations between environments
ord <- hclust(as.dist(1 - gen_cor))$order
cl <- as.data.frame(as.table(gen_cor[ord, ord]))
p <- ggplot(cl, aes(Var1, Var2, fill = Freq)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", Freq)), size = 2.6) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC", limits = c(-1, 1), name = "r") +
  labs(x = NULL, y = NULL, title = "Genetic correlations between environments (FA2 model)",
       subtitle = "Low or negative correlations = strong crossover G x E") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figures/fa_genetic_correlations.png", p, width = 8, height = 7, dpi = 150)

# 9g. FAST: overall performance vs stability
p <- ggplot(stab, aes(FA_stability_RMSD, FA_overall_performance, label = hybrid)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(colour = "#2166AC", size = 2) + geom_text(vjust = -0.7, size = 3) +
  labs(x = "Stability: RMSD from factor-1 response (lower = more stable)",
       y = "Overall performance (factor 1)", title = "FAST selection tool (Smith & Cullis 2018)",
       subtitle = "Ideal hybrids: top-left (high performance, low RMSD)")
ggsave("figures/fa_fast_selection.png", p, width = 7.5, height = 6, dpi = 150)

cat("\nDone. Tables are in results/ and figures are in figures/.\n")
