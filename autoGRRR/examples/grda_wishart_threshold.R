# Finite-sample bidiagonal white-Wishart cutoffs for canonical axis detection
# Known-variance white-Wishart upper 5% cutoff for m = 12 predictors, l = 30 species
wt_known <- grda_wishart_threshold(m = 12L, l = 30L, alpha = 0.05,
                                   draws = 199L, seed = 42L, ncores = 1L)

# Studentised cutoff when error variance is estimated on scale_df = 150 residual df
wt_est <- grda_wishart_threshold(m = 12L, l = 30L, alpha = 0.05,
                                 draws = 199L, seed = 42L, ncores = 1L,
                                 scale_df = 150)

# Compare against the asymptotic Marchenko-Pastur upper edge (sqrt(m) + sqrt(l))^2
mp_edge <- (sqrt(12) + sqrt(30))^2
c(mp_edge = round(mp_edge, 2),
  median_known = round(wt_known$edge, 2),
  cutoff_known = round(wt_known$threshold, 2),
  cutoff_est_scale = round(wt_est$threshold, 2))
