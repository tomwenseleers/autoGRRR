# Evaluating projected Bunea-She-Wegkamp & Gordon canonical axis penalties
# Example: q_eff = 15 environmental predictors, p = 40 response species
strengths <- c(80, 150, 350, 900)

# 1. Prediction-risk penalties across squared Fisher strengths
grda_component_price(predictors = 15, responses = 40, strength = strengths,
                     ic = "prediction")

# 2. Analytic support-detection penalty accounting for finite residual scale_df
grda_component_price(predictors = 15, responses = 40, strength = 350,
                     ic = "support", alpha = 0.05, scale_df = 200)

# 3. Finite-sample bidiagonal Wishart calibration vs sparse predictor Kraft code
wt <- grda_wishart_threshold(m = 15L, l = 40L, alpha = 0.05, draws = 199L,
                             seed = 1L, ncores = 1L)
grda_component_price(predictors = 15, responses = 40, strength = 350,
                     ic = "support", wishart_threshold = wt$threshold)

# Kraft combinatorial code for selecting 4 active predictors out of 100
code_sp <- log(100) + lchoose(100, 4)
grda_component_price(predictors = 4, responses = 40, strength = 350,
                     ic = "support", code = code_sp, alpha = 0.05)
