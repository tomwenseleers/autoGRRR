# Generate all 4 publication-grade figures (PDF + 300-dpi PNG) for Biometrics & pkgdown
library(ggplot2)
library(gridExtra)
library(grid)

res_dir <- "C:/Users/bherr/Documents/Github/bestrankGRDA/benchmarks/results"
out_dirs <- c(
  "C:/Users/bherr/Documents/Github/bestrankGRDA/bestrankGRDA-paper/source/figures",
  "C:/Users/bherr/Documents/Github/bestrankGRDA/bestrankGRDA/vignettes/figures",
  "C:/Users/bherr/Documents/Github/bestrankGRDA/bestrankGRDA/man/figures"
)
for (d in out_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(plot_obj, stem, w, h) {
  for (d in out_dirs) {
    ggsave(file.path(d, paste0(stem, ".png")), plot_obj, width = w, height = h, dpi = 300, bg = "white")
    if (grepl("paper", d)) {
      ggsave(file.path(d, paste0(stem, ".pdf")), plot_obj, width = w, height = h, device = cairo_pdf, bg = "white")
    }
  }
}

# Shared publication theme (matching bestrankGMF & bestrankGTF)
col_navy   <- "#0b1d2e"
col_teal   <- "#00798c"
col_amber  <- "#e07a5f"
col_green  <- "#2a9d8f"
col_red    <- "#c14953"
col_slate  <- "#5c7080"
col_purple <- "#6c5ce7"

theme_pub <- function(base_size = 9.5) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", colour = col_navy, size = base_size + 0.8, margin = margin(b = 4)),
      plot.subtitle = element_text(colour = col_slate, size = base_size - 0.9, margin = margin(b = 6)),
      axis.title = element_text(colour = col_navy, face = "bold", size = base_size - 0.3),
      axis.text = element_text(colour = "#243b4a", size = base_size - 0.8),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e8eff3", linewidth = 0.4),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.3, colour = col_navy),
      legend.position = "bottom",
      legend.key.width = unit(1.0, "lines"),
      legend.margin = margin(t = 2, b = 0),
      plot.margin = margin(6, 10, 6, 6)
    )
}

# ==============================================================================
# FIGURE 1: Simulation Calibration (SNR sweep, Test MSE, High-dim q > n Sparse)
# ==============================================================================
d1a <- read.csv(file.path(res_dir, "sim_snr_sweep.csv"))
lbl_map <- c(
  "GRDA prediction"        = "GRDA pred.",
  "GRDA support (Wishart)" = "GRDA Wishart",
  "GRDA support (an.)"     = "GRDA sup. (an.)",
  "vegan::rda + anova"     = "vegan::rda",
  "pls::plsr (5-fold CV)"  = "pls::plsr (CV)",
  "GRDA BIC"               = "GRDA BIC"
)
d1a$method <- factor(lbl_map[d1a$method], levels = unname(lbl_map))
pal_1a <- c(
  "GRDA pred."      = col_teal,
  "GRDA Wishart"    = col_green,
  "GRDA sup. (an.)" = col_purple,
  "vegan::rda"      = col_amber,
  "pls::plsr (CV)"  = col_red,
  "GRDA BIC"        = col_slate
)
lty_1a <- c(
  "GRDA pred."      = "solid",
  "GRDA Wishart"    = "solid",
  "GRDA sup. (an.)" = "dashed",
  "vegan::rda"      = "dotdash",
  "pls::plsr (CV)"  = "dotted",
  "GRDA BIC"        = "longdash"
)

speed_1a <- mean(d1a$time_s[d1a$method == "vegan::rda"]) / mean(pmax(d1a$time_s[d1a$method == "GRDA Wishart"], 1e-4))
speed_1a_lbl <- if (speed_1a >= 100) ">100x faster" else sprintf("~%.0fx faster", speed_1a)
p1a <- ggplot(d1a, aes(x = s0, y = 100 * exact, colour = method, linetype = method, shape = method)) +
  geom_vline(xintercept = 1.0, linetype = "dotted", colour = "#94a7b3", linewidth = 0.5) +
  annotate("text", x = 1.04, y = 12, label = "MP edge", hjust = 0, size = 2.6, colour = col_slate) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = pal_1a) +
  scale_linetype_manual(values = lty_1a) +
  scale_shape_manual(values = c(16, 17, 15, 18, 4, 3)) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25)) +
  labs(title = "(a) Exact Rank Recovery (k = 3; s0 = 0 Null)",
       subtitle = sprintf("Wishart matches vegan (%s); pls overfits at high SNR", speed_1a_lbl),
       x = expression("Signal strength " * s[0]), y = "Exact rank recovery (%)") +
  theme_pub() +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

p1b <- ggplot(subset(d1a, s0 > 0), aes(x = s0, y = test_mse, colour = method, linetype = method, shape = method)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.0) +
  scale_colour_manual(values = pal_1a) +
  scale_linetype_manual(values = lty_1a) +
  scale_shape_manual(values = c(16, 17, 15, 18, 4, 3)) +
  scale_y_continuous(limits = c(0.03, 0.17)) +
  labs(title = "(b) Held-Out Test Prediction MSE",
       subtitle = "GRDA prediction (shrunk) achieves lowest risk at every SNR",
       x = expression("Signal strength " * s[0]), y = "Mean squared prediction error") +
  theme_pub() +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

d1c <- read.csv(file.path(res_dir, "sim_qgt_n_sparse.csv"))
d1c$method <- factor(d1c$method, levels = c(
  "bestrankGRDA (sparse X)", "mixOmics::spls (oracle k=3)",
  "bestrankGRDA (dense)", "pls::plsr (5-fold CV)"
))
pal_1c <- c(
  "bestrankGRDA (sparse X)"     = col_teal,
  "mixOmics::spls (oracle k=3)" = col_amber,
  "bestrankGRDA (dense)"        = col_slate,
  "pls::plsr (5-fold CV)"       = col_red
)
d1c_top <- subset(d1c, method == "bestrankGRDA (sparse X)")
d1c_top$x_pos <- as.numeric(factor(d1c_top$amp)) - 0.292
p1c <- ggplot(d1c, aes(x = factor(amp), y = test_r2, fill = method)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, colour = "white", linewidth = 0.25) +
  geom_text(data = d1c_top, aes(x = x_pos, y = test_r2, label = sprintf("%.3f", test_r2)),
            inherit.aes = FALSE, vjust = -0.35, size = 2.5, fontface = "bold", colour = col_navy) +
  scale_fill_manual(values = pal_1c) +
  scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
  labs(title = "(c) High-Dim. Sparse GRDA (q = 200 > n = 100)",
       subtitle = "100% exact rank & F1 = 0.96-0.99 vs oracle-rank sPLS",
       x = "True loading amplitude", y = expression("Held-out signal " * R^2)) +
  theme_pub() +
  guides(fill = guide_legend(nrow = 2))

fig1 <- arrangeGrob(p1a, p1b, p1c, ncol = 3, widths = c(1.05, 1.05, 1.0))
save_fig(fig1, "fig1_simulation_calibration", 12.6, 4.35)

# ==============================================================================
# FIGURE 2: Real Ecology & Microbiome (Mites Triplot, Fungi AUC/Speed, Arctic 16S)
# ==============================================================================
mite_obj <- readRDS(file.path(res_dir, "eco_mite_obj.rds"))
fm <- mite_obj$fit_mite
df_mite_sites <- data.frame(
  Axis1 = fm$F[, 1], Axis2 = fm$F[, 2],
  WatrCont = mite_obj$mite.env$WatrCont,
  Topo = mite_obj$mite.env$Topo
)
# Project key environmental predictors (correlation with canonical axes)
env_mat <- scale(cbind(
  WatrCont = mite_obj$mite.env$WatrCont,
  SubsDens = mite_obj$mite.env$SubsDens,
  Hummock  = as.numeric(mite_obj$mite.env$Topo == "Hummock"),
  DenseShrub = as.numeric(mite_obj$mite.env$Shrub == "Many")
))
env_cor <- cor(env_mat, fm$F[, 1:2])
rad_m <- 0.85 * max(abs(c(df_mite_sites$Axis1, df_mite_sites$Axis2)))
df_env_arr <- data.frame(
  x = env_cor[, 1] * rad_m, y = env_cor[, 2] * rad_m,
  lx = env_cor[, 1] * rad_m * c(1.18, 1.12, 1.18, 1.35),
  ly = env_cor[, 2] * rad_m * c(1.18, 1.12, 1.18, 1.35) + c(0.02, 0.02, -0.02, -0.045),
  label = c("Water", "SubsDens", "Hummock", "DenseShrub")
)
# Top 5 species by loading norm
v_norm <- sqrt(rowSums(fm$V[, 1:2]^2))
top_sp <- order(v_norm, decreasing = TRUE)[1:5]
sp_sc <- rad_m * 0.72 / max(abs(fm$V[top_sp, 1:2]))
df_sp_pts <- data.frame(
  x = fm$V[top_sp, 1] * sp_sc, y = fm$V[top_sp, 2] * sp_sc,
  label = colnames(mite_obj$Y_mite)[top_sp]
)

p2a <- ggplot(df_mite_sites, aes(x = Axis1, y = Axis2)) +
  geom_hline(yintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  geom_point(aes(colour = WatrCont, shape = Topo), size = 2.3, alpha = 0.88) +
  geom_segment(data = df_env_arr, aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               colour = col_navy, linewidth = 0.7) +
  geom_text(data = df_env_arr, aes(x = lx, y = ly, label = label),
            colour = col_navy, fontface = "bold", size = 2.55) +
  geom_point(data = df_sp_pts, aes(x = x, y = y), colour = col_amber, shape = 4, size = 2.2, stroke = 0.9) +
  geom_text(data = df_sp_pts, aes(x = x, y = y, label = label), colour = col_amber,
            size = 2.3, vjust = -0.6, fontface = "italic") +
  coord_cartesian(xlim = c(-0.34, 0.30)) +
  scale_colour_gradient(low = "#f4a261", high = "#005f73", name = "Water") +
  labs(title = "(a) Oribatid Mites: Partial NB2 Triplot",
       subtitle = sprintf("70 x 35 counts conditioned on 4 spatial PCNMs (k = 3, %.2f s)",
                          read.csv(file.path(res_dir, "eco_mite.csv"))$fit_time_s[2]),
       x = "Partial NB2 Canonical Axis 1", y = "Partial NB2 Canonical Axis 2") +
  theme_pub() +
  theme(legend.title = element_text(size = 7.8, colour = col_navy, face = "bold"),
        legend.key.height = unit(0.45, "lines"))

# Panel 2b: Fungi 1666 x 166 binary (AUC + Runtime + LogLoss comparison)
d2b <- read.csv(file.path(res_dir, "eco_fungi.csv"))
d2b$short <- factor(c("GRDA\nBernoulli\n(auto k=6)", "GRDA\nSparse Gauss.\n(auto k=11)", "gllvm EVA\nBinomial\n(fixed k=3)"),
                    levels = c("GRDA\nBernoulli\n(auto k=6)", "GRDA\nSparse Gauss.\n(auto k=11)", "gllvm EVA\nBinomial\n(fixed k=3)"))
d2b$lbl <- sprintf("AUC %.3f\nLL %.4f\n%s", d2b$test_auc, d2b$test_logloss,
                   ifelse(d2b$fit_time_s < 0.005, "<0.01s",
                          ifelse(d2b$fit_time_s < 1, sprintf("%.2fs", d2b$fit_time_s), sprintf("%.1fs", d2b$fit_time_s))))
p2b <- ggplot(d2b, aes(x = short, y = test_auc, fill = short)) +
  geom_col(width = 0.58, colour = "white") +
  geom_text(aes(label = lbl), vjust = -0.25, size = 2.55, colour = col_navy, fontface = "bold", lineheight = 0.95) +
  scale_fill_manual(values = c(col_teal, col_green, col_amber)) +
  coord_cartesian(ylim = c(0.84, 0.922)) +
  labs(title = "(b) Wood-Decaying Fungi (276,556 Cells)",
       subtitle = sprintf("%.1fx faster than fixed-rank gllvm, higher AUC & lower log-loss",
                          d2b$fit_time_s[3] / d2b$fit_time_s[1]),
       x = NULL, y = "Held-out Test ROC AUC") +
  theme_pub() +
  theme(legend.position = "none")

# Panel 2c: Arctic Soil 16S Microbiome (56 x 985 sparse OTUs)
mic_obj <- readRDS(file.path(res_dir, "eco_microbiome_obj.rds"))
fmic <- mic_obj$fit_mic_nb
df_mic <- data.frame(
  Axis1 = fmic$F[, 1], Axis2 = fmic$F[, 2],
  Region = mic_obj$X_meta$Region,
  pH = mic_obj$X_meta$pH
)
soil_cor <- cor(scale(mic_obj$X_meta[, c("pH", "SOM", "Phosp")]), fmic$F[, 1:2])
rad_mic <- 0.85 * max(abs(c(df_mic$Axis1, df_mic$Axis2)))
df_soil_arr <- data.frame(
  x = soil_cor[, 1] * rad_mic, y = soil_cor[, 2] * rad_mic,
  label = c("pH", "SOM", "Phosp")
)
p2c <- ggplot(df_mic, aes(x = Axis1, y = Axis2)) +
  geom_hline(yintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  geom_point(aes(colour = Region, size = pH), alpha = 0.88) +
  geom_segment(data = df_soil_arr, aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
               colour = col_navy, linewidth = 0.7) +
  geom_text(data = df_soil_arr, aes(x = x * c(1.22, 1.35, 1.28), y = y * c(1.22, 1.35, 1.28) + c(-0.01, 0.015, 0.01), label = label),
            colour = col_navy, fontface = "bold", size = 2.7) +
  scale_colour_manual(values = c("Aus" = col_amber, "Kil" = col_teal, "NyA" = col_purple)) +
  scale_size_continuous(range = c(1.6, 4.0), guide = "none") +
  labs(title = "(c) Arctic Soil 16S (56 x 985 Sparse OTUs)",
       subtitle = "NB2 + library offset (k = 4); point size = soil pH",
       x = "NB2 Canonical Axis 1", y = "NB2 Canonical Axis 2") +
  theme_pub()

fig2 <- arrangeGrob(p2a, p2b, p2c, ncol = 3, widths = c(1.08, 0.92, 1.0))
save_fig(fig2, "fig2_ecology_microbiome", 12.6, 4.35)

# ==============================================================================
# FIGURE 3: Real Multi-Omics Genomics (TCGA Breast Cancer) + 9-Family EDF Grid
# ==============================================================================
tcga_obj <- readRDS(file.path(res_dir, "genomics_tcga_obj.rds"))
df_tcga_pts <- data.frame(
  Axis1 = tcga_obj$F_te[, 1], Axis2 = tcga_obj$F_te[, 2],
  Subtype = tcga_obj$sub_te
)
p3a <- ggplot(df_tcga_pts, aes(x = Axis1, y = Axis2, colour = Subtype, shape = Subtype)) +
  geom_hline(yintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "#d5e0e6", linewidth = 0.4) +
  stat_ellipse(level = 0.75, linewidth = 0.55, linetype = "dashed", show.legend = FALSE) +
  geom_point(size = 2.5, alpha = 0.9) +
  scale_colour_manual(values = c("Basal" = col_red, "Her2" = col_amber, "LumA" = col_teal)) +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(title = "(a) TCGA Breast Cancer (70 Held-Out Patients)",
       subtitle = "184 miRNAs -> 200 mRNAs (q > n); unseen subtypes",
       x = "Sparse GRDA Canonical Axis 1", y = "Sparse GRDA Canonical Axis 2") +
  theme_pub()

d3b <- read.csv(file.path(res_dir, "genomics_tcga.csv"))
d3b$short <- factor(c("GRDA\n(sparse X)", "GRDA\n(bi-sparse)", "mixOmics\nsPLS", "pls::plsr\n(5-fold CV)"),
                    levels = c("GRDA\n(sparse X)", "GRDA\n(bi-sparse)", "mixOmics\nsPLS", "pls::plsr\n(5-fold CV)"))
d3b_long <- rbind(
  data.frame(short = d3b$short, Metric = "Held-out mRNA R2", Value = d3b$test_mrna_r2),
  data.frame(short = d3b$short, Metric = "Subtype 5-NN Acc. (/3)", Value = d3b$test_subtype_5nn / 3)
)
p3b <- ggplot(d3b, aes(x = short, y = test_mrna_r2, fill = short)) +
  geom_col(width = 0.62, colour = "white") +
  geom_text(aes(label = sprintf("R2 %.3f\n5-NN %.1f%%", test_mrna_r2, 100 * test_subtype_5nn)),
            vjust = -0.25, size = 2.45, fontface = "bold", colour = col_navy, lineheight = 0.95) +
  scale_fill_manual(values = c(col_teal, col_green, col_amber, col_slate)) +
  coord_cartesian(ylim = c(0, 0.305)) +
  labs(title = "(b) TCGA Test mRNA R2 & Subtype 5-NN",
       subtitle = sprintf("Highest test R2 (%.3f) & bi-sparse 5-NN (%.1f%%) in %.1f s",
                          d3b$test_mrna_r2[1], 100 * d3b$test_subtype_5nn[2], d3b$time_s[1]),
       x = NULL, y = expression("Independent test mRNA " * R^2)) +
  theme_pub() +
  theme(legend.position = "none")

d1b <- read.csv(file.path(res_dir, "sim_edf_grid.csv"))
d1b$family_label <- factor(d1b$family_label, levels = rev(d1b$family_label))
p3c <- ggplot(d1b, aes(x = 100 * sig_exact, y = family_label)) +
  geom_col(fill = col_teal, width = 0.66, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.0f%% (R2=%.3f)", 100 * sig_exact, mean_r2)),
            hjust = 1.05, colour = "white", fontface = "bold", size = 2.45) +
  scale_x_continuous(limits = c(0, 104), breaks = seq(0, 100, 25)) +
  labs(title = "(c) 9 Exponential-Family Models (162 Matrices)",
       subtitle = "54/54 (100%) nulls & 107/108 (99.1%) signals",
       x = "Exact signal rank recovery (%)", y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_text(size = 7.6, colour = col_navy))

fig3 <- arrangeGrob(p3a, p3b, p3c, ncol = 3, widths = c(1.0, 0.95, 1.15))
save_fig(fig3, "fig3_genomics_and_edf", 12.6, 4.35)

# ==============================================================================
# FIGURE 4: Matrix-Free Sparse dgCMatrix Scaling & Deterministic OpenMP Speedup
# ==============================================================================
d4a <- read.csv(file.path(res_dir, "sparse_scaling.csv"))
d4a_long <- rbind(
  data.frame(cells_M = d4a$cells_M, time_s = pmax(0.005, d4a$time_cov_s),
             Method = "GRDA Sparse Partial Cov. RDA (0.5% nnz)"),
  data.frame(cells_M = d4a$cells_M, time_s = pmax(0.005, d4a$time_cor_s),
             Method = "GRDA Sparse Partial Corr. RDA (scale_Y)")
)
v_pt <- data.frame(cells_M = d4a$cells_M[1], time_s = d4a$vegan_dense_s[1],
                   Method = "vegan::rda (dense matrix)")

p4a <- ggplot(d4a_long, aes(x = cells_M, y = time_s, colour = Method, shape = Method)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  geom_point(data = v_pt, aes(x = cells_M, y = time_s), colour = col_red, shape = 17, size = 3.2) +
  annotate("text", x = 2.5, y = 1.45,
           label = sprintf("vegan::rda dense\n(%.2f s at 2M cells)", d4a$vegan_dense_s[1]),
           hjust = 0, size = 2.55, colour = col_red, fontface = "bold", lineheight = 0.95) +
  annotate("text", x = 480, y = 0.0085,
           label = sprintf("50,000 x 10,000 (500M cells)\n30 MB sparse vs 4 GB dense\n%.2f s cov. / %.2f s corr. (k = 3)",
                           d4a$time_cov_s[4], d4a$time_cor_s[4]),
           hjust = 1, size = 2.55, colour = col_navy, fontface = "bold", lineheight = 1.05) +
  scale_x_log10(breaks = c(2, 20, 125, 500), labels = c("2M", "20M", "125M", "500M")) +
  scale_y_log10(breaks = c(0.01, 0.1, 1.0), labels = c("0.01 s", "0.1 s", "1.0 s")) +
  scale_colour_manual(values = c(col_teal, col_amber)) +
  labs(title = "(a) Matrix-Free Sparse dgCMatrix Scaling",
       subtitle = "Zero densification up to 500M cells (>100x faster than vegan at 2M)",
       x = "Response matrix cells (n x p, log scale)", y = "Wall-clock runtime (s, log scale)") +
  theme_pub() +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

d4b <- read.csv(file.path(res_dir, "openmp_scaling.csv"))
d4b_8 <- subset(d4b, ncores == 8L)
d4b_8 <- d4b_8[order(d4b_8$speedup, decreasing = TRUE), ]
d4b_8$y_lbl <- c(4.65, 4.18, 3.65)
p4b <- ggplot(d4b, aes(x = ncores, y = speedup, colour = task, shape = task)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#94a7b3", linewidth = 0.55) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.6) +
  geom_text(data = d4b_8,
            aes(x = 8.15, y = y_lbl, label = sprintf("%.2fx (%.1fs)", speedup, time_s), colour = task),
            hjust = 0, size = 2.55, fontface = "bold", show.legend = FALSE) +
  scale_x_continuous(breaks = c(1, 2, 4, 8), limits = c(0.9, 9.7)) +
  scale_y_continuous(limits = c(0.8, 5.2), breaks = 1:5) +
  scale_colour_manual(values = c(col_amber, col_green, col_teal)) +
  labs(title = "(b) Bit-for-Bit Deterministic OpenMP Speedup",
       subtitle = "400 x 150 EDF GRDA (exact k = 3 identical across 1-8 threads)",
       x = "OpenMP threads (ncores)", y = "Wall-clock speedup vs 1 thread") +
  theme_pub() +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

fig4 <- arrangeGrob(p4a, p4b, ncol = 2)
save_fig(fig4, "fig4_sparse_and_openmp_scaling", 10.6, 4.3)

cat("Saved all 4 figures (PDF + 300-dpi PNG) to paper, vignettes, and man/figures.\n")
