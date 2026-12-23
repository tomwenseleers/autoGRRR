// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
#include <random>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct GRDAModel {
  // 0 Gaussian, 1 Poisson, 2 binomial, 3 Gamma, 4 IG, 5 NB2.
  int family, link;
  double lo, hi;
  explicit GRDAModel(Rcpp::NumericVector cfg)
      : family(static_cast<int>(cfg[0])),
        link(static_cast<int>(cfg[1])),
        lo(cfg[2]),
        hi(cfg[3]) {}

  inline double mean(double e, double& d) const {
    double a = 0., m = 0.;
    switch (link) {
      case 0: d = 1.; return e;
      case 1: d = std::exp(e); return d;
      case 2: d = -1. / (e * e); return 1. / e;
      case 3: d = 2. * e; return e * e;
      case 4:
        a = std::exp(-std::abs(e));
        d = a / ((1. + a) * (1. + a));
        return e >= 0. ? 1. / (1. + a) : a / (1. + a);
      case 5:
        d = std::exp(-0.5 * e * e) * 0.39894228040143267794;
        return 0.5 * std::erfc(-e * 0.70710678118654752440);
      case 6:
        a = std::exp(e);
        d = a * std::exp(-a);
        return -std::expm1(-a);
      case 7:
        d = 1. / (M_PI * (1. + e * e));
        return 0.5 + std::atan(e) / M_PI;
      default:
        m = 1. / std::sqrt(e);
        d = -m / (2. * e);
        return m;
    }
  }

  inline double var(double m, double theta) const {
    switch (family) {
      case 0: return 1.;
      case 1: return m;
      case 2: return m * (1. - m);
      case 3: return m * m;
      case 4: return m * m * m;
      default: return m * (1. + m / theta);
    }
  }

  inline double dev(double y, double m, double theta) const {
    double z = y - m;
    switch (family) {
      case 0: return z * z;
      case 1: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - z);
      case 2: return -2. * ((y > 0. ? y * std::log(m) : 0.) + (y < 1. ? (1. - y) * std::log1p(-m) : 0.));
      case 3: return 2. * (z / m - std::log(y / m));
      case 4: return z * z / (y * m * m);
      default: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - (y + theta) * std::log1p(z / (m + theta)));
    }
  }

  inline bool valid(double e) const {
    return std::isfinite(e) && e >= lo && e <= hi && !(link == 2 && std::abs(e) < 1e-12);
  }
};

}  // namespace

// Cyclic OpenMP C++17 Fisher/Newton scoring sweep for Generalised Redundancy
// Analysis / GLM Reduced-Rank Regression:
//   eta = offset + 1 * alpha^T + beta_row * 1^T + W_cond * Gamma^T + (X * C) * V^T
// Supports per-column dispersion phi_vec and per-column NB2 size theta_vec,
// missing response cells (w == 0), row and column intercepts (including exact
// one-step Poisson-log row profiling for Baker's Poisson-Multinomial equivalence),
// nonnegativity on C and/or V, entrywise L0 sparsity prices on C and/or V,
// O(np + nq) exact Gaussian predictor updates, and bit-for-bit deterministic
// OpenMP parallelism.
// [[Rcpp::export]]
Rcpp::List grda_sweep_cpp(
    Rcpp::NumericMatrix y,
    Rcpp::NumericMatrix w,
    Rcpp::NumericMatrix eta0,
    Rcpp::NumericMatrix X,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix V0,
    Rcpp::NumericMatrix F0,
    Rcpp::NumericVector alpha0,
    Rcpp::NumericVector beta_row0,
    Rcpp::NumericMatrix W_cond,
    Rcpp::NumericMatrix Gamma0,
    Rcpp::NumericVector cfg,
    Rcpp::NumericVector phi_vec,
    Rcpp::NumericVector theta_vec,
    Rcpp::NumericVector prices,
    bool fit_intercept,
    bool fit_row_intercept,
    bool nn_c,
    bool nn_v,
    Rcpp::NumericVector ridge_vec,
    int cycles,
    int side = 0,
    int ncores = 1) {

  GRDAModel M(cfg);
  const int n = y.nrow(), p = y.ncol(), q = X.ncol();
  const int k = C0.ncol(), r = W_cond.ncol();
  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (static_cast<long long>(n) * p >= 2048LL);
  const bool gauss_exact = (M.family == 0 && M.link == 0 && !std::isfinite(M.lo) && !std::isfinite(M.hi));
  const bool logcurv_family = (M.family == 1 && M.link == 1) ||
                              (M.family == 2 && M.link == 4) ||
                              (M.family == 5 && M.link == 1) ||
                              (M.family == 3 && M.link == 1);

  Rcpp::NumericMatrix eta = Rcpp::clone(eta0);
  Rcpp::NumericMatrix C = Rcpp::clone(C0);
  Rcpp::NumericMatrix V = Rcpp::clone(V0);
  Rcpp::NumericMatrix F = Rcpp::clone(F0);
  Rcpp::NumericVector alpha = Rcpp::clone(alpha0);
  Rcpp::NumericVector beta_row = Rcpp::clone(beta_row0);
  Rcpp::NumericMatrix Gamma = Rcpp::clone(Gamma0);

  const double *py = y.begin(), *pw = w.begin(), *pX = X.begin();
  const double *pW = (r > 0) ? W_cond.begin() : nullptr;
  const double *pphi = phi_vec.begin(), *pth = theta_vec.begin();
  double *pe = eta.begin(), *pC = C.begin(), *pV = V.begin(), *pF = F.begin();
  double *pa = alpha.begin(), *pbr = beta_row.begin(), *pG = (r > 0) ? Gamma.begin() : nullptr;

  const double price_c = prices[0];
  const double price_v = prices[1];
  const int r_len = ridge_vec.size();
  auto get_ridge = [&](int l) -> double {
    if (r_len == 0) return 0.;
    return (r_len == 1) ? ridge_vec[0] : ridge_vec[l];
  };

  // Helper: 1-D safeguarded update for a column j coefficient along predictor vector x[0..n-1]
  auto update_col_coef = [&](int j, const double* x, double& coef,
                             bool positive, double price_scaled) -> double {
    const double *yj = py + static_cast<size_t>(j) * n;
    const double *wj = pw + static_cast<size_t>(j) * n;
    double *ej = pe + static_cast<size_t>(j) * n;
    const double phij = pphi[j], thj = pth[j];
    const double price_raw = price_scaled * phij;
    const double old = coef;

    if (gauss_exact) {
      double g = 0., h = 0., maxx = 0.;
      for (int i = 0; i < n; ++i) {
        const double xi = x[i];
        if (xi == 0.) continue;
        maxx = std::max(maxx, std::abs(xi));
        const double wi = wj[i];
        if (wi > 0.) {
          g += wi * xi * (yj[i] - ej[i]);
          h += wi * xi * xi;
        }
      }
      if (!(h > 0.) || !std::isfinite(g)) return 0.;
      double v = old + g / h;
      if (positive && v < 0.) v = 0.;
      if (price_raw > 0. && h * v * v <= price_raw * (1. + 8e-16)) v = 0.;
      const double st = v - old;
      if (st != 0.) {
        for (int i = 0; i < n; ++i) if (x[i] != 0.) ej[i] += x[i] * st;
        coef = v;
        return maxx * std::abs(st);
      }
      return 0.;
    }

    // Fast path for self-bounded log-curvature families without L0 screening
    if (price_raw == 0. && logcurv_family) {
      double g = 0., h = 0., low = INFINITY, high = -INFINITY, maxx = 0.;
      for (int i = 0; i < n; ++i) {
        const double xi = x[i];
        if (xi == 0.) continue;
        maxx = std::max(maxx, std::abs(xi));
        const double e = ej[i];
        if (e < low) low = e;
        if (e > high) high = e;
        const double wi = wj[i];
        if (wi <= 0.) continue;
        const double wx = xi * wi;
        if (M.family == 1) {
          const double mu = std::exp(e);
          g += wx * (yj[i] - mu);
          h += wx * xi * mu;
        } else if (M.family == 2) {
          const double a = std::exp(-std::abs(e));
          const double mu = e >= 0. ? 1. / (1. + a) : a / (1. + a);
          g += wx * (yj[i] - mu);
          h += wx * xi * mu * (1. - mu);
        } else if (M.family == 5) {
          const double mu = std::exp(e), inv = 1. / (thj + mu);
          const double t = thj * inv, pr = mu * inv;
          g += wx * t * (yj[i] - mu);
          h += wx * xi * (yj[i] + thj) * t * pr;
        } else {
          const double ye = yj[i] * std::exp(-e);
          g += wx * (ye - 1.);
          h += wx * xi * ye;
        }
      }
      if (h > 0. && std::isfinite(g)) {
        double v = old + g / h;
        if (positive && v < 0.) v = 0.;
        const double st = v - old, rad = maxx * std::abs(st);
        if (rad <= 1.75 && low - rad >= M.lo && high + rad <= M.hi) {
          if (st != 0.) {
            for (int i = 0; i < n; ++i) if (x[i] != 0.) ej[i] += x[i] * st;
            coef = v;
            return rad;
          }
          return 0.;
        }
      }
    }

    // General safeguarded Newton + backtracking fallback
    double g = 0., h = 0., loss = 0., zero = 0.;
    double lower = positive ? 0. : -INFINITY, upper = INFINITY;
    for (int i = 0; i < n; ++i) {
      const double xi = x[i];
      if (xi == 0.) continue;
      const double e = ej[i], base = e - old * xi;
      const double lb = (M.lo - base) / xi, ub = (M.hi - base) / xi;
      lower = std::max(lower, std::min(lb, ub));
      upper = std::min(upper, std::max(lb, ub));
      const double wi = wj[i];
      if (wi <= 0.) continue;
      double d;
      const double mv = M.mean(e, d);
      const double t = wi * d / M.var(mv, thj);
      g += xi * t * (yj[i] - mv);
      h += xi * xi * t * d;
      loss += wi * M.dev(yj[i], mv, thj);
      if (price_raw > 0. && old != 0.) {
        zero += M.valid(base) ? wi * M.dev(yj[i], M.mean(base, d), thj) : INFINITY;
      }
    }
    if (!(h > 0.) || !std::isfinite(g) || lower > upper) return 0.;
    if (old == 0.) zero = loss;
    double v = std::max(lower, std::min(upper, old + g / h));
    double val = loss;
    for (int bt = 0; bt <= 24; ++bt) {
      val = 0.;
      bool ok = true;
      for (int i = 0; i < n; ++i) {
        const double xi = x[i];
        if (xi == 0.) continue;
        const double cand = ej[i] + xi * (v - old);
        if (!M.valid(cand)) { ok = false; break; }
        const double wi = wj[i];
        if (wi > 0.) {
          double d;
          val += wi * M.dev(yj[i], M.mean(cand, d), thj);
        }
      }
      if (ok && std::isfinite(val) && val <= loss) break;
      if (bt == 24) { v = old; val = loss; break; }
      v = 0.5 * (old + v);
    }
    if (price_raw > 0. && zero - val <= price_raw) v = 0.;
    const double st = v - old;
    if (st == 0.) return 0.;
    double chg = 0.;
    for (int i = 0; i < n; ++i) {
      if (x[i] != 0.) {
        const double delta = x[i] * st;
        ej[i] += delta;
        chg = std::max(chg, std::abs(delta));
      }
    }
    coef = v;
    return chg;
  };

  // Helper: 1-D safeguarded update for row intercept beta_row[i] across j = 0..p-1
  // (thread-safe across distinct rows i since each row writes disjoint cells i + j*n).
  auto update_row_intercept = [&](int i, double& coef) -> double {
    const double old = coef;
    if (gauss_exact) {
      double g = 0., h = 0.;
      for (int j = 0; j < p; ++j) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        const double wi = pw[idx];
        if (wi > 0.) {
          const double inv_phi = 1. / pphi[j];
          g += wi * inv_phi * (py[idx] - pe[idx]);
          h += wi * inv_phi;
        }
      }
      if (!(h > 0.) || !std::isfinite(g)) return 0.;
      const double st = g / h;
      if (st != 0.) {
        for (int j = 0; j < p; ++j) pe[static_cast<size_t>(i) + static_cast<size_t>(j) * n] += st;
        coef = old + st;
        return std::abs(st);
      }
      return 0.;
    }

    // Exact closed-form one-step update for Poisson-log (Baker Poisson-Multinomial equivalence!)
    if (M.family == 1 && M.link == 1) {
      double sy = 0., smu = 0., low = INFINITY, high = -INFINITY;
      for (int j = 0; j < p; ++j) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        const double e = pe[idx];
        if (e < low) low = e;
        if (e > high) high = e;
        const double wi = pw[idx];
        if (wi > 0.) {
          const double wf = wi / pphi[j];
          sy += wf * py[idx];
          smu += wf * std::exp(e);
        }
      }
      if (sy > 0. && smu > 0. && std::isfinite(smu)) {
        const double st_min = M.lo - low;
        const double st_max = M.hi - high;
        if (st_min <= st_max) {
          const double st = std::max(st_min, std::min(st_max, std::log(sy / smu)));
          if (std::isfinite(st) && st != 0.) {
            for (int j = 0; j < p; ++j) pe[static_cast<size_t>(i) + static_cast<size_t>(j) * n] += st;
            coef = old + st;
            return std::abs(st);
          }
          return 0.;
        }
      }
    }

    // Fast path for self-bounded log-curvature families (NB2-log, Gamma-log, Binomial-logit)
    if (logcurv_family) {
      double g = 0., h = 0., low = INFINITY, high = -INFINITY;
      for (int j = 0; j < p; ++j) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        const double e = pe[idx];
        if (e < low) low = e;
        if (e > high) high = e;
        const double wi = pw[idx];
        if (wi <= 0.) continue;
        const double wf = wi / pphi[j];
        const double thj = pth[j];
        if (M.family == 1) {
          const double mu = std::exp(e);
          g += wf * (py[idx] - mu);
          h += wf * mu;
        } else if (M.family == 2) {
          const double a = std::exp(-std::abs(e));
          const double mu = e >= 0. ? 1. / (1. + a) : a / (1. + a);
          g += wf * (py[idx] - mu);
          h += wf * mu * (1. - mu);
        } else if (M.family == 5) {
          const double mu = std::exp(e), inv = 1. / (thj + mu);
          const double t = thj * inv, pr = mu * inv;
          g += wf * t * (py[idx] - mu);
          h += wf * (py[idx] + thj) * t * pr;
        } else {
          const double ye = py[idx] * std::exp(-e);
          g += wf * (ye - 1.);
          h += wf * ye;
        }
      }
      if (h > 0. && std::isfinite(g)) {
        const double st = g / h;
        const double rad = std::abs(st);
        if (rad <= 1.75 && low + st >= M.lo && high + st <= M.hi) {
          if (st != 0.) {
            for (int j = 0; j < p; ++j) pe[static_cast<size_t>(i) + static_cast<size_t>(j) * n] += st;
            coef = old + st;
            return rad;
          }
          return 0.;
        }
      }
    }

    // General safeguarded Newton + backtracking fallback
    double g = 0., h = 0., loss = 0.;
    double lower = -INFINITY, upper = INFINITY;
    for (int j = 0; j < p; ++j) {
      const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
      const double e = pe[idx], base = e - old;
      lower = std::max(lower, M.lo - base);
      upper = std::min(upper, M.hi - base);
      const double wi = pw[idx];
      if (wi <= 0.) continue;
      const double inv_phi = 1. / pphi[j], thj = pth[j];
      double dm;
      const double mv = M.mean(e, dm);
      const double t = wi * inv_phi * dm / M.var(mv, thj);
      g += t * (py[idx] - mv);
      h += t * dm;
      loss += wi * inv_phi * M.dev(py[idx], mv, thj);
    }
    if (!(h > 0.) || !std::isfinite(g) || lower > upper) return 0.;
    double v = std::max(lower, std::min(upper, old + g / h));
    for (int bt = 0; bt <= 24; ++bt) {
      double val = 0.;
      bool ok = true;
      const double st_try = v - old;
      for (int j = 0; j < p; ++j) {
        const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(j) * n;
        const double cand = pe[idx] + st_try;
        if (!M.valid(cand)) { ok = false; break; }
        const double wi = pw[idx];
        if (wi > 0.) {
          double dm;
          val += (wi / pphi[j]) * M.dev(py[idx], M.mean(cand, dm), pth[j]);
        }
      }
      if (ok && std::isfinite(val) && val <= loss + 1e-12) break;
      if (bt == 24) { v = old; break; }
      v = 0.5 * (old + v);
    }
    const double st = v - old;
    if (st == 0.) return 0.;
    for (int j = 0; j < p; ++j) pe[static_cast<size_t>(i) + static_cast<size_t>(j) * n] += st;
    coef = v;
    return std::abs(st);
  };

  auto sweep_row_intercepts = [&]() -> double {
    double rchg = 0.;
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:rchg) if (use_omp && n >= 16)
#endif
    for (int i = 0; i < n; ++i) {
      rchg = std::max(rchg, update_row_intercept(i, pbr[i]));
    }
    return rchg;
  };

  std::vector<double> ones(n, 1.0);
  std::vector<double> rvec(n), tvec(n), df_vec(n);
  std::vector<int> nz_v;
  nz_v.reserve(p);

  if (side == 4) {
    if (fit_row_intercept) {
      for (int pass = 0; pass < cycles; ++pass) {
        if (sweep_row_intercepts() < 1e-10) break;
      }
    }
    return Rcpp::List::create(
        Rcpp::_["C"] = C,
        Rcpp::_["V"] = V,
        Rcpp::_["F"] = F,
        Rcpp::_["alpha"] = alpha,
        Rcpp::_["beta_row"] = beta_row,
        Rcpp::_["Gamma"] = Gamma,
        Rcpp::_["eta"] = eta);
  }

  for (int pass = 0; pass < cycles; ++pass) {
    if (pass == 0) Rcpp::checkUserInterrupt();
    double maxchg = 0.;

    // 1. Update response intercepts alpha_j, conditioning slopes Gamma_{j, l},
    //    and optional row intercepts beta_row_i
    if (side == 0 || side == 3) {
      if (fit_intercept || r > 0) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchg) if (use_omp && p >= 16)
#endif
        for (int j = 0; j < p; ++j) {
          if (fit_intercept) {
            maxchg = std::max(maxchg, update_col_coef(j, ones.data(), pa[j], false, 0.));
          }
          for (int l = 0; l < r; ++l) {
            maxchg = std::max(maxchg, update_col_coef(j, pW + static_cast<size_t>(l) * n,
                                                      pG[j + static_cast<size_t>(l) * p], false, 0.));
          }
        }
      }
      if (fit_row_intercept) {
        maxchg = std::max(maxchg, sweep_row_intercepts());
      }
    }

    if (k == 0) {
      if (maxchg < 1e-8) break;
      continue;
    }

    // 2. Update response loadings V[, d] holding F[, d] = X %*% C[, d] fixed
    if (side == 0 || side == 1) {
      for (int d = 0; d < k; ++d) {
        const double* fd = pF + static_cast<size_t>(d) * n;
        double* vd = pV + static_cast<size_t>(d) * p;
        bool any_f = false;
        for (int i = 0; i < n; ++i) if (fd[i] != 0.) { any_f = true; break; }
        if (!any_f) { std::fill(vd, vd + p, 0.); continue; }
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchg) if (use_omp && p >= 16)
#endif
        for (int j = 0; j < p; ++j) {
          maxchg = std::max(maxchg, update_col_coef(j, fd, vd[j], nn_v, price_v));
        }
      }
    }

    // 3. Update canonical predictor weights C[, d] and cached scores F[, d] = X %*% C[, d]
    if (side == 0 || side == 2) {
      for (int d = 0; d < k; ++d) {
        double* cd = pC + static_cast<size_t>(d) * q;
        double* fd = pF + static_cast<size_t>(d) * n;
        const double* vd = pV + static_cast<size_t>(d) * p;
        nz_v.clear();
        double maxv = 0.;
        for (int j = 0; j < p; ++j) {
          if (vd[j] != 0.) {
            nz_v.push_back(j);
            maxv = std::max(maxv, std::abs(vd[j]));
          }
        }
        if (nz_v.empty()) {
          std::fill(cd, cd + q, 0.);
          std::fill(fd, fd + n, 0.);
          continue;
        }
        const int nzv = static_cast<int>(nz_v.size());

        // Fast O(np + nq) exact path for Gaussian identity!
        if (gauss_exact) {
          rvec.assign(n, 0.);
          tvec.assign(n, 0.);
#ifdef _OPENMP
          #pragma omp parallel num_threads(ncores) if (use_omp && n >= 32)
          {
            const int tid = omp_get_thread_num();
            const int nth = omp_get_num_threads();
            const int i0 = (n * tid) / nth;
            const int i1 = (n * (tid + 1)) / nth;
            for (int rj = 0; rj < nzv; ++rj) {
              const int j = nz_v[rj];
              const double vj = vd[j], inv_phi = 1. / pphi[j];
              const double c1 = vj * inv_phi, c2 = vj * vj * inv_phi;
              const double *yj = py + static_cast<size_t>(j) * n;
              const double *wj = pw + static_cast<size_t>(j) * n;
              const double *ej = pe + static_cast<size_t>(j) * n;
              for (int i = i0; i < i1; ++i) {
                const double wi = wj[i];
                if (wi > 0.) {
                  rvec[i] += wi * c1 * (yj[i] - ej[i]);
                  tvec[i] += wi * c2;
                }
              }
            }
          }
#else
          for (int rj = 0; rj < nzv; ++rj) {
            const int j = nz_v[rj];
            const double vj = vd[j], inv_phi = 1. / pphi[j];
            const double c1 = vj * inv_phi, c2 = vj * vj * inv_phi;
            const double *yj = py + static_cast<size_t>(j) * n;
            const double *wj = pw + static_cast<size_t>(j) * n;
            const double *ej = pe + static_cast<size_t>(j) * n;
            for (int i = 0; i < n; ++i) {
              const double wi = wj[i];
              if (wi > 0.) {
                rvec[i] += wi * c1 * (yj[i] - ej[i]);
                tvec[i] += wi * c2;
              }
            }
          }
#endif
          df_vec.assign(n, 0.);
          bool any_fchg = false;
          for (int l = 0; l < q; ++l) {
            const double* xl = pX + static_cast<size_t>(l) * n;
            double g = 0., h0 = 0., maxx = 0.;
            for (int i = 0; i < n; ++i) {
              const double xi = xl[i];
              if (xi == 0.) continue;
              maxx = std::max(maxx, std::abs(xi));
              g += xi * rvec[i];
              h0 += xi * xi * tvec[i];
            }
            if (!(h0 > 0.) || !std::isfinite(g)) continue;
            const double old = cd[l];
            // Exact scale-invariant ridge-penalised quadratic minimiser:
            // r_eff = ridge_vec[l] * h0 scales automatically with ||v||^2 / phi
            const double r_eff = get_ridge(l) * h0;
            const double h = h0 + r_eff;
            double v = (h0 * old + g) / h;
            if (nn_c && v < 0.) v = 0.;
            if (price_c > 0.) {
              // Exact deviance + ridge improvement of v over 0:
              // delta_obj = (h0*old + g)*v - 0.5*h*v^2  (positive when v beats 0)
              // Scaled deviance gain = 2 * delta_obj (since Gaussian deviance = SSE, not 0.5*SSE)
              const double gain = 2. * ((h0 * old + g) * v - 0.5 * h * v * v);
              if (gain <= price_c * (1. + 8e-16)) v = 0.;
            }
            const double st = v - old;
            if (st != 0.) {
              cd[l] = v;
              any_fchg = true;
              for (int i = 0; i < n; ++i) {
                const double d_fi = xl[i] * st;
                if (d_fi != 0.) {
                  fd[i] += d_fi;
                  df_vec[i] += d_fi;
                  rvec[i] -= d_fi * tvec[i];
                }
              }
              maxchg = std::max(maxchg, maxx * maxv * std::abs(st));
            }
          }
          if (any_fchg) {
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && nzv >= 16)
#endif
            for (int rj = 0; rj < nzv; ++rj) {
              const int j = nz_v[rj];
              const double vj = vd[j];
              double* ej = pe + static_cast<size_t>(j) * n;
              for (int i = 0; i < n; ++i) if (df_vec[i] != 0.) ej[i] += df_vec[i] * vj;
            }
          }
          continue;
        }

        // General EDF predictor update for l = 0..q-1 (hoisted buffers avoid heap churn)
        std::vector<double> g_j(nzv), h_j(nzv), loss_j(nzv), zero_j(nzv), lo_j(nzv), hi_j(nzv);
        std::vector<double> val_j(nzv);
        std::vector<int> ok_j(nzv);
        for (int l = 0; l < q; ++l) {
          const double* xl = pX + static_cast<size_t>(l) * n;
          const double old = cd[l];
          double g = 0., h0 = 0., loss = 0., zero = 0.;
          double lower = nn_c ? 0. : -INFINITY, upper = INFINITY;

          std::fill(g_j.begin(), g_j.end(), 0.);
          std::fill(h_j.begin(), h_j.end(), 0.);
          std::fill(loss_j.begin(), loss_j.end(), 0.);
          std::fill(zero_j.begin(), zero_j.end(), 0.);
          std::fill(lo_j.begin(), lo_j.end(), lower);
          std::fill(hi_j.begin(), hi_j.end(), upper);

#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && nzv >= 16)
#endif
          for (int rj = 0; rj < nzv; ++rj) {
            const int j = nz_v[rj];
            const double vj = vd[j], inv_phi = 1. / pphi[j], thj = pth[j];
            const double *yj = py + static_cast<size_t>(j) * n;
            const double *wj = pw + static_cast<size_t>(j) * n;
            const double *ej = pe + static_cast<size_t>(j) * n;
            double gj = 0., hj = 0., lj = 0., zj = 0., lbj = lower, ubj = upper;
            for (int i = 0; i < n; ++i) {
              const double xi = xl[i] * vj;
              if (xi == 0.) continue;
              const double e = ej[i], base = e - old * xi;
              const double lb = (M.lo - base) / xi, ub = (M.hi - base) / xi;
              lbj = std::max(lbj, std::min(lb, ub));
              ubj = std::min(ubj, std::max(lb, ub));
              const double wi = wj[i];
              if (wi <= 0.) continue;
              double dm;
              const double mv = M.mean(e, dm);
              const double t = wi * inv_phi * dm / M.var(mv, thj);
              gj += xi * t * (yj[i] - mv);
              hj += xi * xi * t * dm;
              lj += wi * inv_phi * M.dev(yj[i], mv, thj);
              if (price_c > 0. && old != 0.) {
                zj += M.valid(base) ? wi * inv_phi * M.dev(yj[i], M.mean(base, dm), thj) : INFINITY;
              }
            }
            g_j[rj] = gj; h_j[rj] = hj; loss_j[rj] = lj; zero_j[rj] = zj;
            lo_j[rj] = lbj; hi_j[rj] = ubj;
          }
          for (int rj = 0; rj < nzv; ++rj) {
            g += g_j[rj]; h0 += h_j[rj]; loss += loss_j[rj]; zero += zero_j[rj];
            lower = std::max(lower, lo_j[rj]);
            upper = std::min(upper, hi_j[rj]);
          }
          if (!(h0 > 0.) || !std::isfinite(g) || lower > upper) continue;
          if (old == 0.) zero = loss;
          const double r_eff = get_ridge(l) * h0;
          const double obj_cur = loss + r_eff * old * old;
          const double h = h0 + r_eff;
          double v = std::max(lower, std::min(upper, (h0 * old + g) / h));
          double val = loss;
          for (int bt = 0; bt <= 22; ++bt) {
            std::fill(val_j.begin(), val_j.end(), 0.);
            std::fill(ok_j.begin(), ok_j.end(), 1);
            const double st_try = v - old;
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) if (use_omp && nzv >= 16)
#endif
            for (int rj = 0; rj < nzv; ++rj) {
              const int j = nz_v[rj];
              const double vj = vd[j], inv_phi = 1. / pphi[j], thj = pth[j];
              const double *yj = py + static_cast<size_t>(j) * n;
              const double *wj = pw + static_cast<size_t>(j) * n;
              const double *ej = pe + static_cast<size_t>(j) * n;
              double acc = 0.;
              for (int i = 0; i < n; ++i) {
                const double xi = xl[i] * vj;
                if (xi == 0.) continue;
                const double cand = ej[i] + xi * st_try;
                if (!M.valid(cand)) { ok_j[rj] = 0; break; }
                const double wi = wj[i];
                if (wi > 0.) {
                  double dm;
                  acc += wi * inv_phi * M.dev(yj[i], M.mean(cand, dm), thj);
                }
              }
              val_j[rj] = acc;
            }
            bool ok = true;
            val = 0.;
            for (int rj = 0; rj < nzv; ++rj) {
              if (!ok_j[rj]) { ok = false; break; }
              val += val_j[rj];
            }
            if (ok && std::isfinite(val) && (val + r_eff * v * v) <= obj_cur + 1e-12) break;
            if (bt == 22) { v = old; val = loss; break; }
            v = 0.5 * (old + v);
          }
          if (price_c > 0. && zero - (val + r_eff * v * v) <= price_c) v = 0.;
          const double st = v - old;
          if (st != 0.) {
            cd[l] = v;
            for (int i = 0; i < n; ++i) fd[i] += xl[i] * st;
            double chg = 0.;
#ifdef _OPENMP
            #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:chg) if (use_omp && nzv >= 16)
#endif
            for (int rj = 0; rj < nzv; ++rj) {
              const int j = nz_v[rj];
              const double vj = vd[j] * st;
              double* ej = pe + static_cast<size_t>(j) * n;
              for (int i = 0; i < n; ++i) {
                const double delta = xl[i] * vj;
                if (delta != 0.) {
                  ej[i] += delta;
                  chg = std::max(chg, std::abs(delta));
                }
              }
            }
            maxchg = std::max(maxchg, chg);
          }
        }
      }
    }

    if (side == 0 && fit_row_intercept) {
      maxchg = std::max(maxchg, sweep_row_intercepts());
    }

    if (maxchg < 1e-8) break;
  }

  return Rcpp::List::create(
      Rcpp::_["C"] = C,
      Rcpp::_["V"] = V,
      Rcpp::_["F"] = F,
      Rcpp::_["alpha"] = alpha,
      Rcpp::_["beta_row"] = beta_row,
      Rcpp::_["Gamma"] = Gamma,
      Rcpp::_["eta"] = eta);
}

// Zero-copy OpenMP C++17 column sum-of-squares for sparse dgCMatrix Y
// (enables matrix-free correlation RDA and residual variance without densifying Y).
// [[Rcpp::export]]
Rcpp::NumericVector grda_sparse_col_ssq(
    Rcpp::NumericVector x,
    Rcpp::IntegerVector p_ptr,
    int ncol,
    int ncores = 1) {
  Rcpp::NumericVector out(ncol);
  const double* px = x.begin();
  const int* pp = p_ptr.begin();
  double* po = out.begin();
  if (ncores < 1) ncores = 1;
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores) if (ncores > 1 && ncol >= 64)
#endif
  for (int j = 0; j < ncol; ++j) {
    double s = 0.;
    const int a = pp[j], b = pp[j + 1];
    for (int k = a; k < b; ++k) s += px[k] * px[k];
    po[j] = s;
  }
  return out;
}

// Fast deterministic OpenMP C++17 bidiagonal white-Wishart top singular-value
// simulator for exact finite-sample axis detection on q_eff x p matrices.
// Uses Edelman-Dumitriu bidiagonal form (exact distribution of sigma_1^2 of
// an m x l standard Gaussian matrix) + Sturm bisection on the tridiagonal
// matrix B^T B, costing O(min(m,l) * log(1/eps)) per draw.
// [[Rcpp::export]]
Rcpp::NumericVector grda_wishart_edge(
    int m,
    int l,
    int draws = 199,
    int seed = 1,
    int ncores = 1,
    double scale_df = 0.) {
  if (!std::isfinite(scale_df) || scale_df < 0.)
    Rcpp::stop("Invalid residual degrees of freedom.");
  if (m < 1 || l < 1 || draws < 1) Rcpp::stop("m, l, and draws must be positive.");
  const int k = std::min(m, l);
  const int big = std::max(m, l);
  Rcpp::NumericVector out(draws);
  double* po = out.begin();
  if (ncores < 1) ncores = 1;

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(ncores) if (ncores > 1 && draws >= 8)
#endif
  for (int dr = 0; dr < draws; ++dr) {
    std::mt19937_64 rng(static_cast<uint64_t>(seed) * 1000003ULL + static_cast<uint64_t>(dr) * 131ULL + 29ULL);
    std::vector<double> d_diag(k), e_off(std::max(0, k - 1));
    for (int i = 0; i < k; ++i) {
      std::chi_squared_distribution<double> c1(static_cast<double>(big - i));
      d_diag[i] = std::sqrt(c1(rng));
      if (i + 1 < k) {
        std::chi_squared_distribution<double> c2(static_cast<double>(k - 1 - i));
        e_off[i] = std::sqrt(c2(rng));
      }
    }
    // A Gaussian residual scale estimated in the orthogonal complement
    // is independent of the projected matrix. Generate it once per draw.
    double denom = 1.;
    if (scale_df > 0.) {
      std::chi_squared_distribution<double> independent(scale_df);
      denom = independent(rng) / scale_df;
    }
    if (k == 1) {
      po[dr] = d_diag[0] * d_diag[0] / denom;
      continue;
    }
    // Form symmetric tridiagonal T = B^T B: diag a[i], off-diag b[i]^2
    std::vector<double> a(k), b2(k - 1);
    a[0] = d_diag[0] * d_diag[0];
    for (int i = 1; i < k; ++i) {
      a[i] = d_diag[i] * d_diag[i] + e_off[i - 1] * e_off[i - 1];
      double off = d_diag[i - 1] * e_off[i - 1];
      b2[i - 1] = off * off;
    }
    // Gershgorin upper bound for largest eigenvalue
    double hi = a[0] + std::sqrt(b2[0]);
    for (int i = 1; i < k; ++i) {
      double rad = std::sqrt(b2[i - 1]) + (i + 1 < k ? std::sqrt(b2[i]) : 0.);
      hi = std::max(hi, a[i] + rad);
    }
    double lo = 0.;
    for (int i = 0; i < k; ++i) lo = std::max(lo, a[i]);

    // Sturm count of eigenvalues > x
    auto count_gt = [&](double x) -> int {
      int cnt = 0;
      double qv = a[0] - x;
      if (qv > 0.) ++cnt;
      for (int i = 1; i < k; ++i) {
        double denom = (qv == 0.) ? -1e-30 : qv;
        qv = (a[i] - x) - b2[i - 1] / denom;
        if (qv > 0.) ++cnt;
      }
      return cnt;
    };

    for (int it = 0; it < 55; ++it) {
      double mid = 0.5 * (lo + hi);
      if (count_gt(mid) >= 1) lo = mid; else hi = mid;
      if (hi - lo <= 1e-10 * (1. + hi)) break;
    }
    po[dr] = hi / denom;
  }
  return out;
}
