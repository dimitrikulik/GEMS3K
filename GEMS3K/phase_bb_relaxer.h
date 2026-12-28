//-------------------------------------------------------------------
/// \file phase_bb_relaxer.h
/// Unified header-only Barzilai-Borwein (ABBmin) & GLL non-monotone
/// residual window helper shared across GEMS3K outer fixed-point
/// relaxers (EDL, SACT, coupled Mode A, sublattice SS, aqueous, and
/// opt-in non-ideal phases).
//-------------------------------------------------------------------
#ifndef GEMS3K_PHASE_BB_RELAXER_H
#define GEMS3K_PHASE_BB_RELAXER_H

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace gems3k {

/// 5-step Grippo-Lampariello-Lucidi (GLL) non-monotone residual history window.
struct GLLResidualWindow {
  std::array<double, 5> hist = {0.0, 0.0, 0.0, 0.0, 0.0};
  int len = 0;
  int pos = 0;

  void reset() {
    hist = {0.0, 0.0, 0.0, 0.0, 0.0};
    len = 0;
    pos = 0;
  }

  double maxVal() const {
    double m = 0.0;
    for (int i = 0; i < len; ++i)
      m = std::max(m, hist[i]);
    return m;
  }

  bool exceedsWindow(double r_norm2, double tol_factor = 1.05) const {
    return (len > 0 && r_norm2 > tol_factor * maxVal());
  }

  void push(double r_norm2) {
    hist[pos] = r_norm2;
    pos = (pos + 1) % 5;
    if (len < 5)
      len++;
  }
};

/// Two-point Barzilai-Borwein inner products accumulated over the active-set
/// intersection for fixed-point residual r = Phi(z) - z.
struct BBInnerProducts {
  double s_zz = 0.0;
  double s_zr = 0.0;
  double s_rr = 0.0;
  double dot_rr = 0.0;
  double d_raw2 = 0.0;
  double r_norm2 = 0.0;
  long int n_act = 0;
  long int n_common = 0;

  void addActive(double rj) {
    n_act++;
    r_norm2 += rj * rj;
  }

  void addPair(double dz, double dr, double rj, double prev_rj) {
    s_zz += dz * dz;
    s_zr += dz * dr;
    s_rr += dr * dr;
    dot_rr += rj * prev_rj;
    const double d_raw = dr + dz;
    d_raw2 += d_raw * d_raw;
    n_common++;
  }
};

/// Configuration for unsmoothed Adaptive Alternating Barzilai-Borwein (ABBmin).
struct ABBMinConfig {
  double omega_min = 0.05;
  double omega_max = 1.0;
  double tau_thresh = 0.8;
  double shrink_factor = 0.5;
  double grow_factor = 1.25;
  double eps = 1.0e-18;
  double gll_factor = 1.05;
  bool check_plateau = false;
  double plateau_r2_floor = 1.0e-4;
};

/// Compute unsmoothed ABBmin relaxation factor omega for fixed-point update
/// z_{k+1} = z_k + omega * r_k, where r_k = Phi(z_k) - z_k.
inline double computeABBMinOmega(double prev_omega, const BBInnerProducts &ip,
                                 const GLLResidualWindow &gll,
                                 const ABBMinConfig &cfg) {
  const bool gll_worse = gll.exceedsWindow(ip.r_norm2, cfg.gll_factor);
  const bool is_plateau =
      cfg.check_plateau &&
      (ip.r_norm2 > cfg.plateau_r2_floor && ip.d_raw2 <= 1.0e-10 * ip.s_rr);
  if (!is_plateau && ip.n_common > 0 && ip.s_zr < -cfg.eps &&
      ip.s_rr > cfg.eps && ip.s_zz > cfg.eps) {
    const double w_bb2 = -ip.s_zr / ip.s_rr;
    const double w_bb1 = -ip.s_zz / ip.s_zr;
    const double tau = (ip.s_zr * ip.s_zr) / (ip.s_zz * ip.s_rr);
    const double w_abb = (tau < cfg.tau_thresh) ? w_bb2 : w_bb1;
    return std::clamp(w_abb, cfg.omega_min, cfg.omega_max);
  }
  if (ip.dot_rr < 0.0 && (gll.len == 0 || gll_worse)) {
    return std::max(cfg.omega_min, std::min(cfg.omega_max, prev_omega * cfg.shrink_factor));
  }
  if (!is_plateau && ip.dot_rr >= 0.0) {
    return std::min(cfg.omega_max, prev_omega * cfg.grow_factor);
  }
  return std::min(prev_omega, cfg.omega_max);
}

/// Reusable per-phase vector state for ABBmin + GLL relaxation.
struct PhaseBBRelaxer {
  long int jb = -1;
  bool active = false;
  double omega = 1.0;
  double omega_init = 1.0;
  double omega_eff = 1.0;
  double max_lag = 0.0;
  long int rev_streak = 0;
  long int mono_streak = 0;
  bool has_prev = false;
  bool relaxed_valid = false;
  GLLResidualWindow gll;
  std::vector<double> used;
  std::vector<double> prev_used;
  std::vector<double> prev_res;
  std::vector<double> F0_relaxed;
  std::vector<unsigned char> init;
  std::vector<unsigned char> prev_active;

  void reset() {
    jb = -1;
    active = false;
    omega = 1.0;
    omega_init = 1.0;
    omega_eff = 1.0;
    max_lag = 0.0;
    rev_streak = 0;
    mono_streak = 0;
    has_prev = false;
    relaxed_valid = false;
    gll.reset();
    used.clear();
    prev_used.clear();
    prev_res.clear();
    F0_relaxed.clear();
    init.clear();
    prev_active.clear();
  }

  void ensureSize(size_t n, long int jb_new = -1) {
    if (used.size() != n || prev_used.size() != n || prev_res.size() != n ||
        F0_relaxed.size() != n || init.size() != n ||
        prev_active.size() != n || (jb_new >= 0 && jb != jb_new)) {
      reset();
      used.assign(n, 0.0);
      prev_used.assign(n, 0.0);
      prev_res.assign(n, 0.0);
      F0_relaxed.assign(n, 0.0);
      init.assign(n, 0);
      prev_active.assign(n, 0);
      jb = jb_new;
    }
  }
};

} // namespace gems3k

#endif // GEMS3K_PHASE_BB_RELAXER_H
