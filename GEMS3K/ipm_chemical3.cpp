//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_chemical3.cpp
/// Implementation of chemistry-specific functions (concentrations,
/// activity coefficients, chemical potentials, etc.)
/// for the IPM convex programming Gibbs energy minimization algorithm
//
// Copyright (c) 1992-2012  D.Kulik, T.Wagner, S.Dmitrieva, K.Chudnenko
// <GEMS Development Team, mailto:gems2.support@psi.ch>
//
// This file is part of the GEMS3K code for thermodynamic modelling
// by Gibbs energy minimization <http://gems.web.psi.ch/GEMS3K/>
//
// GEMS3K is free software: you can redistribute it and/or modify
// it under the terms of the GNU Lesser General Public License as
// published by the Free Software Foundation, either version 3 of
// the License, or (at your option) any later version.

// GEMS3K is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU Lesser General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with GEMS3K code. If not, see <http://www.gnu.org/licenses/>.
//-------------------------------------------------------------------
//

#include <algorithm>
#include <cmath>

#include "m_const_base.h"
#include "ms_multi.h"
#include "v_detail.h"
#include "v_service.h"

void TMultiBase::resetEDLPotentialState() {
  edl_psi_state.last_it = -999;
  edl_psi_state.planes.clear();
  edl_psi_state.surfaces.clear();
  edl_psi_state.max_psi_lag = 0.0;
}

void TMultiBase::resetSACTRelaxState() {
  sact_relax_state.last_it = -999;
  sact_relax_state.sp.clear();
  sact_relax_state.phases.clear();
  sact_relax_state.max_lag = 0.0;
}

bool TMultiBase::phaseHasActiveEDL(long int k) const {
  if (!pm.E || pm.FIa <= 0 || !pm.SCMC || !pm.MASDT)
    return false;
  if (k < 0 || k >= pm.FIs)
    return false;
  if (!(pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION ||
        pm.PHC[k] == PH_ADSSBEIL))
    return false;
  if (pm.XF[k] < pm.ScMinM)
    return false;
  const long int ka = k - (pm.FIs - pm.FIa);
  if (ka < 0 || ka >= pm.FIa)
    return false;
  for (long int ist = 0; ist < MNST; ++ist) {
    const char eilm = pm.SCMC[ka][ist][SCMC_EILM_CODE];
    if (eilm != SC_NEM && eilm != SC_NOT_USED &&
        pm.MASDT[ka][ist][MSDT_FSUTSA] >= pm.DHBM) {
      return true;
    }
  }
  return false;
}

bool TMultiBase::hasActiveEDLSorption() const {
  if (!pm.E || pm.FIa <= 0 || !pm.SCMC || !pm.MASDT)
    return false;
  for (long int k = pm.FIs - pm.FIa; k < pm.FIs; ++k) {
    if (phaseHasActiveEDL(k))
      return true;
  }
  return false;
}

void TMultiBase::resetSublatRelaxState() {
  sublat_relax_state.last_it = -999;
  sublat_relax_state.max_lag = 0.0;
  sublat_relax_state.phases.clear();
}

void TMultiBase::resetAqRelaxState() {
  aq_relax_state.last_it = -999;
  aq_relax_state.active = false;
  aq_relax_state.omega = 1.0;
  aq_relax_state.omega_eff = 1.0;
  aq_relax_state.max_lag = 0.0;
  aq_relax_state.prev_used.clear();
  aq_relax_state.prev_res.clear();
  aq_relax_state.prev_active.clear();
  aq_relax_state.r_hist = {0.0, 0.0, 0.0, 0.0, 0.0};
  aq_relax_state.r_hist_len = 0;
  aq_relax_state.r_hist_pos = 0;
  aq_relax_state.has_prev = false;
  aq_relax_state.rev_streak = 0;
  aq_relax_state.mono_streak = 0;
}

bool TMultiBase::phaseIsSublatticeSS(long int k) const {
  if (k < 0 || k >= pm.FIs || !pm.LsMdc || !pm.sMod || !pm.L1 || !pm.PHC)
    return false;
  if (pm.L1[k] <= 1)
    return false;
  const char phc = pm.PHC[k];
  if (phc != PH_SINCOND && phc != PH_SINDIS && phc != PH_LIQUID &&
      phc != PH_SIMELT && phc != PH_HCARBL)
    return false;
  const long int nSub = pm.LsMdc[k * 3 + 1];
  const long int nMoi = pm.LsMdc[k * 3 + 2];
  if (nSub <= 0 || nMoi <= 0)
    return false;
  const char mod_code = pm.sMod[k][SPHAS_TYP];
  return (mod_code == SM_IDEAL || mod_code == SM_BERMAN ||
          mod_code == SM_CEF || mod_code == SM_MBW);
}

bool TMultiBase::hasActiveSublatticeSS() const {
  if (pm.FIs <= 0 || !pm.XF)
    return false;
  for (long int k = 0; k < pm.FIs; ++k) {
    if (phaseIsSublatticeSS(k) && pm.XF[k] > pm.DSM)
      return true;
  }
  return false;
}

double TMultiBase::computeSublatticePhaseStiffness(long int k, long int jb,
                                                   long int jmb,
                                                   long int jpb) const {
  if (pm.FIs <= 0 || k < 0 || k >= pm.FIs || !pm.XF || !pm.LsMdc ||
      !pm.MoiSN || !pm.L1 || !pm.Wx)
    return 0.0;
  const long int nComp = pm.L1[k];
  const long int nSub = pm.LsMdc[k * 3 + 1];
  const long int nMoi = pm.LsMdc[k * 3 + 2];
  const long int nPar = pm.LsMod ? pm.LsMod[k * 3] : 0;
  const long int nPcoef = pm.LsMod ? pm.LsMod[k * 3 + 2] : 0;
  if (!phaseIsSublatticeSS(k) || pm.XF[k] <= pm.DSM || nSub <= 0 || nMoi <= 0 ||
      nComp <= 1)
    return 0.0;

  const double *aMoiSN = pm.MoiSN + jmb;
  std::vector<double> mns_sub(static_cast<size_t>(nSub), 0.0);
  std::vector<double> y_sm(static_cast<size_t>(nSub * nMoi), 0.0);
  double max_g_sub = 0.0;
  for (long int s = 0; s < nSub; ++s) {
    int cnt = 0;
    for (long int m = 0; m < nMoi; ++m) {
      for (long int jc = 0; jc < nComp; ++jc) {
        if (aMoiSN[(jc * nSub + s) * nMoi + m] > 1.0e-12) {
          cnt++;
          break;
        }
      }
    }
    double M_s = 0.0;
    for (long int jc = 0; jc < nComp; ++jc) {
      double site_sum = 0.0;
      for (long int m = 0; m < nMoi; ++m) {
        const double nu = aMoiSN[(jc * nSub + s) * nMoi + m];
        if (nu > 1.0e-12)
          site_sum += nu;
      }
      M_s = std::max(M_s, site_sum);
    }
    if (cnt < 2 || M_s <= 1.0e-12)
      continue;
    mns_sub[static_cast<size_t>(s)] = M_s;
    int n_act_m = 0;
    for (long int m = 0; m < nMoi; ++m) {
      double num = 0.0;
      for (long int jc = 0; jc < nComp; ++jc) {
        const double nu = aMoiSN[(jc * nSub + s) * nMoi + m];
        if (nu > 1.0e-12 && pm.Wx[jb + jc] > 0.0)
          num += nu * pm.Wx[jb + jc];
      }
      const double y = std::clamp(num / M_s, 0.0, 1.0);
      y_sm[static_cast<size_t>(s * nMoi + m)] = y;
      if (y > 1.0e-18)
        n_act_m++;
    }
    if (n_act_m >= 2) {
      for (long int m = 0; m < nMoi; ++m) {
        const double y = y_sm[static_cast<size_t>(s * nMoi + m)];
        if (y > 1.0e-18)
          max_g_sub = std::max(max_g_sub, M_s * (1.0 - y));
      }
    }
  }
  double max_g_phase = max_g_sub;
  for (long int jc = 0; jc < nComp; ++jc) {
    if (pm.Wx[jb + jc] <= 1.0e-16)
      continue;
    double g_j = 0.0;
    for (long int s = 0; s < nSub; ++s) {
      const double M_s = mns_sub[static_cast<size_t>(s)];
      if (M_s <= 1.0e-12)
        continue;
      for (long int m = 0; m < nMoi; ++m) {
        const double nu = aMoiSN[(jc * nSub + s) * nMoi + m];
        const double y = y_sm[static_cast<size_t>(s * nMoi + m)];
        if (nu > 1.0e-12 && y > 1.0e-32) {
          const double f =
              std::clamp((nu * pm.Wx[jb + jc]) / (M_s * y), 0.0, 1.0);
          g_j += nu * f * (1.0 - y);
        }
      }
    }
    max_g_phase = std::max(max_g_phase, g_j);
  }
  // Account for non-ideal excess-energy curvature (Berman/CEF/MBW) so strong
  // reciprocal/ternary |W|/RT terms damp Picard activity-coefficient cycling
  // even when each sublattice has M_s <= 1 (e.g. CASH+).
  if (pm.sMod && pm.PMc && pm.RT > 0.0 && nPar > 0 && nPcoef > 0) {
    const char mod_type = pm.sMod[k][SPHAS_TYP];
    const double *aPMc = pm.PMc + jpb;
    double max_w_rt = 0.0;
    if (mod_type == SM_BERMAN) {
      for (long int ip = 0; ip < nPar; ++ip) {
        const double *c = aPMc + ip * nPcoef;
        double Wpt = c[0];
        if (nPcoef >= 2)
          Wpt -= c[1] * pm.Tc;
        if (nPcoef >= 3)
          Wpt += c[2] * pm.P;
        max_w_rt = std::max(max_w_rt, std::abs(Wpt) / pm.RT);
      }
    } else if (mod_type == SM_CEF || mod_type == SM_MBW) {
      for (long int ip = 0; ip < nPar; ++ip) {
        const double *c = aPMc + ip * nPcoef;
        double Wpt = c[0];
        if (nPcoef >= 2)
          Wpt += c[1] * pm.Tc;
        if (nPcoef >= 3)
          Wpt += c[2] * pm.Tc * std::log(std::max(pm.Tc, 1.0));
        if (nPcoef >= 4)
          Wpt += c[3] * pm.P;
        max_w_rt = std::max(max_w_rt, std::abs(Wpt) / pm.RT);
      }
    }
    max_g_phase += 0.5 * max_w_rt;
  }
  return max_g_phase;
}

double TMultiBase::computeSublatticeSmoothingFactor() const {
  if (pm.FIs <= 0 || !pm.XF || !pm.LsMdc || !pm.MoiSN || !pm.L1 || !pm.Wx)
    return 1.0;
  double max_g_sys = 0.0;
  long int jmb = 0;
  long int jb = 0;
  long int jpb = 0;
  for (long int k = 0; k < pm.FIs; ++k) {
    const long int nComp = pm.L1[k];
    const long int nSub = pm.LsMdc[k * 3 + 1];
    const long int nMoi = pm.LsMdc[k * 3 + 2];
    const long int stride = nSub * nMoi * nComp;
    const long int nPar = pm.LsMod ? pm.LsMod[k * 3] : 0;
    const long int nPcoef = pm.LsMod ? pm.LsMod[k * 3 + 2] : 0;
    const long int p_stride = nPar * nPcoef;
    if (phaseIsSublatticeSS(k) && pm.XF[k] > pm.DSM && nSub > 0 && nMoi > 0 &&
        nComp > 1) {
      max_g_sys = std::max(
          max_g_sys, computeSublatticePhaseStiffness(k, jb, jmb, jpb));
    }
    jmb += stride;
    jb += nComp;
    jpb += p_stride;
  }
  return (max_g_sys <= 1.05) ? 1.0 : std::clamp(1.15 / max_g_sys, 0.08, 0.5);
}

void TMultiBase::relaxSublatticePhase(long int k, long int jb, long int je,
                                      long int jmb, long int jpb) {
  if (k < 0 || k >= pm.FIs || !phaseIsSublatticeSS(k) || pm.XF[k] <= pm.DSM ||
      pm.FitVar[4] < 0.0 || SmoothingFactor() < 0.999)
    return;
  if (sublat_relax_state.phases.size() != static_cast<size_t>(pm.FIs))
    sublat_relax_state.phases.assign(static_cast<size_t>(pm.FIs), {});
  auto &ph = sublat_relax_state.phases[static_cast<size_t>(k)];
  const long int nComp = je - jb;
  if (nComp <= 1) {
    ph.relaxed_valid = false;
    return;
  }
  if (ph.sp.size() != static_cast<size_t>(nComp) ||
      ph.F0_relaxed.size() != static_cast<size_t>(nComp) || ph.jb != jb) {
    ph = {};
    ph.sp.assign(static_cast<size_t>(nComp), {});
    ph.F0_relaxed.assign(static_cast<size_t>(nComp), 0.0);
  }
  ph.jb = jb;
  ph.relaxed_valid = false;

  const double max_g_phase = computeSublatticePhaseStiffness(k, jb, jmb, jpb);
  ph.omega_anal = (max_g_phase <= 1.05)
                      ? 1.0
                      : std::clamp(1.15 / max_g_phase, 0.08, 0.5);
  if (max_g_phase <= 1.05)
    return;

  std::vector<double> raw(static_cast<size_t>(nComp), 0.0);
  std::vector<double> old_f0(static_cast<size_t>(nComp), 0.0);
  std::vector<double> r(static_cast<size_t>(nComp), 0.0);
  std::vector<unsigned char> is_act(static_cast<size_t>(nComp), 0);

  double r_norm2 = 0.0;
  double s_zz = 0.0, s_zr = 0.0, s_rr = 0.0, dot_rr = 0.0;
  long int n_act = 0, n_prev = 0;

  for (long int jc = 0; jc < nComp; ++jc) {
    const long int j = jb + jc;
    const size_t sj = static_cast<size_t>(jc);
    auto &ss = ph.sp[sj];
    const double f_old = pm.F0[j];
    const double f_raw = pm.lnGmM[j] + pm.lnGam[j];
    old_f0[sj] = f_old;
    raw[sj] = std::isfinite(f_raw) ? f_raw : f_old;
    const bool act = (pm.Wx && pm.Wx[j] > 1.0e-16 &&
                      pm.X[j] > pm.DcMinM * 100.0 && std::isfinite(f_raw));
    is_act[sj] = act ? 1 : 0;
    if (!ss.init)
      ss.used = f_old;
    const double rj = raw[sj] - ss.used;
    r[sj] = rj;
    if (!act)
      continue;
    n_act++;
    r_norm2 += rj * rj;
    if (ss.init && ss.has_prev) {
      const double dx = ss.used - ss.prev_used;
      const double df = rj - ss.prev_res;
      s_zz += dx * dx;
      s_zr += dx * df;
      s_rr += df * df;
      dot_rr += rj * ss.prev_res;
      n_prev++;
    }
  }
  if (n_act == 0)
    return;

  double r_hist_max = 0.0;
  for (int hi = 0; hi < ph.r_hist_len; ++hi)
    r_hist_max = std::max(r_hist_max, ph.r_hist[hi]);

  if (n_prev == 0) {
    ph.omega = ph.omega_anal;
    ph.rev_streak = 0;
    ph.mono_streak = 0;
  } else {
    const double omega_max =
        (r_norm2 <= 0.25)
            ? 1.0
            : std::min(1.0, std::max(0.5, 1.8 / std::max(1.0, max_g_phase)));
    const bool gll_worse =
        (ph.r_hist_len > 0 && r_norm2 > 1.05 * r_hist_max);
    if (dot_rr < 0.0 && gll_worse) {
      ph.rev_streak++;
      ph.mono_streak = 0;
    } else if (dot_rr >= 0.0) {
      ph.mono_streak++;
      if (ph.mono_streak >= 3)
        ph.rev_streak = 0;
    }
    if (s_zr < -1.0e-18 && s_rr > 1.0e-18 && s_zz > 1.0e-18) {
      const double w_bb2 = -s_zr / s_rr;
      const double w_bb1 = -s_zz / s_zr;
      const double tau = (s_zr * s_zr) / (s_zz * s_rr);
      const double w_abb = (tau < 0.8) ? w_bb2 : w_bb1;
      ph.omega = std::clamp(w_abb, 0.05, omega_max);
    } else if (dot_rr < 0.0 && (ph.r_hist_len == 0 || gll_worse)) {
      ph.omega = std::max(0.05, ph.omega * 0.5);
    } else if (dot_rr >= 0.0) {
      ph.omega = std::min(omega_max, ph.omega * 1.25);
    }
  }

  for (long int jc = 0; jc < nComp; ++jc) {
    const size_t sj = static_cast<size_t>(jc);
    auto &ss = ph.sp[sj];
    const double step = (ss.has_prev ? ph.omega : ph.omega_anal) * r[sj];
    const double new_f0 = old_f0[sj] + step;
    ph.F0_relaxed[sj] = std::isfinite(new_f0) ? new_f0 : raw[sj];
    if (is_act[sj]) {
      const double lag =
          std::max(std::fabs(raw[sj] - ph.F0_relaxed[sj]),
                   0.5 * std::fabs(ph.F0_relaxed[sj] - old_f0[sj]));
      sublat_relax_state.max_lag = std::max(sublat_relax_state.max_lag, lag);
      ss.prev_used = ss.used;
      ss.prev_res = r[sj];
      ss.has_prev = true;
      ss.used = ph.F0_relaxed[sj];
      ss.init = true;
    } else {
      ss.used = ph.F0_relaxed[sj];
      ss.init = true;
      ss.has_prev = false;
    }
  }
  ph.r_hist[ph.r_hist_pos] = r_norm2;
  ph.r_hist_pos = (ph.r_hist_pos + 1) % 5;
  if (ph.r_hist_len < 5)
    ph.r_hist_len++;
  ph.relaxed_valid = true;
}

void TMultiBase::relaxEDLPotentials(long int ka) {
  if (ka < 0 || ka >= pm.FIa || pm.FIa <= 0)
    return;
  const size_t n_slots = static_cast<size_t>(pm.FIa * MNST);
  if (edl_psi_state.planes.size() != n_slots ||
      edl_psi_state.surfaces.size() != n_slots) {
    edl_psi_state.planes.assign(n_slots, {});
    edl_psi_state.surfaces.assign(n_slots, {});
    edl_psi_state.last_it = -999;
    edl_psi_state.max_psi_lag = 0.0;
  }
  if (edl_psi_state.last_it != pm.IT) {
    edl_psi_state.last_it = pm.IT;
    edl_psi_state.max_psi_lag = 0.0;
  }
  const long int k = (pm.FIs - pm.FIa) + ka;
  const bool is_site_bal_edl =
      (k >= 0 && k < pm.FIs && pm.PHC[k] == PH_ADSSBEIL);
  const double base_max_step = is_site_bal_edl ? 0.035 : 0.05;
  for (long int ist = 0; ist < MNST; ++ist) {
    const char eilm = pm.SCMC ? pm.SCMC[ka][ist][SCMC_EILM_CODE] : SC_NEM;
    if (eilm == SC_NEM || eilm == SC_NOT_USED)
      continue;
    const size_t idx = static_cast<size_t>(ka * MNST + ist);
    auto &surf = edl_psi_state.surfaces[idx];
    double *ptrs[3] = {&pm.XpsiA[ka][ist], &pm.XpsiB[ka][ist],
                       &pm.XpsiC[ka][ist]};
    double raws[3] = {*ptrs[0], *ptrs[1], *ptrs[2]};

    // Compute coherent Barzilai-Borwein under-relaxation across coupled planes
    // (0, 1, B/2) of surface type `ist` so instantaneous capacitive jumps
    // stay synchronized without cross-plane phase lag.
    bool all_init = true;
    bool all_has_prev = true;
    bool all_has_prev2 = true;
    double r[3] = {0.0, 0.0, 0.0};
    double dx0[3] = {0.0, 0.0, 0.0};
    double df0[3] = {0.0, 0.0, 0.0};
    double dx1[3] = {0.0, 0.0, 0.0};
    double df1[3] = {0.0, 0.0, 0.0};
    double s_zz = 0.0;
    double num_bb = 0.0;
    double den_bb = 0.0;
    double d_raw2 = 0.0;
    double dot_rr = 0.0;
    double r_norm2 = 0.0;
    double omega_ist = edl_psi_state.planes[idx][0].omega;
    for (int p = 0; p < 3; ++p) {
      const auto &ps = edl_psi_state.planes[idx][p];
      if (!ps.init)
        all_init = false;
      if (!ps.has_prev)
        all_has_prev = false;
      if (!ps.has_prev2)
        all_has_prev2 = false;
      if (ps.init) {
        r[p] = raws[p] - ps.used;
        r_norm2 += r[p] * r[p];
        if (ps.has_prev) {
          dx0[p] = ps.used - ps.prev_used;
          df0[p] = r[p] - ps.prev_res;
          const double d_raw = df0[p] + dx0[p];
          d_raw2 += d_raw * d_raw;
          dx1[p] = ps.prev2_dx;
          df1[p] = ps.prev2_df;
          s_zz += dx0[p] * dx0[p];
          num_bb += dx0[p] * df0[p];
          den_bb += df0[p] * df0[p];
          dot_rr += r[p] * ps.prev_res;
        }
      }
    }

    constexpr double kOmegaMin = 1.0e-3;
    const double bb_min = is_site_bal_edl ? kOmegaMin : 0.005;
    // Unlock full Newton/secant steps smoothly as residual enters the basin.
    const double omega_max =
        (r_norm2 <= 1.0e-4) ? 1.0 : ((r_norm2 <= 1.0e-2) ? 0.75 : 0.5);
    double r_hist_max = 0.0;
    for (int hi = 0; hi < surf.r_hist_len; ++hi)
      r_hist_max = std::max(r_hist_max, surf.r_hist[hi]);

    if (!all_init) {
      omega_ist = 0.15;
      surf.step_cap = base_max_step;
      surf.rev_streak = 0;
      surf.mono_streak = 0;
      surf.r_hist = {0.0, 0.0, 0.0, 0.0, 0.0};
      surf.r_hist_len = 0;
      surf.r_hist_pos = 0;
    } else if (all_has_prev && den_bb > 1e-18) {
      if (surf.step_cap <= 0.0)
        surf.step_cap = base_max_step;
      // Non-monotone GLL trust-region guard: allow BB's natural short spikes
      // and only shrink step_cap on sustained growth beyond the 5-step window.
      const bool gll_worse =
          (surf.r_hist_len > 0 && r_norm2 > 1.05 * r_hist_max);
      if (dot_rr < 0.0 &&
          (gll_worse ||
           (r_norm2 > 0.5 * surf.prev_r_norm2 && surf.rev_streak >= 2))) {
        surf.rev_streak++;
        surf.mono_streak = 0;
        if (surf.rev_streak >= 3) {
          surf.step_cap = std::max(2.0e-4, surf.step_cap * 0.5);
        }
      } else if (dot_rr >= 0.0 ||
                 (surf.r_hist_len > 0 && r_norm2 <= 0.5 * r_hist_max)) {
        surf.mono_streak++;
        if (surf.mono_streak >= 3 ||
            (surf.r_hist_len > 0 && r_norm2 <= 0.5 * r_hist_max)) {
          surf.rev_streak = 0;
          surf.step_cap = std::min(base_max_step, surf.step_cap * 1.15);
        }
      }
      // Avoid inflating omega_ist on charge-saturated (±2.5 C/m2) plateaus where
      // raw potentials stay flat (d_raw == 0 => df0 == -dx0 => -num_bb/den_bb == 1).
      const bool is_saturated_plateau =
          (r_norm2 > 1.0e-4 && d_raw2 <= 1.0e-10 * den_bb);
      if (!is_saturated_plateau && num_bb < -1.0e-18 && s_zz > 1.0e-18) {
        const double w_bb2 = -num_bb / den_bb;
        const double w_bb1 = -s_zz / num_bb;
        const double tau = (num_bb * num_bb) / (s_zz * den_bb);
        const double w_abb = (tau < 0.8) ? w_bb2 : w_bb1;
        omega_ist = std::clamp(w_abb, bb_min, omega_max);
      } else if (dot_rr < 0.0 && (surf.r_hist_len == 0 || gll_worse)) {
        omega_ist = std::max(bb_min, omega_ist * 0.5);
      } else if (!is_saturated_plateau && dot_rr >= 0.0) {
        omega_ist = std::min(omega_max, omega_ist * 1.25);
      }
    }
    if (all_init) {
      surf.r_hist[surf.r_hist_pos] = r_norm2;
      surf.r_hist_pos = (surf.r_hist_pos + 1) % 5;
      if (surf.r_hist_len < 5)
        surf.r_hist_len++;
    }
    const double step_cap =
        (surf.step_cap > 0.0) ? surf.step_cap : base_max_step;
    surf.prev_r_norm2 = r_norm2;

    // Use safeguarded Anderson Acceleration (m <= 2) on site-balance EDL
    // models (PH_ADSSBEIL), where pm.X responds solely to (Psi, X) without
    // nonlinear SACT relaxation transients (PH_SORPTION uses coherent BB).
    double step_vec[3] = {0.0, 0.0, 0.0};
    bool used_aa = false;
    if (is_site_bal_edl && all_init && all_has_prev && den_bb > 1e-18) {
      double g00 = 0.0, g01 = 0.0, g11 = 0.0, b0 = 0.0, b1 = 0.0;
      for (int p = 0; p < 3; ++p) {
        g00 += df0[p] * df0[p];
        g01 += df0[p] * df1[p];
        g11 += df1[p] * df1[p];
        b0 += df0[p] * r[p];
        b1 += df1[p] * r[p];
      }
      double gamma0 = 0.0, gamma1 = 0.0;
      bool solved_aa = false;
      if (all_has_prev2 && g00 > 1e-18 && g11 > 1e-18) {
        const double reg = 1.0e-12 * (g00 + g11);
        const double a00 = g00 + reg;
        const double a11 = g11 + reg;
        const double det = a00 * a11 - g01 * g01;
        if (det > 1.0e-10 * a00 * a11) {
          gamma0 = (a11 * b0 - g01 * b1) / det;
          gamma1 = (a00 * b1 - g01 * b0) / det;
          solved_aa = true;
        }
      }
      if (!solved_aa && g00 > 1e-18) {
        gamma0 = b0 / g00;
        gamma1 = 0.0;
        solved_aa = true;
      }
      if (solved_aa && (std::fabs(gamma0) + std::fabs(gamma1)) <= 20.0) {
        double r_aa[3] = {0.0, 0.0, 0.0};
        double r_aa_norm2 = 0.0;
        const double beta_max =
            (r_norm2 <= 1.0e-4) ? 0.85 : ((r_norm2 <= 1.0e-2) ? 0.5 : 0.25);
        const double beta_aa = std::clamp(omega_ist, 0.05, beta_max);
        double cand_step[3] = {0.0, 0.0, 0.0};
        double max_cand = 0.0;
        for (int p = 0; p < 3; ++p) {
          r_aa[p] = r[p] - gamma0 * df0[p] - gamma1 * df1[p];
          r_aa_norm2 += r_aa[p] * r_aa[p];
          const double x_aa_shift = -gamma0 * dx0[p] - gamma1 * dx1[p];
          cand_step[p] = x_aa_shift + beta_aa * r_aa[p];
          max_cand = std::max(max_cand, std::fabs(cand_step[p]));
        }
        if (r_aa_norm2 <= 1.05 * r_norm2) {
          const double scale =
              (max_cand > step_cap) ? (step_cap / max_cand) : 1.0;
          for (int p = 0; p < 3; ++p)
            step_vec[p] = scale * cand_step[p];
          used_aa = true;
        }
      }
    }

    for (int p = 0; p < 3; ++p) {
      auto &ps = edl_psi_state.planes[idx][p];
      const double raw = raws[p];
      if (!ps.init) {
        ps.omega = omega_ist;
        const double init_psi =
            (pm.pNP) ? std::clamp(raw, -0.5, 0.5)
                     : std::clamp(omega_ist * raw, -0.05, 0.05);
        ps.prev_used = init_psi;
        ps.prev_res = raw - init_psi;
        ps.prev2_dx = 0.0;
        ps.prev2_df = 0.0;
        ps.used = init_psi;
        ps.has_prev = false;
        ps.has_prev2 = false;
        ps.init = true;
        edl_psi_state.max_psi_lag =
            std::max(edl_psi_state.max_psi_lag, std::fabs(raw - ps.used));
      } else {
        const double step =
            used_aa ? step_vec[p]
                    : std::clamp(omega_ist * r[p], -step_cap, step_cap);
        if (ps.has_prev) {
          ps.prev2_dx = dx0[p];
          ps.prev2_df = df0[p];
          ps.has_prev2 = true;
        }
        if (is_site_bal_edl) {
          // Track pre-step residual |raw - psi_old| and step magnitude so IPM
          // cannot exit on the same iteration that Psi jumped to meet raw.
          edl_psi_state.max_psi_lag = std::max(
              edl_psi_state.max_psi_lag,
              std::max(std::fabs(r[p]), std::fabs(step)));
        }
        ps.prev_used = ps.used;
        ps.prev_res = r[p];
        ps.has_prev = true;
        ps.omega = omega_ist;
        ps.used += step;
        if (!is_site_bal_edl) {
          edl_psi_state.max_psi_lag =
              std::max(edl_psi_state.max_psi_lag, std::fabs(raw - ps.used));
        }
      }
      *ptrs[p] = ps.used;
    }
  }
}

/// Returns current value of smoothing factor for chemical potentials of highly
/// non-ideal DCs
// added 18.06.2008 DK
double TMultiBase::SmoothingFactor() {
  if (pm.FitVar[4] < 0) { // To start SIA mode (smart initial approximation)
    return 1.0;
  }
  if (pm.FitVar[3] > 0)
    return pm.FitVar[3];
  else
    return pm.FitVar[4];
}

/// New correction of smoothing factor for highly non-ideal systems.
// re-written 18.04.2009 DK+TW
/// Smoothing function choice: AG >= 0.0001 and DGC > -0.0001: old f(IT)
///                            AG >= 0.0001 and DGC <= -0.0001: new f(1/IT)
///                            AG <= -0.0001 and DGC <= -0.0001: new f(1/CD)
/// \param mode 0 - taking single log(CD) value for calculation of smoothing
/// factor SF;
///       1, 2, ...  taking log(CD) average from the moving window of length
///       mode (up to 5 consecutive values)
///
void TMultiBase::SetSmoothingFactor(long int mode) {
  double TF = 1., al, ag, dg, iim, irf; // rg=0.0;
  long int ir;                          //, Level, itqF, itq;

  ir = pm.IT;
  irf = static_cast<double>(ir);
  ag = base_param()->AG; // pm.FitVar[4];
  dg = base_param()->DGC;
  iim = base_param()->IIM;

  if (dg > -0.0001 && ag >= 0.0001) // Smoothing used in the IPM-2 algorithm
  {                                 // with some improvements
    if (ag > 1)
      ag = 1;
    if (ag < 0.1)
      ag = 0.1;
    if (dg > 0.15)
      dg = 0.15;
    // if( irf > 1000. )
    //	irf = 1000;
    if (dg <= 0.0)
      TF = ag;
    else
      TF = ag * (1 - pow(1 - exp(-dg * irf), 60.));
    if (TF < 1e-6)
      TF = 1e-6;
  } else if (dg <= -0.0001 && ag >= 0.0001) {
    // New sigmoid smoothing function of 1/IT
    double logr, inv_r = 1., logr_m;
    dg = fabs(dg);
    if (pm.IT)
      inv_r = 1. / static_cast<double>(pm.IT);
    logr = log(inv_r);
    logr_m = log(1. / iim);
    al = dg + (ag - dg) / (1. + exp(logr_m - logr) / dg);
    if (!essentiallyEqual(ag, 1.0)) {
      al += exp(log(1. - ag) + logr);
    }
    if (al > 1.)
      al = 1.;
    TF = al;
  } else if (dg <= -0.0001 && ag <= -0.0001) {
    double dk, cd;
    long int i;
    dg = fabs(dg);
    ag = fabs(ag);
    dk = log(pm.DXM);
    // Checking the mode where it is called
    switch (mode) {
    default:
    case 0: // MassBalanceRefinement() after SolveSimplex()
      cd = log(pm.PCI);
      break;
    case 1:
    case 2:
    case 3:
    case 4:
    case 5: // Getting average (log geometric mean) from sampled CD values
      cd = 0.0;
      for (i = 0; i < mode; i++)
        cd += pm.logCDvalues[i];
      cd /= (static_cast<double>(mode)); // 5. - bugfix
      break;
    }
    al = dg + (ag - dg) / (1. + exp(dk - cd) / dg);
    if (!essentiallyEqual(ag, 1.0)) {
      al += exp(log(1. - ag) + cd);
    }
    if (al > 1.)
      al = 1.;
    TF = al;
  }
  //    if( pm.IT )
  pm.FitVar[3] = TF;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
// - - -
///  Function for converting internal lnGam[j] value into an external
///  (phase-scale-specific)
///      Gamma[j] if DirFlag = 0 or external into internal value if DirFlag = 1.
///  Returns the respectively corrected external gamma activity coefficient or
///  internal lnGam Returns trivial values (lnGam = 0 or Gamma = 1) when the
///  respective component
///    amount is zero (X[j] == 0) (is this a correct policy for zeroed-off
///    components?)
//
double TMultiBase::PhaseSpecificGamma(long int j, long int jb, long int je,
                                      long int k, long int DirFlag) {
  double NonLogTerm = 0., NonLogTermW = 0., NonLogTermS = 0.; //, MMC = 0.;

  if (k >= pm.FIs || pm.sMod[k][SPHAS_TYP] != SM_AQPITZ) {
    switch (pm.PHC[k]) {
    case PH_AQUEL:
      if (noZero(pm.XF[k]) && noZero(pm.XFA[k])) {
        NonLogTerm = 1. - pm.XFA[k] / pm.XF[k];
        NonLogTermW = 2. - pm.XFA[k] / pm.XF[k] - pm.XF[k] / pm.XFA[k];
      }
      break;
    case PH_GASMIX:
    case PH_FLUID:
    case PH_PLASMA:
    case PH_SIMELT:
    case PH_HCARBL:
    case PH_SINCOND:
    case PH_SINDIS:
    case PH_LIQUID:
    case PH_IONEX: // 'i' phase - ion exchange by site balance has no carrier DC
    case PH_ADSORPT:  // 'q' phase - adsorption on site balances, no carrier DC
    case PH_ADSSBEIL: // 'z' phase - ads. site balances, no real carrier, EIL
      break;
    case PH_POLYEL:
    case PH_SORPTION: // only sorbent end-members!
      if (noZero(pm.XF[k]) && noZero(pm.XFA[k])) {
        //                for( long int jj=jb; jj<je; jj++ )
        //                {
        //                    if( pm.DCC[jj] == DC_SUR_CARRIER ||
        //                            pm.DCC[jj] == DC_SUR_MINAL || pm.DCC[jj]
        //                            == DC_PEL_CARRIER )
        //                        MMC += pm.MM[jj]*pm.X[jj]/pm.XFA[k];
        //                    // Weighted-average sorbent mole mass
        //                }
        NonLogTerm = 1. - pm.XFA[k] / pm.XF[k]; // Also for sorption phases
        NonLogTermS = 2. - pm.XFA[k] / pm.XF[k] - pm.XF[k] / pm.XFA[k];
      }
      break;
    default:
      break; // Phase class code error should be generated here!
    }
  }
#ifdef NOMUPNONLOGTERM
  NonLogTerm = 0.0;
  NonLogTermS = 0.0;
#endif
  if (DirFlag == 0) { // Converting lnGam[j] into Gamma[j]
    if (approximatelyZero(pm.X[j]) &&
        approximatelyZero(pm.XF[k])) // && !pm->XF[k]  added by DK 13.04.2012
      return 1.;
    double Gamma = 1.;
    double lnGamS = pm.lnGam[j];

    switch (pm.DCC[j]) { // Aqueous electrolyte
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
    case DC_AQ_SURCOMP:
      lnGamS += NonLogTerm; // Correction by asymmetry term
      break;
      // calculate molar mass of solvent
    case DC_AQ_SOLVCOM:
    case DC_AQ_SOLVENT:
      lnGamS += NonLogTermW;
      break;
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:
      break;
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR:
    case DC_SOL_MAJOR:
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
    case DC_SCM_SPECIES:
    case DC_IESC_A:
    case DC_IEWC_B:
      break;
      // non-electrolyte condensed mixtures
    case DC_SCP_CONDEN:
    case DC_SUR_MINAL:
      break;
    case DC_SUR_CARRIER:
    case DC_PEL_CARRIER:
      lnGamS += NonLogTermS;
      break;
      // Sorption phases
    case DC_SUR_SPECIES:
    case DC_SUR_GROUP:
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
      // case DC_IESC_A:
      // case DC_IEWC_B:
      lnGamS += NonLogTerm;
      break;
    default:
      break;
    }
    if (fabs(lnGamS) < 706.8936)
      Gamma = exp(lnGamS);
    else
      Gamma = 1.0; // Workaround - warning is needed
    return Gamma;
  } else { // Converting Gamma[j] into lnGam[j]
    if (approximatelyZero(pm.X[j]) &&
        approximatelyZero(pm.XF[k])) // && !pm->XF[k]  added by DK 13.04.2012
      return 0.;
    double Gamma = pm.Gamma[j];
    double lnGam = 0.0; // Cleanup by DK 5.12.2009
    if (!essentiallyEqual(Gamma, 1.0) && Gamma > 1.0e-305)
      lnGam = log(Gamma);
    switch (pm.DCC[j]) { // Aqueous electrolyte
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
    case DC_AQ_SURCOMP:
      lnGam -= NonLogTerm; // Correction by asymmetry term
      break;
    case DC_AQ_SOLVCOM:
    case DC_AQ_SOLVENT:
      lnGam -= NonLogTermW;
      break;
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:
      break;
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR:
    case DC_SOL_MAJOR:
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
    case DC_SCM_SPECIES:
    case DC_IESC_A:
    case DC_IEWC_B:
      break;
    case DC_SCP_CONDEN:
    case DC_SUR_MINAL:
      break;
    case DC_SUR_CARRIER:
    case DC_PEL_CARRIER:
      lnGam -= NonLogTermS;
      break;
      // Sorption phases
    case DC_SUR_SPECIES:
    case DC_SUR_GROUP:
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
      // case DC_IESC_A:
      // case DC_IEWC_B:
      lnGam -= NonLogTerm;
      break;
    default:
      break;
    }
    return lnGam;
  }
}

//--------------------------------------------------------------------------------
/// Main call point for calculation of DC activity coefficients (lnGam vector)
///    formerly GammaCalc().
/// Controls various built-in models, as well as generic Phase script
/// calculation LinkMode is a parameter indicating the status of Gamma
/// calculations: LINK_TP_MODE - calculation of equations depending on TP only;
/// LINK_UX_MODE - calculation of equations depending on current
///      IPM approximation of the equilibrium state;
/// LINK_PP_MODE - calculation of integral phase properties after GEMIPM has
/// converged
///		needs to be implemented
/// \return status code (0 if o.k., non-zero values if there were problems
///     with surface complexation models)
long int TMultiBase::CalculateActivityCoefficients(long int LinkMode) {
  long int k, ka, j, jb, je = 0, jpb, jdb, ipb, jpe = 0, jde = 0, ipe = 0;
  // long int  jmb, jme=0, jsb, jse=0;
  // long int jphl=0, jlphc=0, jdqfc=0,  jrcpc=0;
  char *sMod;
  long int statusGam = 0, statusGC = 0, statusSACT = 0, SmMode = 0;
  double LnGam, pmpXFk;
  const BASE_PARAM *pa_p = base_param();

  ipm_logger->trace("CalculateActivityCoefficients {}", LinkMode);
  // calculating concentrations of species in multi-component phases
  switch (LinkMode) {
  case LINK_TP_MODE: // Built-in functions depending on T,P only
  {
    long int jdqfc = 0, jrcpc = 0; // jphl=0, jlphc=0,
    long int jmb, jme = 0, jsb, jse = 0;

    pm.FitVar[3] = 1.0; // resetting the IPM smoothing factor
    resetAqRelaxState();

    for (k = 0; k < pm.FIs; k++) { // loop on solution phases
      jb = je;
      je += pm.L1[k];
      if (pm.L1[k] == 1 && !(pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA ||
                             pm.PHC[k] == PH_FLUID)) // SD 13/12/19
        continue;
      // Indexes for extracting data from IPx, PMc and DMc arrays
      ipb = ipe;
      ipe += pm.LsMod[k * 3] * pm.LsMod[k * 3 + 1];
      jpb = jpe;
      jpe += pm.LsMod[k * 3] * pm.LsMod[k * 3 + 2];
      jdb = jde;
      jde += pm.LsMdc[k * 3] * pm.L1[k];
      sMod = pm.sMod[k];

      jmb = jme;
      jme += pm.LsMdc[k * 3 + 1] * pm.LsMdc[k * 3 + 2] * pm.L1[k];
      jsb = jse;
      jse += pm.LsMdc[k * 3 + 1] * pm.LsMdc[k * 3 + 2];

      double nxk = 1. / pm.L1[k];
      for (j = jb; j < je; j++) {
        if (pm.XF[k] <
            std::min(pm.DSM,
                     pm.PhMinM)) // pm.lowPosNum )   // workaround 10.03.2008 DK
          pm.Wx[j] = nxk; // need this eventually to avoid problems with zero
                          // mole fractions
        pm.fDQF[j] = 0.0; // cleaning fDQF in TP mode!
        pm.lnGmo[j] = pm.lnGam[j]; // saving activity coefficients in TP mode
      }
      // if( sMod[SGM_MODE] != SM_STNGAM ) This should not be the case anymore
      // DK 24.11.2010 continue;  // The switch below is for built-in functions
      // only!

      // the following section probably needs to be re-written to allow more
      // flexible combinations of fluid models for pure gases with gE mixing
      // models, scheme should probably be the same as in LINK_UX_MODE,
      // 03.06.2008 (TW)
      switch (pm.PHC[k]) {
      case PH_AQUEL:
      case PH_LIQUID:
      case PH_SINCOND:
      case PH_SINDIS:
      case PH_HCARBL:
      case PH_SIMELT:
      case PH_GASMIX:
      case PH_PLASMA:
      case PH_FLUID:
      case PH_ADSORPT: // Site balance based
      case PH_IONEX:   // Site balance based
                       // PH_SORPTION:
        SolModCreate(jb, jmb, jsb, jpb, jdb, k, ipb, sMod[SPHAS_TYP],
                     sMod[MIX_TYP], /* jphl, jlphc,*/ jdqfc /*,  jrcpc*/);
        // new solution models (TW, DK 2007)
        SolModParPT(k, sMod[SPHAS_TYP]);
        break;
        //     case PH_ADSSBEIL:  // site balance based
        //     case PH_SORPTION:
        //     case PH_POLYEL:  // New functionality of TSorpMod class
        //       SorpModCreate(jb, jmb, jsb, jpb, jdb, k, ipb, sMod[SPHAS_TYP],
        //                    sMod[MIX_TYP], /* jphl, jlphc,*/ jdqfc /*,
        //                    jrcpc*/);
        //       SorpModParPT(k, sMod[SPHAS_TYP]);
        //       break;
      default:
        break;
      }

      // move pointers
      //           jphl  +=  (pm.LsPhl[k*2]*2);
      //           jlphc += (pm.LsPhl[k*2 ]*pm.LsPhl[k*2+1]);
      jdqfc += (pm.LsMdc2[k * 3] * pm.L1[k]);
      jrcpc += (pm.LsMdc2[k * 3 + 1] * pm.L1[k]);

    } // k
  }
    ipm_logger->trace("CalculateActivityCoefficients - LINK_TP_MODE");
    break;

  case LINK_PP_MODE: // Mode of calculation of integral solution phase
                     // properties
    for (k = 0; k < pm.FIs; k++) { // loop on solution phases
      jb = je;
      je += pm.L1[k];
      if (pm.L1[k] <= 1 && !(pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA ||
                             pm.PHC[k] == PH_FLUID))
        continue;
      sMod = pm.sMod[k];
      switch (pm.PHC[k]) {
      case PH_AQUEL:
      case PH_LIQUID:
      case PH_SINCOND:
      case PH_SINDIS:
      case PH_HCARBL:
      case PH_SIMELT:
      case PH_GASMIX:
      case PH_PLASMA:
      case PH_FLUID:
      case PH_ADSORPT:
      case PH_IONEX:
        ipm_logger->trace("CalculateActivityCoefficients - LINK_PP_MODE");
        SolModExcessProp(
            k, sMod[SPHAS_TYP]); // extracting integral phase properties
        SolModIdealProp(/*jb,*/ k, sMod[SPHAS_TYP]);
        SolModStandProp(/*jb,*/ k, sMod[SPHAS_TYP]);
        SolModDarkenProp(/*jb,*/ k /*, sMod[SPHAS_TYP]*/);
        break;
      default:
        break;
      }
    } // k
    break;

  case LINK_UX_MODE:
    // Getting actual smoothing parameter
    SetSmoothingFactor(SmMode);
    // calculating DC concentrations after this IPM iteration
    CalculateConcentrations(pm.X, pm.XF, pm.XFA);
    if (sublat_relax_state.last_it != pm.IT) {
      sublat_relax_state.last_it = pm.IT;
      sublat_relax_state.max_lag = 0.0;
      for (auto &ph : sublat_relax_state.phases)
        ph.relaxed_valid = false;
    }
    if (aq_relax_state.last_it != pm.IT) {
      aq_relax_state.last_it = pm.IT;
      aq_relax_state.max_lag = 0.0;
      aq_relax_state.omega_eff = 1.0;
    }
    // cleaning activity coefficients
    for (j = 0; j < pm.L; j++) {
      pm.lnGam[j] = 0.;
      pm.Gamma[j] = 1.;
    }
    if (pm.E && pm.LO) // checking electrostatics
    {
      IS_EtaCalc(); //  calculating charges and charge densities
      if (pm.FIa > 0 && pm.XpsiA && pm.XpsiB && pm.XpsiC && pm.XpsiD && pm.XpsiZ)
        for (k = 0; k < pm.FIs; k++) {
          if (pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION ||
              pm.PHC[k] == PH_ADSSBEIL) {
            long int ist;
            ka = k - (pm.FIs - pm.FIa);
            if (ka < 0 || ka >= pm.FIa)
              continue;
            for (ist = 0; ist < MNST; ist++) // loop over surface types
            {
              pm.XpsiA[ka][ist] = 0.0; // cleaning Psi before GouyChapman()
              pm.XpsiB[ka][ist] = 0.0;
              pm.XpsiC[ka][ist] = 0.0;
              pm.XpsiD[ka][ist] = 0.0;
              pm.XpsiZ[ka][ist] = 0.0;
            } // ist
          }
        } // k
    } // pm.E
    break;
  default:
    Error("CalculateActivityCoefficients()",
          "Invalid LinkMode for a built-in solution model");
  }

  jpe = 0;
  jde = 0;
  ipe = 0;
  je = 0;
  long int jmb_sl = 0, jme_sl = 0;
  for (k = 0; k < pm.FI; k++) { // loop on phases
    jb = je;
    je += pm.L1[k];
    if (k >= pm.FIs || pm.L1[k] <= 1)
      goto END_LOOP;
    ka = k - (pm.FIs - pm.FIa);
    sMod = pm.sMod[k];
    // if( sMod[SGM_MODE] == SM_IDEAL )  Comm.out 29.11.2010 by DK to introduce
    // multi-site ideal models goto END_LOOP;
    pmpXFk = 0.; // Added 07.01.05 by KD
    for (j = jb; j < je; j++)
      pmpXFk += pm.X[j];
    if (pm.XF[k] < pm.DSM) // Bugfix by KD 09.08.2005 (bug report Th.Matschei)
      pm.XF[k] = pmpXFk;

    // Indexes for extracting data from IPx, PMc and DMc arrays
    ipb = ipe; // added 07.12.2006 by KD
    ipe += pm.LsMod[k * 3] * pm.LsMod[k * 3 + 1];
    jpb = jpe;
    jpe += pm.LsMod[k * 3] * pm.LsMod[k * 3 + 2]; // Changed 07.12.2006  by KD
    jdb = jde;
    jde += pm.LsMdc[k * 3] * pm.L1[k];
    jmb_sl = jme_sl;
    jme_sl += pm.LsMdc[k * 3 + 1] * pm.LsMdc[k * 3 + 2] * pm.L1[k];

    if (LinkMode == LINK_UX_MODE &&
        sMod[SGM_MODE] ==
            SM_STNGAM) {   // check that SGM_MODE for adsorption or multi-site
                           // ideal SS is not SM_IDEAL in Phase records!
      switch (pm.PHC[k]) { // calculating activity coefficients using built-in
                           // functions
      case PH_AQUEL:       // DH III variant consistent with HKF
        if (pmpXFk > pm.DSM && pm.X[pm.LO] > pm.XwMinM && pm.IC > pa_p->ICmin) {
          switch (sMod[SPHAS_TYP]) {
          case SM_AQDH3:
          case SM_AQDH2:
          case SM_AQDH1:
          case SM_AQDHS:
          case SM_AQDHH:
          case SM_AQDAV:
          case SM_AQSIT:
          case SM_AQPITZ:
          case SM_AQEXUQ:
          case SM_AQELVIS:
            SolModActCoeff(k, sMod[SPHAS_TYP]);
            break;
          default:
            break;
          }
        }
        goto END_LOOP;
        break;
      case PH_GASMIX:
      case PH_PLASMA:
      case PH_FLUID:
        if (pmpXFk > pm.DSM && pm.XF[k] > pa_p->PhMin) {
          if (sMod[SPHAS_TYP] == SM_CGFLUID) // CG EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
          if (sMod[SPHAS_TYP] == SM_PRFLUID) // PRSV EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
          if (sMod[SPHAS_TYP] == SM_SRFLUID) // SRK EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
          if (sMod[SPHAS_TYP] == SM_PR78FL) // PR78 EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
          if (sMod[SPHAS_TYP] == SM_CORKFL) // CORK EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
          if (sMod[SPHAS_TYP] == SM_STFLUID) // STP EoS fluid model
            SolModActCoeff(k, sMod[SPHAS_TYP]);
        }
        goto END_LOOP;
        break;
      case PH_LIQUID:
      case PH_SIMELT:
      case PH_SINCOND:
      case PH_SINDIS:
      case PH_HCARBL:
      case PH_ADSORPT:
      case PH_IONEX:
        if (pmpXFk > pm.DSM) { // solid and liquid mixtures
          switch (sMod[SPHAS_TYP]) {
          case SM_IDEAL:  // Ideal (multi-site) model (DK 29.11.2010)
          case SM_BERMAN: // Non-ideal (multi-site) model (DK 07.12.2010)
          case SM_CEF: // multi-site non-ideal ss model (CALPHAD) DK 15.08.2014
          case SM_MBW: // Modified Bragg-Williams model, [Vinograd et al. 2018]
          case SM_REDKIS:  // Redlich-Kister model (binary)
          case SM_MARGB:   // Subregular Margules model (binary)
          case SM_MARGT:   // Regular Margules model (ternary)
          case SM_GUGGENM: // Redlich-Kister model (multicomponent), 2007 (TW)
          case SM_VANLAAR: // VanLaar model (multicomponent), 2007 (TW)
          case SM_REGULAR: // Regular model (multicomponent), 2007 (TW)
          case SM_NRTLLIQ: // NRTL model (multicomponent), 03.06.2007 (TW)
          case SM_WILSLIQ: // Wilson model (multicomponent), 09.06.2007 (TW)
            SolModActCoeff(k, sMod[SPHAS_TYP]);
            break;
          case SM_SURCOM: // new SCMs with site balances
            SolModActCoeff(k, sMod[SPHAS_TYP]);
            break;
          default:
            break;
          }
        }
        goto END_LOOP;
        break;
      case PH_POLYEL:   // PoissonBoltzmann( q, jb, je, k ); break;
      case PH_SORPTION: // electrostatic potenials from Gouy-Chapman eqn
        if (pm.PHC[0] == PH_AQUEL && pmpXFk > pm.DSM &&
            (pm.XFA[0] > pm.XwMinM && pm.XF[0] > pm.DSM)) {
          if (pm.E) {
            statusGC = GouyChapman(jb, je, k);
            if (ka >= 0 && ka < pm.FIa && pm.FitVar[4] >= 0.0 &&
                SmoothingFactor() >= 0.999)
              relaxEDLPotentials(ka);
            // PoissonBoltzmann( q, jb, je, k )
          }
          // Calculating surface activity coefficient terms
          statusSACT = SurfaceActivityCoeff(jb, je, jpb, jdb, k);
        }
        break;
      case PH_ADSSBEIL: // Extension of electrostatic models to site-balance SCM
        if (pm.PHC[0] == PH_AQUEL && pmpXFk > pm.DSM &&
            (pm.XFA[0] > pm.XwMinM && pm.XF[0] > pm.DSM)) {
          if (pm.E) {
            statusGC = GouyChapman(jb, je, k);
            if (ka >= 0 && ka < pm.FIa && pm.FitVar[4] >= 0.0 &&
                SmoothingFactor() >= 0.999)
              relaxEDLPotentials(ka);
            // PoissonBoltzmann( q, jb, je, k )
          }
          // Calculating surface activity coefficient terms & populating XFTS / lnSAC
          statusSACT = SurfaceActivityCoeff(jb, je, jpb, jdb, k);
          // For site-balance SCMs, site mole balances already simulate the competitive
          // Langmuir isotherm terms, so reset lnGam to prevent double-counting in chemical potential
          for (j = jb; j < je; j++) {
            pm.lnGam[j] = 0.0;
            if (pm.lnSACT)
              pm.lnSACT[j] = 0.0;
            int ja = j - (pm.Ls - pm.Lads);
            if (pm.lnSAC && ja >= 0 && ja < pm.Lads) {
              pm.lnSAC[ja][0] = 0.0;
              pm.lnSAC[ja][1] = 0.0;
            }
          }
        }
        break;
      default:
        goto END_LOOP;
      } // end switch
    } // end if LinkMode == LINK_UX_MODE

    if (!calculateActivityCoefficients_scripts(LinkMode, k, jb, jpb, jdb, ipb,
                                               pmpXFk))
      goto END_LOOP;

  END_LOOP:
    if (LinkMode == LINK_TP_MODE) // TP mode - added 04.03.2008 by DK
    {
      for (j = jb; j < je; j++) {
        if (pm.XF[k] < pm.DSM) // workaround 10.03.2008 DK
          pm.Wx[j] = 0.0;      //
        LnGam = pm.lnGmo[j];
        pm.lnGam[j] = LnGam;
        if (fabs(LnGam) < 700.)
          pm.Gamma[j] = PhaseSpecificGamma(j, jb, je, k, 0);
        else
          pm.Gamma[j] = 1.0;
      }
    } else if (LinkMode == LINK_UX_MODE) // Bugfix! DK 06.04.11
    {                                    // Real mode for activity coefficients
      if (k == 0 && pm.PHC[k] == PH_AQUEL && pm.LO >= 0 && pm.LO < je &&
          pm.X[pm.LO] > pm.XwMinM && pm.sMod[k][SGM_MODE] != SM_IDEAL) {
        // Guard against transient quadratic activity-model overflow during
        // near-dry-out iterates (e.g., THelgeson/TDavies at tiny X[LO]).
        for (long int jj = jb; jj < je; ++jj) {
          if (!std::isfinite(pm.lnGam[jj]))
            pm.lnGam[jj] = 0.0;
          else
            pm.lnGam[jj] = std::clamp(pm.lnGam[jj], -100.0, 100.0);
        }
      }
      if (k == 0 && pm.PHC[k] == PH_AQUEL && pm.LO >= 0 && pm.LO < je &&
          pm.X[pm.LO] > pm.XwMinM && pm.sMod[k][SGM_MODE] != SM_IDEAL &&
          pm.FitVar[4] >= 0.0 && SmoothingFactor() >= 0.999) {
        if (aq_relax_state.prev_used.size() != static_cast<size_t>(je) ||
            aq_relax_state.prev_res.size() != static_cast<size_t>(je) ||
            aq_relax_state.prev_active.size() != static_cast<size_t>(je)) {
          aq_relax_state.prev_used.assign(static_cast<size_t>(je), 0.0);
          aq_relax_state.prev_res.assign(static_cast<size_t>(je), 0.0);
          aq_relax_state.prev_active.assign(static_cast<size_t>(je), 0);
          aq_relax_state.has_prev = false;
          aq_relax_state.r_hist = {0.0, 0.0, 0.0, 0.0, 0.0};
          aq_relax_state.r_hist_len = 0;
          aq_relax_state.r_hist_pos = 0;
        }
        const double used_lo = pm.F0[pm.LO];
        const double raw_F0_lo = pm.lnGmM[pm.LO] + pm.lnGam[pm.LO];
        const double res_lo = raw_F0_lo - used_lo;
        double max_raw_dF0 = std::fabs(res_lo);
        double res_dom = res_lo;
        double r_norm2 = 0.0;
        double s_uu = 0.0, s_ur = 0.0, s_rr = 0.0, dot_rr = 0.0;
        long int n_common = 0;
        const double active_cut =
            std::max(pm.DcMinM * 100.0, pm.XF[0] * 1.0e-12);
        for (long int jj = jb; jj < je; ++jj) {
          const bool is_act = (jj == pm.LO || pm.X[jj] > active_cut);
          if (!is_act)
            continue;
          const double used_j = pm.F0[jj];
          const double raw_j = pm.lnGmM[jj] + pm.lnGam[jj];
          const double res_j = raw_j - used_j;
          const double df = std::fabs(res_j);
          r_norm2 += res_j * res_j;
          if (df > max_raw_dF0) {
            max_raw_dF0 = df;
            res_dom = res_j;
          }
          const size_t sj = static_cast<size_t>(jj);
          if (aq_relax_state.has_prev && aq_relax_state.prev_active[sj]) {
            const double du = used_j - aq_relax_state.prev_used[sj];
            const double dr = res_j - aq_relax_state.prev_res[sj];
            s_uu += du * du;
            s_ur += du * dr;
            s_rr += dr * dr;
            dot_rr += res_j * aq_relax_state.prev_res[sj];
            n_common++;
          }
        }
        // Trigger diagnostics still monitor H2O@ or dominant solute when H2O@
        // is pinned at the lnGam clamp; step sizing uses the full vector ABBmin.
        const bool track_dom =
            (std::fabs(res_lo) < 1.0e-6 && max_raw_dF0 > 1.0e-3);
        const double res_track = track_dom ? res_dom : res_lo;
        const bool flipped_sign = (n_common > 0) && (dot_rr < 0.0);
        if (flipped_sign && max_raw_dF0 > 1.0e-5) {
          aq_relax_state.rev_streak++;
          aq_relax_state.mono_streak = 0;
        } else if (max_raw_dF0 > 1.0e-5) {
          aq_relax_state.rev_streak = 0;
          if (n_common > 0 && dot_rr > 0.0)
            aq_relax_state.mono_streak++;
          else
            aq_relax_state.mono_streak = 0;
        }
        const bool large_sign_rev =
            flipped_sign &&
            (std::fabs(res_track) > 0.1 ||
             (aq_relax_state.active && std::fabs(res_track) > 1.0e-3));
        const bool small_2cycle =
            (!aq_relax_state.active) && (aq_relax_state.rev_streak >= 4) &&
            (pm.IT >= 15) && (pm.PCI > pm.DXM);
        const bool extreme_shock =
            (std::fabs(res_lo) > 20.0 || max_raw_dF0 > 20.0);
        const bool big_shock =
            extreme_shock ||
            ((pm.IT >= 2) && (std::fabs(res_lo) > 3.0 || max_raw_dF0 > 5.0));
        // Never throttle recovery when raw_F0_lo relaxes back toward 0 from a spike
        const bool recovering =
            (std::fabs(raw_F0_lo) < std::fabs(used_lo) - 1.0) &&
            (std::fabs(used_lo) > 10.0);
        double r_hist_max = 0.0;
        for (int hi = 0; hi < aq_relax_state.r_hist_len; ++hi)
          r_hist_max = std::max(r_hist_max, aq_relax_state.r_hist[hi]);
        if (!aq_relax_state.active &&
            (large_sign_rev || big_shock || small_2cycle)) {
          aq_relax_state.active = true;
          aq_relax_state.omega =
              (small_2cycle && !big_shock && !large_sign_rev) ? 0.5 : 0.2;
        } else if (aq_relax_state.active) {
          const double aq_omega_max =
              (!big_shock && max_raw_dF0 < 1.0) ? 1.0 : 0.75;
          if (n_common > 0 && s_ur < -1.0e-18 && s_rr > 1.0e-18 &&
              s_uu > 1.0e-18) {
            const double w_bb2 = -s_ur / s_rr;
            const double w_bb1 = -s_uu / s_ur;
            const double tau = (s_ur * s_ur) / (s_uu * s_rr);
            const double w_abb = (tau < 0.8) ? w_bb2 : w_bb1;
            aq_relax_state.omega = std::clamp(w_abb, 0.03, aq_omega_max);
          } else if ((large_sign_rev ||
                      (flipped_sign && aq_relax_state.rev_streak >= 2)) &&
                     (aq_relax_state.r_hist_len == 0 ||
                      r_norm2 > 1.05 * r_hist_max ||
                      aq_relax_state.rev_streak >= 3)) {
            aq_relax_state.omega = std::max(0.03, aq_relax_state.omega * 0.7);
          } else if (!big_shock && aq_relax_state.mono_streak >= 2) {
            aq_relax_state.omega =
                std::min(aq_omega_max, aq_relax_state.omega * 1.25);
          }
        }
        double om = aq_relax_state.active ? aq_relax_state.omega : 1.0;
        const double max_step_dF0 = std::max(std::fabs(res_lo), max_raw_dF0);
        if (big_shock && !recovering && max_step_dF0 > 3.0)
          om = std::min(om, 2.0 / max_step_dF0);
        aq_relax_state.omega_eff = om;
        aq_relax_state.r_hist[aq_relax_state.r_hist_pos] = r_norm2;
        aq_relax_state.r_hist_pos = (aq_relax_state.r_hist_pos + 1) % 5;
        if (aq_relax_state.r_hist_len < 5)
          aq_relax_state.r_hist_len++;
        for (long int jj = jb; jj < je; ++jj) {
          const size_t sj = static_cast<size_t>(jj);
          const bool is_act = (jj == pm.LO || pm.X[jj] > active_cut);
          aq_relax_state.prev_active[sj] = is_act ? 1 : 0;
          if (is_act) {
            const double used_j = pm.F0[jj];
            const double raw_j = pm.lnGmM[jj] + pm.lnGam[jj];
            aq_relax_state.prev_used[sj] = used_j;
            aq_relax_state.prev_res[sj] = raw_j - used_j;
          }
        }
        aq_relax_state.has_prev = true;
      }
      if (k < pm.FIs && phaseIsSublatticeSS(k)) {
        relaxSublatticePhase(k, jb, je, jmb_sl, jpb);
      }
      double lnGamG;
      for (j = jb; j < je; j++) {
        if (pm.DCC[j] == DC_AQ_SURCOMP) // Workaround for aqueous surface
                                        // complexes DK 22.07.09
        {
          pm.lnGam[j] = 0.0;
          lnGamG = 0.0;
        } else
          lnGamG = PhaseSpecificGamma(j, jb, je, k, 1);
        LnGam = pm.lnGam[j];
        if (fabs(lnGamG) > 1e-9)
          LnGam += lnGamG;
        pm.lnGmo[j] = LnGam;
        if (fabs(LnGam) < 700.)
          pm.Gamma[j] = PhaseSpecificGamma(j, jb, je, k, 0);
        else
          pm.Gamma[j] = 1.0;
        if (pm.DCC[j] ==
            DC_AQ_SURCOMP) // bugfix 18.11.2017 by DK for K aq species
          pm.Gamma[j] = 1.0;
        pm.F0[j] = DC_PrimalChemicalPotentialUpdate(j, k);
        pm.G[j] = pm.G0[j] + pm.fDQF[j] + pm.F0[j];
      }
    }
  } // k - end loop over phases

  if (statusGC)
    return statusGC;
  if (statusSACT)
    return statusSACT;
  return statusGam;
}

//--------------------------------------------------------------------------------
/// Wrapper calls for creating multi-component mixing models for phases
/// using  TSolMod class. Now including multi-site ideal and scripted models
//
void TMultiBase::SolModCreate(
    long int jb, long int jmb, long int jsb, long int jpb, long int jdb,
    long int k, long int ipb, char ModCode, char MixCode,
    /* long int jphl, long int jlphc, */ long int jdqfc /*, long int  jrcpc*/) {
  double *aZ, *aM; //, *aVol;
  // long int *aIPx;
  // char *DCCp;
  SolutionData sd;
  sd.NSpecies = pm.L1[k]; // Number of components (end members) in the phase
  sd.NParams = pm.LsMod[k * 3]; // Number of interaction parameters
  sd.NPcoefs =
      pm.LsMod[k * 3 + 2]; // and number of coefs per parameter in PMc table
  sd.MaxOrder = pm.LsMod[k * 3 + 1]; // max. parameter order (cols in IPx)
  sd.NPperDC = pm.LsMdc[k * 3]; // Number of non-ideality coeffs per one DC in
                                // multicomponent phase
  sd.NSublat =
      pm.LsMdc[k * 3 +
               1]; // Number of site types (sublattices) for multi-site SS model
  sd.NMoiet = pm.LsMdc[k * 3 + 2]; // Number of moieties for multi-site SS model
  sd.Mod_Code = ModCode;
  sd.Mix_Code = MixCode;

  // new objects to Phase 06/06/12
  //    sd.NlPhs = pm.LsPhl[k*2];
  //    sd.NlPhC = pm.LsPhl[k*2+1];
  sd.NDQFpDC = pm.LsMdc2[k * 3];
  //    sd.NrcPpDC = pm.LsMdc2[k*3+1];

  if (phSolMod[k])
    if (phSolMod[k]->testSizes(&sd)) {
      phSolMod[k]->UpdatePT(pm.Tc, pm.P);
      return; // using old allocation and setup of the solution model
    }

  // properties generic to all models
  sd.arIPx = pm.IPx + ipb; // Pointer to list of indexes for non-ideal solutions
                           // -> NPar x MaxOrd
  sd.arIPc =
      pm.PMc + jpb; // Interaction parameter coefficients f(TP) -> NPar x NPcoef
  sd.arDCc =
      pm.DMc + jdb; // End-member parameter coefficients f(TPX) -> NComp x NP_DC
  sd.arWx = pm.Wx + jb;       // End member mole fractions
  sd.arlnGam = pm.lnGam + jb; // End member ln activity coeffs

  sd.arlnDQFt = pm.lnDQFt + jb; // End member ln activity coeffs
  sd.arlnRcpt = pm.lnRcpt + jb; // End member ln activity coeffs
  sd.arlnExet = pm.lnExet + jb; // End member ln activity coeffs
  sd.arlnCnft = pm.lnCnft + jb; // End member ln activity coeffs
  sd.arCTermt = pm.CTerms + jb; // End member coulombic terms

  sd.aphVOL = pm.FVOL + k;
  sd.DC_Codes =
      pm.DCC + jb; // pointer to Dcomp class codes (added 02.05.2010 TW)
  sd.arMoiSN =
      pm.MoiSN + jmb; // Pointer to sublattice-moiety multiplicity array
  sd.arSitFr =
      pm.SitFr + jsb;      // Pointer to sublattice-moiety multiplicity array
  sd.arGEX = pm.fDQF + jb; // DQF parameters or pure-gas fugacities
  sd.arPparc = pm.Pparc + jb;
  sd.TP_Code = &pm.dcMod[jb];
  sd.T_k = pm.Tc;
  sd.P_bar = pm.P;

  // new objects to Phase 06/06/12
  //    sd.arPhLin = pm.PhLin+jphl;
  //    sd.lPhc = pm.lPhc+ jlphc;
  sd.arDQFc = pm.DQFc + jdqfc;
  //    sd.rcpc = pm.rcpc+ jrcpc;

  // specific properties
  aM = pm.Y_m + jb;
  aZ = pm.EZ + jb;
  sd.arVol = pm.Vol + jb;
  sd.arSM = pm.SM + jb;
  auto phase_name = char_array_to_string(pm.SF[k] + MAXSYMB, MAXPHNAME);
  strip(phase_name);
  sd.phaseName = phase_name;

  TSolMod *mySM = nullptr;

  // creating instances of subclasses of TSolMod base class
  switch (ModCode) {

  case SM_OTHER: // Hard-coded solid solution models (selected by phase name)
  {
    TModOther *myPT = new TModOther(&sd, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_VANLAAR: // Van Laar solid solution model (multicomponent)
  {
    TVanLaar *myPT = new TVanLaar(&sd);
    mySM = myPT;
    break;
  }
    // break;

  case SM_REGULAR: // Regular solid solution model (multicomponent)
  {
    TRegular *myPT = new TRegular(&sd);
    mySM = myPT;
    break;
  }

  case SM_GUGGENM: // Redlich-Kister solid solution model (multicomponent)
  {
    TRedlichKister *myPT = new TRedlichKister(&sd);
    mySM = myPT;
    break;
  }

  case SM_NRTLLIQ: // NRTL liquid solution model (multicomponent)
  {
    TNRTL *myPT = new TNRTL(&sd);
    mySM = myPT;
    break;
  }

  case SM_WILSLIQ: // Wilson liquid solution model (multicomponent)
  {
    TWilson *myPT = new TWilson(&sd);
    mySM = myPT;
    break;
  }

  case SM_MARGT: // Margules ternary (regular) solid solution model
  {
    TMargules *myPT = new TMargules(&sd);
    mySM = myPT;
    break;
  }

  case SM_MARGB: // Margules binary (subregular) solid solution model
  {
    TSubregular *myPT = new TSubregular(&sd);
    mySM = myPT;
    break;
  }

  case SM_REDKIS: // Gugenheim binary (REdlich-Kister) solid solution
  {
    TGuggenheim *myPT = new TGuggenheim(&sd);
    mySM = myPT;
    break;
  }

  case SM_AQPITZ: // Pitzer aqueous electrolyte model (multicomponent)
  {
    TPitzer *myPT = new TPitzer(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQSIT: // SIT aqueous electrolyte model (multicomponent)
  {
    TSIT *myPT = new TSIT(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQEXUQ: // EUNIQUAC aqueous electrolyte model (multicomponent)
  {
    TEUNIQUAC *myPT = new TEUNIQUAC(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }
    /*
            case SM_AQELVIS:  // ELVIS aqueous electrolyte model
       (multicomponent)
            {
                    TELVIS* myPT = new TELVIS( &sd, aM, aZ, pm.denW, pm.epsW );
                    mySM = (TSolMod*)myPT;
                    break;
            }
    */
  case SM_AQDH3: // extended Debye-Hueckel aqueous electrolyte model (Karpov
                 // version)
  {
    TKarpov *myPT = new TKarpov(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQDH2: // Debye-Hueckel aqueous electrolyte model
  {
    TDebyeHueckel *myPT = new TDebyeHueckel(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQDH1: // Debye-Hueckel limiting law aqueous electrolyte model
  {
    TLimitingLaw *myPT = new TLimitingLaw(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQDHS: // extended Debye-Hueckel aqueous electrolyte model (Shvarov
                 // version)
  {
    TShvarov *myPT = new TShvarov(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQDHH: // extended Debye-Hueckel aqueous electrolyte model (Helgeson
                 // version)
  {
    THelgeson *myPT = new THelgeson(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_AQDAV: // Davies aqueous electrolyte model (in NEA TDB version)
  {
    TDavies *myPT = new TDavies(&sd, aM, aZ, pm.denW, pm.epsW);
    mySM = myPT;
    break;
  }

  case SM_PRFLUID: // PRSV fluid mixture (multicomponent)
  {
    TPRSVcalc *myPT = new TPRSVcalc(&sd);
    mySM = myPT;
    break;
  }

  case SM_CGFLUID: // CG fluid mixture (multicomponent)
  {
    TCGFcalc *myPT = new TCGFcalc(&sd, pm.FWGT + k, pm.X + jb);
    mySM = myPT;
    break;
  }

  case SM_SRFLUID: // SRK fluid mixture (multicomponent)
  {
    TSRKcalc *myPT = new TSRKcalc(&sd);
    mySM = myPT;
    break;
  }

  case SM_PR78FL: // PR78 fluid mixture (multicomponent)
  {
    TPR78calc *myPT = new TPR78calc(&sd);
    mySM = myPT;
    break;
  }

  case SM_CORKFL: // CORK fluid mixture (multicomponent)
  {
    TCORKcalc *myPT = new TCORKcalc(&sd);
    mySM = myPT;
    break;
  }

  case SM_STFLUID: // STP fluid mixture (H2O-CO2)
  {
    TSTPcalc *myPT = new TSTPcalc(&sd);
    mySM = myPT;
    break;
  }

  case SM_BERMAN: // Non-ideal (multi-site) model
  {
    TBerman *myPT = new TBerman(&sd, pm.G0 + jb);
    mySM = myPT;
    break;
  }
  case SM_CEF: // Non-ideal (multi-site) model (CALPHAD)
  {
    TCEFmod *myPT = new TCEFmod(&sd, pm.G0 + jb);
    mySM = myPT;
    break;
  }

  case SM_MBW: {
    TMBWmod *myPT = new TMBWmod(&sd, pm.G0 + jb);
    mySM = myPT;
    break;
  }

  case SM_IDEAL: {
    TIdeal *myPT = new TIdeal(&sd);
    mySM = myPT;
    break;
  }
  // case SM_USERDEF:
  case SM_SURCOM: {
    TSCM_NEM *myPT = new TSCM_NEM(&sd);
    mySM = myPT;
    break;
  }
  default:
    break;
  }
  if (phSolMod[k])
    delete phSolMod[k];

  phSolMod[k] = mySM; // set up new pointer for the solution model
  if (mySM && TSolMod::solmod_logger->should_log(spdlog::level::debug)) {
    phSolMod[k]->to_json_file(std::string("solmod_") + std::to_string(k) +
                              ".json");
  }
}

/// Wrapper call for calculation of temperature and pressure correction
/// uses TSolMod class
void TMultiBase::SolModParPT(long int k, char ModCode) {
  // Extended constructor to connect to params, coeffs, and mole fractions
  switch (ModCode) { // solid and liquid solutions
  // case SM_USERDEF:
  case SM_IDEAL:
  case SM_VANLAAR:
  case SM_REGULAR:
  case SM_GUGGENM:
  case SM_NRTLLIQ:
  case SM_WILSLIQ: /* old ss models */
  case SM_MARGT:
  case SM_MARGB:
  case SM_REDKIS:
  case SM_BERMAN:
  case SM_CEF: /* new ss models */
  case SM_MBW: /* new mbw model */
  case SM_SURCOM:
  // aqueous DH models
  case SM_AQDH3:
  case SM_AQDH2:
  case SM_AQDH1:
  case SM_AQDHH:
  case SM_AQDHS:
  case SM_AQDAV:
  // aqueous SIT models
  case SM_AQPITZ:
  case SM_AQSIT:
  case SM_AQEXUQ:
  case SM_AQELVIS:
  // fluid (gas) models
  case SM_PRFLUID:
  case SM_CGFLUID:
  case SM_SRFLUID:
  case SM_PR78FL:
  case SM_CORKFL:
  case SM_STFLUID: {
    if (!phSolMod || !phSolMod[k]) {
      break;
    }
    TSolMod *mySM = phSolMod[k];
    mySM->PTparam();
    break;
  }
  default:
    break;
  }
}

/// Wrapper call for calculation of activity coefficients
/// uses TSolMod class
void TMultiBase::SolModActCoeff(long int k, char ModCode) {
  switch (ModCode) { // solid and liquid solutions
  // case SM_USERDEF:
  case SM_IDEAL:
  case SM_VANLAAR:
  case SM_REGULAR:
  case SM_GUGGENM:
  case SM_NRTLLIQ:
  case SM_WILSLIQ: /* old ss models */
  case SM_MARGT:
  case SM_MARGB:
  case SM_REDKIS:
  case SM_BERMAN:
  case SM_CEF:
  case SM_MBW:
  case SM_SURCOM:
  // aqueous DH models
  case SM_AQDH3:
  case SM_AQDH2:
  case SM_AQDH1:
  case SM_AQDHH:
  case SM_AQDHS:
  case SM_AQDAV:
  // aqueous SIT models
  case SM_AQPITZ:
  case SM_AQSIT:
  case SM_AQEXUQ:
  case SM_AQELVIS:
  // fluid (gas) models
  case SM_PRFLUID:
  case SM_CGFLUID:
  case SM_SRFLUID:
  case SM_PR78FL:
  case SM_CORKFL:
  case SM_STFLUID: {
    if (!phSolMod || !phSolMod[k]) {
      break;
    }
    TSolMod *mySM = phSolMod[k];
    mySM->MixMod();
    if (TSolMod::solmod_logger->should_log(spdlog::level::debug)) {
      phSolMod[k]->to_text_file(
          std::string("solmod_act_coef_") + std::to_string(k) + ".txt", true);
    }
    break;
  }
  default:
    break;
  }
}

/// Wrapper call for calculation of bulk phase excess properties
/// uses TSolMod class
void TMultiBase::SolModExcessProp(long int k, char ModCode) {

  // order of phase properties: G, H, S, CP, V, A, U
  long int j;
  double Gex, Hex, Sex, CPex, Vex, Aex, Uex;
  double zex[7];

  for (j = 0; j < 7; j++) {
    zex[j] = 0.0;
  }
  // insert cases for old solution and activity models
  switch (ModCode) {
  // case SM_USERDEF:  case SM_IDEAL:
  case SM_VANLAAR:
  case SM_REGULAR:
  case SM_GUGGENM:
  case SM_NRTLLIQ:
  case SM_WILSLIQ: /* old ss models */
  case SM_MARGT:
  case SM_MARGB:
  case SM_REDKIS:
  case SM_BERMAN:
  case SM_CEF:
  case SM_MBW:
  case SM_SURCOM:
  // aqueous DH models
  case SM_AQDH3:
  case SM_AQDH2:
  case SM_AQDH1:
  case SM_AQDHH:
  case SM_AQDHS:
  case SM_AQDAV:
  // aqueous SIT models
  case SM_AQPITZ:
  case SM_AQSIT:
  case SM_AQEXUQ:
  case SM_AQELVIS:
  // fluid (gas) models
  case SM_PRFLUID:
  case SM_CGFLUID:
  case SM_SRFLUID:
  case SM_PR78FL:
  case SM_CORKFL:
  case SM_STFLUID: {
    if (!phSolMod || !phSolMod[k]) {
      break;
    }
    TSolMod *mySM = phSolMod[k];
    mySM->ExcessProp(zex);
    break;
  }
  default:
    break;
  }
  // assignments
  Gex = zex[0];
  Hex = zex[1];
  Sex = zex[2];
  CPex = zex[3];
  Vex = zex[4];
  Aex = zex[5];
  Uex = zex[6];
  ipm_logger->debug("Assignment of calculated excess properties of mixing [2] "
                    "Gex={} Hex={} Sex={} CPex={}",
                    Gex, Hex, Sex, CPex);
  pm.GPh[k][2] = Gex;
  pm.HPh[k][2] = Hex;
  pm.SPh[k][2] = Sex;
  pm.CPh[k][2] = CPex;
  pm.VPh[k][2] = Vex;
  pm.APh[k][2] = Aex;
  pm.UPh[k][2] = Uex;
}

/// Wrapper call for calculation of bulk phase ideal mixing properties
void TMultiBase::SolModIdealProp(/*long int jb,*/ long int k, char ModCode) {
  // order of phase properties: G, H, S, CP, V, A, U
  long int j;
  double Gid, Hid, Sid, CPid, Vid, Aid, Uid;
  double zid[7];

  for (j = 0; j < 7; j++) {
    zid[j] = 0.0;
  }
  // needs to check for DC class state to catch ideal gas phase case
  switch (ModCode) { // check what solution phase (ideal gas?)
  // case SM_USERDEF:
  case SM_IDEAL:
  case SM_VANLAAR:
  case SM_REGULAR:
  case SM_GUGGENM:
  case SM_NRTLLIQ:
  case SM_WILSLIQ: /* old ss models */
  case SM_MARGT:
  case SM_MARGB:
  case SM_REDKIS:
  case SM_BERMAN:
  case SM_CEF:
  case SM_MBW:
  case SM_SURCOM:
  // aqueous DH models
  case SM_AQDH3:
  case SM_AQDH2:
  case SM_AQDH1:
  case SM_AQDHH:
  case SM_AQDHS:
  case SM_AQDAV:
  // aqueous SIT models
  case SM_AQPITZ:
  case SM_AQSIT:
  case SM_AQEXUQ:
  case SM_AQELVIS:
  // fluid (gas) models
  case SM_PRFLUID:
  case SM_CGFLUID:
  case SM_SRFLUID:
  case SM_PR78FL:
  case SM_CORKFL:
  case SM_STFLUID: {
    if (!phSolMod || !phSolMod[k]) {
      break;
    }
    TSolMod *mySM = phSolMod[k];
    mySM->IdealProp(zid);
    break;
  }
  default:
    break;
  }
  // assignments
  Gid = zid[0];
  Hid = zid[1];
  Sid = zid[2];
  CPid = zid[3];
  Vid = zid[4];
  Aid = zid[5];
  Uid = zid[6];
  ipm_logger->debug("Assignment of calculated excess properties of mixing [1] "
                    "Gid={} Hid={} Sid={} CPid={}",
                    Gid, Hid, Sid, CPid);
  pm.GPh[k][1] = Gid;
  pm.HPh[k][1] = Hid;
  pm.SPh[k][1] = Sid;
  pm.CPh[k][1] = CPid;
  pm.VPh[k][1] = Vid;
  pm.APh[k][1] = Aid;
  pm.UPh[k][1] = Uid;
}

/// Wrapper call for retrieving bulk phase Darken quadratic terms
void TMultiBase::SolModDarkenProp(
    /*long int jb,*/ long int k /*, char ModCode*/) {
  // order of phase properties: G, H, S, CP, V, A, U
  long int j;
  double Gdq, Hdq, Sdq, CPdq, Vdq, Adq, Udq;
  double zdq[7];

  for (j = 0; j < 7; j++) {
    zdq[j] = 0.0;
  }

  // data object for derivative properties needs to be added in Multi and DODs
  // in scripts assignments
  Gdq = zdq[0];
  Hdq = zdq[1];
  Sdq = zdq[2];
  CPdq = zdq[3];
  Vdq = zdq[4];
  Adq = zdq[5];
  Udq = zdq[6];
  ipm_logger->debug("Assignment of calculated Darken terms of mixing [2] "
                    "Gdq={} Hdq={} Sdq={} CPdq={}",
                    Gdq, Hdq, Sdq, CPdq);
  pm.GPh[k][3] = Gdq;
  pm.HPh[k][3] = Hdq;
  pm.SPh[k][3] = Sdq;
  pm.CPh[k][3] = CPdq;
  pm.VPh[k][3] = Vdq;
  pm.APh[k][3] = Adq;
  pm.UPh[k][3] = Udq;
}

/// Wrapper call for retrieving bulk phase standard state terms
void TMultiBase::SolModStandProp(/*long int jb,*/ long int k, char ModCode) {
  // order of phase properties: G, H, S, CP, V, A, U
  long int j;
  double Gst = 0., Hst = 0., Sst = 0., CPst = 0., Vst = 0., Ast = 0., Ust = 0.;
  double zst[7];

  // add if statement that checks DC class code (aqueous or not)
  for (j = 0; j < 7; j++) {
    zst[j] = 0.0;
  }
  // needs to check for DC class state to catch ideal gas phase case
  switch (ModCode) { // check what solution phase (ideal gas?)
  // case SM_USERDEF:
  case SM_IDEAL:
  case SM_VANLAAR:
  case SM_REGULAR:
  case SM_GUGGENM:
  case SM_NRTLLIQ:
  case SM_WILSLIQ: /* old ss models */
  case SM_MARGT:
  case SM_MARGB:
  case SM_REDKIS:
  case SM_BERMAN:
  case SM_CEF:
  case SM_MBW:
  case SM_SURCOM:
  // aqueous DH models
  case SM_AQDH3:
  case SM_AQDH2:
  case SM_AQDH1:
  case SM_AQDHH:
  case SM_AQDHS:
  case SM_AQDAV:
  // aqueous SIT models
  case SM_AQPITZ:
  case SM_AQSIT:
  case SM_AQEXUQ:
  case SM_AQELVIS:
  // fluid (gas) models
  case SM_PRFLUID:
  case SM_CGFLUID:
  case SM_SRFLUID:
  case SM_PR78FL:
  case SM_CORKFL:
  case SM_STFLUID: {
    if (!phSolMod || !phSolMod[k]) {
      break;
    }
    TSolMod *mySM = phSolMod[k];
    mySM->StandardProp(zst);
    break;
  }
  default:
    break;
  }
  // assignments
  Gst = zst[0];
  Hst = zst[1];
  Sst = zst[2];
  CPst = zst[3];
  Vst = zst[4];
  Ast = zst[5];
  Ust = zst[6];
  ipm_logger->debug("Assignment of calculated standard (reference) properties "
                    "of mixed phase [0] Gst={} Hst={} Sst={} CPst={}",
                    Gst, Hst, Sst, CPst);
  pm.GPh[k][0] = Gst;
  pm.HPh[k][0] = Hst;
  pm.SPh[k][0] = Sst;
  pm.CPh[k][0] = CPst;
  pm.VPh[k][0] = Vst;
  pm.APh[k][0] = Ast;
  pm.UPh[k][0] = Ust;
}

//-------------------------------------------------------------------------
/// Internal memory allocation for TSolMod performance optimization
/// (since version 2.3.0)
void TMultiBase::Alloc_TSolMod(long int newFIs) {
  if (phSolMod && (newFIs == sizeFIs))
    return;

  Free_TSolMod();
  // alloc memory for all multicomponents phases
  phSolMod = new TSolMod *[newFIs];
  sizeFIs = newFIs;
  for (long int ii = 0; ii < newFIs; ii++)
    phSolMod[ii] = nullptr;
}

void TMultiBase::Free_TSolMod() {
  long int kk;

  if (phSolMod) {
    for (kk = 0; kk < sizeFIs; kk++)
      if (phSolMod[kk])
        delete phSolMod[kk];
    delete[] phSolMod;
  }
  phSolMod = nullptr;
  sizeFIs = 0;
}

/// Internal memory allocation for TSorpMod performance optimization
/// (since version 3.4.0)
// void TMultiBase::Alloc_TSorpMod(long int newFIs) {
//   if (phSorpMod && (newFIs == sizeFIa))
//     return;
//
//   Free_TSorpMod();
//   // alloc memory for all multicomponents phases
//   phSorpMod = new TSorpMod *[newFIs];
//   sizeFIa = newFIs;
//   for (long int ii = 0; ii < newFIs; ii++)
//     phSorpMod[ii] = nullptr;
//  }

// void TMultiBase::Free_TSorpMod() {
//  long int kk;
//
//  if (phSorpMod) {
//    for (kk = 0; kk < sizeFIa; kk++)
//      if (phSorpMod[kk])
//        delete phSorpMod[kk];
//    delete[] phSorpMod;
//  }
//  phSorpMod = nullptr;
//  sizeFIa = 0;
//}

//--------------------- End of ipm_chemical3.cpp ---------------------------
