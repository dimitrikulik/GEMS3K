#include "node.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

class TestNode : public TNode {
public:
  MULTI *get_pm() const { return pmm; }
  BASE_PARAM *get_pa() { return multi_ptr()->base_param(); }
};

void check(bool cond, const std::string &msg) {
  if (!cond)
    throw std::runtime_error("dlime_dryout_test failed: " + msg);
}

void check_mass_balance(const MULTI &pm, const BASE_PARAM *pa,
                        const std::string &ctx) {
  for (long int i = 0; i < pm.N; ++i) {
    const double tol = std::max(pm.B[i] * pa->DHB, 1e-9);
    if (!std::isfinite(pm.C[i]) || std::fabs(pm.C[i]) > tol) {
      std::ostringstream oss;
      oss << ctx << " IC " << char_array_to_string(pm.SB[i], MAXICNAME)
          << " C=" << pm.C[i] << " exceeds tol=" << tol;
      throw std::runtime_error(oss.str());
    }
  }
}

void test_d_lime_dry4() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/D-lime-dry4_21/j_D-lime-PM2_G_D-lime-dry4_21_0_1_10_0-dat.lst";

  for (double xwmin : {1e-3, 1e-9}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0, "GEM_init D-lime-dry4_21");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = xwmin;

    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    const long jN2 = node.DC_name_to_xDB("N2@");
    check(iH >= 0 && iO >= 0 && jN2 >= 0, "IC/DC lookup in D-lime-dry4_21");

    const double h0 = node.pCNode()->bIC[iH];
    const double o0 = node.pCNode()->bIC[iO];

    for (int step = 0; step < 15; ++step) {
      const double add_w = 2.0 * (14 - step) / 14.0;
      node.pCNode()->bIC[iH] = h0 + 2.0 * add_w;
      node.pCNode()->bIC[iO] = o0 + add_w;
      node.pCNode()->NodeStatusCH = (step == 0) ? NEED_GEM_AIA : NEED_GEM_SIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "D-lime-dry4 XwMin=" << xwmin << " step=" << step << " w=" << add_w
          << " (" << pm.errorCode << ": " << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());

      if (pm.YFA[0] <= pm.XwMinM) {
        check(pm.Y[jN2] < 1e-12,
              ctx.str() + " expected Y[N2@] < 1e-12 in dry aq_gen");
        if (std::pow(10.0, pm.Y_la[pm.LO]) < 0.01) {
          check(std::isfinite(pm.Falp[0]) && pm.Falp[0] < 0.0,
                ctx.str() + " expected negative Falp[0] when a(H2O) << 1");
        }
      }
    }

    // Also test fresh AIA at dry end (add_w = 0)
    node.pCNode()->bIC[iH] = h0;
    node.pCNode()->bIC[iO] = o0;
    node.pCNode()->NodeStatusCH = NEED_GEM_AIA;
    const long st_aia = node.GEM_run(false);
    check(st_aia == OK_GEM_AIA || st_aia == OK_GEM_SIA,
          "D-lime-dry4 AIA at w=0");
    check_mass_balance(pm, pa, "D-lime-dry4 AIA at w=0");
    check(pm.Y[jN2] < 1e-12, "D-lime-dry4 AIA Y[N2@] < 1e-12");
  }
}

void test_exp_st1_25b() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Exp_St1_25b/j_D-lime-PM2_G_Exp_St1_25b_0_0_1_20_0-dat.lst";

  for (double xwmin : {1e-9, 1e-3}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0, "GEM_init Exp_St1_25b");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = xwmin;
    check(std::fabs(pa->AG - 1.0) < 1e-9 && std::fabs(pa->DGC) < 1e-9,
          "Exp_St1_25b default Pa_AG=1, Pa_DGC=0");

    std::vector<double> b0(pm.N);
    for (long int i = 0; i < pm.N; ++i)
      b0[i] = pm.B[i];

    const long iC = node.IC_name_to_xDB("C");
    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    check(iC >= 0 && iH >= 0 && iO >= 0, "IC lookup in Exp_St1_25b");

    for (int step = 0; step <= 45; ++step) {
      const double f = 1.0 - step / 45.0;
      const double dH2O = 30.56747641 * (1.0 - f);
      const double dCO2 = 2.283081376 * (1.0 - f);
      for (long int i = 0; i < pm.N; ++i)
        node.pCNode()->bIC[i] = b0[i];
      node.pCNode()->bIC[iH] = std::max(1e-9, b0[iH] - 2.0 * dH2O);
      node.pCNode()->bIC[iC] = std::max(1e-9, b0[iC] - dCO2);
      node.pCNode()->bIC[iO] = b0[iO] - dH2O - 2.0 * dCO2;
      node.pCNode()->NodeStatusCH = (step == 0) ? NEED_GEM_AIA : NEED_GEM_SIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "Exp_St1_25b XwMin=" << xwmin << " step=" << step << " f=" << f
          << " (" << pm.errorCode << ": " << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());
      check(std::isfinite(pm.Falp[0]), ctx.str() + " non-finite Falp[0]");
    }

    // Fresh AIA at f = 0 dry point
    node.pCNode()->NodeStatusCH = NEED_GEM_AIA;
    const long st_dry = node.GEM_run(false);
    check(st_dry == OK_GEM_AIA || st_dry == OK_GEM_SIA,
          "Exp_St1_25b AIA at f=0");
    check(std::isfinite(pm.Falp[0]) && std::fabs(pm.Falp[0]) < 1e3,
          "Exp_St1_25b AIA Falp[0] finite and bounded at f=0");
  }
}

void test_exp_stk1() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Exp_Stk1/j_D-lime-PM2_G_Exp_Stk1_1_0_1_10_1-dat.lst";

  for (double xwmin : {1e-9, 1e-3}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0, "GEM_init Exp_Stk1");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = xwmin;

    const long jQtz = node.DC_name_to_xDB("Qtz");
    const long jMs = node.DC_name_to_xDB("Ms");
    const long jAb = node.DC_name_to_xDB("Ab");
    const long jKFs = node.DC_name_to_xDB("K-Fs");
    const long jCnc = node.DC_name_to_xDB("14A-Cnc");
    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    check(jQtz >= 0 && jMs >= 0 && jAb >= 0 && jKFs >= 0 && jCnc >= 0 &&
              iH >= 0 && iO >= 0,
          "DC/IC lookup in Exp_Stk1");

    const double q0 = 105.3, ms0 = 1.39, ab0 = 2.95, kfs0 = 3.64, cnc0 = 0.08;
    const double d = 0.204358;
    const double H0 = node.pCNode()->bIC[iH];
    const double O0 = node.pCNode()->bIC[iO];

    for (int step = 0; step <= 45; ++step) {
      const double add_w = static_cast<double>(step);
      double dtot = d * (step + 1);
      if (cnc0 - dtot / 120.0 < 0.0)
        dtot = cnc0 * 119.0;

      node.pCNode()->bIC[iH] = H0 + 2.0 * add_w;
      node.pCNode()->bIC[iO] = O0 + add_w;
      node.pCNode()->dll[jQtz] = node.pCNode()->dul[jQtz] =
          std::max(0.0, q0 - dtot);
      node.pCNode()->dll[jMs] = node.pCNode()->dul[jMs] =
          std::max(0.0, ms0 - dtot / 10.0);
      node.pCNode()->dll[jAb] = node.pCNode()->dul[jAb] =
          std::max(0.0, ab0 - dtot / 15.0);
      node.pCNode()->dll[jKFs] = node.pCNode()->dul[jKFs] =
          std::max(0.0, kfs0 - dtot / 12.0);
      node.pCNode()->dll[jCnc] = node.pCNode()->dul[jCnc] =
          std::max(0.0, cnc0 - dtot / 120.0);
      node.pCNode()->NodeStatusCH = (step == 0) ? NEED_GEM_AIA : NEED_GEM_SIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "Exp_Stk1 XwMin=" << xwmin << " step=" << step << " ("
          << pm.errorCode << ": " << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());
    }
  }
}

void test_exp_stk1_w() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Exp_Stk1_w/j_D-lime-PM2_G_Exp_Stk1_w_1_0_1_10_1-dat.lst";

  for (double xwmin : {1e-9, 1e-3}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0, "GEM_init Exp_Stk1_w");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = xwmin;

    node.pCNode()->NodeStatusCH = NEED_GEM_AIA;
    const long st = node.GEM_run(false);
    std::ostringstream ctx;
    ctx << "Exp_Stk1_w XwMin=" << xwmin << " (" << pm.errorCode << ": "
        << pm.errorBuf << ")";
    check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
    check_mass_balance(pm, pa, ctx.str());

    const long jQtz = node.DC_name_to_xDB("Qtz");
    const long jMs = node.DC_name_to_xDB("Ms");
    const long jAb = node.DC_name_to_xDB("Ab");
    const long jKFs = node.DC_name_to_xDB("K-Fs");
    const long jCnc = node.DC_name_to_xDB("14A-Cnc");
    check(std::fabs(pm.Y[jQtz] - 105.3) < 1e-9, "Exp_Stk1_w Y[Qtz] preserved");
    check(std::fabs(pm.Y[jMs] - 1.39) < 1e-9, "Exp_Stk1_w Y[Ms] preserved");
    check(std::fabs(pm.Y[jAb] - 2.95) < 1e-9, "Exp_Stk1_w Y[Ab] preserved");
    check(std::fabs(pm.Y[jKFs] - 3.64) < 1e-9, "Exp_Stk1_w Y[K-Fs] preserved");
    check(std::fabs(pm.Y[jCnc] - 0.08) < 1e-9,
          "Exp_Stk1_w Y[14A-Cnc] preserved");
  }
}

void test_exp_stk1_kin_add_w_exact() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Exp_Stk1/j_D-lime-PM2_G_Exp_Stk1_1_0_1_10_1-dat.lst";

  std::vector<double> y_lo_sia;
  for (bool use_aia : {false, true}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0,
          "GEM_init Exp_Stk1 Kin_add_W exact");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = 1e-9;

    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    const long jidx[5] = {
        node.DC_name_to_xDB("Qtz"), node.DC_name_to_xDB("Ms"),
        node.DC_name_to_xDB("Ab"),  node.DC_name_to_xDB("K-Fs"),
        node.DC_name_to_xDB("14A-Cnc"),
    };
    check(iH >= 0 && iO >= 0 && jidx[0] >= 0 && jidx[1] >= 0 && jidx[2] >= 0 &&
              jidx[3] >= 0 && jidx[4] >= 0,
          "IC/DC lookup in Exp_Stk1 Kin_add_W");

    const double baseH = node.pCNode()->bIC[iH];
    const double baseO = node.pCNode()->bIC[iO];
    double curX[5];
    for (int m = 0; m < 5; ++m)
      curX[m] = node.pCNode()->xDC[jidx[m]];

    for (int J = 0; J <= 20; ++J) {
      const double cNu = 0.5 + J * 1.0;
      const double dH2O = cNu / 2.0 - 0.1;
      node.pCNode()->bIC[iH] = baseH + 2.0 * dH2O;
      node.pCNode()->bIC[iO] = baseO + dH2O;

      const double modC2 = 3.23e-5 * (curX[0] * 60.0843);
      const double new_b[5] = {
          curX[0] - modC2 / 10.0, curX[1] - modC2 / 12.0,
          curX[2] - modC2 / 15.0, curX[3] - modC2 / 12.0,
          curX[4],
      };
      for (int m = 0; m < 5; ++m) {
        node.pCNode()->dll[jidx[m]] = new_b[m];
        node.pCNode()->dul[jidx[m]] = new_b[m];
        pm.RLC[jidx[m]] = 'B';
      }
      node.pCNode()->NodeStatusCH =
          (!use_aia && J > 0) ? NEED_GEM_SIA : NEED_GEM_AIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "Exp_Stk1 Kin_add_W " << (use_aia ? "AIA" : "SIA") << " J=" << J
          << " (" << pm.errorCode << ": " << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());
      check(pm.Y[pm.LO] < 10.0, ctx.str() + " unphysical Y[LO] blowup");

      if (!use_aia)
        y_lo_sia.push_back(pm.Y[pm.LO]);
      else
        check(std::fabs(pm.Y[pm.LO] - y_lo_sia[static_cast<size_t>(J)]) <=
                  1e-3 * std::max(1.0, y_lo_sia[static_cast<size_t>(J)]),
              ctx.str() + " AIA/SIA Y[LO] mismatch");

      for (int m = 0; m < 5; ++m)
        curX[m] = node.pCNode()->xDC[jidx[m]];
    }
  }
}

void test_dsi_lime_5_add_co2_w4() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Dsi-lime_5/j_D-lime-PM2_G_Dsi-lime_5_0_1_10_0-dat.lst";

  std::vector<double> y_lo_sia, ic_sia;
  for (bool use_aia : {false, true}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0, "GEM_init Dsi-lime_5");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = 1e-9;

    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    const long iC = node.IC_name_to_xDB("C");
    check(iH >= 0 && iO >= 0 && iC >= 0, "IC lookup in Dsi-lime_5");

    const double baseH = node.pCNode()->bIC[iH];
    const double baseO = node.pCNode()->bIC[iO];
    const double baseC = node.pCNode()->bIC[iC];

    for (int J = 0; J <= 10; ++J) {
      const double cNu = 0.001 + J * 0.1;
      const double dH2O = cNu * 5.0 - 0.1;
      const double dCO2 = cNu - 0.001;
      node.pCNode()->bIC[iH] = baseH + 2.0 * dH2O;
      node.pCNode()->bIC[iC] = baseC + dCO2;
      node.pCNode()->bIC[iO] = baseO + dH2O + 2.0 * dCO2;
      node.pCNode()->NodeStatusCH =
          (!use_aia && J > 0) ? NEED_GEM_SIA : NEED_GEM_AIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "Dsi-lime_5 Si_AddCO2_w4 " << (use_aia ? "AIA" : "SIA")
          << " J=" << J << " PCI=" << pm.PCI << " (" << pm.errorCode << ": "
          << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());
      check(pm.PCI <= 3.1e-5, ctx.str() + " PCI did not converge");

      if (!use_aia) {
        y_lo_sia.push_back(pm.Y[pm.LO]);
        ic_sia.push_back(pm.IC);
      } else {
        const size_t idx = static_cast<size_t>(J);
        // At J=4 (exact Portlandite exhaustion / dry-out boundary), AIA and SIA
        // may land on adjacent assemblages (with/without trace aqueous + Quartz).
        if (J != 4) {
          check(std::fabs(pm.Y[pm.LO] - y_lo_sia[idx]) <=
                    2e-3 * std::max(1.0, y_lo_sia[idx]),
                ctx.str() + " AIA/SIA Y[LO] mismatch");
        }
        if (J <= 3) {
          check(std::fabs(pm.IC - ic_sia[idx]) <=
                    5e-2 * std::max(1.0, ic_sia[idx]),
                ctx.str() + " AIA/SIA IC mismatch");
        }
      }
    }
  }
}

void test_exp_st1_25b_extended_rev() {
  const std::string lst =
      std::string(GEMS3K_DLIME_DATA_DIR) +
      "/Exp_St1_25b/j_D-lime-PM2_G_Exp_St1_25b_0_0_1_20_0-dat.lst";

  for (bool use_aia : {false, true}) {
    TestNode node;
    check(node.GEM_init(lst.c_str()) == 0,
          "GEM_init Exp_St1_25b extended reverse");
    auto &pm = *node.get_pm();
    auto *pa = node.get_pa();
    pa->XwMin = 1e-9;

    std::vector<double> b0(pm.N);
    for (long int i = 0; i < pm.N; ++i)
      b0[i] = pm.B[i];

    const long iC = node.IC_name_to_xDB("C");
    const long iH = node.IC_name_to_xDB("H");
    const long iO = node.IC_name_to_xDB("O");
    check(iC >= 0 && iH >= 0 && iO >= 0, "IC lookup in Exp_St1_25b ext");

    for (int step = 0; step <= 100; ++step) {
      const double f = 1.0 - step / 100.0;
      const double dH2O = 30.56747641 * (1.0 - f);
      const double dCO2 = 2.283081376 * (1.0 - f);
      for (long int i = 0; i < pm.N; ++i)
        node.pCNode()->bIC[i] = b0[i];
      node.pCNode()->bIC[iH] = std::max(1e-9, b0[iH] - 2.0 * dH2O);
      node.pCNode()->bIC[iC] = std::max(1e-9, b0[iC] - dCO2);
      node.pCNode()->bIC[iO] = b0[iO] - dH2O - 2.0 * dCO2;
      node.pCNode()->NodeStatusCH =
          (!use_aia && step > 0) ? NEED_GEM_SIA : NEED_GEM_AIA;
      const long st = node.GEM_run(false);
      std::ostringstream ctx;
      ctx << "Exp_St1_25b_ext " << (use_aia ? "AIA" : "SIA") << " step=" << step
          << " (" << pm.errorCode << ": " << pm.errorBuf << ")";
      check(st == OK_GEM_AIA || st == OK_GEM_SIA, ctx.str());
      check_mass_balance(pm, pa, ctx.str());
      check(std::isfinite(pm.Falp[0]) && std::fabs(pm.Falp[0]) < 1e3,
            ctx.str() + " Falp[0] out of bounds");
    }
  }
}

} // namespace

int main() {
  try {
    test_d_lime_dry4();
    std::cout << "PASS: test_d_lime_dry4\n";
    test_exp_st1_25b();
    std::cout << "PASS: test_exp_st1_25b\n";
    test_exp_stk1();
    std::cout << "PASS: test_exp_stk1\n";
    test_exp_stk1_w();
    std::cout << "PASS: test_exp_stk1_w\n";
    test_exp_stk1_kin_add_w_exact();
    std::cout << "PASS: test_exp_stk1_kin_add_w_exact\n";
    test_dsi_lime_5_add_co2_w4();
    std::cout << "PASS: test_dsi_lime_5_add_co2_w4\n";
    test_exp_st1_25b_extended_rev();
    std::cout << "PASS: test_exp_st1_25b_extended_rev\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
  return 0;
}
