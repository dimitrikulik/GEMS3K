//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_main.cpp
/// Implementation of parts of the Interior Points Method (IPM) module
/// for convex programming Gibbs energy minimization
/// Uses: JAMA/C++ Linear Algebra Package based on the Template
/// Numerical Toolkit (TNT) - an interface for scientific computing in C++,
/// (c) Roldan Pozo, NIST (USA), http://math.nist.gov/tnt/download.html
//
// Copyright (c) 1992-2012  D.Kulik, S.Dmitrieva, K.Chudnenko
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

#include "jama_cholesky.h"
#include "jama_lu.h"
#include "kinetics.h"
#include "ms_multi.h"
#include "v_service.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <sstream>
#include <vector>
#include <spdlog/sinks/stdout_color_sinks.h>

// Thread-safe logger to stdout with colors
std::shared_ptr<spdlog::logger> TMultiBase::ipm_logger =
    spdlog::stdout_color_mt("ipm");

#define uDDtrace false

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Call to GEM IPM calculation of equilibrium state in MULTI
/// (with already scaled GEM problem)
void TMultiBase::GibbsEnergyMinimization() {
  bool IAstatus;
  Reset_uDD(0L, uDDtrace); // Experimental - added 06.05.2011 KD
  pm.CondNum = 0.; // reset condition-number diagnostics for this GEM call;
  pm.CondNumDiag =
      0.; // updated to the worst case seen across internal linear solves below
  pm.SolveTimeMs =
      0.; // per-phase timing: reset, accumulated across internal linear
  pm.CondNumTimeMs =
      0.; // solves below (SolveTimeMs) and its diagnostics-only subset
  pm.SolveCallCount =
      0; // (CondNumTimeMs); lets per-system overhead be measured directly,
         // from a single run, instead of differencing two separate builds

  TNode::ipmlog_file->debug(" GEMIPM TC={}", pm.TCc);

#ifndef NDEBUG
  // DATABR values as received, before any internal processing -- lets a
  // caller-side bug (e.g. a bulk composition silently zeroed before GEMS3K ever
  // runs) be visually distinguished from a solver-side one without needing a
  // second historical build.
  if (gems_logger->should_log(spdlog::level::debug)) {
    gems_logger->debug(
        "GibbsEnergyMinimization() entry - bulk composition B[]:");
    for (int i = 0; i < pm.N; i++)
      gems_logger->debug("  B[{}] = {:.6e}", i, pm.B[i]);
    gems_logger->debug(
        "GibbsEnergyMinimization() entry - DC limits DUL[]/DLL[]:");
    for (int j = 0; j < pm.L; j++)
      gems_logger->debug("  j={} DUL={:.6e} DLL={:.6e}", j, pm.DUL[j],
                         pm.DLL[j]);
  }
#endif

FORCED_AIA:
  GEM_IPM_Init();
  if (pm.pNP) {
    if (pm.ITaia <= 30) // Foolproof
      pm.IT = 30;
    else
      pm.IT =
          pm.ITaia; // Setting number of iterations for the smoothing parameter
    Set_DC_limits(true); // Experimental location for setting AMRs 29.07.15
  }

  IAstatus = GEM_IPM_InitialApproximation();
  if (IAstatus == false) {
    // Wrapper call for the IPM iteration sequence
    GEM_IPM(-1);
    if (!pm.pNP)
      pm.ITaia = pm.IT;

    // calculation of demo data for gases
    for (long int ii = 0; ii < pm.N; ii++)
      pm.U_r[ii] = pm.U[ii] * pm.RT;
    GasParcP(); // do we really need it?
  }
  pm.IT = pm.ITG;

  // testing results
  if (pm.MK == 2) {
    if (pm.pNP) { // SIA mode failed
      pm.pNP = 0;
      pm.MK = 0;
      Reset_uDD(0L, uDDtrace); // resetting u divergence detector
      goto FORCED_AIA;         // Trying again with AIA set after bad SIA
    } else {                   // AIA mode failed
      if (nCNud <=
          0L) // Generic AIA IPM failure, except the case of u divergence
        Error(pm.errorCode, pm.errorBuf);
      // Now trying again with AIA down to cnr-2 IPM iteration, no
      // PhaseSelection() and possibly cleanup only for species with much lower
      // activity than concentration
      pm.ITG = 0;
      goto FORCED_AIA;
    }
  }
  pm.FitVar[0] = bfc_mass(); // getting total mass of solid phases in the system
  if (pm.MK || pm.PZ)        // no good solution
    /*TProfil::pm->*/ testMulti();
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Main sequence of GEM IPM algorithm implementation.
///  Main place for implementation of diagnostics and setup
///  of IPM precision and convergence
///  rLoop is the index of the primal solution refinement loop (for tracing)
///   or -1 if this is main GEM_IPM call
//
void TMultiBase::GEM_IPM(long int /*rLoop*/) {
  long int i, j, eRet, status = 0;
  long int csRet = 0;
  // bool CleanAfterIPM = true;
  const BASE_PARAM *pa_p = base_param();

#ifdef GEMITERTRACE
  to_text_file("MultiDumpB.txt"); // Debugging
#endif

  pm.W1 = 0;
  pm.K2 = 0;                 // internal counters and indicators
  pm.Ec = pm.MK = pm.PZ = 0; // Return codes
  if (!nCNud && !cnr)
    setErrorMessage(0, "", ""); // empty error info
  //   if( TProfil::pm->pa.p.PLLG == 0 )  // Disabled by DK 11.05.2011
  //       TProfil::pm->pa.p.PLLG = 20;  // Changed 28.04.2010 KD

  //    if( pm.pULR && pm.PLIM )
  //        Set_DC_limits( DC_LIM_INIT );
  //          Set_DC_limits( false );

mEFD: // Mass balance refinement (formerly EnterFeasibleDomain())
  eRet = MassBalanceRefinement(pm.K2); // Here the MBR() algorithm is called

#ifndef NDEBUG
  if (gems_logger->should_log(spdlog::level::debug)) {
    gems_logger->debug(
        "After MassBalanceRefinement (eRet={}) - species amounts:", eRet);
    for (int j = 0; j < pm.L; j++)
      gems_logger->debug("  j={} Y={:.6e} X={:.6e}", j, pm.Y[j], pm.X[j]);
  }
#endif

#ifdef GEMITERTRACE
  to_text_file("MultiDumpC.txt"); // Debugging
#endif

  // STEPWISE (2)  - stop point to examine output from EFD()
  STEP_POINT("After FIA");

  switch (eRet) {
  case 0: // OK
    break;
  case 5:         // Initial Lagrange multiplier for metastability broken for DC
  case 4:         // Initial mass balance broken for IC
  case 3:         // too small step length in descent algorithm
  case 2:         // max number of iterations has been exceeded in
                  // MassBalanceRefinement()
  case 1:         // degeneration in R matrix  for MassBalanceRefinement()
    if (pm.pNP) { // bad SIA mode - trying the AIA mode
      pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
      TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  ! PIA->AIA on E04IPM",
                                pm.ITF, pm.ITG, pm.IT);
      goto FORCED_AIA;
    } else
      Error(pm.errorCode, pm.errorBuf);
    break;
  }

  // calling the MainIPMDescent() minimization algorithm
  eRet = InteriorPointsMethod(status /*, pm.K2*/);

#ifndef NDEBUG
  if (gems_logger->should_log(spdlog::level::debug)) {
    gems_logger->debug(
        "After InteriorPointsMethod (eRet={}, status={}) - species amounts:",
        eRet, status);
    for (int j = 0; j < pm.L; j++)
      gems_logger->debug("  j={} Y={:.6e} X={:.6e}", j, pm.Y[j], pm.X[j]);
  }
#endif

#ifdef GEMITERTRACE
  to_text_file("MultiDumpD.txt"); // Debugging
#endif

  // STEPWISE (3)  - stop point to examine output from IPM()
  STEP_POINT("After IPM");

  // Diagnostics of IPM results
  switch (eRet) {
  case 0: // OK
#ifndef NDEBUG
    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug("Before CalculateActivityCoefficients:");
      for (int j = 0; j < pm.L; j++)
        gems_logger->debug(
            "  j={} Y={:.6e} X={:.6e} W={:.6e} F={:.6e} lnGam={:.6e}", j,
            pm.Y[j], pm.X[j], pm.W[j], pm.F[j], pm.lnGam[j]);
    }
#endif

    CalculateActivityCoefficients(LINK_PP_MODE);
#ifndef NDEBUG
    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug("After CalculateActivityCoefficients:");
      for (int j = 0; j < pm.L; j++)
        gems_logger->debug(
            "  j={} Y={:.6e} X={:.6e} W={:.6e} F={:.6e} lnGam={:.6e}", j,
            pm.Y[j], pm.X[j], pm.W[j], pm.F[j], pm.lnGam[j]);
    }
#endif
    break;
  case 2:         // max number of iterations has been exceeded in
                  // InteriorPointsMethod()
  case 1:         // degeneration in R matrix  for InteriorPointsMethod()
    if (pm.pNP) { // bad PIA mode - trying the AIA mode
      pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
      TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}   ! PIA->AIA on E06IPM",
                                pm.ITF, pm.ITG, pm.IT);
      goto FORCED_AIA;
    }

    TNode::ipmlog_file->trace(
        "ITF={} ITG={}  IT={}   AIA: DX->1e-4, DHBM->1e-6 on E06IPM", pm.ITF,
        pm.ITG, pm.IT);
    Error(pm.errorCode, pm.errorBuf);
    break;
  case 3:         // bad CalculateActivityCoefficients() status in SIA mode
  case 4:         // Mass balance broken after DualTh recover of DC amounts
    if (pm.pNP) { // bad SIA mode - trying the AIA mode
      pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
      goto FORCED_AIA;
    }
    Error(pm.errorCode, pm.errorBuf);
    break;
  case 5:         // Divergence in dual solution approximation
                  // no or only partial cleanup can be done
    pm.MK = 2;    // Set to check in CalculateEquilibriumState() later on
    if (pm.pNP) { // bad SIA mode - trying the AIA mode
      goto FORCED_AIA;
    }
    goto FORCED_AIA; // even if in AIA, start over and go until r-1 then finish
                     // and do MBR
    break;
  }

  // Here the entry to new PSSC() module controlled by PC >= 2
  if (pa_p->PC >= 2 &&
      nCNud <= 0) // only if there is no divergence in the dual solution
  {
    long int ps_rcode, k_miss, k_unst, cleanupStatus = 1;
    if (pa_p->PC > 2)
      cleanupStatus = 0; // in this case separate SpeciationCleanup() is called

#ifndef NDEBUG
    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug(
          "Before PhaseSelectionSpeciationCleanup - species amounts:");
      for (int i = 0; i < pm.N; i++)
        gems_logger->debug("  x[{}] = {:.6e}", i,
                           pm.X[i]); // or whatever the species array is
    }
#endif
    ps_rcode = PhaseSelectionSpeciationCleanup(k_miss, k_unst, cleanupStatus);

#ifndef NDEBUG
    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug(
          "After PhaseSelectionSpeciationCleanup - species amounts:");
      for (int i = 0; i < pm.N; i++)
        gems_logger->debug("  x[{}] = {:.6e}", i, pm.X[i]);
      gems_logger->debug("cleanupStatus={}, k_miss={}, k_unst={}",
                         cleanupStatus, k_miss, k_unst);
    }

    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug("After PSSC - Y vs W:");
      for (int j = 0; j < pm.L; j++)
        if (pm.Y[j] > min(pm.lowPosNum, pm.DcMinM))
          gems_logger->debug("  j={} Y={:.6e} W={:.6e} ratio={:.3f}", j,
                             pm.Y[j], pm.W[j],
                             pm.W[j] > 0 ? pm.Y[j] / pm.W[j] : 0.0);
    }
#endif

    // STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
    STEP_POINT("After PSSC()");

    switch (ps_rcode) // analyzing return code of PSSC()
    {
    case 1: // IPM solution is final and consistent, no phases were inserted
      pm.PZ = 0;
      break;
    case 0: // some phases were inserted and a new IPM loop is needed
      TNode::ipmlog_file->trace(
          "ITF={} ITG={} K2={} k_miss={}  k_unst={}  ! (new Selekt loop)",
          pm.ITF, pm.ITG, pm.K2, k_miss, k_unst);
      pm.PZ = 1;
      goto mEFD;
    default:
    case -1: // the IPM solution is inconsistent after 5 phase insertion loops
    {
      std::string pmbuf = std::to_string(k_miss) + ": ";
      if (k_miss >= 0)
        pmbuf += char_array_to_string(pm.SF[k_miss], 20);
      std::string pubuf = std::to_string(k_unst) + ": ";
      if (k_unst >= 0)
        pubuf += char_array_to_string(pm.SF[k_unst], 20);

      std::string buf = " Computed phase assemblage remains inconsistent after "
                        "5 phase selection loops.\n"
                        " Problematic phase(s): ";
      buf += pmbuf + "  " + pubuf + "\n";
      setErrorMessage(8, "W08IPM: PSSC():", buf.c_str());
      if (pm.pNP) { // bad SIA mode - there are inconsistent phases after 5
                    // attempts. Attempting AIA mode
        pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
        TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} k_miss={}  k_unst={} ! "
                                  "PIA->AIA on E08IPM (Selekt)",
                                  pm.ITF, pm.ITG, pm.IT, k_miss, k_unst);
        goto FORCED_AIA;
      } else {
        pm.PZ = 2; // IPM solution could not be improved in PhaseSelect() -
                   //   therefore, some inconsistent phases remain
        // return;
      }
    }
    } // end switch

  } else if (pa_p->PC == 1 && nCNud <= 0) // Old PhaseSelect() mode PC = 1
  {
    //=================== calling old Phase Selection algorithm
    //=====================
    long int ps_rcode, k_miss, k_unst, RaiseZeroDCs = 0;

    ps_rcode = PhaseSelect(k_miss, k_unst, RaiseZeroDCs);

    if ((ps_rcode == 0 || ps_rcode == 1) && pa_p->PRD != 0)
    // This block is calling the separate cleanup speciation function
    {
      double AmThExp, AmountThreshold, ChemPotDiffCutoff = 1e-2;
      //      long int eRet;

      AmThExp = abs(pa_p->PRD);
      if (AmThExp < 4.)
        AmThExp = 4.;
      AmountThreshold = pow(10, -AmThExp);
      if (pa_p->GAS > 1e-6)
        ChemPotDiffCutoff = pa_p->GAS;
      for (j = 0; j < pm.L; j++)
        pm.XY[j] = pm.Y[j]; // Storing a copy of speciation vector
      csRet = SpeciationCleanup(AmountThreshold, ChemPotDiffCutoff);
      if (csRet == 1 || csRet == 2 || csRet == -1 ||
          csRet == -2) { //  Significant cleanup has been done - mass balance
                         //  refinement is necessary
        TotalPhasesAmounts(pm.Y, pm.YF, pm.YFA);
        for (j = 0; j < pm.L; j++)
          pm.X[j] = pm.Y[j];
        TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
        CalculateConcentrations(pm.X, pm.XF,
                                pm.XFA); // also ln activities (DualTh)

        // STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
        STEP_POINT("After Cleanup");
      }
      if (csRet != 0) { // Cleanup removed something
        //         for( j=0; j<pm.L; j++ )   // restoring the Y vector
        //             pm.Y[j]=pm.XY[j];
        pm.W1 = 1;
        //          goto mEFD;   // Forced after cleanup ( check what to do with
        //          pm.K2 )
      }
    } // end cleanup

    CalculateActivityCoefficients(LINK_PP_MODE);

    switch (ps_rcode) {
    case 1: // IPM solution is final and consistent, no phases were inserted
      pm.PZ = 0;
      break;
    case 0: // some phases were inserted and a new IPM loop is needed
      TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  K2={} k_miss={}  "
                                "k_unst={}  ! (new Selekt loop)",
                                pm.ITF, pm.ITG, pm.IT, pm.K2, k_miss, k_unst);
      pm.PZ = 1;
      goto mEFD;
    default:
    case -1: // the IPM solution is inconsistent after 3 phase selection loops
    {
      std::string pmbuf = std::to_string(k_miss) + ": ";
      if (k_miss >= 0)
        pmbuf += char_array_to_string(pm.SF[k_miss], 20);
      std::string pubuf = std::to_string(k_unst) + ": ";
      if (k_unst >= 0)
        pubuf += char_array_to_string(pm.SF[k_unst], 20);

      std::string buf = " Computed phase assemblage remains inconsistent after "
                        "3 phase selection loops.\n"
                        " Problematic phase(s): ";
      buf += pmbuf + "  " + pubuf + "\n";
      setErrorMessage(8, "W09IPM: Phase Selection:", buf.c_str());
      if (pm.pNP) { // bad SIA mode - there are inconsistent phases after 3
                    // attempts. Attempting AIA mode
        pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
        TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} k_miss={}  k_unst={}  "
                                  "! PIA->AIA on E08IPM (Selekt)",
                                  pm.ITF, pm.ITG, pm.IT, k_miss, k_unst);
        goto FORCED_AIA;
      } else {
        pm.PZ = 2; // IPM solution could not be improved in PhaseSelect() -
                   //   therefore, some inconsistent phases remain
        // return;
      }
    }
    } // end switch
  } // end old PhaseSelect
  /*
     if( pa->p.PRD != 0 && !( pa->p.PC == 2 || pa->p.PC == 1 ) && nCNud <= 0 )
     {    // This block is calling the selarate cleanup speciation function
        double AmThExp, AmountThreshold, ChemPotDiffCutoff = 1e-2;
  //      long int eRet;

        AmThExp = (double)abs(pa->p.PRD);
        if( AmThExp < 4.)
            AmThExp = 4.;
        AmountThreshold = pow(10,-AmThExp);
        if( pa->p.GAS > 1e-6 )
             ChemPotDiffCutoff = pa->p.GAS;
        for( j=0; j<pm.L; j++ )
            pm.XY[j]=pm.Y[j];    // Storing a copy of speciation vector
        csRet = SpeciationCleanup( AmountThreshold, ChemPotDiffCutoff );
        if( csRet == 1 || csRet == 2 || csRet == -1 || csRet == -2 )
        {  //  Significant cleanup has been done - mass balance refinement is
  necessary TotalPhasesAmounts( pm.Y, pm.YF, pm.YFA ); for( j=0; j<pm.L; j++ )
               pm.X[j]=pm.Y[j];
           TotalPhasesAmounts( pm.X, pm.XF, pm.XFA );
           CalculateConcentrations( pm.X, pm.XF, pm.XFA );  // also ln
  activities (DualTh)

  // STEPWISE (3)  - stop point to examine output from SpeciationCleanup()
     STEP_POINT("After Cleanup");

        }
        if( csRet != 0 )  {   // Cleanup removed something
   //         for( j=0; j<pm.L; j++ )   // restoring the Y vector
   //             pm.Y[j]=pm.XY[j];
            pm.W1 = 1;
  //          goto mEFD;   // Forced after cleanup ( check what to do with pm.K2
  )
        }
     } // end cleanup
  */
  if (pa_p->PC == 3)
    XmaxSAT_IPM2(); // Install upper limits to xj of surface species
                    // (questionable)!

  if (nCNud <= 0) {
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_DEBUG
    if (gems_logger->should_log(spdlog::level::debug)) {
      gems_logger->debug("W and F arrays before second MBR:");
      for (int j = 0; j < pm.L; j++)
        if (pm.Y[j] > min(pm.lowPosNum, pm.DcMinM))
          gems_logger->debug("  j={} Y={:.6e} W={:.6e} F={:.6e}", j, pm.Y[j],
                             pm.W[j], pm.F[j]);
    }
#endif
    eRet = MassBalanceRefinement(
        pm.K2); // Mass balance improvement in all normal cases
    switch (eRet) {
    case 0: // OK - refinement of concentrations and activity coefficients
      for (j = 0; j < pm.L; j++)
        pm.X[j] = pm.Y[j];
      TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
      CalculateConcentrations(pm.X, pm.XF,
                              pm.XFA); // also ln activities (DualTh)
      if (pm.PD >= 2) {
        if (hasActiveEDLSorption() || hasActiveSublatticeSS()) {
          // Post-IPM cleanup/MBR is final: commit exact GouyChapman()
          // potentials and sublattice activity coefficients matching pm.X
          // without re-damping toward stale iterates.
          const double saved_fitvar4 = pm.FitVar[4];
          pm.FitVar[4] = -1.0;
          CalculateActivityCoefficients(LINK_UX_MODE);
          pm.FitVar[4] = saved_fitvar4;
        } else {
          CalculateActivityCoefficients(LINK_UX_MODE);
        }
        CalculateActivityCoefficients(LINK_PP_MODE);
      }
      for (long int kk = 0; kk < pm.FI; ++kk) {
        pm.YF[kk] = pm.XF[kk];
        if (kk < pm.FIs)
          pm.YFA[kk] = pm.XFA[kk];
      }
      PrimalChemicalPotentials(pm.F, pm.X, pm.XF, pm.XFA);
      if (pa_p->PC == 1)
        KarpovsPhaseStabilityCriteria();
      else if (pa_p->PC >= 2)
        StabilityIndexes();
      if (pm.Falps && pm.Falp) {
        for (long int kk = 0; kk < pm.FI; ++kk)
          pm.Falps[kk] = pm.Falp[kk];
      }
      break;
    case 5: // Cleaned-up Lagrange multiplier for metastability broken for DC
    case 4: // Cleaned-up mass balance broken for IC
    case 3: // too small step length in MB refinement algorithm after cleanup
    case 2: // max number of iterations has been exceeded in
            // MassBalanceRefinement()
    case 1: // degeneration of R matrix in MassBalanceRefinement() after cleanup
      if (pm.pNP) { // bad SIA mode - trying the AIA mode
        pm.MK = 2;  // Set to check in CalculateEquilibriumState() later on
        TNode::ipmlog_file->trace("ITF={} ITG={}  IT={}  ! PIA->AIA on E04IPM",
                                  pm.ITF, pm.ITG, pm.IT);
        goto FORCED_AIA;
      } else
        Error(pm.errorCode, pm.errorBuf);
      break;
    }
  }

  pm.t_end = clock();
  pm.t_elap_sec = double(pm.t_end - pm.t_start) / double(CLOCKS_PER_SEC);
  // STEPWISE (4) Stop point after PhaseSelect()
  STEP_POINT("Before Refine()");
  //   if( pm.MK == 2 )
  //       goto FORCED_AIA;

  TNode::ipmlog_file->trace("ITF={} ITG={}  IT={} MBPRL={}  {}", pm.ITF, pm.ITG,
                            pm.IT, pm.W1,
                            (pm.pNP ? " Ok after PIA" : " Ok after AIA"));

FORCED_AIA:   // Finish
  pm.FI1 = 0; // Recomputing the number of non-zeroed-off phases
  pm.FI1s = 0;
  for (i = 0; i < pm.FI; i++) {
    if (pm.YF[i] >= min(pm.PhMinM, 1e-22)) // Check 1e-22 !!!!!
    {
      pm.FI1++;
      if (i < pm.FIs)
        pm.FI1s++;
    }
  }
  for (i = 0; i < pm.L; i++)
    pm.G[i] = pm.G0[i];
  // At pm.MK == 1, normal return after successful improvement of mass balance
  // precision
  pm.t_end = clock(); // Fix pure runtime
  pm.t_elap_sec = double(pm.t_end - pm.t_start) / double(CLOCKS_PER_SEC);

#ifdef GEMITERTRACE
  to_text_file("MultiDumpE.txt"); // Debugging
#endif
}

// ------------------------------------------------------------------------------------------------------
/// Finding out whether the automatic initial approximation is necessary for
/// launching the IPM algorithm.
/// Uses a modified simplex method with two-side constraints (Karpov ea 1997)
/// \return
/// false - OK for IPM
/// true  - OK solved (pure phases only in the system)
//
bool TMultiBase::GEM_IPM_InitialApproximation() {
  long int i, j, k, NN, eCode = -1L;
  double minB; //, sfactor;
  const BASE_PARAM *pa_p = base_param();

#ifdef GEMITERTRACE
  to_text_file("MultiDumpA.txt"); // Debugging
#endif

  // Scaling the IPM numerical controls for the system total amount and minimum
  // b(IC)
  NN = pm.N - pm.E; // Charge is not checked!
  minB = pm.B[0];   // pa->p.DB;
  for (i = 0; i < NN; i++) {
    if (pm.B[i] < pa_p->DB) {
      if (eCode < 0) {
        eCode = i; // Error state is activated
        pm.PZ = 3;
        std::string buf = "Too small input amount of independent component ";
        buf +=
            char_array_to_string(pm.SB[i], 3) + " = " + std::to_string(pm.B[i]);
        setErrorMessage(20, "W20IPM: IPM Main Descent:", buf.c_str());
      } else {
        addErrorMessage((std::string(", ") + char_array_to_string(pm.SB[i], 3) +
                         " = " + std::to_string(pm.B[i]))
                            .c_str());
      }
      pm.B[i] = pa_p->DB;
    }
    if (pm.B[i] < minB)
      minB = pm.B[i]; // Looking for the smallest IC amount
  }

  if (eCode >= 0) {
    /*TProfil::pm->*/ testMulti();
    pm.PZ = 0;
    setErrorMessage(-1, "", "");
  }

  /*sfactor =*/RescaleToSize(false); //  replacing calcSfactor();

  bool AllPhasesPure = true; // Added by DK on 09.03.2010
  // checking if all phases are pure
  for (k = 0; k < pm.FI; k++)
    if (pm.L1[k] > 1)
      AllPhasesPure = false;
  if (AllPhasesPure == true) // Provisional
    pm.pNP = 0;              // call SolveSimplex() also in SIA mode!

  // Analyzing if the Simplex LPP approximation is necessary
  if (!pm.pNP) {
    // Preparing to call SolveSimplex() - "cold start"
    //    	pm.FitVar[4] = 1.0; // Debugging: no smoothing
    //        pm.FitVar[4] = pa->p.AG;  //  initializing the smoothing parameter
    pm.ITaia = 0; // resetting the previous number of AIA iterations
    TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
    //      pm.IC = 0.0;  For reproducibility of simplex LPP-based IA?
    pm.PCI = 1.0;
    pm.logCDvalues[0] = pm.logCDvalues[1] = pm.logCDvalues[2] =
        pm.logCDvalues[3] = pm.logCDvalues[4] =
            log(pm.PCI); // reset CD sampler array

    // Cleaning vectors of activity coefficients
    for (j = 0; j < pm.L; j++) {
      if (noZero(pm.lnGmf[j]))
        pm.lnGam[j] =
            pm.lnGmf[j]; // setting up fixed act.coeff. for SolveSimplex()
      else
        pm.lnGam[j] = 0.;
      pm.Gamma[j] = 1.;
    }
    for (j = 0; j < pm.L; j++)
      pm.G[j] = pm.G0[j] + pm.lnGam[j]; // Provisory cleanup 4.12.2009 DK
    if (pm.LO) {
      CalculateConcentrations(pm.X, pm.XF, pm.XFA); // cleanup for aq phase?
      pm.IC = 0.0; // Important for the LPP-based AIA reproducibility
      if (pm.E && pm.FIat > 0 && pm.FIa > 0) {
        for (k = 0; k < pm.FIs; k++) {
          long int ist;
          if (pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION ||
              pm.PHC[k] == PH_ADSSBEIL) {
            long int ka = k - (pm.FIs - pm.FIa);
            for (ist = 0; ist < pm.FIat; ist++) // loop over surface types
            {
              pm.XetaA[ka][ist] = 0.0;
              pm.XetaB[ka][ist] = 0.0;
              pm.XpsiA[ka][ist] = 0.0;
              pm.XpsiB[ka][ist] = 0.0;
              pm.XpsiD[ka][ist] = 0.0;
              pm.XcapD[ka][ist] = 0.0;
            } // ist
          }
        } // k
      } // FIat
    } // LO
    //        if( pa->p.PC == 2 )
    //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface
    //           species
    pm.IT = 0;
    pm.ITF += 1; // Assuming SolveSimplex() time equal to one iteration of MBR()
                 //        pm.PCI = 0.0;
                 // Calling the simplex LP approximation here
    AutoInitialApproximation();
    // experimental 15.03.10 (probably correct)
    TotalPhasesAmounts(pm.Y, pm.YF, pm.YFA);
    for (j = 0; j < pm.L; j++)
      pm.X[j] = pm.Y[j];
    TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);

    // Calculation of mass-balance residuals and DC concentrations in phases
    MassBalanceResiduals(pm.N, pm.L, pm.A, pm.X, pm.B, pm.C);
    CalculateConcentrations(pm.X, pm.XF, pm.XFA); // also ln activities (DualTh)
    //  STEPWISE (0) - stop point for examining results from LPP-based IA
    STEP_POINT("End Simplex");
    if (AllPhasesPure) // bugfix DK 09.03.2010   was if(!pm.FIs)
    {                  // no multi-component phases!
      pm.W1 = 0;
      pm.K2 = 0; // set internal counters
      pm.Ec = pm.MK = pm.PZ = 0;
#ifdef GEMITERTRACE
      to_text_file("MultiDumpLP.txt"); // Debugging
#endif

      pm.t_end = clock();
      pm.t_elap_sec = double(pm.t_end - pm.t_start) / double(CLOCKS_PER_SEC);
      pm.FI1 = 0;
      pm.FI1s = 0;
      for (i = 0; i < pm.FI; i++)
        if (pm.YF[i] > 1e-18) {
          pm.FI1++;
          if (i < pm.FIs)
            pm.FI1s++;
        }
      return true; // If so, the GEM problem is already solved !
    }
    // Setting default trace amounts to DCs that were zeroed off
    DC_RaiseZeroedOff(0, pm.L);
    // this operation greatly affects the accuracy of mass balance!
    TotalPhasesAmounts(pm.Y, pm.YF, pm.YFA);
    for (j = 0; j < pm.L; j++)
      pm.X[j] = pm.Y[j];
    TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
    //        if( pa->p.PC == 2 )
    //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface
    //           species
    if (pm.PD == 2 /* && pm.Lads==0 */) {
      pm.FitVar[4] =
          -1.0; // To avoid smoothing when F0[j] is calculated first time
      CalculateActivityCoefficients(LINK_UX_MODE);
      pm.FitVar[4] = 1.0;
    }
#ifdef GEMITERTRACE
    to_text_file("MultiDumpAA.txt"); // Debugging
#endif
  } else // Taking previous GEMIPM result as an initial approximation
  {
    TotalPhasesAmounts(pm.Y, pm.YF, pm.YFA);
    for (j = 0; j < pm.L; j++)
      pm.X[j] = pm.Y[j];
    TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);

    pm.PCI = 1.; // SD 05/05/2010 for smaller number of iterations for systems
                 // with adsorbtion

    pm.logCDvalues[0] = pm.logCDvalues[1] = pm.logCDvalues[2] =
        pm.logCDvalues[3] = pm.logCDvalues[4] =
            log(pm.PCI); // reset CD sampler array
    if (pm.PD >= 2 /* && pm.Lads==0 */) {
      pm.FitVar[4] =
          -1.0; // To avoid smoothing when F0[j] is calculated first time
      CalculateActivityCoefficients(LINK_UX_MODE);
      pm.FitVar[4] = 1.0;
      // if( pm.PD >= 3 )
      // CalculateActivityCoefficients( LINK_PP_MODE );  // Temporarily disabled
      // (DK 06.07.2009)
    }

    if (pm.pNP <=
        -1) { // With raising species and phases zeroed off by SolveSimplex()
      // Setting default trace amounts of DCs that were zeroed off
      DC_RaiseZeroedOff(0, pm.L);
    }
  }

  // STEPWISE (1) - stop point to see IA from old solution or raised LPP IA
  STEP_POINT("Before FIA");
  return false;
}

// ------------------- ------------------ ----------------
/// Calculation of a feasible IPM approximation, refinement of the mass balance.
//
/// Algorithm: see Karpov, Chudnenko, Kulik 1997 Amer.J.Sci. vol 297 p. 798-799
/// (Appendix B)
//
/// Control: MaxResidualRatio, 0 (deactivated), > DHBM and < 1 - accuracy for
///     "trace" independent components (max residual for i should not exceed
///     B[i]*MaxResidualRatio)
//
/// \param WhereCalledFrom, 0 - at entry after automatic LPP-based IA;
///                         1 - at entry in SIA (start without SolveSimplex()
///                         2 - after post-IPM cleanup
///                         3 - additional (after PhaseSelection)
/// \return  0 -  OK,
///          1 -  no SLE solution at the specified precision pa.p.DHB
///          2  - used up more than pa.p.DP iterations
///          3  - too small step length (< 1e-6), no descent possible
///          4  - error in Initial mass balance residuals (debugging)
///          5  - error in MetastabilityLagrangeMultiplier() (debugging)
//
long int TMultiBase::MassBalanceRefinement(long int WhereCalledFrom) {
  long int IT1;
  long int I, J, Z, N, sRet, iRet = 0, j, jK;
  double LM; //, pmp_PCI;
  const BASE_PARAM *pa_p = base_param();

  ErrorIf(!pm.MU || !pm.W, "MassBalanceRefinement()",
          "Error of memory allocation for pm.MU or pm.W.");

  // calculation of total mole amounts of phases
  TotalPhasesAmounts(pm.Y, pm.YF, pm.YFA);

  //    if( pm.PLIM )
  //        Set_DC_limits(  DC_LIM_INIT );

  // Adjustment of primal approximation according to kinetic constraints
  // Now returns <0 (OK) or index of DC that caused a problem
  jK = MetastabilityLagrangeMultiplier();
  if (jK >= 0) { // Experimental
    std::string buf = "(EFD(" + std::to_string(WhereCalledFrom);
    buf += ")) Invalid initial Lagrange multiplier for "
           "metastability-constrained DC ";
    buf += char_array_to_string(pm.SM[jK], MAXDCNAME);
    setErrorMessage(17, "E17IPM: Mass Balance Refinement: ", buf.c_str());
    return 5;
  }

  //----------------------------------------------------------------------------
  // BEGIN:  main loop
  // AbsMbCutoff_stall computed once before the loop —
  // mirrors the convergence check logic for the combined mode
  double AbsMbCutoff_stall = pm.DHBM;
  // Track previous max normalized residual to detect oscillation
  double prev_maxRelRes = std::numeric_limits<double>::max();
  long int stalledIter = 0;
  bool tried_dual_proj = false;
  for (IT1 = 0; IT1 < pa_p->DP; IT1++, pm.ITF++) {
    // get size of task
    pm.NR = pm.N;
    if (shouldDeactivateChargeBalance())
      pm.NR = pm.N - 1;
    N = pm.NR;
    // Calculation of mass-balance residuals in IPM
    MassBalanceResiduals(pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C);
    // Testing mass balance residuals
    Z = pm.N - pm.E;
    if (!pa_p->DT) { // relative balance accuracy for all ICs
      for (I = 0; I < Z; I++)
        if (fabs(pm.C[I]) > pm.B[I] * pm.DHBM)
          break;
    } else { // combined balance accuracy - absolute for major and relative for
             // trace ICs
      double AbsMbAccExp, AbsMbCutoff;
      AbsMbAccExp = abs(pa_p->DT);
      if (AbsMbAccExp < 2.) // If DT is set to 1 or -1 then DHBM is used also as
                            // the absolute cutoff
        AbsMbCutoff = pm.DHBM;
      else {
        AbsMbCutoff = pow(10, -AbsMbAccExp);
        AbsMbCutoff_stall = pow(10., -AbsMbAccExp);
      }
      for (I = 0; I < Z; I++)
        if (fabs(pm.C[I]) > AbsMbCutoff || fabs(pm.C[I]) > pm.B[I] * pm.DHBM)
          break;
    }
    if (I == Z) // balance residuals OK
    {           // very experimental - updating activity coefficients
      for (j = 0; j < pm.L; j++)
        pm.X[j] = pm.Y[j];
      TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
      //        if( pa->p.PC == 2 )
      //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface
      //           species
      if (pm.PD == 2 /* && pm.Lads==0 */) {
        //               CalculateConcentrations( pm.X, pm.XF, pm.XFA );
        CalculateActivityCoefficients(LINK_UX_MODE);
      }
      if (iRet == 1) {
        iRet = 0; // no SLE solution on internal iterations SD 02/2026
      }
      return iRet; // mass balance refinement finished OK
    }

    // Compute tolerance-weighted 1D least-squares step along MU when Tikhonov
    // regularization is active (since A*MU != C along damped modes).
    auto computeRegStep = [&](double lm_feas) -> double {
      if (!std::isfinite(lm_feas) || lm_feas <= 0.0)
        return 0.0;
      std::vector<double> amu(static_cast<size_t>(N), 0.0);
      for (long int jj = 0; jj < pm.L; ++jj) {
        const double mu = pm.MU[jj];
        if (mu == 0.0)
          continue;
        for (long int idx = arrL[jj]; idx < arrL[jj + 1]; ++idx) {
          const long int ii = arrAN[idx];
          if (ii < N)
            amu[static_cast<size_t>(ii)] += pm.A[jj * pm.N + ii] * mu;
        }
      }
      double num = 0.0, den = 0.0;
      for (long int ii = 0; ii < N; ++ii) {
        double tol_i;
        if (pm.E && ii == pm.N - 1) {
          tol_i = std::max(pm.DSM, 1.0e-18);
        } else {
          tol_i = pa_p->DT ? std::min(AbsMbCutoff_stall, pm.B[ii] * pm.DHBM)
                           : (pm.B[ii] * pm.DHBM);
          tol_i = std::max(tol_i, 1.0e-18);
        }
        const double ci = pm.C[ii] / tol_i;
        const double vi = amu[static_cast<size_t>(ii)] / tol_i;
        num += ci * vi;
        den += vi * vi;
      }
      if (den > 1.0e-300 && num > 0.0) {
        const double lm_cap =
            (lm_feas < 1.0) ? lm_feas : std::min(lm_feas, 2.0);
        const double lm_opt = num / den;
        if (std::isfinite(lm_opt) && lm_opt > 0.0)
          return std::min(lm_opt, lm_cap);
      }
      return std::min(lm_feas, 1.0);
    };

    // Try Dual Box-Projection (Semismooth Newton + Preconditioned ABBmin)
    // once if standard MBR hits singular matrix, bound-jammed LM, or stall.
    auto tryDualBoxProjectionExit = [&]() -> bool {
      if (tried_dual_proj)
        return false;
      tried_dual_proj = true;
      if (solveMBRDualBoxProjection(N, Z, AbsMbCutoff_stall)) {
        for (j = 0; j < pm.L; j++)
          pm.X[j] = pm.Y[j];
        TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
        if (pm.PD == 2)
          CalculateActivityCoefficients(LINK_UX_MODE);
        gems_logger->debug("MBR({}): recovered feasibility via Dual "
                           "Box-Projection (IT1={})",
                           WhereCalledFrom, IT1);
        return true;
      }
      return false;
    };

    WeightMultipliers(true); // creating R matrix

    // Assembling and solving the system of linearized equations
    sRet = MakeAndSolveSystemOfLinearEquations(N, true);
    bool used_reg = false;

    if (sRet == 1) {
      // Singular quadratic-weight normal equations: try linear-weight Tikhonov recovery first
      const double lambdas[3] = {1e-12, 1e-9, 1e-6};
      for (int li = 0; li < 3; ++li) {
        if (solveMBRWithRegularization(N, true, lambdas[li]) == 0) {
          DikinsCriterion(N, true);
          const double lm_feas = StepSizeEstimate(true);
          const double lm_try = computeRegStep(lm_feas);
          if (lm_try >= 1e-6) {
            sRet = 0;
            LM = lm_try;
            used_reg = true;
            break;
          }
        }
      }
      if (sRet == 1) {
        if (tryDualBoxProjectionExit())
          return 0;
        iRet = 1;
        std::string buf = "(EFD(" + std::to_string(WhereCalledFrom) + ")";
        buf += "Degeneration in R matrix (fault in SLE solver).\n"
               "Mass balance cannot be improved, not possible to proceed.";
        setErrorMessage(5, "E05IPM: Mass Balance Refinement: ", buf.c_str());
        gems_logger->warn(buf);
        DikinsCriterion(N, true);
        LM = StepSizeEstimate(true);
      } else {
        iRet = 0;
      }
    } else {
      iRet = 0; // matrix solved cleanly
      DikinsCriterion(N, true);
      LM = StepSizeEstimate(true);
      if (LM < 1e-6) {
        const double lambdas[3] = {1e-12, 1e-9, 1e-6};
        for (int li = 0; li < 3; ++li) {
          if (solveMBRWithRegularization(N, true, lambdas[li]) == 0) {
            DikinsCriterion(N, true);
            const double lm_feas = StepSizeEstimate(true);
            const double lm_try = computeRegStep(lm_feas);
            if (lm_try >= 1e-6) {
              LM = lm_try;
              used_reg = true;
              gems_logger->debug(
                  "MBR({}): recovered step size LM={:.3e} via regularized "
                  "linear-weight solve (lambda={:.1e}) at IT1={}",
                  WhereCalledFrom, LM, lambdas[li], IT1);
              break;
            }
          }
        }
      }
    }

    if (LM < 1e-6) // SD 1e-6 was
    {              // Experimental
      if (tryDualBoxProjectionExit())
        return 0;
      iRet = 3;
      // Identify exact limiting DC and top failing ICs for actionable diagnostics
      long int j_lim = -1;
      double lm_min = 1e300;
      for (long int jj = 0; jj < pm.L; ++jj) {
        const double mu = pm.MU[jj];
        if ((pm.RLC[jj] == NO_LIM || pm.RLC[jj] == LOWER_LIM ||
             pm.RLC[jj] == BOTH_LIM) &&
            mu < 0.0 && fabs(mu) > pm.lowPosNum) {
          const double lm_cand = -(pm.Y[jj] - pm.DLL[jj]) / mu;
          if (lm_cand < lm_min) {
            lm_min = lm_cand;
            j_lim = jj;
          }
        }
        if ((pm.RLC[jj] == UPPER_LIM || pm.RLC[jj] == BOTH_LIM) &&
            mu > pm.lowPosNum) {
          const double lm_cand = (pm.DUL[jj] - pm.Y[jj]) / mu;
          if (lm_cand < lm_min) {
            lm_min = lm_cand;
            j_lim = jj;
          }
        }
      }
      struct FailIC {
        long int idx;
        double abs_c;
        double tol;
      };
      std::vector<FailIC> failing_ics;
      double abs_cut = pm.DHBM;
      if (pa_p->DT) {
        const int exp_dt = abs(pa_p->DT);
        abs_cut = (exp_dt < 2) ? pm.DHBM : pow(10., -static_cast<double>(exp_dt));
      }
      for (long int ii = 0; ii < pm.N - pm.E; ++ii) {
        const double tol_i =
            pa_p->DT ? std::min(abs_cut, pm.B[ii] * pm.DHBM)
                     : (pm.B[ii] * pm.DHBM);
        if (fabs(pm.C[ii]) > tol_i)
          failing_ics.push_back({ii, fabs(pm.C[ii]), tol_i});
      }
      std::sort(failing_ics.begin(), failing_ics.end(),
                [](const FailIC &x, const FailIC &y) {
                  return x.abs_c > y.abs_c;
                });

      std::ostringstream oss;
      oss << "(MBR(" << WhereCalledFrom
          << ")): Too small LM step size - cannot converge (check Pa_DG?); LM="
          << LM;
      if (j_lim >= 0) {
        oss << "; limiting DC=" << char_array_to_string(pm.SM[j_lim], MAXDCNAME)
            << " (Y=" << pm.Y[j_lim] << ", DLL=" << pm.DLL[j_lim]
            << ", DUL=" << pm.DUL[j_lim] << ", MU=" << pm.MU[j_lim] << ")";
      }
      if (pm.PHC && pm.PHC[0] == PH_AQUEL && pm.Y[pm.LO] <= pm.XwMinM) {
        oss << "; aq_gen at dry-out (Y[LO]=" << pm.Y[pm.LO] << ")";
      }
      if (!failing_ics.empty()) {
        oss << "; failing ICs:";
        const size_t n_show = std::min<size_t>(3, failing_ics.size());
        for (size_t idx = 0; idx < n_show; ++idx) {
          const auto &f = failing_ics[idx];
          oss << " " << char_array_to_string(pm.SB[f.idx], MAXICNAME)
              << "(B=" << pm.B[f.idx] << ",C=" << pm.C[f.idx]
              << ",tol=" << f.tol << ",Uefd=" << pm.Uefd[f.idx] << ")";
        }
      }
      setErrorMessage(3, "E03IPM: Mass Balance Refinement",
                      oss.str().c_str());
      break;
    }
    if (!used_reg && LM > 1.)
      LM = 1.;
    ipm_logger->trace("LM {}", LM);

    // calculation of new primal solution approximation
    // from step size LM and the gradient vector MU
    for (J = 0; J < pm.L; J++)
      pm.Y[J] += LM * pm.MU[J];

    // Stall detection: exit early if normalized residuals are no longer improving
    // across consecutive iterations. Gated behind pa_p->PSTALL (default 1,
    // preserving prior behavior) -- with it disabled, a stalled run no
    // longer exits early and instead keeps iterating until pa_p->DP is
    // exhausted, surfacing as a real "Maximum allowed number of MBR
    // iterations exceeded" failure below instead of a silent iRet=0.
    if (pa_p->PSTALL) {
      double maxDeltaY = 0.0;
      for (J = 0; J < pm.L; J++)
        maxDeltaY = std::max(maxDeltaY, fabs(pm.MU[J]) * LM);

      // Compute max normalized and absolute residual across all failing active
      // mass-balance ICs (0..Z-1, excluding charge balance pm.E).
      double cur_maxAbsRes = 0.0;
      double cur_maxRelRes = 0.0;
      bool any_failing = false;
      bool degenerate_cause = false;
      for (long int II = 0; II < Z; II++) {
        bool ic_failing;
        const double ic_tol = pm.B[II] * pm.DHBM;
        const double ic_tol_eff =
            !pa_p->DT ? ic_tol : std::min(AbsMbCutoff_stall, ic_tol);
        if (!pa_p->DT)
          ic_failing = fabs(pm.C[II]) > ic_tol;
        else
          ic_failing =
              fabs(pm.C[II]) > AbsMbCutoff_stall || fabs(pm.C[II]) > ic_tol;
        if (ic_failing) {
          if (pm.B[II] >= pm.DcMinM) {
            // Non-negligible IC is failing — not purely degenerate
            any_failing = true;
            cur_maxAbsRes = std::max(cur_maxAbsRes, fabs(pm.C[II]));
            cur_maxRelRes =
                std::max(cur_maxRelRes,
                         fabs(pm.C[II]) / std::max(ic_tol_eff, 1.0e-30));
            degenerate_cause = false; // permanently cleared
          } else if (!any_failing) {
            // Negligible IC failing, no non-negligible failures yet
            degenerate_cause = true;
          }
        }
      }

      bool stalled = false;
      if (any_failing) {
        // Stall if steps are tiny relative to the residual magnitude
        if (maxDeltaY < cur_maxAbsRes * pm.DHBM)
          stalled = true;
        // Also stall if normalized worst residual is not decreasing
        if (cur_maxRelRes >= prev_maxRelRes * 0.999)
          stalledIter++;
        else {
          stalledIter = 0; // residuals improving, reset
          prev_maxRelRes = cur_maxRelRes;
        }
      }

      if (stalled || stalledIter >= 10) {
        if (any_failing && tryDualBoxProjectionExit())
          return 0;
        gems_logger->warn("MBR({}): stall at IT1={} stalledIter={} "
                          "maxDeltaY={:.3e} curRelRes={:.3e} prevRelRes={:.3e} "
                          "curAbsRes={:.3e}",
                          WhereCalledFrom, IT1, stalledIter, maxDeltaY,
                          cur_maxRelRes, prev_maxRelRes, cur_maxAbsRes);
        // Reset iRet if stall is caused only by physically degenerate ICs:
        // - degeneracy is due to negligible bulk amount, not numerical failure
        // - active ICs have converged sufficiently
        // - returning iRet=1 would incorrectly trigger AIA fallback
        // if( iRet == 1 && degenerate_cause )
        iRet = 0;
        break;
      }
    }

    // STEPWISE (5) Stop point at end of iteration of FIA()
    STEP_POINT("FIA Iteration");

  } /* End loop on IT1 */
  //----------------------------------------------------------------------------
  //  Prescribed mass balance precision cannot be reached
  // Temporary workaround for pathological systems 06.05.2010 DK
  const bool dpExhaustedWithoutStallDetection =
      !pa_p->PSTALL && IT1 == pa_p->DP;
  if ((pa_p->DW && (WhereCalledFrom == 0L || pm.pNP)) ||
      dpExhaustedWithoutStallDetection) // DW behavior plus mandatory failure on
                                        // PSTALL=0 exhaustion
  {
    // Last-resort Dual Box-Projection before returning E04IPM
    pm.NR = pm.N;
    if (shouldDeactivateChargeBalance())
      pm.NR = pm.N - 1;
    N = pm.NR;
    Z = pm.N - pm.E;
    if (solveMBRDualBoxProjection(N, Z, AbsMbCutoff_stall)) {
      for (j = 0; j < pm.L; j++)
        pm.X[j] = pm.Y[j];
      TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
      if (pm.PD == 2)
        CalculateActivityCoefficients(LINK_UX_MODE);
      return 0;
    }
    iRet = 2;
    std::string buf = "(MBR(" + std::to_string(WhereCalledFrom);
    buf += ")) Maximum allowed number of MBR iterations (";
    buf += std::to_string(pa_p->DP) + ") exceeded! ";
    setErrorMessage(4, "E04IPM: Mass Balance Refinement: ", buf.c_str());
    return iRet; // no MBR() solution
  }
  // very experimental - updating activity coefficients after MBR()
  for (j = 0; j < pm.L; j++)
    pm.X[j] = pm.Y[j];
  TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);
  //        if( pa->p.PC == 2 )
  //           XmaxSAT_IPM2_reset();  // Reset upper limits for surface species
  if (pm.PD == 2 /* && pm.Lads==0 */) {
    //        CalculateConcentrations( pm.X, pm.XF, pm.XFA );
    CalculateActivityCoefficients(LINK_UX_MODE);
  }
  return iRet; // inaccurate MBR() solution
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of chemical equilibrium using the Interior Points
///  Method algorithm (see Karpov et al., 1997, p. 785-786)
///  GEM IPM
/// \return  0, if converged;
///          1, in the case of R matrix degeneration
///          2, (more than max iteration) - no convergence
///              or user's interruption
///          3, CalculateActivityCoefficients() returns bad (non-zero) status
///          4, Mass balance broken  in DualTH (Mol_u)
///          5, Divergence in dual solution u vector has been detected
//
long int
TMultiBase::InteriorPointsMethod(long int &status /*, long int rLoop*/) {
  bool StatusDivg;
  long int N, IT1, J, Z, iRet, i, nDivIC;
  double LM = 0., LM1 = 1., FX1, DivTol;
  const BASE_PARAM *pa_p = base_param();

  // Reset relaxers only on the initial IPM entry; preserve warm EDL/SACT
  // iterates across PSSC phase-selection retries (pm.K2 > 0) to prevent
  // cold-start transients from re-zeroing minor aqueous species (e.g. Al+3).
  if (!pm.K2) {
    resetEDLPotentialState();
    resetSACTRelaxState();
    resetModeASorpRelaxState();
    resetSublatRelaxState();
    resetNonIdealRelaxState();
    resetAqRelaxState();
  } else {
    edl_psi_state.last_it = -999;
    edl_psi_state.max_psi_lag = 0.0;
    sact_relax_state.last_it = -999;
    sact_relax_state.max_lag = 0.0;
    mode_a_sorp_state.last_it = -999;
    sublat_relax_state.last_it = -999;
    sublat_relax_state.max_lag = 0.0;
    nonideal_relax_state.last_it = -999;
    nonideal_relax_state.max_lag = 0.0;
    resetAqRelaxState();
  }
  status = 0;
  if (pm.FIs)
    for (J = 0; J < pm.Ls; J++)
      pm.lnGmo[J] = pm.lnGam[J];

  pm.FX = GX(LM); // calculation of G(x)

  if (pm.FIs) // multicomponent phases are present
    for (Z = 0; Z < pm.FIs; Z++)
      pm.YFA[Z] = pm.XFA[Z];

  //----------------------------------------------------------------------------
  //  Main loop of IPM iterations
  double last_edl_pci = 0.0;
  double prev_sublat_lag = 1e30;
  double prev_sublat_dmu = 1e30;
  long int sublat_stall_cnt = 0;
  long int sublat_post_pci_cnt = 0;
  for (IT1 = 0; IT1 < pa_p->IIM; IT1++, pm.IT++, pm.ITG++) {
    StatusDivg = false;
    pm.NR = pm.N;
    if (shouldDeactivateChargeBalance())
      pm.NR = pm.N - 1;
    N = pm.NR;

#ifdef GEMITERTRACE
    to_text_file("MultiDumpDC1.txt"); // Debugging
#endif

    PrimalChemicalPotentials(pm.F, pm.Y, pm.YF, pm.YFA);

    // Saving previous content of the U vector to Uc vector
    if (pm.PCI <= pm.DXM * 10.) // only at low enough Dikin criterion values
    {
      for (J = 0; J < pm.N; J++)
        pm.Uc[J][0] = pm.U[J];
    }
    // Setting weight multipliers for DC
    WeightMultipliers(false);

    // Making and solving the R matrix of IPM linearized equations
    iRet = MakeAndSolveSystemOfLinearEquations(N, false);
    if (iRet == 1) {
      setErrorMessage(
          7, "E07IPM: IPM Main Descent: ",
          " Degeneration in R matrix (fault in the linearized system solver).\n"
          " It is not possible to obtain a valid GEM IPM solution.\n");
      return 1;
    }

    if (!nCNud && base_param()->PLLG) // disabled if PLLG = 0
    {                                 // Experimental - added 06.05.2011 by DK
      Increment_uDD(pm.ITG, uDDtrace);
      //   DivTol = pow( 10., -fabs( (double)TProfil::pm->pa.p.PLLG ) );
      DivTol = (double)base_param()->PLLG;
      if (fabs(DivTol) >= 30000.)
        DivTol =
            1e6; // this is to allow complete tracing in the case of divergence
                 //      if( pm.ITG )
                 //          DivTol /= pm.ITG;
                 //       DivTol -= log(pm.ITG);
                 //      if( DivTol < 0.3 )
                 //          DivTol = 0.3;
      // Checking the dual solution for divergence
      if (DivTol < 0.)
        nDivIC = Check_uDD(0, -DivTol, uDDtrace);
      else
        nDivIC = Check_uDD(1, DivTol, uDDtrace);

      if (nDivIC) { // Printing error message
        char buf[512];
        memset(buf, '\0', 512);
        StatusDivg = true;
        sprintf(buf,
                "Divergence in dual solution approximation (u) \n at IPM "
                "iteration %ld with gen.tolerance %g "
                "for %ld ICs:   %-6.5s",
                pm.ITG, DivTol, nDivIC, pm.SB[ICNud[0]]);
        setErrorMessage(14, "W14IPM: IPM Main Descent:", buf);
        for (Z = 1; Z < nCNud; Z++) {
          addErrorMessage(
              (std::string(" ") + char_array_to_string(pm.SB[ICNud[Z]], 6))
                  .c_str());
        }
      }
    }

    // Got the dual solution u vector - calculating the Dikin's Criterion of IPM
    // convergence
    pm.PCI = DikinsCriterion(N, false);

#ifdef GEMITERTRACE
    to_text_file("MultiDumpDC.txt"); // Debugging
#endif

    if (StatusDivg)
      return 5L;

    // Initial estimate of IPM descent step size LM
    LM = StepSizeEstimate(false);
    LM1 = OptimizeStepSize(
        LM);       // Finding an optimal value of the descent step size
    FX1 = GX(LM1); // Calculation of the total Gibbs energy of the system G(X)
                   // and copying of Y, YF vectors into X,XF, respectively.
    pm.FX = FX1;
    // temporary
    for (i = 4; i > 0; i--)
      pm.logCDvalues[i] = pm.logCDvalues[i - 1];
    pm.logCDvalues[0] = log(pm.PCI); // updating CD sampler array

    if (pm.PHC[0] == PH_AQUEL) {
      if (pm.XF[0] < pm.DSM) {
        pm.XF[0] = 0.; // elimination of aqueous phase if too little amount
        pm.XFA[0] = 0.;
        for (long int jj = 0; jj < pm.L1[0]; ++jj) {
          pm.X[jj] = 0.;
          pm.lnGam[jj] = 0.;
        }
      } else if (pm.X[pm.LO] <= pm.XwMinM) {
        // Water below cutoff while solutes remain >= DSM: keep XF[0] and X[j]
        // intact so PrimalChemicalPotentials() (+101 RT penalty matching GX())
        // drains solutes smoothly into gas/solids without breaking mass balance.
        for (long int jj = 0; jj < pm.L1[0]; ++jj)
          pm.lnGam[jj] = 0.;
      }
    }

    // Main IPM iteration done
    // Main calculation of activity coefficients
    if (pm.PD >= 2)
      status = CalculateActivityCoefficients(LINK_UX_MODE);

    if (pm.pNP && status) // && rLoop < 0  )
    {
      setErrorMessage(18, "E18IPM: IPM Main Descent",
                      "Bad CalculateActivityCoefficients() status in SIA mode");
      return 3L;
    }

    // STEPWISE (6)  Stop point at IPM() main iteration
    STEP_POINT("IPM Iteration");

    bool edl_converged = true;
    last_edl_pci = 0.0;
    if (hasActiveEDLSorption()) {
      // Trace sorption sites in 1 kg solvent can pass global Dikin (pm.PCI)
      // while still carrying multi-mV surface potential errors when C2 is low
      // on site-balance SCMs (PH_ADSSBEIL).
      bool has_site_bal_edl = false;
      double edl_pci = 0.0;
      long int jb_k = 0;
      for (long int kk = 0; kk < pm.FIs; ++kk) {
        const long int je_k = jb_k + pm.L1[kk];
        if (phaseHasActiveEDL(kk) && pm.PHC[kk] == PH_ADSSBEIL) {
          has_site_bal_edl = true;
          const double xf_norm = std::max(pm.XF[kk], 1.0e-6);
          for (long int jj = jb_k; jj < je_k; ++jj) {
            edl_pci += fabs(pm.MU[jj]) / xf_norm;
          }
        }
        jb_k = je_k;
      }
      last_edl_pci = edl_pci;
      if (has_site_bal_edl) {
        edl_converged = (edl_psi_state.max_psi_lag <= 2.0e-5 &&
                         edl_pci <= std::max(pm.DXM, 1.0e-5));
      }
    }

    bool sublat_converged = true;
    double sublat_max_dmu = 0.0;
    if (hasActiveSublatticeSS()) {
      long int jb_k = 0;
      for (long int kk = 0; kk < pm.FIs; ++kk) {
        const long int je_k = jb_k + pm.L1[kk];
        if (phaseIsSublatticeSS(kk) && pm.XF[kk] > pm.DSM) {
          const double y_floor =
              std::max(1.0e-16 * pm.XF[kk], pm.DcMinM * 100.0);
          for (long int jj = jb_k; jj < je_k; ++jj) {
            if (pm.Y[jj] > y_floor && pm.W[jj] > 0.0) {
              if ((pm.DUL[jj] < 1e6 && pm.Y[jj] >= pm.DUL[jj] - 1.0e-12) ||
                  (pm.DLL[jj] > 0.0 && pm.Y[jj] <= pm.DLL[jj] + 1.0e-12))
                continue;
              sublat_max_dmu =
                  std::max(sublat_max_dmu, fabs(pm.MU[jj]) / pm.W[jj]);
            }
          }
        }
        jb_k = je_k;
      }
      const bool strict_ok = (sublat_relax_state.max_lag <= 2.0e-2 &&
                              sublat_max_dmu <= 2.0e-2);
      if (!strict_ok && pm.PCI <= pm.DXM) {
        sublat_post_pci_cnt++;
        if (sublat_relax_state.max_lag < prev_sublat_lag * 0.99 ||
            sublat_max_dmu < prev_sublat_dmu * 0.99) {
          prev_sublat_lag = std::min(prev_sublat_lag, sublat_relax_state.max_lag);
          prev_sublat_dmu = std::min(prev_sublat_dmu, sublat_max_dmu);
          sublat_stall_cnt = 0;
        } else {
          sublat_stall_cnt++;
        }
      } else {
        sublat_stall_cnt = 0;
        if (strict_ok || pm.PCI > pm.DXM * 10.0)
          sublat_post_pci_cnt = 0;
      }
      const bool stall_ok =
          (pm.PCI <= pm.DXM &&
           ((sublat_stall_cnt >= 60 &&
             sublat_relax_state.max_lag <= 8.0e-2 && sublat_max_dmu <= 8.0e-2) ||
            (sublat_post_pci_cnt >= 200 &&
             sublat_relax_state.max_lag <= 1.5e-1 && sublat_max_dmu <= 1.5e-1)));
      sublat_converged = strict_ok || stall_ok;
    }

    if (pm.PCI <= pm.DXM && edl_converged && sublat_converged &&
        edl_psi_state.max_psi_lag <= 1e-4 &&
        sact_relax_state.max_lag <= 5e-3 &&
        aq_relax_state.max_lag <= 1e-3 &&
        nonideal_relax_state.max_lag <= 1e-2) // Dikin + EDL + SACT + sublattice + aq + non-ideal self-consistency!
      goto CONVERGED;
    if (nCNud > 0L &&
        (IT1 >= cnr - 2 && IT1 >= 2)) // finish here because u vector diverges
                                      // at further IPM iterations
      goto CONDITIONALLY_CONVERGED;
    // Restoring vectors Y and YF from X and XF for the next IPM iteration
    Restore_Y_YF_Vectors();
  } // end of the main IPM cycle
  // DXM was not reached in IPM iterations
  {
    std::string e06 =
        "IPM convergence criterion tolerance (Pa_DK) could not be reached"
        " (more than Pa_IIM iterations done; PCI=" +
        std::to_string(pm.PCI) + ", edl_psi_lag=" +
        std::to_string(edl_psi_state.max_psi_lag) +
        ", edl_pci=" + std::to_string(last_edl_pci);
    if (sact_relax_state.max_lag > 0.0)
      e06 += ", sact_lag=" + std::to_string(sact_relax_state.max_lag);
    if (aq_relax_state.max_lag > 0.0)
      e06 += ", aq_lag=" + std::to_string(aq_relax_state.max_lag);
    if (nonideal_relax_state.max_lag > 0.0)
      e06 += ", nonideal_lag=" + std::to_string(nonideal_relax_state.max_lag);
    e06 += ");\n";
    setErrorMessage(6, "E06IPM: IPM Main Descent: ", e06.c_str());
  }
  return 2L; // bad convergence - too many IPM iterations or deterioration of
             // dual solution!
//----------------------------------------------------------------------------
CONVERGED:
  // if( !StatusDivg )
  pm.PCI = pm.DXM * 0.999999; // temporary - for smoothing
  return 0L;
CONDITIONALLY_CONVERGED:
  pm.PZ = 5; // Evtl. do something to reconfigure or circumvent PSSC()
  return 0L;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of mass-balance residuals in GEM IPM CSD.
/// \param   N - number of IC in IPM problem
/// \param   L -   number of DC in IPM problem
/// \param   A - DC stoichiometry matrix (LxN)
/// \param   Y - moles  DC quantities in IPM solution (L)
/// \param   B - Input bulk chem. compos. (N)
/// \param   C - mass balance residuals (N)
void TMultiBase::MassBalanceResiduals(long int N, long int L, double *A,
                                      double *Y, double *B, double *C) {
  long int ii, jj, i;
  for (ii = 0; ii < N; ii++)
    C[ii] = B[ii];
  for (jj = 0; jj < L; jj++)
    for (i = arrL[jj]; i < arrL[jj + 1]; i++) {
      ii = arrAN[i];
      C[ii] -= (*(A + jj * N + ii)) * Y[jj];
    }

  if (ipm_logger->should_log(spdlog::level::trace)) {
    ipm_logger->trace("MassBalanceResiduals {}", to_string(C, N));
  }
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Diagnostics for a severe break of mass balance (abs.moles)
/// after GEM IPM PhaseSelect(). When pm.X is passed as parameter
/// \return -1 (Ok) or index of the first IC for which the balance is broken
long int TMultiBase::CheckMassBalanceResiduals(double *Y) {
  double cutoff;
  long int iRet = -1L;
  std::string buf;

  cutoff = min(pm.DHBM * 1e10, 1e-2); // 11.05.2010 DK
  MassBalanceResiduals(pm.N, pm.L, pm.A, Y, pm.B, pm.C);

  for (long int i = 0; i < (pm.N - pm.E); i++) {
    if (fabs(pm.C[i]) < cutoff)
      continue;
    if (iRet < 0) {
      iRet = i; // Error state is activated
      buf = "Mass balance is broken on iteration %ld  for ICs %-3.3s";
      buf += std::to_string(pm.ITG) + "  for ICs ";
      buf += char_array_to_string(pm.SB[i], 3);
      setErrorMessage(2, "E02IPM: PSSC(): ", buf.c_str());
    } else {
      addErrorMessage(
          (std::string(", ") + char_array_to_string(pm.SB[i], 3)).c_str());
    }
  } // i
  return iRet;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Interior Points Method
/// subroutine for unconditional optimization of the descent step length
/// on the interval 0 to LM.
/// uses the "Golden Section" algorithm
/// Formerly called LMD()
/// \return optimal value of LM which provides the largest possible monotonous
/// decrease in G(X)
//
double TMultiBase::OptimizeStepSize(double LM) {
  if (!std::isfinite(LM) || LM <= 0.0)
    return 0.0;

  // Fast cancellation-free 1D safeguarded secant / Illinois root-finder on
  // dG/d(lambda) = 0 using DirectionalDerivativeGX_Sublat (exact for frozen
  // pm.G across all phase types). Fall back to Golden Section near aqueous
  // dry-out cutoff transitions or on non-finite / unbounded steps.
  const bool near_aq_dryout =
      (pm.PHC && pm.PHC[0] == PH_AQUEL && pm.YFA && pm.YFA[0] > 0.0 &&
       pm.YFA[0] <= pm.XwMinM * 10.0);
  if (!near_aq_dryout && pm.W && pm.MU && pm.Y && pm.YF && pm.YFA) {
    const double d_0 = DirectionalDerivativeGX_Sublat(0.0);
    if (std::isfinite(d_0) && d_0 < 0.0) {
      const double lam_unit = std::min(1.0, 0.95 * LM);
      if (lam_unit > 0.0) {
        const double d_unit = DirectionalDerivativeGX_Sublat(lam_unit);
        bool have_bracket = false;
        double lo = 0.0, hi = lam_unit, d_lo = d_0, d_hi = d_unit;
        if (std::isfinite(d_unit)) {
          if (d_unit > 0.0) {
            have_bracket = true;
          } else if (LM <= 1.0) {
            return lam_unit;
          } else {
            const double lam_hi = std::min(0.95 * LM, 2.0);
            const double d_try = DirectionalDerivativeGX_Sublat(lam_hi);
            if (std::isfinite(d_try)) {
              if (d_try > 0.0) {
                lo = lam_unit;
                d_lo = d_unit;
                hi = lam_hi;
                d_hi = d_try;
                have_bracket = true;
              } else if (LM <= 2.0) {
                return lam_hi;
              }
            }
          }
        }
        if (have_bracket) {
          const double x_tol = 1.0e-4 * std::max(1.0, hi);
          const double g_tol = 1.0e-7 * std::fabs(d_0);
          int last_side = 0;
          bool valid = true;
          for (int it_s = 0; it_s < 16 && (hi - lo) > x_tol; ++it_s) {
            double mid;
            if (d_hi < 1.0e299 && std::fabs(d_hi - d_lo) > 1.0e-300) {
              mid = hi - d_hi * (hi - lo) / (d_hi - d_lo);
              if (mid <= lo + 0.05 * (hi - lo) ||
                  mid >= hi - 0.05 * (hi - lo))
                mid = 0.5 * (lo + hi);
            } else {
              mid = 0.5 * (lo + hi);
            }
            const double d_mid = DirectionalDerivativeGX_Sublat(mid);
            if (!std::isfinite(d_mid)) {
              valid = false;
              break;
            }
            if (std::fabs(d_mid) <= g_tol)
              return mid;
            if (d_mid < 0.0) {
              lo = mid;
              d_lo = d_mid;
              if (last_side == -1 && d_hi < 1.0e299)
                d_hi *= 0.5;
              last_side = -1;
            } else {
              hi = mid;
              d_hi = d_mid;
              if (last_side == 1)
                d_lo *= 0.5;
              last_side = 1;
            }
          }
          if (valid) {
            const double res = 0.5 * (lo + hi);
            if (std::isfinite(res) && res > 0.0)
              return res;
          }
        }
      }
    }
  }

  double A = 0.0;
  double B = LM;
  double C = (LM < 2.) ? (0.05 * LM) : 0.1;
  if (!(B - A >= C))
    return A + (B - A) / 2.0;

  double LM1 = A + 0.382 * (B - A);
  double LM2 = A + 0.618 * (B - A);

  double FX1 = GX(LM1);
  double FX2 = GX(LM2);
  if (!std::isfinite(FX1) || !std::isfinite(FX2))
    return 0.0;

  constexpr int kMaxGoldenIter = 200;
  for (int iter = 0; iter < kMaxGoldenIter; ++iter) {
    if (!std::isfinite(FX1) || !std::isfinite(FX2))
      return A;
    if (fabs(FX1 - FX2) <=
        ((fabs(FX1) < fabs(FX2) ? fabs(FX2) : fabs(FX1)) * 1e-13)) {
      // When trace EDL sorption or trace sublattice solid-solution changes
      // are smaller than bulk |FX| * 1e-13 (mainly solvent water offset),
      // refine on [A, B] using the cancellation-free directional derivative
      // dG/d(lambda) when no SACT relaxation is active (fixed pm.G during
      // line search).
      bool has_sact_phase = false;
      for (long int kk = 0; kk < pm.FIs; ++kk) {
        if (pm.PHC[kk] == PH_SORPTION || pm.PHC[kk] == PH_POLYEL) {
          has_sact_phase = true;
          break;
        }
      }
      const bool has_sublat = hasActiveSublatticeSS();
      const bool has_aq_relax = aq_relax_state.phase.active;
      if (!has_sact_phase &&
          (hasActiveEDLSorption() || has_sublat || has_aq_relax) &&
          (B > C || has_sublat || has_aq_relax)) {
        double lo = A;
        double hi = std::min(B, 0.95 * LM);
        if (has_sublat)
          hi = std::min(hi, 1.0);
        else if (hasActiveEDLSorption() || has_aq_relax)
          hi = std::min(hi, 2.0);
        if (hi > lo) {
          auto eval_dG = [&](double lam) {
            return has_sublat ? DirectionalDerivativeGX_Sublat(lam)
                              : DirectionalDerivativeGX(lam);
          };
          double d_lo = eval_dG(lo);
          if (d_lo < 0.0) {
            double d_hi = eval_dG(hi);
            if (d_hi <= 0.0)
              return hi;
            const int max_b_it = has_aq_relax ? 20 : 14;
            const double b_tol =
                (has_aq_relax ? 1e-4 : 1e-3) * std::max(1.0, hi);
            for (int it_b = 0; it_b < max_b_it && (hi - lo) > b_tol; ++it_b) {
              const double mid = 0.5 * (lo + hi);
              const double d_mid = eval_dG(mid);
              if (d_mid < 0.0)
                lo = mid;
              else
                hi = mid;
            }
            return 0.5 * (lo + hi);
          }
        }
      }
      break; // Important fix of loss of IPM3 convergence (fix by Svitlana SD
             // on 5.Mar.2020)
    }
    if (FX1 > FX2) {
      A = LM1;
      if (!(B - A >= C))
        break;
      LM1 = LM2;
      FX1 = FX2;
      LM2 = A + 0.618 * (B - A);
      FX2 = GX(LM2);
    } else {
      B = LM2;
      if (!(B - A >= C))
        break;
      LM2 = LM1;
      FX2 = FX1;
      LM1 = A + 0.382 * (B - A);
      FX1 = GX(LM1);
    }
  }
  LM1 = A + (B - A) / 2.0;
  return std::isfinite(LM1) ? LM1 : 0.0;
}

//===================================================================

/// Cleaning the unstable phase with index k >= 0 (if k < 0 only DC will be
/// cleaned)
void TMultiBase::DC_ZeroOff(long int jStart, long int jEnd, long int k) {
  if (k >= 0)
    pm.YF[k] = 0.;

  for (long int j = jStart; j < jEnd; j++)
    pm.Y[j] = 0.0;
}

/// Inserting minor quantities of DC which were zeroed off by SolveSimplex().
/// Important for the automatic initial approximation with solution phases
///  (k = -1)  or inserting a solution phase after PhaseSelect() (k >= 0)
//
void TMultiBase::DC_RaiseZeroedOff(long int jStart, long int jEnd, long int k) {
  //  double sfactor = scalingFactor;
  //  if( fabs( sfactor ) > 1. )   // can reach 30 at total moles in system
  //  above 300000 (DK 11.03.2008)
  //	  sfactor = 1.;       // Workaround for very large systems (insertion
  //breaks the EFD convergence)
  if (k >= 0)
    pm.YF[k] = 0.;

  for (long int j = jStart; j < jEnd; j++) {
    switch (pm.DCC[j]) {
    case DC_AQ_PROTON:
    case DC_AQ_ELECTRON:
    case DC_AQ_SPECIES:
    case DC_AQ_SURCOMP:
      if (k >= 0 || pm.Y[j] < pm.DFYaqM)
        pm.Y[j] = pm.DFYaqM;
      break;
    case DC_AQ_SOLVCOM:
    case DC_AQ_SOLVENT:
      if (k >= 0 || pm.Y[j] < pm.DFYwM)
        pm.Y[j] = pm.DFYwM;
      break;
    case DC_GAS_H2O:
    case DC_GAS_CO2:
    case DC_GAS_H2:
    case DC_GAS_N2:
    case DC_GAS_COMP:
    case DC_SOL_IDEAL:
    case DC_SCM_SPECIES:
      if (k >= 0 || pm.Y[j] < pm.DFYidM)
        pm.Y[j] = pm.DFYidM;
      break;
    case DC_SOL_MINOR:
    case DC_SOL_MINDEP:
      if (k >= 0 || pm.Y[j] < pm.DFYhM)
        pm.Y[j] = pm.DFYhM;
      break;
    case DC_SOL_MAJOR:
    case DC_SOL_MAJDEP:
      if (k >= 0 || pm.Y[j] < pm.DFYrM)
        pm.Y[j] = pm.DFYrM;
      break;
    case DC_SCP_CONDEN:
      if (k >= 0) { // Added 05.11.2007 DK
        pm.Y[j] = pm.DFYsM;
        break;
      }
      if (pm.Y[j] < pm.DFYcM)
        pm.Y[j] = pm.DFYcM;
      break;
      // implementation for adsorption?
    default:
      if (k >= 0 || pm.Y[j] < pm.DFYaqM)
        pm.Y[j] = pm.DFYaqM;
      break;
    }
    if (k >= 0)
      pm.YF[k] += pm.Y[j];
  } // i
}

/// Adjustment of primal approximation according to kinetic constraints
long int TMultiBase::MetastabilityLagrangeMultiplier() {
  double E =
      base_param()->DKIN; // 1E-8;  Default min value of Lagrange multiplier p
  //    E = 1E-30;

  for (long int J = 0; J < pm.L; J++) {
    if (pm.Y[J] < 0.) // negative number of moles!
      return J;
    if (pm.Y[J] < min(pm.lowPosNum, pm.DcMinM))
      continue;
    // kg44 why use a switch? Much to complicated! Simply correct all the values
    // that are to big or to small. values that are in the intervall given by
    // DLL and DUL need no change.
    if (pm.Y[J] < pm.DLL[J]) {
      if ((pm.DUL[J] - pm.DLL[J]) / 2.0 > E)
        pm.Y[J] = pm.DLL[J] + E;
      else
        pm.Y[J] = pm.DLL[J] + (pm.DUL[J] - pm.DLL[J]) /
                                  2.0; // this seems to work better than setting
                                       // it directly to constraints
    }
    if (pm.Y[J] > pm.DUL[J]) {
      if ((pm.DUL[J] - pm.DLL[J]) / 2.0 > E)
        pm.Y[J] = pm.DUL[J] - E;
      else
        pm.Y[J] = pm.DLL[J] + (pm.DUL[J] - pm.DLL[J]) /
                                  2.0; // this seems to work better than setting
                                       // it directly to constraints
    }

  } // J
  return -1L;
}

/// Calculation of weight multipliers for DCs
void TMultiBase::WeightMultipliers(bool square) {
  long int J;
  double W1, W2;

  for (J = 0; J < pm.L; J++) {
    switch (pm.RLC[J]) {
    case NO_LIM:
    case LOWER_LIM:
      W1 = (pm.Y[J] - pm.DLL[J]);
      if (square) {
        if (fabs(W1) > 1.34e120) //  1.34e154
        {
          if (signbit(W1))
            W1 = -1.34e120;
          else
            W1 = 1.34e120;
        }
        pm.W[J] = W1 * W1;
      } else
        pm.W[J] = max(W1, 0.);
      break;
    case UPPER_LIM:
      W1 = (pm.DUL[J] - pm.Y[J]);
      if (square) {
        if (fabs(W1) > 1.34e120) {
          if (signbit(W1))
            W1 = -1.34e120;
          else
            W1 = 1.34e120;
        }
        pm.W[J] = W1 * W1;
      } else
        pm.W[J] = max(W1, 0.);
      break;
    case BOTH_LIM:
      W1 = (pm.Y[J] - pm.DLL[J]);
      W2 = (pm.DUL[J] - pm.Y[J]);
      if (square) {
        if (fabs(W1) > 1.34e120) {
          if (signbit(W1))
            W1 = -1.34e120;
          else
            W1 = 1.34e120;
        }
        W1 = W1 * W1;
        if (fabs(W2) > 1.34e120) {
          if (signbit(W2))
            W2 = -1.34e120;
          else
            W2 = 1.34e120;
        }
        W2 = W2 * W2;
      }
      pm.W[J] = (W1 < W2) ? W1 : W2;
      if (!square && pm.W[J] < 0.)
        pm.W[J] = 0.;
      break;
    default: // error
      setErrorMessage(16, "E16IPM: IPM Main Descent:",
                      "Error in codes of some DC metastability constraints");
      Error(pm.errorCode, pm.errorBuf);
    }
  } // J
}

#define a(j, i) ((*(pm.A + (i) + (j) * Na)))

#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
// Condition-number estimation and per-phase timing for the IPM linear solve.
// Adds real overhead per call — up to several hundred percent of the
// Cholesky/LU solve itself for small systems — so it only compiles in when
// ENABLE_BENCHMARK_DIAGNOSTICS is enabled.

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Cheap proxy for conditioning: ratio of largest to smallest |diagonal|
/// entry of the (symmetric) IPM matrix AA (N x N, column-major, AA[i+k*N]).
/// O(N), computed before any decomposition. Returns +inf if the smallest
/// diagonal magnitude is (numerically) zero.
static double DiagRatioConditionProxy(const double *AA, long int N) {
  if (N <= 0)
    return 0.;
  double diag_max = 0., diag_min = std::numeric_limits<double>::max();
  for (long int i = 0; i < N; i++) {
    double d = fabs(AA[i + i * N]);
    if (d > diag_max)
      diag_max = d;
    if (d < diag_min)
      diag_min = d;
  }
  if (diag_min < 1e-300)
    return std::numeric_limits<double>::infinity();
  return diag_max / diag_min;
}

/// A few steps of power iteration on the symmetric matrix AA (N x N,
/// column-major, AA[i+k*N]) to estimate its largest-magnitude eigenvalue.
/// Reuses no factorization (plain matrix-vector products) so it works
/// regardless of whether Cholesky or LU ends up solving the system.
static double PowerIterationMaxEig(const double *AA, long int N, int iters) {
  if (N <= 0)
    return 0.;
  std::vector<double> x(N), Ax(N);
  for (long int i = 0; i < N; i++)
    x[i] = 1. + 0.001 * (double)(i % 7);

  double lambda_max = 0.;
  for (int it = 0; it < iters; it++) {
    for (long int i = 0; i < N; i++) {
      double s = 0.;
      for (long int j = 0; j < N; j++)
        s += AA[i + j * N] * x[j];
      Ax[i] = s;
    }
    double norm = 0.;
    for (long int i = 0; i < N; i++)
      norm += Ax[i] * Ax[i];
    norm = sqrt(norm);
    if (norm < 1e-300)
      return 0.;
    for (long int i = 0; i < N; i++)
      x[i] = Ax[i] / norm;
    lambda_max = norm;
  }
  return lambda_max;
}

/// A few steps of inverse iteration using an already-computed factorization
/// (JAMA::Cholesky or JAMA::LU, both expose Array1D<double> solve(const
/// Array1D<double>&)) to estimate the smallest-magnitude eigenvalue of the
/// factorized matrix. Cheap: each step is just a triangular solve reusing
/// the factors already paid for by the main solve() call.
template <class Decomp>
static double InverseIterationMinEig(Decomp &decomp, long int N, int iters) {
  if (N <= 0)
    return 0.;
  Array1D<double> x(N);
  for (long int i = 0; i < N; i++)
    x[(int)i] = 1. + 0.001 * (double)(i % 7);

  double inv_norm = 0.;
  for (int it = 0; it < iters; it++) {
    Array1D<double> y = decomp.solve(x);
    double norm = 0.;
    for (long int i = 0; i < N; i++)
      norm += y[(int)i] * y[(int)i];
    norm = sqrt(norm);
    if (norm < 1e-300)
      return std::numeric_limits<double>::infinity();
    for (long int i = 0; i < N; i++)
      x[(int)i] = y[(int)i] / norm;
    inv_norm = norm;
  }
  if (inv_norm < 1e-300)
    return std::numeric_limits<double>::infinity();
  return 1. / inv_norm;
}
#endif // GEMS3K_BENCHMARK_DIAGNOSTICS

bool TMultiBase::shouldDeactivateChargeBalance() const {
  if (!pm.LO || !pm.E)
    return false;
  if (pm.YF[0] < pm.DSM)
    return true;
  if (pm.YFA[0] <= pm.XwMinM && pm.Y[pm.LO] <= pm.XwMinM) {
    double sum_charged = 0.0;
    const long int iZ = pm.N - 1;
    for (long int jj = 0; jj < pm.L; ++jj) {
      if (pm.Y[jj] > 0.0 && fabs(pm.A[jj * pm.N + iZ]) > 1e-12)
        sum_charged += pm.Y[jj];
    }
    if (sum_charged < pm.DSM)
      return true;
  }
  return false;
}

static void assembleNormalEquations(const MULTI &pm, const long int *arrL,
                                    const long int *arrAN,
                                    const BASE_PARAM *pa_p, long int N,
                                    bool initAppr, double *AA, double *BB) {
  const long int Na = pm.N;
  for (long int kk = 0; kk < N; kk++)
    for (long int ii = 0; ii < N; ii++)
      (*(AA + (ii) + (kk)*N)) = 0.;

  for (long int jj = 0; jj < pm.L; jj++) {
    if (pm.Y[jj] > min(pm.lowPosNum, pm.DcMinM)) {
      for (long int k = arrL[jj]; k < arrL[jj + 1]; k++)
        for (long int i = arrL[jj]; i < arrL[jj + 1]; i++) {
          const long int ii = arrAN[i];
          const long int kk = arrAN[k];
          if (ii >= N || kk >= N)
            continue;
          (*(AA + (ii) + (kk)*N)) +=
              (*(pm.A + (ii) + (jj)*Na)) * (*(pm.A + (kk) + (jj)*Na)) * pm.W[jj];
        }
    }
  }

  if (initAppr) {
    for (long int ii = 0; ii < N; ii++)
      BB[ii] = pm.C[ii];

    // Decouple ICs that already satisfy their mass-balance tolerance AND have
    // negligible free sensitivity (e.g., all major Si solids kinetically pinned)
    // so they cannot destabilize LU/Cholesky with extreme spurious Uefd values.
    double max_diag = 0.0;
    for (long int ii = 0; ii < N; ++ii)
      max_diag = std::max(max_diag, AA[ii + ii * N]);

    double AbsMbCutoff = pm.DHBM;
    if (pa_p && pa_p->DT) {
      const int AbsMbAccExp = abs(pa_p->DT);
      if (AbsMbAccExp >= 2)
        AbsMbCutoff = pow(10., -static_cast<double>(AbsMbAccExp));
    }

    for (long int ii = 0; ii < N; ++ii) {
      double tol_i;
      if (pm.E && ii == pm.N - 1) {
        tol_i = pm.DSM;
      } else {
        tol_i = (pa_p && pa_p->DT)
                    ? std::min(AbsMbCutoff, pm.B[ii] * pm.DHBM)
                    : (pm.B[ii] * pm.DHBM);
      }
      const double diag = AA[ii + ii * N];
      if (fabs(BB[ii]) <= tol_i &&
          (diag <= 0.0 || sqrt(diag) < 1e-2 * fabs(BB[ii]) ||
           (max_diag > 0.0 && diag < 1e-28 * max_diag &&
            sqrt(diag) < 1e-2 * tol_i))) {
        for (long int kk2 = 0; kk2 < N; ++kk2) {
          AA[ii + kk2 * N] = 0.0;
          AA[kk2 + ii * N] = 0.0;
        }
        AA[ii + ii * N] = 1.0;
        BB[ii] = 0.0;
      }
    }
  } else {
    for (long int ii = 0; ii < N; ii++)
      BB[ii] = 0.;
    for (long int jj = 0; jj < pm.L; jj++)
      if (pm.Y[jj] > min(pm.lowPosNum, pm.DcMinM))
        for (long int i = arrL[jj]; i < arrL[jj + 1]; i++) {
          const long int ii = arrAN[i];
          if (ii >= N)
            continue;
          BB[ii] += pm.F[jj] * (*(pm.A + (ii) + (jj)*Na)) * pm.W[jj];
        }
  }
}

bool TMultiBase::solveMBRDualBoxProjection(long int N, long int Z,
                                           double AbsMbCutoff) {
  if (N <= 0 || Z <= 0 || pm.L <= 0 || !pm.Y || !pm.A || !pm.B || !pm.C ||
      !pm.RLC || !pm.DLL || !pm.DUL)
    return false;

  const BASE_PARAM *pa_p = base_param();
  const double y_min = std::min(pm.lowPosNum, pm.DcMinM);
  const long int Na = pm.N;

  std::vector<double> tol(static_cast<size_t>(N), pm.DHBM);
  for (long int i = 0; i < N; ++i) {
    if (pm.E && i == pm.N - 1) {
      tol[static_cast<size_t>(i)] = pm.DSM;
    } else {
      tol[static_cast<size_t>(i)] =
          pa_p->DT ? std::min(AbsMbCutoff, pm.B[i] * pm.DHBM)
                   : (pm.B[i] * pm.DHBM);
    }
  }

  std::vector<double> y0(static_cast<size_t>(pm.L), 0.0);
  std::vector<double> lo_b(static_cast<size_t>(pm.L), 0.0);
  std::vector<double> hi_b(static_cast<size_t>(pm.L), 0.0);
  std::vector<double> w(static_cast<size_t>(pm.L), 0.0);
  bool any_free = false;
  for (long int j = 0; j < pm.L; ++j) {
    const size_t sj = static_cast<size_t>(j);
    const double yj = pm.Y[j];
    y0[sj] = yj;
    if (yj <= y_min ||
        (pm.E && N < pm.N && std::fabs(pm.A[j * Na + (pm.N - 1)]) > 1.0e-12)) {
      lo_b[sj] = hi_b[sj] = yj;
      w[sj] = 0.0;
      continue;
    }
    switch (pm.RLC[j]) {
    case NO_LIM:
    case LOWER_LIM: {
      const double d = std::max(yj - pm.DLL[j], 0.0);
      const double eps = std::min(1.0e-12, 1.0e-4 * d);
      lo_b[sj] = pm.DLL[j] + std::max(eps, y_min);
      hi_b[sj] = 1.0e100;
      w[sj] = std::max(d, 1.0e-12);
      any_free = true;
      break;
    }
    case UPPER_LIM: {
      const double d = std::max(pm.DUL[j] - yj, 0.0);
      const double eps = std::min(1.0e-12, 1.0e-4 * d);
      lo_b[sj] = y_min;
      hi_b[sj] = std::max(lo_b[sj], pm.DUL[j] - eps);
      w[sj] = std::max(d, 1.0e-12);
      any_free = true;
      break;
    }
    case BOTH_LIM: {
      const double span = pm.DUL[j] - pm.DLL[j];
      if (span <= 2.0 * y_min) {
        lo_b[sj] = hi_b[sj] = yj;
        w[sj] = 0.0;
      } else {
        const double eps = std::min(1.0e-12, 1.0e-3 * span);
        lo_b[sj] = pm.DLL[j] + eps;
        hi_b[sj] = pm.DUL[j] - eps;
        if (hi_b[sj] < lo_b[sj]) {
          lo_b[sj] = hi_b[sj] = 0.5 * (pm.DLL[j] + pm.DUL[j]);
          w[sj] = 0.0;
        } else {
          const double d_lo = std::max(yj - pm.DLL[j], 0.0);
          const double d_hi = std::max(pm.DUL[j] - yj, 0.0);
          const double d_harm = (d_lo * d_hi) / span;
          w[sj] = std::max(d_harm, 1.0e-3 * span);
          any_free = true;
        }
      }
      break;
    }
    default:
      lo_b[sj] = hi_b[sj] = yj;
      w[sj] = 0.0;
      break;
    }
  }
  if (!any_free)
    return false;

  std::vector<double> c0(static_cast<size_t>(N), 0.0);
  std::vector<double> h_diag_full(static_cast<size_t>(N), 0.0);
  for (long int i = 0; i < N; ++i)
    c0[static_cast<size_t>(i)] = pm.B[i];
  for (long int j = 0; j < pm.L; ++j) {
    const size_t sj = static_cast<size_t>(j);
    for (long int idx = arrL[j]; idx < arrL[j + 1]; ++idx) {
      const long int i = arrAN[idx];
      if (i >= N)
        continue;
      const double aji = pm.A[j * Na + i];
      c0[static_cast<size_t>(i)] -= aji * y0[sj];
      if (w[sj] > 0.0)
        h_diag_full[static_cast<size_t>(i)] += aji * aji * w[sj];
    }
  }

  auto evalDual = [&](const std::vector<double> &u,
                      std::vector<double> &y_out,
                      std::vector<unsigned char> &free_out,
                      std::vector<double> &g_out, double &psi_out,
                      double &max_rel_out, bool &conv_out) -> bool {
    g_out.assign(static_cast<size_t>(N), 0.0);
    for (long int i = 0; i < N; ++i)
      g_out[static_cast<size_t>(i)] = -pm.B[i];
    double psi = 0.0;
    for (long int j = 0; j < pm.L; ++j) {
      const size_t sj = static_cast<size_t>(j);
      double yj = y0[sj];
      if (w[sj] > 0.0) {
        double tj = 0.0;
        for (long int idx = arrL[j]; idx < arrL[j + 1]; ++idx) {
          const long int i = arrAN[idx];
          if (i < N)
            tj += pm.A[j * Na + i] * u[static_cast<size_t>(i)];
        }
        const double zj = y0[sj] + w[sj] * tj;
        if (zj <= lo_b[sj]) {
          yj = lo_b[sj];
          free_out[sj] = 0;
        } else if (zj >= hi_b[sj]) {
          yj = hi_b[sj];
          free_out[sj] = 0;
        } else {
          yj = zj;
          free_out[sj] = 1;
        }
        const double dy = yj - y0[sj];
        psi += dy * tj - 0.5 * (dy * dy) / w[sj];
      } else {
        free_out[sj] = 0;
      }
      if (!std::isfinite(yj))
        return false;
      y_out[sj] = yj;
      for (long int idx = arrL[j]; idx < arrL[j + 1]; ++idx) {
        const long int i = arrAN[idx];
        if (i < N)
          g_out[static_cast<size_t>(i)] += pm.A[j * Na + i] * yj;
      }
    }
    for (long int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      psi -= u[si] * c0[si];
      if (!std::isfinite(g_out[si]))
        return false;
    }
    if (!std::isfinite(psi))
      return false;
    psi_out = psi;
    bool conv = true;
    double max_rel = 0.0;
    for (long int i = 0; i < N; ++i) {
      const size_t si = static_cast<size_t>(i);
      const double ag = std::fabs(g_out[si]);
      if (i < Z) {
        const double ti = tol[si];
        const bool fail_i = pa_p->DT ? (ag > AbsMbCutoff || ag > pm.B[i] * pm.DHBM)
                                     : (ag > pm.B[i] * pm.DHBM);
        if (fail_i)
          conv = false;
        if (pm.B[i] >= pm.DcMinM)
          max_rel = std::max(max_rel, ag / std::max(ti, 1.0e-30));
      } else if (pm.E && i == pm.N - 1) {
        // Enforce electroneutrality when charge balance is active in N=pm.NR.
        constexpr double kChargeTol = 1.0e-10;
        if (ag > kChargeTol)
          conv = false;
        max_rel = std::max(max_rel, ag / kChargeTol);
      }
    }
    max_rel_out = max_rel;
    conv_out = conv;
    return true;
  };

  auto solveNewtonDir = [&](const std::vector<unsigned char> &free_mask,
                            const std::vector<double> &g,
                            std::vector<double> &d_out) -> bool {
    std::vector<double> H(static_cast<size_t>(N * N), 0.0);
    for (long int j = 0; j < pm.L; ++j) {
      const size_t sj = static_cast<size_t>(j);
      if (!free_mask[sj] || w[sj] <= 0.0)
        continue;
      const double wj = w[sj];
      for (long int a = arrL[j]; a < arrL[j + 1]; ++a) {
        const long int ia = arrAN[a];
        if (ia >= N)
          continue;
        const double ai = pm.A[j * Na + ia] * wj;
        for (long int b = arrL[j]; b < arrL[j + 1]; ++b) {
          const long int ib = arrAN[b];
          if (ib >= N)
            continue;
          H[static_cast<size_t>(ia + ib * N)] += ai * pm.A[j * Na + ib];
        }
      }
    }
    std::vector<double> scale(static_cast<size_t>(N), 1.0);
    for (long int i = 0; i < N; ++i) {
      const double di = H[static_cast<size_t>(i + i * N)];
      scale[static_cast<size_t>(i)] = (di > 1.0e-300) ? std::sqrt(di) : 1.0;
    }
    const double regs[3] = {0.0, 1.0e-11, 1.0e-8};
    for (int ri = 0; ri < 3; ++ri) {
      Array2D<double> M(N, N, 0.0);
      Array1D<double> rhs(N, 0.0);
      for (long int i = 0; i < N; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double di = H[static_cast<size_t>(i + i * N)];
        rhs[(int)i] = (di > 1.0e-300) ? (-g[si] / scale[si]) : 0.0;
        for (long int k = 0; k < N; ++k) {
          if (i == k)
            M[(int)i][(int)k] = ((di > 1.0e-300) ? 1.0 : 0.0) + regs[ri];
          else if (di > 1.0e-300 && H[static_cast<size_t>(k + k * N)] > 1.0e-300)
            M[(int)i][(int)k] = H[static_cast<size_t>(i + k * N)] /
                                (scale[si] * scale[static_cast<size_t>(k)]);
        }
      }
      JAMA::Cholesky<double> chol(M);
      if (!chol.is_spd())
        continue;
      Array1D<double> sol = chol.solve(rhs);
      bool ok = true;
      d_out.assign(static_cast<size_t>(N), 0.0);
      double gd = 0.0, g2 = 0.0, d2 = 0.0;
      for (long int i = 0; i < N; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double val =
            (H[static_cast<size_t>(i + i * N)] > 1.0e-300)
                ? (sol[(int)i] / scale[si])
                : 0.0;
        if (!std::isfinite(val)) {
          ok = false;
          break;
        }
        d_out[si] = val;
        gd += g[si] * val;
        g2 += g[si] * g[si];
        d2 += val * val;
      }
      if (ok && d2 > 0.0 && gd < -1.0e-14 * std::sqrt(g2 * d2))
        return true;
    }
    return false;
  };

  std::vector<double> u(static_cast<size_t>(N), 0.0);
  std::vector<double> u_prev(static_cast<size_t>(N), 0.0);
  std::vector<double> g(static_cast<size_t>(N), 0.0);
  std::vector<double> g_prev(static_cast<size_t>(N), 0.0);
  std::vector<double> y(static_cast<size_t>(pm.L), 0.0);
  std::vector<unsigned char> free_mask(static_cast<size_t>(pm.L), 0);
  std::vector<double> u_try(static_cast<size_t>(N), 0.0);
  std::vector<double> g_try(static_cast<size_t>(N), 0.0);
  std::vector<double> y_try(static_cast<size_t>(pm.L), 0.0);
  std::vector<unsigned char> free_try(static_cast<size_t>(pm.L), 0);
  std::vector<double> d_step(static_cast<size_t>(N), 0.0);

  double psi = 0.0, max_rel = 0.0;
  bool conv = false;
  if (!evalDual(u, y, free_mask, g, psi, max_rel, conv))
    return false;

  std::array<double, 5> psi_hist = {psi, psi, psi, psi, psi};
  int hist_len = 1, hist_pos = 1 % 5;
  bool has_prev = false;
  double best_rel = max_rel;
  int stall_cnt = 0;

  constexpr int kMaxDualIter = 60;
  for (int it = 0; it < kMaxDualIter; ++it) {
    if (conv) {
      for (long int j = 0; j < pm.L; ++j)
        pm.Y[j] = y[static_cast<size_t>(j)];
      for (long int i = 0; i < N; ++i)
        pm.Uefd[i] = u[static_cast<size_t>(i)];
      MassBalanceResiduals(pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C);
      return true;
    }

    double psi_max = psi_hist[0];
    for (int hi = 1; hi < hist_len; ++hi)
      psi_max = std::max(psi_max, psi_hist[hi]);

    bool accepted = false;
    double psi_try = 0.0, rel_try = 0.0;
    bool conv_try = false;

    // 1. Equilibrated Semismooth Newton step with GLL non-monotone Armijo
    if (solveNewtonDir(free_mask, g, d_step)) {
      double gd = 0.0;
      for (long int i = 0; i < N; ++i)
        gd += g[static_cast<size_t>(i)] * d_step[static_cast<size_t>(i)];
      double alpha = 1.0;
      for (int ls = 0; ls < 8; ++ls) {
        for (long int i = 0; i < N; ++i)
          u_try[static_cast<size_t>(i)] =
              u[static_cast<size_t>(i)] + alpha * d_step[static_cast<size_t>(i)];
        if (evalDual(u_try, y_try, free_try, g_try, psi_try, rel_try,
                     conv_try) &&
            (conv_try || psi_try <= psi_max + 1.0e-4 * alpha * gd)) {
          accepted = true;
          break;
        }
        alpha *= 0.5;
      }
    }

    // 2. Preconditioned ABBmin fallback (factorization-free)
    if (!accepted) {
      double alpha_bb = 1.0;
      if (has_prev) {
        double s_uu = 0.0, s_ug = 0.0, s_gg = 0.0;
        for (long int i = 0; i < N; ++i) {
          const size_t si = static_cast<size_t>(i);
          if (h_diag_full[si] <= 1.0e-300)
            continue;
          const double p_i = 1.0 / std::max(h_diag_full[si], 1.0e-30);
          const double du = u[si] - u_prev[si];
          const double dg = g[si] - g_prev[si];
          s_uu += (du * du) / p_i;
          s_ug += du * dg;
          s_gg += p_i * dg * dg;
        }
        if (s_ug > 1.0e-300 && s_uu > 1.0e-300 && s_gg > 1.0e-300) {
          const double a_bb2 = s_ug / s_gg;
          const double a_bb1 = s_uu / s_ug;
          const double tau = (s_ug * s_ug) / (s_uu * s_gg);
          alpha_bb = std::clamp((tau < 0.8) ? a_bb2 : a_bb1, 1.0e-6, 1.0e6);
        }
      }
      double gd = 0.0;
      for (long int i = 0; i < N; ++i) {
        const size_t si = static_cast<size_t>(i);
        const double p_i = (h_diag_full[si] > 1.0e-300)
                               ? (1.0 / std::max(h_diag_full[si], 1.0e-30))
                               : 0.0;
        d_step[si] = -alpha_bb * p_i * g[si];
        gd += g[si] * d_step[si];
      }
      if (gd < 0.0) {
        double alpha = 1.0;
        for (int ls = 0; ls < 10; ++ls) {
          for (long int i = 0; i < N; ++i)
            u_try[static_cast<size_t>(i)] =
                u[static_cast<size_t>(i)] +
                alpha * d_step[static_cast<size_t>(i)];
          if (evalDual(u_try, y_try, free_try, g_try, psi_try, rel_try,
                       conv_try) &&
              (conv_try || psi_try <= psi_max + 1.0e-4 * alpha * gd)) {
            accepted = true;
            break;
          }
          alpha *= 0.5;
        }
      }
    }

    if (!accepted)
      break;

    u_prev = u;
    g_prev = g;
    has_prev = true;
    u.swap(u_try);
    g.swap(g_try);
    y.swap(y_try);
    free_mask.swap(free_try);
    psi = psi_try;
    max_rel = rel_try;
    conv = conv_try;

    psi_hist[hist_pos] = psi;
    hist_pos = (hist_pos + 1) % 5;
    if (hist_len < 5)
      hist_len++;

    if (max_rel < best_rel * 0.999) {
      best_rel = max_rel;
      stall_cnt = 0;
    } else if (++stall_cnt >= 10) {
      break;
    }
  }

  if (conv) {
    for (long int j = 0; j < pm.L; ++j)
      pm.Y[j] = y[static_cast<size_t>(j)];
    for (long int i = 0; i < N; ++i)
      pm.Uefd[i] = u[static_cast<size_t>(i)];
    MassBalanceResiduals(pm.N, pm.L, pm.A, pm.Y, pm.B, pm.C);
    return true;
  }
  return false;
}

long int TMultiBase::solveMBRWithRegularization(long int N, bool useLinearWeights,
                                                double lambda) {
  WeightMultipliers(!useLinearWeights);
  Alloc_A_B(N);
  assembleNormalEquations(pm, arrL, arrAN, base_param(), N, true, AA, BB);

  Array2D<double> M(N, N, 0.0);
  Array1D<double> rhs(N, 0.0);
  std::vector<double> d(static_cast<size_t>(N), 1.0);
  for (long int i = 0; i < N; ++i) {
    const double diag = AA[i + i * N];
    d[static_cast<size_t>(i)] = (diag > 1e-300) ? sqrt(diag) : 1.0;
  }
  for (long int i = 0; i < N; ++i) {
    const double diag = AA[i + i * N];
    rhs[(int)i] =
        (diag > 1e-300) ? (BB[i] / d[static_cast<size_t>(i)]) : 0.0;
    for (long int k = 0; k < N; ++k) {
      if (i == k) {
        M[(int)i][(int)k] = ((diag > 1e-300) ? 1.0 : 0.0) + lambda;
      } else if (diag > 1e-300 && AA[k + k * N] > 1e-300) {
        M[(int)i][(int)k] =
            AA[i + k * N] /
            (d[static_cast<size_t>(i)] * d[static_cast<size_t>(k)]);
      } else {
        M[(int)i][(int)k] = 0.0;
      }
    }
  }

  JAMA::Cholesky<double> chol(M);
  Array1D<double> y;
  if (chol.is_spd()) {
    y = chol.solve(rhs);
  } else {
    JAMA::LU<double> lu(M);
    if (!lu.isNonsingular())
      return 1;
    y = lu.solve(rhs);
  }
  for (long int i = 0; i < N; ++i) {
    const double diag = AA[i + i * N];
    const double val =
        (diag > 1e-300) ? (y[(int)i] / d[static_cast<size_t>(i)]) : 0.0;
    if (!std::isfinite(val))
      return 1;
    pm.Uefd[i] = val;
  }
  return 0;
}

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Make and Solve a system of linear equations to find the dual vector
/// approximation using a method of Cholesky Decomposition. Good if a
/// square matrix R happens to be symmetric and positive defined.
/// If Cholesky Decomposition does not solve the problem, an attempt is done
/// to solve the SLE using method of LU Decomposition
/// (A = L*U , L is lower triangular ( has elements only on the diagonal and
/// below )
///   U is is upper triangular ( has elements only on the diagonal and above))
/// \param
///    initAppr - Inital approximation point(true) or iteration of IPM (false)
///    N - dimension of the matrix R (number of equations)
/// \return 0  - solved OK;
///         1  - no solution, degenerated or inconsistent system
long int TMultiBase::MakeAndSolveSystemOfLinearEquations(long int N,
                                                         bool initAppr) {
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
  auto solve_t0 = std::chrono::steady_clock::now();
  double diag_ms = 0.; // condition-number-diagnostics-only time, this call
  pm.SolveCallCount++;
#endif

  long int ii, kk;
  Alloc_A_B(N);
  assembleNormalEquations(pm, arrL, arrAN, base_param(), N, initAppr, AA, BB);

  // Exact symmetric diagonal equilibration D^{-1/2} R D^{-1/2} for MBR
  // (initAppr == true) to tame squared boundary-distance weight conditioning.
  std::vector<double> d_eq;
  Array2D<double> A;
  Array1D<double> B;
  if (initAppr) {
    d_eq.assign(static_cast<size_t>(N), 1.0);
    for (ii = 0; ii < N; ii++) {
      const double diag = AA[ii + ii * N];
      if (diag > 1.0e-300)
        d_eq[static_cast<size_t>(ii)] = std::sqrt(diag);
    }
    A = Array2D<double>(N, N, 0.0);
    B = Array1D<double>(N, 0.0);
    for (ii = 0; ii < N; ii++) {
      const double di = AA[ii + ii * N];
      if (di <= 1.0e-300)
        continue;
      const double inv_di = 1.0 / d_eq[static_cast<size_t>(ii)];
      B[(int)ii] = BB[ii] * inv_di;
      for (kk = 0; kk < N; kk++) {
        if (ii == kk) {
          A[(int)ii][(int)kk] = 1.0;
        } else if (AA[kk + kk * N] > 1.0e-300) {
          A[(int)ii][(int)kk] =
              AA[ii + kk * N] * (inv_di / d_eq[static_cast<size_t>(kk)]);
        }
      }
    }
  } else {
#ifndef PGf90
    A = Array2D<double>(N, N, AA);
    B = Array1D<double>(N, BB);
#else
    A = Array2D<double>(N, N);
    B = Array1D<double>(N);
    for (kk = 0; kk < N; kk++)
      for (ii = 0; ii < N; ii++)
        A[kk][ii] = (*(AA + (ii) + (kk)*N));
    for (ii = 0; ii < N; ii++)
      B[ii] = BB[ii];
#endif
  }

#ifndef NDEBUG
  ipm_logger->debug("MakeAndSolveSystemOfLinearEquations\n {} \n {} \n",
                    A.to_string(), B.to_string());
#endif

#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
  // Condition-number diagnostics: cheap diagonal-ratio proxy (always available)
  // and a power-iteration estimate of the largest eigenvalue (reused below for
  // both the Cholesky and LU branches, whichever ends up solving the system).
  // Timed separately from the rest of the solve (diag_ms) so its cost can be
  // attributed per system instead of inferred from noisy whole-call timing.
  auto diag_t0 = std::chrono::steady_clock::now();
  pm.CondNumDiag = std::max(pm.CondNumDiag, DiagRatioConditionProxy(AA, N));
  double lambda_max = PowerIterationMaxEig(AA, N, 6);
  diag_ms += std::chrono::duration<double, std::milli>(
                 std::chrono::steady_clock::now() - diag_t0)
                 .count();
#endif

  // From here on, the NIST TNT Jama/C++ linear algebra package is used
  //    (credit: http://math.nist.gov/tnt/download.html)
  // this routine constructs the Cholesky decomposition, A = L x LT .
  JAMA::Cholesky<double> chol(A);
#ifndef NDEBUG
  ipm_logger->debug("Cholesky Decomposition\n{}", chol.to_string());
#endif

  if (chol.is_spd()) {
    B = chol.solve(B);
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
    auto inv_t0 = std::chrono::steady_clock::now();
    double lambda_min = InverseIterationMinEig(chol, N, 6);
    diag_ms += std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now() - inv_t0)
                   .count();
    double cond = (lambda_min > 1e-300)
                      ? lambda_max / lambda_min
                      : std::numeric_limits<double>::infinity();
    pm.CondNum = std::max(pm.CondNum, cond);
#endif
  } else {
    // no solution by Cholesky decomposition; Trying the LU Decompositon
    // The LU decompostion with pivoting always exists, even if the matrix is
    // singular, so the constructor will never fail.
    JAMA::LU<double> lu(A);
    // The primary use of the LU decomposition is in the solution
    // of square systems of simultaneous linear equations.
    // This will fail if isNonsingular() returns false.
    if (!lu.isNonsingular()) {
      // Singular matrix — log diagnostics to identify the cause
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
      pm.CondNum = std::numeric_limits<double>::infinity();
#endif
      for (long int r = 0; r < N; r++) {
        double row_norm = 0.0;
        for (long int c = 0; c < N; c++)
          row_norm += std::abs(*(AA + (r) + (c)*N));
        if (row_norm < 1e-20)
          ipm_logger->trace("  IC[{}] B={:.3e} — zero row, "
                            "no active species contribute to this IC",
                            r, pm.B[r]);
      }
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
      pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - solve_t0)
                            .count();
      pm.CondNumTimeMs += diag_ms;
#endif
      return 1; // Singular matrix - too bad! No solution ...
    }

    B = lu.solve(B);
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
    auto inv_t0 = std::chrono::steady_clock::now();
    double lambda_min = InverseIterationMinEig(lu, N, 6);
    diag_ms += std::chrono::duration<double, std::milli>(
                   std::chrono::steady_clock::now() - inv_t0)
                   .count();
    double cond = (lambda_min > 1e-300)
                      ? lambda_max / lambda_min
                      : std::numeric_limits<double>::infinity();
    pm.CondNum = std::max(pm.CondNum, cond);
#endif
  }

  if (initAppr) {
    for (ii = 0; ii < N; ii++) {
      B[(int)ii] = (AA[ii + ii * N] > 1.0e-300)
                       ? (B[(int)ii] / d_eq[static_cast<size_t>(ii)])
                       : 0.0;
    }
  }

  for (ii = 0; ii < N; ii++) {
    if (!std::isfinite(B[(int)ii])) {
      ipm_logger->error(
          "MakeAndSolveSystemOfLinearEquations: non-finite dual solution "
          "B[{}]={} at IT={} (initAppr={})",
          ii, B[(int)ii], pm.IT, initAppr);
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
      pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - solve_t0)
                            .count();
      pm.CondNumTimeMs += diag_ms;
#endif
      return 1;
    }
  }

  if (initAppr) {
    for (ii = 0; ii < N; ii++)
      pm.Uefd[ii] = B[(int)ii];
  } else {
    for (ii = 0; ii < N; ii++)
      pm.U[ii] = B[(int)ii];
  }
#ifdef GEMS3K_BENCHMARK_DIAGNOSTICS
  pm.SolveTimeMs += std::chrono::duration<double, std::milli>(
                        std::chrono::steady_clock::now() - solve_t0)
                        .count();
  pm.CondNumTimeMs += diag_ms;
#endif
  return 0;
}

#undef a

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
// - - - -
/// Calculation of MU values (in the vector of direction of descent) and Dikin
/// criterion
/// \param initAppr - use in MassBalanceRefinement() (true) or main iteration of
/// IPM (false)
/// \param N - dimension of the matrix R (number of equations)
double TMultiBase::DikinsCriterion(long int N, bool initAppr) {
  long int J;
  double Mu, PCI = 0., qMu;

  for (J = 0; J < pm.L; J++) {
    if (pm.Y[J] > min(pm.lowPosNum, pm.DcMinM)) {
      if (initAppr) {
        Mu = DC_DualChemicalPotential(pm.Uefd, pm.A + J * pm.N, N, J);
        qMu = Mu * pm.W[J];
        if (fabs(qMu) > 1.34e120) // workaround of NAN in PCI += qMu*qMu
        {
          if (signbit(qMu))
            qMu = -1.34e120;
          else
            qMu = 1.34e120;
        }
        pm.MU[J] = qMu;
        PCI += qMu * qMu;
        //          PCI += sqrt(fabs(qMu));  // Experimental - absolute
        //          differences?
      } else {
        Mu = DC_DualChemicalPotential(pm.U, pm.A + J * pm.N, N, J);
        Mu -= pm.F[J];
        qMu = Mu * pm.W[J];
        pm.MU[J] = qMu;
        PCI += fabs(qMu);
        //          PCI += qMu*qMu;    // sum of squares (see Chudnenko ea 2001
        //          report) PCI += fabs(qMu*Mu);   // As it was before 2009
      }
    } else
      pm.MU[J] = 0.; // initializing dual potentials
  }
  if (initAppr) {
    if (PCI > pm.lowPosNum) {
      PCI = 1. / sqrt(PCI);
      //         PCI = 1./PCI;
      //         PCI = 1./PCI/PCI;
    } else
      PCI = 1.; // zero Psi value ?
  } else {      // if PCI += qMu * qMu
    ;
    //      PCI = sqrt( PCI );
    //      PCI *= PCI;
  }

  ipm_logger->trace("DikinsCriterion {}", PCI);
  return PCI;
}

/// Estimation of the descent step length LM
/// \param initAppr - MBR() (true) or iteration of IPM (false)
double TMultiBase::StepSizeEstimate(bool initAppr) {
  long int J, Z = -1;
  double LM = 1., LM1 = 1., Mu;

  for (J = 0; J < pm.L; J++) {
    Mu = pm.MU[J];
    if (pm.RLC[J] == NO_LIM || pm.RLC[J] == LOWER_LIM ||
        pm.RLC[J] == BOTH_LIM) {
      if (Mu < 0 && fabs(Mu) > pm.lowPosNum) {
        if (Z == -1) {
          Z = J;
          LM = (-1) * (pm.Y[Z] - pm.DLL[Z]) / Mu;
        } else {
          LM1 = (-1) * (pm.Y[J] - pm.DLL[J]) / Mu;
          if (LM > LM1)
            LM = LM1;
        }
      }
    }
    if (pm.RLC[J] == UPPER_LIM || pm.RLC[J] == BOTH_LIM) {
      if (Mu > pm.lowPosNum) // *100.)
      {
        if (Z == -1) {
          Z = J;
          LM = (pm.DUL[Z] - pm.Y[Z]) / Mu;
        } else {
          LM1 = (pm.DUL[J] - pm.Y[J]) / Mu;
          if (LM > LM1)
            LM = LM1;
        }
      }
    }
  }

  if (initAppr) {
    if (Z == -1)
      LM = 1.0; // Unblocked Newton feasibility step (avoid stale pm.PCI)
    else
      LM *= .95; // Smoothing of final lambda value
  } else {
    if (Z == -1) {
      if (!std::isfinite(pm.PCI) || pm.PCI <= 0.0)
        LM = 0.0;
      else
        LM = 1. / sqrt(pm.PCI); // Guarded against non-finite / non-positive PCI
    }
    //     LM = min( LM, 10./pm.DX );
    if (!std::isfinite(LM) || LM < 0.0)
      LM = 0.0;
    LM = min(LM,
             1.0e10); // Set an empirical upper limit for LM to prevent freezing
  }
  return LM;
}

/// Restoring primal vectors Y and YF
void TMultiBase::Restore_Y_YF_Vectors() {
  long int Z, I, JJ = 0;

  for (Z = 0; Z < pm.FI; Z++) {
    if (pm.XF[Z] <= pm.DSM ||
        (pm.PHC[Z] == PH_SORPTION && (pm.XFA[Z] < base_param()->ScMin))) {
      pm.YF[Z] = 0.;
      if (pm.FIs && Z < pm.FIs)
        pm.YFA[Z] = 0.;
      for (I = JJ; I < JJ + pm.L1[Z]; I++) {
        pm.Y[I] = 0.;
        pm.lnGam[I] = 0.;
      }
    } else {
      pm.YF[Z] = pm.XF[Z];
      if (pm.FIs && Z < pm.FIs)
        pm.YFA[Z] = pm.XFA[Z];
      for (I = JJ; I < JJ + pm.L1[Z]; I++)
        pm.Y[I] = pm.X[I];
    }
    JJ += pm.L1[Z];
  } // Z
}

/// Calculation of the system size scaling factor and modified
/// thresholds/cutoffs/insertion values Replaces calcSfactor()
double TMultiBase::RescaleToSize(bool /*standard_size*/) {
  double SizeFactor = 1.;
  const BASE_PARAM *pa_p = base_param();

  pm.SizeFactor = 1.;
  //  re-scaling numeric settings
  pm.DHBM = SizeFactor * pa_p->DHB; // Mass balance accuracy threshold
  pm.DXM = SizeFactor * pa_p->DK;   // Dikin' convergence threshold
                                    //    pm.DX = pa_p->DK;
  pm.DSM = SizeFactor * pa_p->DS;   // Cutoff for solution phase amount
                                    // Cutoff amounts for DCs
  pm.XwMinM =
      SizeFactor * pa_p->XwMin; // cutoff for the amount of water-solvent
  pm.ScMinM = SizeFactor * pa_p->ScMin; // cutoff for amount of the sorbent
  pm.DcMinM =
      SizeFactor *
      pa_p->DcMin; // cutoff for Ls set (amount of solution phase component)
  pm.PhMinM = SizeFactor *
              pa_p->PhMin; // cutoff for single-comp.phase amount and its DC
  // insertion values before SolveSimplex() (re-scaled to system size)
  pm.DFYwM = SizeFactor * pa_p->DFYw;
  pm.DFYaqM = SizeFactor * pa_p->DFYaq;
  pm.DFYidM = SizeFactor * pa_p->DFYid;
  pm.DFYrM = SizeFactor * pa_p->DFYr;
  pm.DFYhM = SizeFactor * pa_p->DFYh;
  pm.DFYcM = SizeFactor * pa_p->DFYc;
  // Insertion value for PhaseSelection()
  pm.DFYsM = SizeFactor * pa_p->DFYs; // pure condenced phase and its DC

  return SizeFactor;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Internal memory allocation for IPM performance optimization
/// (since version 2.2.0)
//
void TMultiBase::Alloc_A_B(long int newN) {
  if (AA && BB && (newN == sizeN))
    return;
  Free_A_B();
  AA = new double[newN * newN];
  BB = new double[newN];
  sizeN = newN;
}

void TMultiBase::Free_A_B() {
  if (AA) {
    delete[] AA;
    AA = 0;
  }
  if (BB) {
    delete[] BB;
    BB = 0;
  }
  sizeN = 0;
}

#define a(j, i) ((*(pm.A + (i) + (j) * pm.N)))
/// Building an index list of non-zero elements of the matrix pm.A
void TMultiBase::Build_compressed_xAN() {
  long int ii, jj, k;

  // Calculate number of non-zero elements in A matrix
  k = 0;
  for (jj = 0; jj < pm.L; jj++)
    for (ii = 0; ii < pm.N; ii++)
      if (fabs(a(jj, ii)) > 1e-12)
        k++;

  // Free old memory allocation
  Free_compressed_xAN();

  // Allocate memory
  arrL = new long int[pm.L + 1];
  arrAN = new long int[k];

  // Set indexes in the index arrays
  k = 0;
  for (jj = 0; jj < pm.L; jj++) {
    arrL[jj] = k;
    for (ii = 0; ii < pm.N; ii++)
      if (fabs(a(jj, ii)) > 1e-12) {
        arrAN[k] = ii;
        k++;
      }
  }
  arrL[jj] = k;
}
#undef a

void TMultiBase::Free_compressed_xAN() {
  if (arrL) {
    delete[] arrL;
    arrL = 0;
  }
  if (arrAN) {
    delete[] arrAN;
    arrAN = 0;
  }
}

void TMultiBase::Free_internal() {
  Free_compressed_xAN();
  Free_A_B();
}

/// Internal memory allocation for IPM performance optimization
void TMultiBase::Alloc_internal() {
  // optimization 08/02/2007
  Alloc_A_B(pm.N);
  Build_compressed_xAN();
}

// add09
void TMultiBase::setErrorMessage(long int num, const char *code,
                                 const char *msg) {
  size_t len_code, len_msg;
  pm.Ec = num;
  len_code = strlen(code);
  if (len_code > 99)
    len_code = 99;
  memcpy(pm.errorCode, code, len_code);
  pm.errorCode[len_code] = '\0';
  len_msg = strlen(msg);
  if (len_msg > 1023)
    len_msg = 1023;
  memcpy(pm.errorBuf, msg, len_msg);
  pm.errorBuf[len_msg] = '\0';
}

void TMultiBase::addErrorMessage(const char *msg) {
  auto len = strlen(pm.errorBuf);
  auto lenm = strlen(msg);
  if (len + lenm < 1023) {
    memcpy(pm.errorBuf + len, msg, lenm);
    pm.errorBuf[len + lenm] = '\0';
  }
}

/// Added for implementation of divergence detection in dual solution 06.05.2011
/// DK
void TMultiBase::Alloc_uDD(long int newN) {
  if (U_mean && U_M2 && U_CVo && U_CV && ICNud && (newN == nNu))
    return;
  Free_uDD();
  U_mean = new double[newN]; // w3 u mean values for r
  U_M2 = new double[newN];   // w3 u mean values for r-1
  U_CVo = new double[newN];  // w3 u mean difference for r-1
  U_CV = new double[newN];   // w3 u mean difference for r
  ICNud = new long int[newN];
  nNu = newN;
}

void TMultiBase::Free_uDD() {
  if (U_mean) {
    delete[] U_mean;
    U_mean = 0;
  }
  if (U_M2) {
    delete[] U_M2;
    U_M2 = 0;
  }
  if (U_CVo) {
    delete[] U_CVo;
    U_CVo = 0;
  }
  if (U_CV) {
    delete[] U_CV;
    U_CV = 0;
  }
  if (ICNud) {
    delete[] ICNud;
    ICNud = 0;
  }
  nNu = 0;
}

/// initializing data for u divergence detection
void TMultiBase::Reset_uDD(long int nr, bool trace) {
  long int i;
  cnr = nr;
  for (i = 0; i < nNu; i++) {
    U_mean[i] = 0.;
    U_M2[i] = 0.;
    U_CVo[i] = 0.;
    U_CV[i] = 0;
    ICNud[i] = -1L;
  }
  nCNud = 0;
  if (trace) {
    ipm_logger->info("UD3 trace: {}  SIA={}  Itr   C_D:  {}",
                     char_array_to_string(pm.stkey, EQ_RKLEN), pm.pNP,
                     char_array_to_string(pm.SB1[0], MAXICNAME));
  }
  if (base_param()->PSM >= 3) {
    TNode::ipmlog_file->info(" UD3 trace: {}  SIA= {} Itr   C_D: {}",
                             char_array_to_string(pm.stkey, EQ_RKLEN), pm.pNP,
                             char_array_to_string(pm.SB1[0], MAXICNAME));
  }
}

/// Incrementing mean u values for r-th (current) IPM iteration
void TMultiBase::Increment_uDD(long int r, bool trace) {
  long int i;
  // double delta;
  cnr = r; // r+1;
  if (cnr == 0)
    return;
  if (base_param()->PSM >= 3) {
    TNode::ipmlog_file->info("ncrement_uDD {}  {}", r, pm.PCI);
  }
  if (trace) {
    ipm_logger->info("ncrement_uDD {}  {}", r, pm.PCI);
  }

  for (i = 0; i < nNu; i++) {
    // Calculating moving average of three u_i values
    switch (cnr) {
    case 1:
      U_mean[i] = pm.U[i];
      U_M2[i] = U_mean[i];
      U_CV[i] = 0.;
      pm.Uc[i][0] = pm.U[i];
      pm.Uc[i][1] = pm.U[i];
      break;
    case 2:
      U_M2[i] = U_mean[i];
      U_mean[i] = (pm.U[i] + pm.Uc[i][0] + pm.Uc[i][0]) / 3.;
      pm.Uc[i][1] = pm.Uc[i][0];
      pm.Uc[i][0] = pm.U[i];
      break;
    default:
      U_M2[i] = U_mean[i];
      U_mean[i] = (pm.U[i] + pm.Uc[i][0] + pm.Uc[i][1]) / 3.;
      pm.Uc[i][1] = pm.Uc[i][0];
      pm.Uc[i][0] = pm.U[i];
      break;
    }
    U_CVo[i] = U_CV[i];
    U_CV[i] = U_mean[i] - U_M2[i];
    // delta = fabs(U_CV[i] - U_CVo[i]);
    if (trace) {
      ipm_logger->info("U={}  U_mean={} U_CV={}", pm.U[i], U_mean[i], U_CV[i]);
    }
    if (base_param()->PSM >= 3) {
      TNode::ipmlog_file->info("U={}  U_mean={} U_CV={}", pm.U[i], U_mean[i],
                               U_CV[i]);
    }
    //      delta = pm.U[i] - U_mean[i];
    //      U_mean[i] += delta / cnr;
    //      U_M2[i] += delta * ( pm.U[i] - U_mean[i] );
    //      if( cnr > 2 )
    //          U_CVo[i] = U_CV[i];
    //      U_CV[i] = sqrt( U_M2[i]/cnr ) / fabs( U_mean[i] );
    //      if( cnr < 2 )
    //          U_CVo[i] = U_mean[i];
    // Copy of dual solution approximation
    //      if( cnr < 2 )
    //          pm.Uc[i][0] = pm.U[i];
    //
  } // end for i
}

/// Checking for divergence in coef.variation of dual solution approximation.
/// Compares with CV value tolerance (mode = 0) or with CV increase
///          tolerance (mode = 1)
/// \return  0 if no divergence has been detected
///          >0 - number of diverging dual chemical potentials
///            (their IC names are collected in the ICNud list)
///
long int TMultiBase::Check_uDD(long int mode, double DivTol, bool trace) {
  long int i;
  double delta = 0., tol_gen = 1., tolerance = 1., log_bi = 0.;
  bool FirstTime = true;

  tol_gen = DivTol;
  if (pm.PCI < 1)
    tol_gen *= pm.PCI;
  if (cnr <= 1)
    return 0;

  //  Check here that pm.PCI is reasonable (i.e. C_D < 1)?
  //
  for (i = 0; i < nNu; i++) {
    if (DivTol >= 1e6)
      continue; // Disabling divergence checks for complete tracing
    // Checking absolute ranges of u[i] - to be checked for 'exotic' systems!
    if (i == nNu - 1 && pm.E && pm.U[i] >= -50. && pm.U[i] <= 100.) // charge
      continue;
    else if (pm.U[i] >= -600. && pm.U[i] <= 400.) // range for other ICs
    {
      tolerance = tol_gen;
      log_bi = log(pm.B[i]); // Fixed 11.07.2011 DK
      if (log_bi > 0.)
        tolerance = tol_gen / log_bi;
      if (log_bi < 0.)
        tolerance = tol_gen * -log_bi;
      if (tolerance < 1.)
        tolerance = 1.; // To prevent dangerous low tolerances
      if (tolerance > DivTol)
        tolerance = DivTol; // To prevent useless high tolerances

      if (!mode) // Monitor difference between new and old mean3 u_i
      {
        // Calculation of abs.difference of moving averages at r and r-1
        delta = fabs(U_mean[i] - U_M2[i]);
        if (delta <= tolerance || cnr <= 2)
          continue;
      }
      if (mode) // Monitor the difference between differences between new and
                // old mean3 u_i
      {
        // Calculation of abs.difference of moving average differences at r and
        // r-1
        delta = fabs(U_CV[i] - U_CVo[i]);
        if (delta <= tolerance || cnr <= 2)
          continue;
      }
    }
    // Divergence detected
    ICNud[nCNud++] = i;
    if (FirstTime) {
      if (trace) {
        ipm_logger->info(" Tol = {} | uDD ITG = {}", tol_gen, pm.ITG);
      }
      if (base_param()->PSM >= 3) {
        TNode::ipmlog_file->info(" Tol = {} | uDD ITG = {}", tol_gen, pm.ITG);
      }
      FirstTime = false;
    }
    if (trace) {
      ipm_logger->info("Divergent ICs: {} | ln_bi= {} | Tol= {} |",
                       char_array_to_string(pm.SB[i], MAXICNAME), log_bi,
                       tolerance);
    }
    if (base_param()->PSM >= 3) {
      TNode::ipmlog_file->info("Divergent ICs: {} | ln_bi= {} | Tol= {} |",
                               char_array_to_string(pm.SB[i], MAXICNAME),
                               log_bi, tolerance);
    }
  } // for i
  return nCNud;
}

//--------------------- End of ipm_main.cpp ---------------------------
