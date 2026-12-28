//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_chemical2.cpp
/// Implementation of chemistry-specific functions (concentrations,
/// activity coefficients, adsorption models etc.)
/// for the IPM convex programming Gibbs energy minimization algorithm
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

#include <algorithm>
#include <cmath>
#include <vector>

#include "m_const_base.h"
#include "ms_multi.h"

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating bulk stoichiometry of a multicomponent phase
//
void TMultiBase::phase_bcs(long int N, long int M, long int jb, double *A,
                           double X[], double BF[]) {
  long int ii, i, j;
  double Xx;

  if (!A || !X || !BF)
    return;
  for (i = 0; i < N; i++)
    BF[i] = 0.;

  for (j = 0; j < M; j++) {
    Xx = X[j];
    if (fabs(Xx) < 1e-16) // was 1e-12
      continue;
    for (ii = arrL[j + jb]; ii < arrL[j + jb + 1]; ii++) {
      i = arrAN[ii];
      BF[i] += A[i + j * N] * Xx;
    }
  }
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Adds phase to total bulk stoichiometry of all solid phases in the system
// Done on request by TW in November 2006
//
void TMultiBase::phase_bfc(long int k, long int jj) {
  long int ii, i, j;
  double Xx;

  if (pm.PHC[k] == PH_AQUEL || pm.PHC[k] == PH_GASMIX ||
      pm.PHC[k] == PH_FLUID || pm.PHC[k] == PH_PLASMA ||
      pm.PHC[k] == PH_SIMELT || pm.PHC[k] == PH_LIQUID)
    return;
  for (j = 0; j < pm.L1[k]; j++) {
    Xx = pm.X[j + jj];
    if (fabs(Xx) < 1e-12)
      continue;
    for (ii = arrL[j + jj]; ii < arrL[j + jj + 1]; ii++) {
      i = arrAN[ii];
      pm.BFC[i] += pm.A[i + (jj + j) * pm.N] * Xx;
    }
  }
}

/// Returns mass of all solid phases in grams (from the BFC vector)
double TMultiBase::bfc_mass(void) {
  double TotalMass = 0.;
  for (long int i = 0; i < pm.N; i++)
    TotalMass += pm.BFC[i] * pm.Awt[i];
  return TotalMass;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#define a(j, i) ((*(pm.A + (i) + (j) * pm.N)))
/// Calculation of dual chemical potentials, activities, and primal
/// concentrations for DCs (indexed jb to je) in a k-th phase.
// Input arrays X, XF, XFA,  input factors: Factor, MMC
//
//  Do we need this all in GEMIPM ?
//
void TMultiBase::CalculateConcentrationsInPhase(double X[], double XF[],
                                                double XFA[], double Factor,
                                                double MMC, double /*Dsur*/,
                                                long int jb, long int je,
                                                long int k) {
  long int j, ii, i;
  double Muj, /* DsurT=0.0,*/ SPmol, lnFmol = 4.016535;

  if (pm.PHC[0] == PH_AQUEL) { // mole fraction to molality conversion
    if (!k)
      lnFmol = log(1000. / MMC); // aq species
    else
      lnFmol = log(H2O_mol_to_kg); // 4.016535; 	   // other species
  }

  for (j = jb; j < je;
       j++) { // loop over DC - with important bugfixes from 02.04.2003
    Muj = DC_DualChemicalPotential(pm.U, pm.A + j * pm.N, pm.NR, j);
    pm.Fx[j] = Muj; // *pmp->RT; Fixed DK 12.03.2012

    //        if( X[j] <= pm.lowPosNum )
    if (X[j] <= pm.DcMinM) { // zeroing off
      pm.Wx[j] = 0.0;
      pm.VL[j] = log(pm.lowPosNum);
      pm.Y_w[j] = 0.0;
      pm.lnGam[j] = 0.0;
      if (pm.PHC[0] == PH_AQUEL)
        pm.Y_m[j] = 0.0;
      switch (pm.DCC[j]) // choice of expressions
      { // since 10.03.2008, changed the concept of DualTh activity
      case DC_SCP_CONDEN:
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
        break;
      case DC_AQ_ELECTRON:
      case DC_AQ_PROTON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j] + lnFmol);
        break;
      case DC_AQ_SOLVENT:
      case DC_AQ_SOLVCOM:
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
        break;
      case DC_GAS_COMP:
      case DC_GAS_H2O:
      case DC_GAS_CO2: // gases
      case DC_GAS_H2:
      case DC_GAS_N2:
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
        if (pm.P > 1e-29)
          pm.Y_la[j] += log10(pm.P);
        break;
      case DC_SOL_IDEAL:
      case DC_SOL_MINOR:
      case DC_SOL_MAJOR:
      case DC_SOL_MINDEP:
      case DC_SOL_MAJDEP:
      case DC_SCM_SPECIES:
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
        break;
      case DC_SUR_GROUP:
        pm.Y_la[j] =
            ln_to_lg * (Muj - pm.G0[j]); // + lnFmol ); corr. 06.10.10 DK
        break;
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      case DC_SUR_SPECIES:
      case DC_IESC_A:
      case DC_IEWC_B:
        pm.Y_la[j] =
            ln_to_lg * (Muj - pm.G0[j]); // + lnFmol ); corr. 06.10.10 DK
        break;
      case DC_PEL_CARRIER:
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER: // sorbent
        pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
        break;
      default:
        break; // error in DC class code
      }
      continue;
    }
    // calculation of the mole fraction
    if (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL) {
      if (pm.DCC[j] == DC_SUR_CARRIER || pm.DCC[j] == DC_PEL_CARRIER ||
          pm.DCC[j] == DC_SUR_MINAL) {
        if (XFA[k] > pm.ScMinM)
          pm.Wx[j] = X[j] / XFA[k];
        else
          pm.Wx[j] = 0.0;
      } else {
        double X_surf = XF[k] - XFA[k];
        if (X_surf > pm.ScMinM)
          pm.Wx[j] = X[j] / X_surf;
        else
          pm.Wx[j] = 0.0;
      }
    } else {
      pm.Wx[j] = X[j] / XF[k];
    }
    if (pm.Wx[j] > std::min(pm.lowPosNum, pm.DcMinM))
      pm.VL[j] =
          log(pm.Wx[j]); // this is used nowhere except in some scripts. Remove?
    else
      pm.VL[j] = log(pm.lowPosNum); // debugging 29.11.05 KD
    pm.Y_la[j] = 0.0;
    switch (pm.DCC[j]) // choice of expressions
    {
    case DC_SCP_CONDEN:
      pm.Wx[j] = 1;
      pm.VL[j] = 0.0;
      if (pm.LO) {                 //  bugfix DK 08.02.10
        pm.Y_m[j] = X[j] * Factor; // molality
      }
      pm.Y_w[j] = // mass % of the system
          1e2 * X[j] * pm.MM[j] / pm.MBX;
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
      pm.FVOL[k] += pm.Vol[j] * X[j];
      break;
    case DC_AQ_ELECTRON:
      pm.Y_m[j] = 0.0;
      pm.Y_la[j] = 0.0 - pm.pe;
      pm.Y_w[j] = 0.0;
      break;
    case DC_AQ_PROTON: // in molal scale!
      pm.pH = -ln_to_lg * (Muj - pm.G0[j] + lnFmol);
      [[fallthrough]];
    case DC_AQ_SPECIES:
      pm.IC += 0.5 * X[j] * Factor *
               (pm.EZ[j] * pm.EZ[j]); // increment to effective molal ionic
                                      // strength Ieff = 0.5*sum(c_i * z_i^2)
      // TBD to implement other forms of ions effective valency
      // pm.Zeff += X[j] * Factor * fabs(pm.EZ[j] * pm.EZ[j] * pm.EZ[j]));
      pm.Zeff += X[j] * Factor * (pm.EZ[j] * pm.EZ[j] * pm.EZ[j] * pm.EZ[j]);
      //      Increment to sum(c_i * z_i^4) of effective mean-field valency
      //      z_eff = sqrt(sum(c_i * z_i^4) / sum(c_i * z_i^2))
      [[fallthrough]];
    case DC_AQ_SURCOMP:
      SPmol = X[j] * Factor; // molality
      //           pm.IC += 0.5* SPmol *(pm.EZ[j]*pm.EZ[j]); // Bugfix
      //           DK 21.10.2011 'K' species don't count here!
      pm.FVOL[k] += pm.Vol[j] * X[j]; // fixed 04.02.03 KD
      pm.Y_m[j] = SPmol;
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j] + lnFmol);
      pm.Y_w[j] = 1e6 * X[j] * pm.MM[j] / pm.FWGT[k];
      if (pm.DCC[j] != DC_AQ_SURCOMP) { // Bugfix 21.10.2011  DK - excluding 'K'
                                        // species from total IC molality
        //  Optimized for performance - calculation inline
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= pm.NR)
            continue;
          pm.IC_m[ii] += SPmol * a(j, ii); // total aqueous molality
          pm.IC_wm[ii] += X[j] * a(j, ii); // total aqueous mass concentration
        }
      }
      break;
    case DC_AQ_SOLVENT: // mole fractions of solvent
    case DC_AQ_SOLVCOM:
      //            pm.Y_m[j] = X[j]/XFA[k];  Replaced by DK 12.03.2012
      pm.Y_m[j] = H2O_mol_to_kg;
      pm.Y_w[j] = 1e3 * X[j] * pm.MM[j] / pm.FWGT[k];
      pm.FVOL[k] += pm.Vol[j] * X[j];
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
      break;
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2: // gases
    case DC_GAS_H2:
    case DC_GAS_N2:
      pm.FVOL[k] += pm.Vol[j] * X[j];
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
      if (pm.P > 1e-9)
        pm.Y_la[j] += log10(pm.P);
      break;
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR: // solution end member
    case DC_SOL_MAJOR:
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
    case DC_SCM_SPECIES:
      pm.FVOL[k] += pm.Vol[j] * X[j];
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]);
      if (pm.LO) {                 //  bugfix DK 16.04.2012
        pm.Y_m[j] = X[j] * Factor; // molality
        if (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_ADSSBEIL ||
            pm.PHC[k] == PH_IONEX || pm.PHC[k] == PH_ADSORPT) {
          for (i = arrL[j]; i < arrL[j + 1]; i++) {
            ii = arrAN[i];
            if (ii >= pm.NR)
              continue;
            if (pm.ICC[ii] == IC_ADDIT || pm.ICC[ii] == IC_SSITE) {
              pm.IC_m[ii] += pm.Y_m[j] * a(j, ii);
              pm.IC_wm[ii] += X[j] * a(j, ii);
            }
          }
        }
      }
      break;
    case DC_SUR_GROUP:           // adsorption:
      pm.Y_m[j] = X[j] * Factor; // molality
      pm.Y_w[j] =                // mg/g sorbent
          1e3 * X[j] * pm.MM[j] / (MMC * XFA[k]);
      pm.Y_la[j] = ln_to_lg * (Muj - pm.G0[j]); // + lnFmol ); corr. 06.10.10
      pm.FVOL[k] += pm.Vol[j] * X[j];           // fixed 11.03.2008 KD
      if (pm.LO && (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_ADSSBEIL ||
                    pm.PHC[k] == PH_IONEX || pm.PHC[k] == PH_ADSORPT)) {
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= pm.NR)
            continue;
          if (pm.ICC[ii] == IC_ADDIT || pm.ICC[ii] == IC_SSITE) {
            pm.IC_m[ii] += pm.Y_m[j] * a(j, ii);
            pm.IC_wm[ii] += X[j] * a(j, ii);
          }
        }
      }
      break;
      // case DC_SUR_GROUP:  // Check if commenting away of this is correct
      // !!!
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
    case DC_SUR_SPECIES:
    case DC_IESC_A:
    case DC_IEWC_B:
      pm.Y_m[j] = X[j] * Factor; // molality
      pm.Y_w[j] =                // mg/g sorbent
          1e3 * X[j] * pm.MM[j] / (MMC * XFA[k]);
      //           DsurT = MMC * pm.Aalp[k] * pa->p.DNS*1.66054e-6;
      pm.Y_la[j] =
          ln_to_lg *
          (Muj - pm.G0[j]); // + lnFmol - pm.GEX[j] + Dsur + DsurT/( 1.0+DsurT )
      pm.FVOL[k] += pm.Vol[j] * X[j]; // fixed 11.03.2008   KD
      if (pm.LO && (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_ADSSBEIL ||
                    pm.PHC[k] == PH_IONEX || pm.PHC[k] == PH_ADSORPT)) {
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= pm.NR)
            continue;
          if (pm.ICC[ii] == IC_ADDIT || pm.ICC[ii] == IC_SSITE) {
            pm.IC_m[ii] += pm.Y_m[j] * a(j, ii);
            pm.IC_wm[ii] += X[j] * a(j, ii);
          }
        }
      }
      break;
    case DC_PEL_CARRIER:
    case DC_SUR_MINAL:
    case DC_SUR_CARRIER:         // sorbent
      pm.Y_m[j] = X[j] * Factor; // molality
      pm.Y_w[j] = 0.0;
      if (pm.YF[0] >= pm.DSM)
        pm.Y_w[j] = // mg of sorbent per kg aq solution
            1e6 * X[j] * pm.MM[j] / pm.FWGT[0];
      pm.Y_la[j] =
          ln_to_lg * (Muj - pm.G0[j]); // - pm.GEX[j] + Dsur - 1. + 1./(1.+Dsur)
                                       // - DsurT + DsurT/(1+DsurT)
      pm.FVOL[k] += pm.Vol[j] * X[j];
      break;
    default:
      break; // error in DC class code
    };
  } // j
  if (pm.PHC[k] == PH_AQUEL) {
    pm.Zeff = (pm.IC > 0.0 && pm.Zeff > 0.0) ? sqrt(pm.Zeff / (2.0 * pm.IC))
                                             : 1.0;
  }
  // Effective valency z_eff = sqrt(sum(c_i * z_i^4) / sum(c_i * z_i^2))
  // or z_eff = sqrt(sum(c_i * |z_i|^3) / sum(c_i * z_i^2))
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of derived values (concentrations etc.) on IPM iteration
///  from X,XF, and XFA vectors. Also calculates pH, pe, Eh
// This function has to be rewritten using new set of built-in
// chemical functions.
//
void TMultiBase::CalculateConcentrations(double X[], double XF[],
                                         double XFA[]) {
  long int k, ka, ii, i, j, ist, jj, jja;
  double Factor = 0.0, Dsur = 0.0, MMC = 0.0;
  const BASE_PARAM *pa_p = base_param();

  //    if( pm.Ls < 2 || !pm.FIs )  Temporary disabled  09.03.2010 DK
  //        return;

  for (i = 0; i < pm.N; i++)
    pm.BFC[i] = 0.; // cleanup for phase_bfc() calculation

  for (j = 0; j < pm.Ls; j++) {
    pm.Wx[j] = 0.;
    pm.VL[j] = 0.;
  }
  j = 0;
  pm.VXc = 0.0;
  std::vector<bool> inAquel(pm.NR, false);
  for (k = 0; k < pm.FI; k++) { // cycle by phases
    i = j + pm.L1[k];
    pm.FWGT[k] = 0.0;
    if (k < pm.FIs && pm.FWGTS)
      pm.FWGTS[k] = 0.0;
    pm.FVOL[k] = 0.0;
    //   Dsur = 0.0;

    if (XF[k] > pm.DSM && !(pm.PHC[k] == PH_SORPTION && XFA[k] <= pa_p->ScMin))
      phase_bfc(k, j);

    if (k >= pm.FIs || pm.L1[k] == 1) { // this is a single- component phase
      pm.Wx[j] = 1.0;                   // SD 04/05/2010
      if (XF[k] < pm.DSM) {             // This phase to be zeroed off
        if (pm.LO)
          pm.Y_m[j] = 0.0;
        pm.Wx[j] = 0.0;
        pm.Y_w[j] = 0.0;
        pm.Fx[j] = DC_DualChemicalPotential(pm.U, pm.A + j * pm.N, pm.NR, j);
        pm.Y_la[j] = ln_to_lg * (pm.Fx[j] - pm.G0[j]); // -pm.GEX[j]
        //                pm.Fx[j] *= pm.RT;     // el-chem potential
        goto NEXT_PHASE;
      }
      pm.VL[j] = 0.0;
      if (pm.LO && XFA[0] > 0)
        pm.Y_m[j] = X[j] * 1000. / 18.01528 / XFA[0]; // molality
      pm.Y_w[j] =                                     // mass % in the system
          1e2 * X[j] * pm.MM[j] / pm.MBX;
      pm.Fx[j] = DC_DualChemicalPotential(pm.U, pm.A + j * pm.N, pm.NR, j);
      pm.Y_la[j] = ln_to_lg * (pm.Fx[j] - pm.G0[j]); // - pm.GEX[j]
      //            pm.Fx[j] *= pm.RT;     // el-chem potential
      pm.FWGT[k] += X[j] * pm.MM[j];
      pm.FVOL[k] += X[j] * pm.Vol[j];
      goto NEXT_PHASE;
    }
    if (pm.LO && !k) { // aqueous phase present
      pm.IC = 0.;      // fix 20.06.13 DK
      pm.Zeff = 0.;    // added 17.10.2026 DK
      for (ii = 0; ii < pm.N; ii++) {
        pm.IC_m[ii] = 0.0;
        pm.IC_lm[ii] = 0.0;
        pm.IC_wm[ii] = 0.0;
      }
    }
    if (XF[k] <= pm.DSM ||
        (pm.PHC[k] == PH_AQUEL && (XFA[k] <= pm.XwMinM || XF[k] <= pm.DSM)) ||
        (pm.PHC[k] == PH_SORPTION && XFA[k] <= pm.ScMinM)) {
      for (jj = 0; jj < pm.N; jj++)
        pm.BF[k * pm.N + jj] = 0.;

      for (jj = j; jj < i; jj++) // Loop added 10.03.01  KD (GTDEMO)
      {
        pm.Wx[j] = 0.0;
        if (pm.LO)
          pm.Y_m[jj] = 0.0;
        pm.Y_w[jj] = 0.0;
        pm.Fx[jj] = DC_DualChemicalPotential(pm.U, pm.A + jj * pm.N, pm.NR, jj);
        pm.Y_la[jj] = ln_to_lg * (pm.Fx[jj] - pm.G0[jj]);
        if (pm.PHC[k] ==
            PH_AQUEL) // || pm.PHC[k] == PH_SORPTION ) corr. 06.10.10 DK
          pm.Y_la[jj] += 1.74438;
        if (pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_PLASMA)
          pm.Y_la[jj] += log10(pm.P);
        //                pm.Fx[jj] *= pm.RT;     // el-chem potential
        pm.lnGam[jj] = 0.0;
      }
      goto NEXT_PHASE;
    }
    // calculate bulk stoichiometry of a multicomponent phase
    phase_bcs(pm.N, pm.L1[k], j, pm.A + j * pm.N, pm.X + j, pm.BF + k * pm.N);
    ka = k - (pm.FIs - pm.FIa); // array index only for sorption phases
    switch (pm.PHC[k]) {
    case PH_AQUEL:
      MMC = 0.0; // molar mass of carrier
      //            Dsur = XFA[k]/XF[k] - 1.0; // Asymm.corr. - aq only!
      //            if( XFA[k] > pm.lowPosNum )
      if (XFA[k] > pm.XwMinM) {
        for (jj = j; jj < i; jj++)
          if (pm.DCC[jj] == DC_AQ_SOLVENT || pm.DCC[jj] == DC_AQ_SOLVCOM)
            MMC += pm.MM[jj] * X[jj] / XFA[k];
      } else
        MMC = 18.01528; // Assuming water-solvent
      //            if( (XFA[k] > pm.lowPosNum) && (MMC > pm.lowPosNum) )
      if ((XFA[k] > pm.XwMinM) && (MMC > pm.lowPosNum))
        Factor = 1000. / MMC / XFA[k]; // molality
      else
        Factor = 0.0;
      //            pm.IC=0.;
      pm.pe = ln_to_lg * pm.U[pm.N - 1];
      pm.Eh = 0.000086 * pm.U[pm.N - 1] * pm.T;
      [[fallthrough]];
    case PH_GASMIX:
    case PH_FLUID:
    case PH_PLASMA:
    case PH_SIMELT:
    case PH_HCARBL:
    case PH_IONEX:
    case PH_ADSORPT:
    case PH_SINCOND:
    case PH_SINDIS:
    case PH_LIQUID:
      pm.YFk = XF[k];
      for (jj = j; jj < i; jj++) {
        if (X[jj] > pm.DcMinM) // fixed 30.08.2009 DK
          pm.FWGT[k] += X[jj] * pm.MM[jj];
      }
      break;
    case PH_POLYEL:
    case PH_SORPTION:  // only sorbent end-members!
      pm.YFk = XFA[k]; // not XF[k] as any other phase?
      MMC = 0.0;
      if (ka >= 0 && ka < pm.FIa && pm.XFTS) {
        for (ist = 0; ist < MNST; ist++)
          pm.XFTS[ka][ist] = 0.0;
      }
      if (XFA[k] < pm.ScMinM)
        XFA[k] = pm.ScMinM;
      for (jj = j; jj < i; jj++) {
        jja = jj - (pm.Ls - pm.Lads);
        if (pm.DCC[jj] == DC_SUR_CARRIER || pm.DCC[jj] == DC_SUR_MINAL ||
            pm.DCC[jj] == DC_PEL_CARRIER) {
          MMC += pm.MM[jj] * X[jj] / pm.YFk;
          // Only sorbent mass
          pm.FWGT[k] += X[jj] * pm.MM[jj];
        } else {
          ist =
              (pm.SATX && jja >= 0 && jja < pm.Lads) ? pm.SATX[jja][XL_ST] : 0;
          if (ist < 0 || ist >= MNST)
            ist = 0;
          if (ka >= 0 && ka < pm.FIa && pm.XFTS && X[jj] > pm.DcMinM)
            pm.XFTS[ka][ist] += X[jj];
        }
      }
      pm.FWGTS[k] = pm.FWGT[k]; // Use for surfaces and charges only pm.FWGTS[k]
      pm.logYFk = log(pm.YFk);
      break;
    case PH_ADSSBEIL: // New: sorption phase with site balances and without
                      // carrier DC
      if (XF[k] < pm.ScMinM)
        break;
      pm.YFk = XF[k];
      if (ka >= 0 && ka < pm.FIa && pm.XFTS) {
        for (ist = 0; ist < MNST; ist++)
          pm.XFTS[ka][ist] = 0.0;
      }
      for (jj = j; jj < i; jj++) {
        if (X[jj] > pm.DcMinM) {
          pm.FWGT[k] += X[jj] * pm.MM[jj];
          jja = jj - (pm.Ls - pm.Lads);
          ist =
              (pm.SATX && jja >= 0 && jja < pm.Lads) ? pm.SATX[jja][XL_ST] : 0;
          if (ist < 0 || ist >= MNST)
            ist = 0;
          if (ka >= 0 && ka < pm.FIa && pm.XFTS)
            pm.XFTS[ka][ist] += X[jj];
        }
      }
      if (pm.FWGTS)
        pm.FWGTS[k] = virtualSorbentMass(j, i, pm.N);
      pm.logYFk = log(pm.YFk);
      break;
    default:
      return; // Phase class code error!
    }
    // calculation of species concentrations in k-th phase
    CalculateConcentrationsInPhase(X, XF, XFA, Factor, MMC, Dsur, j, i, k);

  NEXT_PHASE:
    pm.VXc += pm.FVOL[k];
    if (pm.PHC[k] == PH_AQUEL && XF[k] > pm.DSM && XFA[k] > pm.XwMinM) {
      for (ii = 0; ii < pm.NR; ii++) {
        if (pm.LO) {
          if (pm.IC_m[ii] >= pa_p->DB) {
            pm.IC_lm[ii] = ln_to_lg * log(pm.IC_m[ii]);
            inAquel[ii] = true;
          } else {
            pm.IC_lm[ii] = 0;
          }
          if (pm.FWGT[k] >= pa_p->DB) {
            pm.IC_wm[ii] *= pm.Awt[ii] * 1000. / pm.FWGT[k];
            if (pm.IC_wm[ii] > 0.0)
              inAquel[ii] = true;
          } else {
            pm.IC_wm[ii] = 0;
          }
        }
      }
    }
    j = i;
  } // k

  // Modernized/site-balance SCM: compute dissolved-equivalent molalities and
  // mass concentrations for site IComps (IC_ADDIT = 'a' and IC_SSITE = 's')
  // that were accumulated from sorption phases
  if (pm.LO && pm.FWGT[0] >= pa_p->DB) {
    for (ii = 0; ii < pm.NR; ii++) {
      if (!inAquel[ii] && (pm.ICC[ii] == IC_ADDIT || pm.ICC[ii] == IC_SSITE)) {
        if (pm.IC_m[ii] >= pa_p->DB)
          pm.IC_lm[ii] = ln_to_lg * log(pm.IC_m[ii]);
        else
          pm.IC_lm[ii] = 0.0;
        if (pm.IC_wm[ii] >= pa_p->DB)
          pm.IC_wm[ii] *= pm.Awt[ii] * 1000. / pm.FWGT[0];
        else
          pm.IC_wm[ii] = 0.0;
      }
    }
  }
}

// Calculation of virtual sorbent mass (g) from site IC amounts in the system
// First, we detect from DC stoichiometry which site ICs are used in this phase,
// then calculate the sorbent mass from those IC amounts and their mol masses
double TMultiBase::virtualSorbentMass(long int jb, long int je, long int N) {
  const BASE_PARAM *pa_p = base_param();
  long int j, i;
  std::vector<long int> nDConSite(N, 0);
  std::vector<double> Btot(N, 0.0);
  double SMASS = 0.0;
  double db_b = (pm.DHBM > 0.0) ? pm.DHBM : pa_p->DB;
  for (j = jb; j < je; j++) {
    // screening which site ICs are used in DCs in this phase
    for (i = 0; i < N; i++) {
      if (a(j, i) <= pa_p->DB)
        continue;
      if (pm.ICC[i] == IC_SSITE ||
          pm.ICC[i] ==
              IC_ADDIT) { // IC_ADDIT is provisorial and should be removed!
                          // Now kept here because of error E37FPun when
                          // opening a project caused by IC_SSITE
        nDConSite[i] += 1;
        if (Btot[i] < db_b)
          Btot[i] = pm.B[i];
      }
    }
  }
  // Now calculating the mass of sorbent in the system for the sorption phase
  for (i = 0; i < N; i++) {
    if (Btot[i] < db_b || nDConSite[i] == 0)
      continue;
    SMASS += Btot[i] * pm.Awt[i];
  }
  return SMASS;
  //  #define a(j, i) ((*(pm.A + (i) + (j) * pm.N)))
}

//--------------------------------------------------------------------------------
/// Calculation of surface charge densities on multi-surface sorption phase
// Revised by DK on 17.10.2026 using updated input data propagation
void TMultiBase::IS_EtaCalc() {
  long int k, i, ist, j = 0, ja, ka;
  double XetaS = 0., XetaW = 0., etaA, Ez, CDA, CDB, CDC;

  for (k = 0; k < pm.FIs; k++) { // loop over all solution phases
    i = j + pm.L1[k];
    ka = k - (pm.FIs - pm.FIa);
    if (pm.FIa > 0 && (pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION ||
                       pm.PHC[k] == PH_ADSSBEIL)) {
      // ka = k - (pm.FIs-pm.FIa);
      if (ka >= 0 && ka < pm.FIa && pm.XetaA && pm.XetaB && pm.XetaC &&
          pm.XetaD) {
        for (ist = 0; ist < MNST; ist++) { // Replaced pm.FIat with MNST
          pm.XetaA[ka][ist] = 0.0;         // plane charges in eq (moles)
          pm.XetaB[ka][ist] = 0.0;
          pm.XetaC[ka][ist] = 0.0;
          pm.XetaD[ka][ist] = 0.0; // added 12.09.05  KD
        }
      }
    }
    if (pm.XF[k] <= pm.DSM ||
        (pm.PHC[k] == PH_AQUEL && (pm.X[pm.LO] <= pm.XwMinM //  pa->p.XwMin
                                   || pm.XF[k] <= pm.DHBM)) ||
        (pm.PHC[k] == PH_SORPTION &&
         pm.XF[k] <= pm.ScMinM) // no site balances, sorbent DC
        || (pm.PHC[k] == PH_ADSSBEIL &&
            pm.XF[k] <= pm.ScMinM) // site balances, no sorbent DC
        )                          //  pa->p.ScMin) )
      goto NEXT_PHASE;

    switch (pm.PHC[k]) { // initialization according to the phase class
    case PH_AQUEL:       // aqueous solution
      pm.Yw = pm.XFA[k];
      XetaW = 0.0;
      break;
    case PH_PLASMA:
    case PH_SIMELT:
    case PH_IONEX:
    case PH_ADSORPT:
      // XetaS = 0.0;
      break;
    case PH_POLYEL:
    case PH_SORPTION:
    case PH_ADSSBEIL:
      if (ka >= 0 && ka < pm.FIa && pm.XfIEC && pm.MASDT && pm.XetaA) {
        for (ist = 0; ist < MNST; ist++) {
          char eil_model = pm.SCMC ? pm.SCMC[ka][ist][SCMC_EILM_CODE] : SC_NEM;
          bool is_electrostatic = (eil_model == SC_4LM || eil_model == SC_3LM ||
                                   eil_model == SC_TLM || eil_model == SC_BSM ||
                                   eil_model == SC_DDL || eil_model == SC_CCM ||
                                   eil_model == SC_TCE);
          if (!is_electrostatic)
            continue; // For SC_NEM or unused, permanent charge is kept in XfIEC
                      // and not added to XetaA

          etaA = 0.0; // Units of etaA, etaB, ... in moles (eq)
          if (fabs(pm.XfIEC[ka][ist][FSIT_S_CAPACITY]) > pm.DHBM) {
            etaA += pm.XfIEC[ka][ist][FSIT_S_CAPACITY] // eq/kg
                    * pm.FWGTS[k] / 1e3; // must be converted to eq (moles)
          } else {
            // capacity in eq/kg not given, trying to get the moles of perm
            // charge from density in 1/nm2, mass and SSA
            // W-02: convert (1/nm2)*g*(m2/g) into mol via 1/(1e-6 * N_A) = 1.660539e-6
            if (fabs(pm.XfIEC[ka][ist][FSIT_S_DENSITY]) > pm.DHBM)
              etaA += pm.XfIEC[ka][ist][FSIT_S_DENSITY] * pm.FWGTS[k] *
                      pm.Aalp[k] * 1.660539e-6 *
                      pm.MASDT[ka][ist][MSDT_FSUTSA]; // fraction of this domain
          }
          pm.XetaA[ka][ist] += etaA; // Add moles of permanent charge to A-plane
                                     // on electrostatic surface type
        }
      }
      break;
    default:
      break;
    }
    for (; j < i; j++) { // loop over DC for calculating total phase charge
      if (pm.X[j] <= pm.lowPosNum * 100.)
        continue; // Skipping too low concentrations
      ja = j - (pm.Ls - pm.Lads);

      switch (pm.DCC[j]) // select expressions for species classes
      {
      case DC_AQ_ELECTRON:
      case DC_AQ_PROTON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        XetaW += pm.X[j] * pm.EZ[j];
      case DC_AQ_SOLVCOM:
      case DC_AQ_SOLVENT:
        break;
      case DC_PEL_CARRIER:
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER: // charge of carrier: ???????
                           // pm.XetaA[k] += pm.X[j]*pm.EZ[j];
        break;
      // surface species
      case DC_SUR_GROUP:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      case DC_SUR_SPECIES:
      case DC_SCM_SPECIES:
      case DC_IESC_A:
      case DC_IEWC_B:
        if (ka >= 0 && ka < pm.FIa && ja >= 0 && ja < pm.Lads && pm.SATX &&
            pm.XetaA && pm.XetaB && pm.XetaC) {
          //  SCM Modernization: charges from mCDc[ja][0..1]
          CDA = pm.mCDc ? pm.mCDc[ja][CHARGE_ON_A]
                        : 0.0; // species charge that goes into 0 plane
          CDB = pm.mCDc ? pm.mCDc[ja][CHARGE_ON_B]
                        : 0.0; // species charge that goes into b (1) plane
          CDC = pm.mCDc ? pm.mCDc[ja][CHARGE_ON_C]
                        : 0.0; // species charge that goes into c (2) plane
          //
          Ez = pm.EZ[j]; // take formula charge if no plane charges are provided
          if (fabs(CDA) < pm.DHBM && fabs(CDB) < pm.DHBM && fabs(CDC) < pm.DHBM)
            CDA = Ez; // Only as 0-plane charge
          // FInd out to which surface type this surface species belongs
          ist = pm.SATX[ja][SURSP_ALLOC_SURFTYPE];
          if (ist < 0 || ist >= MNST)
            ist = 0;
          pm.XetaA[ka][ist] += pm.X[j] * CDA;
          pm.XetaB[ka][ist] += pm.X[j] * CDB;
          pm.XetaC[ka][ist] += pm.X[j] * CDC;
        } else {
          XetaS += pm.X[j] * pm.EZ[j];
        }
        break;
      default: // Any other phase: charge balance over the phase
        XetaS += pm.X[j] * pm.EZ[j];
        break;
      }
    } // j
    // Charge balance for d-plane on all surface types
    if (pm.FIa > 0 && (pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_SORPTION ||
                       pm.PHC[k] == PH_ADSSBEIL)) {
      if (ka >= 0 && ka < pm.FIa && pm.XetaD && pm.XetaA && pm.XetaB &&
          pm.XetaC) {
        for (ist = 0; ist < MNST; ist++) {
          pm.XetaD[ka][ist] =
              0.0 - pm.XetaA[ka][ist] - pm.XetaB[ka][ist] - pm.XetaC[ka][ist];
        }
      }
    }
  NEXT_PHASE:
    j = i;
  } // k
    // compare pm.Xetaf[k]+pm.XetaA[k]+pm.XetaB[k] and XetaS
    // Test XetaW
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of the surface potential pm[q].XpsiD[k] on diffuse.
/// layer plane on k-th sorption phase. From total charge pm.Xeta[k]
/// ( in moles ) using Gouy-Chapman equation.
/// Strictly valid at PSI < 30 mV. Modified by DK 5 Jan 2000
/// to add a Basic Stern EIL model, then revised on 18.10.2026 to process
/// EIL models plus NEM using the same data structure
///    Added 13.03.2008 by DK: returns int value showing (if not 0)
///    that some extreme values were reached for charge densities or
///    electric potentials (for detecting bad PIA), 0 otherwise
//
namespace {
double calc_tce_spillover_A3(const double par[], double I) {
  const bool par_uninit =
      (!par || (par[MSDT_TCE_PA1] <= 0.0 && par[MSDT_TCE_PA2] <= 0.0));
  const double a3 =
      par_uninit ? ((par && par[MSDT_TCE_PA3] != 0.0 &&
                     std::isfinite(par[MSDT_TCE_PA3]))
                        ? par[MSDT_TCE_PA3]
                        : -0.02)
                 : ((par && std::isfinite(par[MSDT_TCE_PA3]))
                        ? par[MSDT_TCE_PA3]
                        : 0.0);
  const double I_clamped = std::clamp(I, 1.0e-6, 10.0);
  const double neg_log10_I = std::max(0.0, -std::log10(I_clamped));
  return a3 * std::pow(neg_log10_I, 1.60);
}
} // namespace

long int TMultiBase::GouyChapman(long int, long int, long int k) {
  long int ka, ist, status = 0;
  double sigA = 0., sigB = 0., sigC = 0., sigD = 0., debye_m, x_slip;
  double SigmA[MNST], SigmB[MNST], SigmC[MNST], SigmD[MNST];
  double convFactor, I, Zeff;
  EILModelResult emr;
  // const BASE_PARAM *pa_p = base_param();

  if (pm.XF[k] < pm.ScMinM) // TProfil::pm->pa.p.ScMin )
    return status;          // no sorbent or sorbed component amounts

  ka = k - (pm.FIs - pm.FIa);
  if (ka < 0 || ka >= pm.FIa || !pm.SCMC || !pm.MASDT || !pm.XetaA ||
      !pm.XetaB || !pm.XetaC || !pm.XetaD || !pm.XpsiA || !pm.XpsiB ||
      !pm.XpsiC || !pm.XpsiD || !pm.XpsiZ || !pm.XcapA || !pm.XcapB ||
      !pm.XcapC || !pm.XcapD || !pm.XcapZ)
    return status; // not a sorption phase or arrays not allocated

  // newly implemented for the sorbent mass, both with or without site balances
  // Now calculating charge densities in C/m2
  for (ist = 0; ist < MNST;
       ist++) // loop over surface types // ist<pm.FIat=MNST
  {
    // SCM Modernization: SCMC[k][ist][0] and MASDT [k][ist][MSDT_FSUTSA]
    if (pm.SCMC[ka][ist][SCMC_EILM_CODE] == SC_NOT_USED ||
        pm.MASDT[ka][ist][MSDT_FSUTSA] < pm.DHBM)
      continue; // this surface type is not defined, skip this loop
    sigA = 0.0, sigB = 0.0, sigC = 0.0, sigD = 0.0;
    convFactor = 1.;
    // psiA = 0.0, psiB = 0.0, psiC = 0.0, psiD = 0.0, psiZ = 0.0; // Cleanup
    convFactor = F_CONSTANT / (pm.FWGTS[k] * pm.Aalp[k] *
                               pm.MASDT[ka][ist][MSDT_FSUTSA]); // C/mol/(m2)
    // Calculation of charge densities (now limited to total charges > max.
    // balance residual)
    if (fabs(pm.XetaA[ka][ist]) > pm.DHBM)   // moles (eq)
      sigA = pm.XetaA[ka][ist] * convFactor; // result in C/m2
    if (fabs(pm.XetaB[ka][ist]) > pm.DHBM)   // moles (eq)
      sigB = pm.XetaB[ka][ist] * convFactor; // result in C/m2
    if (fabs(pm.XetaC[ka][ist]) > pm.DHBM)   // moles
      sigC = pm.XetaC[ka][ist] * convFactor; // result in C/m2
    if (fabs(pm.XetaD[ka][ist]) > pm.DHBM)   // moles
      sigD = pm.XetaD[ka][ist] * convFactor; // C/m2

    // Limit maximum charge densities to prevent GEM divergence without aborting SIA
    if (fabs(sigA) > 2.5) {
      ipm_logger->debug(
          "EIL charge density plane A {} truncated to +- 2.5 C/m2  "
          "IT={} k= {} ist= {}",
          sigA, pm.IT, ka, ist);
      SigmA[ist] = sigA < 0.0 ? -2.5 : 2.5;
    } else
      SigmA[ist] = sigA;
    if (fabs(sigB) > 2.5) {
      ipm_logger->debug(
          "EIL charge density plane B {} truncated to +- 2.5 C/m2  "
          "IT={} k= {} ist= {}",
          sigB, pm.IT, ka, ist);
      SigmB[ist] = sigB < 0.0 ? -2.5 : 2.5;
    } else
      SigmB[ist] = sigB;
    if (fabs(sigC) > 2.5) {
      ipm_logger->debug(
          "EIL charge density plane C {} truncated to +- 2.5 C/m2  "
          "IT={} k= {} ist= {}",
          sigC, pm.IT, ka, ist);
      SigmC[ist] = sigC < 0.0 ? -2.5 : 2.5;
    } else
      SigmC[ist] = sigC;
    if (fabs(sigD) > 2.5) {
      ipm_logger->debug(
          "EIL charge density plane D {} truncated to +- 2.5 C/m2  "
          "IT={} k= {} ist= {}",
          sigD, pm.IT, ka, ist);
      SigmD[ist] = sigD < 0.0 ? -2.5 : 2.5;
    } else
      SigmD[ist] = sigD;

    // W-17: per-phase effective valency mode stored in pm.sMod[k][7] (TPhase::kin_t[1])
    const char zeff_mode =
        (pm.sMod && pm.sMod[k][7] != '\0') ? pm.sMod[k][7] : ZEFF_AUTO;
    const char eil_code = pm.SCMC[ka][ist][SCMC_EILM_CODE];
    I = pm.IC;
    const double tce_a3_bias =
        (eil_code == SC_TCE) ? calc_tce_spillover_A3(pm.MASDT[ka][ist], I)
                             : 0.0;
    const double sigma_d_guess =
        (eil_code == SC_DDL || eil_code == SC_CCM)
            ? (-SigmA[ist])
            : -(SigmA[ist] + SigmB[ist] + SigmC[ist] + tce_a3_bias);
    Zeff = calc_effective_valency(zeff_mode, sigma_d_guess);
    // rhoW = pm.denW[0];
    // epsW = pm.epsW[0];
    //  Calculation of Debye length in metres
    debye_m = calc_debye_length(I);
    x_slip = pm.XcapZ[ka][ist] * debye_m; // slip plane shift factor f * debye_m

    // Calculating EIL models for this surface type (domain)
    switch (eil_code) {
    case SC_NEM: // Non-electrostatic, charge densities on zero plane
      // calculated, but potentials and Coulomb terms are zeros
      emr = compute_nem(SC_NEM, SigmA[ist]);
      break;
    case SC_4LM: // Four-layer model
      emr = compute_flm(SC_4LM, I, Zeff, pm.XcapA[ka][ist], pm.XcapB[ka][ist],
                        pm.XcapC[ka][ist], SigmA[ist], SigmB[ist], SigmC[ist],
                        x_slip, debye_m, zeff_mode);
      break;
    case SC_3LM: // Three-layer EIL model for CD-MUSIC (classic + distance-resolved)
      emr = compute_cd_music(SC_3LM, I, Zeff, pm.XcapA[ka][ist],
                             pm.XcapB[ka][ist], SigmA[ist], SigmB[ist],
                             SigmC[ist], x_slip, debye_m, zeff_mode);
      break;
    case SC_TLM: // Triple-layer model
      emr = compute_tlm(SC_TLM, I, Zeff, pm.XcapA[ka][ist], pm.XcapB[ka][ist],
                        SigmA[ist], SigmB[ist], SigmC[ist], x_slip, debye_m,
                        zeff_mode);
      break;
    case SC_BSM: // Basic Stern model (W-04: passes SigmB[ist], maps B & C to psi_d)
      emr = compute_bsm(SC_BSM, I, Zeff, pm.XcapA[ka][ist], SigmA[ist],
                        SigmB[ist], SigmC[ist], x_slip, debye_m, zeff_mode);
      break;
    case SC_CCM: // Constant-capacitance model
      emr = compute_ccm(SC_CCM, pm.XcapA[ka][ist], SigmA[ist]);
      break;
    case SC_DDL: // Double-layer model
      emr = compute_ddl(SC_DDL, I, Zeff, SigmA[ist], x_slip, zeff_mode);
      break;
    case SC_TCE: // Tournassat 2013, 2016 clay edge potential model with charge
                 // spillover + TLM/3LM/BSM
      emr = compute_tce(SC_TCE, I, Zeff, pm.XcapA[ka][ist], pm.XcapB[ka][ist],
                        SigmA[ist], SigmB[ist], SigmC[ist], pm.MASDT[ka][ist],
                        x_slip, debye_m);
      break;
    default:
      continue; // Skip this surface domain (no EIL model assigned)
    }
    // Unpack results from EILModelResult emr fields to MULTI data for this
    // phase and surface type
    // Physical bracketing of EDL plane potentials (V)
    const double MAX_PSI = 1.00; // Safety overflow guard for EDL potential (1000 mV)
    if (emr.psi0 > MAX_PSI)
      emr.psi0 = MAX_PSI;
    else if (emr.psi0 < -MAX_PSI)
      emr.psi0 = -MAX_PSI;
    if (emr.psi1 > MAX_PSI)
      emr.psi1 = MAX_PSI;
    else if (emr.psi1 < -MAX_PSI)
      emr.psi1 = -MAX_PSI;
    if (emr.psi2 > MAX_PSI)
      emr.psi2 = MAX_PSI;
    else if (emr.psi2 < -MAX_PSI)
      emr.psi2 = -MAX_PSI;
    if (emr.psid > MAX_PSI)
      emr.psid = MAX_PSI;
    else if (emr.psid < -MAX_PSI)
      emr.psid = -MAX_PSI;

    pm.XpsiA[ka][ist] = emr.psi0;
    pm.XpsiB[ka][ist] = emr.psi1;
    pm.XpsiC[ka][ist] = emr.psi2;
    pm.XpsiD[ka][ist] = emr.psid;
    pm.XpsiZ[ka][ist] = emr.zeta;  // zeta potential
    pm.XcapD[ka][ist] = emr.cap_d; // Eff. capacitance density of diffuse layer
    pm.XdlA[ka][ist] =
        emr.sld01; // Effective thickness of 0-1 A EIL layer, nm
    pm.XdlB[ka][ist] =
        emr.sld02; // Effective thickness of 0-2 B EIL layer, nm
    pm.XdlC[ka][ist] =
        emr.sld0d; // Effective thickness of 0-d C EIL layer, nm
    double xdl_d = (emr.dlth > 0.0)
                       ? emr.dlth
                       : calc_diffuse_exclusion_nm(emr.psid, debye_m, Zeff);
    if (eil_code != SC_NEM && eil_code != SC_CCM && pm.SorMc && k >= 0 &&
        k < pm.FIs) {
      const double f_don_max = pm.SorMc[k * 16 + 10];
      const double n_deb = pm.SorMc[k * 16 + 15];
      if (std::isfinite(f_don_max) && f_don_max > 0.0) {
        if (std::isfinite(n_deb) && n_deb > 0.0) {
          xdl_d = calc_donnan_thickness_nm(k, ka, ist, debye_m, n_deb,
                                           f_don_max);
        } else if (debye_m > 0.0) {
          const double n_equiv = xdl_d / (debye_m * 1.0e9);
          xdl_d = calc_donnan_thickness_nm(k, ka, ist, debye_m, n_equiv,
                                           f_don_max);
        }
      }
    }
    pm.XdlD[ka][ist] = xdl_d; // W-18: d_ex / pore-confined Donnan / Debye length (nm)
    if (pm.XdlZ)
      pm.XdlZ[ka][ist] =
          (eil_code == SC_NEM || eil_code == SC_CCM)
              ? emr.sld0d
              : (emr.sld0d + x_slip * 1.0e9); // W-18: cumulative 0-slipplane thickness, nm
  } // ist   end of loop over surface types
  return status;
}

// Added on 18.10.2026  by DK in ClaySorEl project
// Dynamic relative permittivity of water via Malmberg & Maryott (1956)
// polynomial.
double TMultiBase::calc_water_permittivity(double T_kelvin,
                                           double P_bar) const {
  double T_C = T_kelvin - 273.15;
  double epsW1, epsW2, epsW;
  epsW1 = 87.740 - 0.40008 * T_C + 9.398e-4 * (T_C * T_C) -
          1.410e-6 * (T_C * T_C * T_C);
  // for P > 1 bar, get water permittivity from SUPCRT
  if (P_bar > 1.0) {
    epsW2 = pm.epsW[0];
    epsW = epsW2;
  } else
    epsW = epsW1;
  return epsW;
}

// Calculates Debye screening length (kappa^-1) in meters from ionic strength I
// (mol/L).
double TMultiBase::calc_debye_length(double I) const {
  double EPS_0 = 8.8541878128e-12;
  double FARADAY = 96485.3321;
  double RT = pm.RT;
  double I_m3 = I * 1000.0;
  //  double Rho = pm.FWGT[0] / pm.FVOL[0]; // density of aq phase
  double rhoW = pm.denW[0]; // density of water at T,P
  double epsW =
      calc_water_permittivity(pm.Tc, pm.Pc); // permittivity of water at T,P
  double debye_m;                            // Debye length in m
  debye_m =
      std::sqrt((EPS_0 * epsW * RT) / (2.0 * FARADAY * FARADAY * I_m3 * rhoW));
  // debye_m = std::sqrt((EPS_0 * epsW * RT) /
  //                 (2.0 * FARADAY * FARADAY * I_m3 * Rho));
  return debye_m;
}

// Calculates effective electrolyte valency z_eff according to pm.sMod[k][7]
// (W-17: 'N'/'4' quartic RMS, '3' cubic, '2' charge-weighted, '1' 1:1 fixed,
//  'C' counterion-selective, 'G' exact Grahame counterion fallback)
double TMultiBase::calc_effective_valency(char zeff_mode,
                                          double sigma_d) const {
  if (zeff_mode == ZEFF_FIX1)
    return 1.0;
  if (pm.PHC[0] != PH_AQUEL || pm.L1[0] <= 0 || !pm.Y_m || !pm.EZ || !pm.DCC) {
    return (std::isfinite(pm.Zeff) && pm.Zeff >= 1.0) ? pm.Zeff : 1.0;
  }
  double sum_mz2 = 0.0, sum_mz4 = 0.0, sum_mz3 = 0.0, sum_mz1 = 0.0;
  double sum_ct_z2 = 0.0, sum_ct_z1 = 0.0;
  const int sig_sign =
      (sigma_d > 1e-12) ? 1 : ((sigma_d < -1e-12) ? -1 : 0);
  for (long int j = 0; j < pm.L1[0]; ++j) {
    if (pm.DCC[j] != DC_AQ_PROTON && pm.DCC[j] != DC_AQ_SPECIES)
      continue;
    const double m = pm.Y_m[j];
    const double z = pm.EZ[j];
    const double az = std::fabs(z);
    if (!std::isfinite(m) || m <= 0.0 || az < 1e-6)
      continue;
    const double z2 = z * z;
    sum_mz1 += m * az;
    sum_mz2 += m * z2;
    sum_mz3 += m * z2 * az;
    sum_mz4 += m * z2 * z2;
    if (sig_sign != 0 &&
        ((z > 0.0 && sig_sign > 0) || (z < 0.0 && sig_sign < 0))) {
      sum_ct_z1 += m * az;
      sum_ct_z2 += m * z2;
    }
  }
  if (sum_mz2 <= 1e-18)
    return (std::isfinite(pm.Zeff) && pm.Zeff >= 1.0) ? pm.Zeff : 1.0;

  double ze = 1.0;
  switch (zeff_mode) {
  case ZEFF_POW3:
    ze = sum_mz3 / sum_mz2;
    break;
  case ZEFF_POW2:
    ze = (sum_mz1 > 1e-18) ? (sum_mz2 / sum_mz1) : 1.0;
    break;
  case ZEFF_CNTR:
  case ZEFF_GRAHAME:
    if (sig_sign != 0 && sum_ct_z1 > 1e-18)
      ze = sum_ct_z2 / sum_ct_z1;
    else if (sum_mz1 > 1e-18)
      ze = sum_mz2 / sum_mz1;
    break;
  case ZEFF_POW4:
  case ZEFF_AUTO:
  default:
    ze = std::sqrt(sum_mz4 / sum_mz2);
    break;
  }
  return (std::isfinite(ze) && ze >= 1.0e-3) ? ze : 1.0;
}

// W-10: Nominal Helmholtz/Stern layer capacitance thickness in nm
// d = eps_0 * eps_stern / C * 1e9 (nominal eps_stern = 10.0)
double TMultiBase::calc_stern_thickness_nm(double C, double eps_stern) const {
  if (!std::isfinite(C) || C <= 1e-9)
    return 0.0;
  constexpr double EPS_0 = 8.8541878128e-12;
  return (EPS_0 * eps_stern / C) * 1.0e9;
}

// W-18: Nonlinear Poisson-Boltzmann anion-exclusion diffuse thickness in nm
// d_ex = 2 * lambda_D_nm * [1 - exp(-z_eff * FRT * |psi_d| / 2)], falling back
// to Debye screening length lambda_D_nm near PZC or for NEM/CCM (psi_d == 0).
double TMultiBase::calc_diffuse_exclusion_nm(double psi_d, double debye_m,
                                             double z_eff) const {
  if (!std::isfinite(debye_m) || debye_m <= 0.0)
    return 0.0;
  const double debye_nm = debye_m * 1.0e9;
  const double ze = (std::isfinite(z_eff) && z_eff > 1.0e-9) ? z_eff : 1.0;
  const double arg = 0.5 * ze * pm.FRT * std::fabs(psi_d);
  if (arg < 1.0e-6)
    return debye_nm;
  return 2.0 * debye_nm * (1.0 - std::exp(-std::min(arg, 50.0)));
}

// W-18: Effective Donnan layer thickness (nm) for domain (k, ka, ist), capped
// by available aqueous volume pm.FVOL[0] (cm3 = 1e-6 m3).
double TMultiBase::calc_donnan_thickness_nm(long int k, long int ka,
                                            long int ist, double debye_m,
                                            double n_debye,
                                            double max_pore_frac) const {
  if (!std::isfinite(debye_m) || debye_m <= 0.0 || k < 0 || k >= pm.FIs ||
      ka < 0 || ka >= pm.FIa || ist < 0 || ist >= MNST)
    return 0.0;
  const double d_unconf_nm = std::max(0.0, n_debye) * debye_m * 1.0e9;
  const double mass_g = (pm.FWGTS && pm.FWGTS[k] > 0.0)
                            ? pm.FWGTS[k]
                            : ((pm.FWGT && pm.FWGT[k] > 0.0) ? pm.FWGT[k] : 0.0);
  const double f_area = (pm.MASDT) ? pm.MASDT[ka][ist][MSDT_FSUTSA] : 1.0;
  const double aalp = (pm.Aalp) ? pm.Aalp[k] : 0.0;
  const double area_m2 = mass_g * aalp * f_area;
  const double Vw_m3 = (pm.FVOL && pm.FVOL[0] > 0.0) ? pm.FVOL[0] * 1.0e-6 : 0.0;
  if (area_m2 <= 1.0e-18 || Vw_m3 <= 0.0 || !std::isfinite(max_pore_frac) ||
      max_pore_frac <= 0.0)
    return d_unconf_nm;
  const double d_pore_cap_nm = (max_pore_frac * Vw_m3 / area_m2) * 1.0e9;
  return std::min(d_unconf_nm, d_pore_cap_nm);
}

// Calculates capacitance density of the diffuse layer from ionic strength I
// W-06: include z_eff in sqrt(4*A^2*I_m3 + z_eff^2*Sig^2) and use pm.denW[0]
// instead of solution density Rho for consistency with calc_psi_d_from_sigma_d.
double TMultiBase::calc_cap_d_from_sigma_d(double sigma_d, double I,
                                           double z_eff) const {
  double I_m3 = I * 1000.0;
  double EPS_0 = 8.8541878128e-12;
  double rhoW = pm.denW[0]; // W-06: water density denW[0] instead of solution Rho
  double epsW =
      calc_water_permittivity(pm.Tc, pm.Pc); // permittivity of water at T,P
  double RT = pm.RT;
  double Sig = sigma_d;
  double ze = (std::isfinite(z_eff) && z_eff > 1e-9) ? z_eff : 1.0;
  double A = 0.0;
  if (I > 1e-12) {
    A = std::sqrt(2.0 * EPS_0 * epsW * RT * rhoW);
  }
  double Cap_d =
      pm.FRT / 2.0 * std::sqrt(4.0 * A * A * I_m3 + ze * ze * Sig * Sig);
  return Cap_d;
}

// Inverted Gouy-Chapman relation generalized for mixed aqueous electrolytes
// with effective valency z_eff.
double TMultiBase::calc_psi_d_from_sigma_d(double sigma_d, double I,
                                           double z_eff) const {
  double I_m3 = std::max(I, 1e-12) * 1000.0;
  double EPS_0 = 8.8541878128e-12;
  double RT = pm.RT;
  double F_RT = pm.FRT; // FARADAY / (R_GAS * T);
  double rhoW = pm.denW[0];
  double eps_r = calc_water_permittivity(pm.Tc, pm.Pc);
  double ze = (std::isfinite(z_eff) && z_eff > 1e-9) ? z_eff : 1.0;
  double gc_coeff = std::sqrt(8.0 * EPS_0 * eps_r * RT * I_m3 * rhoW);
  double arg = ze * sigma_d / (-gc_coeff); // W-06: include z_eff in sinh argument
  double psiD = (2.0 / (ze * F_RT)) * std::asinh(arg);
  // Safety overflow guard for diffuse plane potential
  if (fabs(psiD) > 0.8) {
    psiD = psiD < 0.0 ? -0.8 : 0.8;
  }
  return psiD;
}

// W-17: Exact multi-ion asymmetric Grahame Poisson-Boltzmann solver ('G' mode)
// Solves sigma_d^2 = 2000*eps0*epsW*rhoW*RT * sum_i m_i*(exp(-z_i*F_RT*psi_d) - 1 + z_i*F_RT*psi_d)
void TMultiBase::calc_grahame_multiion(double sigma_d, double I, double &psi_d,
                                       double &cap_d,
                                       double z_eff_fallback) const {
  const double epsW = calc_water_permittivity(pm.Tc, pm.Pc);
  constexpr double EPS_0 = 8.8541878128e-12;
  const double debye_m = calc_debye_length(std::max(I, 1e-12));
  const double cap_d_0 = (debye_m > 1e-18) ? (EPS_0 * epsW / debye_m) : 0.0;
  if (std::fabs(sigma_d) < 1e-8) {
    cap_d = cap_d_0;
    psi_d = (cap_d > 1e-12) ? (-sigma_d / cap_d) : 0.0;
    return;
  }
  bool has_ions = false;
  if (pm.PHC[0] == PH_AQUEL && pm.L1[0] > 0 && pm.Y_m && pm.EZ && pm.DCC) {
    for (long int j = 0; j < pm.L1[0]; ++j) {
      if ((pm.DCC[j] == DC_AQ_PROTON || pm.DCC[j] == DC_AQ_SPECIES) &&
          pm.Y_m[j] > 1e-18 && std::fabs(pm.EZ[j]) > 1e-6) {
        has_ions = true;
        break;
      }
    }
  }
  if (!has_ions) {
    psi_d = calc_psi_d_from_sigma_d(sigma_d, I, z_eff_fallback);
    cap_d = calc_cap_d_from_sigma_d(sigma_d, I, z_eff_fallback);
    return;
  }

  const double rhoW = pm.denW[0];
  const double F_RT = pm.FRT;
  const double K_G = 2000.0 * EPS_0 * epsW * rhoW * pm.RT;
  const double target = std::fabs(sigma_d);
  const double s_psi = (sigma_d > 0.0) ? -1.0 : 1.0;

  auto eval_phi = [&](double phi, double &f_val, double &cd_val) {
    double S = 0.0, dS = 0.0;
    for (long int j = 0; j < pm.L1[0]; ++j) {
      if (pm.DCC[j] != DC_AQ_PROTON && pm.DCC[j] != DC_AQ_SPECIES)
        continue;
      const double m = pm.Y_m[j];
      const double z = pm.EZ[j];
      if (!std::isfinite(m) || m <= 1e-18 || std::fabs(z) < 1e-6)
        continue;
      const double alpha = -z * s_psi * F_RT;
      const double u = std::clamp(alpha * phi, -150.0, 150.0);
      if (std::fabs(u) < 1e-5) {
        S += m * u * u * (0.5 + u * (1.0 / 6.0 + u / 24.0));
        dS += m * alpha * u * (1.0 + u * (0.5 + u / 6.0));
      } else {
        const double em1 = std::expm1(u);
        S += m * (em1 - u);
        dS += m * alpha * em1;
      }
    }
    if (S <= 1e-30) {
      f_val = -target;
      cd_val = cap_d_0;
      return;
    }
    const double sig_mag = std::sqrt(K_G * S);
    f_val = sig_mag - target;
    cd_val = (sig_mag > 1e-15) ? ((K_G * dS) / (2.0 * sig_mag)) : cap_d_0;
  };

  double phi = std::fabs(calc_psi_d_from_sigma_d(sigma_d, I, z_eff_fallback));
  phi = std::clamp(phi, 1e-9, 0.8);
  double lo = 0.0, hi = 0.8;
  double f_val = 0.0, cd_val = cap_d_0;
  for (int it = 0; it < 40; ++it) {
    eval_phi(phi, f_val, cd_val);
    if (f_val < 0.0)
      lo = std::max(lo, phi);
    else
      hi = std::min(hi, phi);
    if (std::fabs(f_val) <= 1e-12 * std::max(1.0, target))
      break;
    double phi_next =
        (cd_val > 1e-15) ? (phi - f_val / cd_val) : (0.5 * (lo + hi));
    if (!(phi_next > lo && phi_next < hi) || !std::isfinite(phi_next))
      phi_next = 0.5 * (lo + hi);
    if (std::fabs(phi_next - phi) <= 1e-12) {
      phi = phi_next;
      eval_phi(phi, f_val, cd_val);
      break;
    }
    phi = phi_next;
  }
  phi = std::clamp(phi, 0.0, 0.8);
  eval_phi(phi, f_val, cd_val);
  psi_d = s_psi * phi;
  cap_d = std::max(cd_val, cap_d_0);
}

// Non-linear Poisson-Boltzmann potential decay through the diffuse layer at a
// given distance x_dist.
double TMultiBase::calc_gc_potential_at_distance(double psi_d, double I,
                                                 double x_dist,
                                                 double z_eff) const {
  if (std::abs(psi_d) < 1e-7)
    return 0.0;
  // double F_RT = FARADAY / (R_GAS * T);
  double F_RT = pm.FRT;
  double gamma_0 = std::tanh(z_eff * F_RT * psi_d / 4.0);
  double debye_len = calc_debye_length(I);
  double ratio = gamma_0 * std::exp(-x_dist / debye_len);
  ratio = std::clamp(ratio, -0.9999999, 0.9999999);
  double psi_x = (4.0 / (z_eff * F_RT)) * std::atanh(ratio);
  return psi_x;
}

EILModelResult TMultiBase::compute_flm(char ModCode, double I, double z_eff,
                                       double C1, double C2, double C3,
                                       double sig0, double sig1, double sig2,
                                       double x_slip, double debye_m,
                                       char zeff_mode) const {
  double sigma0 = sig0;
  double sigma1 = sig1;
  double sigma2 = sig2;
  double sigmad = -(sigma0 + sigma1 + sigma2);
  double sigmanet = sigma0 + sigma1 + sigma2 + sigmad;

  double cap_d = 0.0, psi_d = 0.0;
  if (zeff_mode == ZEFF_GRAHAME) {
    calc_grahame_multiion(sigmad, I, psi_d, cap_d, z_eff);
  } else {
    cap_d = calc_cap_d_from_sigma_d(sigmad, I, z_eff);
    psi_d = calc_psi_d_from_sigma_d(sigmad, I, z_eff);
  }
  double psi_2 = psi_d + (-(sigmad) / C3);
  double psi_1 = psi_2 + ((sigma0 + sigma1) / C2);
  double psi_0 = psi_1 + (sigma0 / C1);
  double zeta = calc_gc_potential_at_distance(psi_d, I, x_slip, z_eff);
  const double d01 = calc_stern_thickness_nm(C1);
  const double d12 = calc_stern_thickness_nm(C2);
  const double d2d = calc_stern_thickness_nm(C3);

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Four-Layer Model (FLM, 4LM)";
  res.sigma0 = sigma0;
  res.sigma1 = sigma1;
  res.sigma2 = sigma2;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = psi_1;
  res.psi2 = psi_2;
  res.psid = psi_d;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld01 = d01;
  res.sld02 = d01 + d12;
  res.sld0d = d01 + d12 + d2d;
  return res;
}

EILModelResult TMultiBase::compute_tlm(char ModCode, double I, double z_eff,
                                       double C1, double C2, double sig0,
                                       double sig1, double sig2, double x_slip,
                                       double debye_m, char zeff_mode) const {
  double sigma0 = sig0;
  double sigma_beta = sig1;
  double sigma2 = sig2; // d-plane charge density from mCDc[][CHARGE_ON_C]
  double sigmad = -(sigma0 + sigma_beta + sigma2);
  double sigmanet = sigma0 + sigma_beta + sigma2 + sigmad;

  double cap_d = 0.0, psi_d = 0.0;
  if (zeff_mode == ZEFF_GRAHAME) {
    calc_grahame_multiion(sigmad, I, psi_d, cap_d, z_eff);
  } else {
    cap_d = calc_cap_d_from_sigma_d(sigmad, I, z_eff);
    psi_d = calc_psi_d_from_sigma_d(sigmad, I, z_eff);
  }
  double psi_beta = psi_d + ((sigma0 + sigma_beta) / C2); // sigma2 is outside C2
  double psi_0 = psi_beta + (sigma0 / C1);
  double zeta = calc_gc_potential_at_distance(psi_d, I, x_slip, z_eff);
  const double d01 = calc_stern_thickness_nm(C1);
  const double d1d = calc_stern_thickness_nm(C2);

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Triple-Layer Model (TLM)";
  res.sigma0 = sigma0;
  res.sigma1 = sigma_beta;
  res.sigma2 = sigma2;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = psi_beta;
  res.psi2 = psi_d;
  res.psid = psi_d;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld01 = d01;
  res.sld02 = d01 + d1d;
  res.sld0d = d01 + d1d;
  return res;
}

EILModelResult TMultiBase::compute_cd_music(char ModCode, double I,
                                            double z_eff, double C1, double C2,
                                            double sig0, double sig1,
                                            double sig2, double x_slip,
                                            double debye_m,
                                            char zeff_mode) const {
  double sigma0 = sig0;
  double sigma1 = sig1;
  double sigma2 = sig2; // 2-plane (d-plane) charge density from mCDc[][CHARGE_ON_C]
  double sigmad = -(sigma0 + sigma1 + sigma2);
  double sigmanet = sigma0 + sigma1 + sigma2 + sigmad;

  double cap_d = 0.0, psi_2 = 0.0; // 2-plane == d-plane
  if (zeff_mode == ZEFF_GRAHAME) {
    calc_grahame_multiion(sigmad, I, psi_2, cap_d, z_eff);
  } else {
    cap_d = calc_cap_d_from_sigma_d(sigmad, I, z_eff);
    psi_2 = calc_psi_d_from_sigma_d(sigmad, I, z_eff);
  }
  double psi_1 = psi_2 + ((sigma0 + sigma1) / C2);          // sigma2 is outside C2
  double psi_0 = psi_1 + (sigma0 / C1);
  double zeta = calc_gc_potential_at_distance(psi_2, I, x_slip, z_eff);
  const double d01 = calc_stern_thickness_nm(C1);
  const double d1d = calc_stern_thickness_nm(C2);

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "CD-MUSIC Model (3LM)";
  res.sigma0 = sigma0;
  res.sigma1 = sigma1;
  res.sigma2 = sigma2;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = psi_1;
  res.psi2 = psi_2; // Propagates to XpsiC for CoulombC = psiC * CDC * FRT
  res.psid = psi_2;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld01 = d01;
  res.sld02 = d01 + d1d;
  res.sld0d = d01 + d1d;
  return res;
}

EILModelResult TMultiBase::compute_bsm(char ModCode, double I, double z_eff,
                                       double C1, double sig0, double sig1,
                                       double sig2, double x_slip,
                                       double debye_m, char zeff_mode) const {
  // W-04: include sig1 in BSM charge balance and map both B and C planes to psi_d
  double sigma0 = sig0;
  double sigma1 = sig1;
  double sigma2 = sig2; // d-plane charge density from mCDc[][CHARGE_ON_C]
  double sigmad = -(sigma0 + sigma1 + sigma2);
  double sigmanet = sigma0 + sigma1 + sigma2 + sigmad;

  double cap_d = 0.0, psi_d = 0.0;
  if (zeff_mode == ZEFF_GRAHAME) {
    calc_grahame_multiion(sigmad, I, psi_d, cap_d, z_eff);
  } else {
    cap_d = calc_cap_d_from_sigma_d(sigmad, I, z_eff);
    psi_d = calc_psi_d_from_sigma_d(sigmad, I, z_eff);
  }
  double psi_0 = psi_d + (sigma0 / C1);
  double zeta = calc_gc_potential_at_distance(psi_d, I, x_slip, z_eff);
  const double d0d = calc_stern_thickness_nm(C1);

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Basic Stern Model (BSM)";
  res.sigma0 = sigma0;
  res.sigma1 = sigma1;
  res.sigma2 = sigma2;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = psi_d;
  res.psi2 = psi_d;
  res.psid = psi_d;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld01 = d0d;
  res.sld02 = d0d;
  res.sld0d = d0d;
  return res;
}

EILModelResult TMultiBase::compute_ddl(char ModCode, double I, double z_eff,
                                       double sig0, double x_slip,
                                       char zeff_mode) const {
  double sigma0 = sig0;
  double sigmad = -sigma0;
  double sigmanet = sigma0 + sigmad;

  double cap_d = 0.0, psi_d = 0.0;
  if (zeff_mode == ZEFF_GRAHAME) {
    calc_grahame_multiion(sigmad, I, psi_d, cap_d, z_eff);
  } else {
    cap_d = calc_cap_d_from_sigma_d(sigmad, I, z_eff);
    psi_d = calc_psi_d_from_sigma_d(sigmad, I, z_eff);
  }
  double psi_0 = psi_d;
  double zeta = calc_gc_potential_at_distance(psi_d, I, x_slip, z_eff);

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Diffuse Double Layer (DDL) model";
  res.sigma0 = sigma0;
  res.sigma1 = 0.0;
  res.sigma2 = 0.0;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = 0.0;
  res.psi2 = 0.0;
  res.psid = psi_d;
  res.zeta = zeta; // perhaps not reliable in case of DDL model
  res.cap_d = cap_d;
  return res;
}

EILModelResult TMultiBase::compute_ccm(char ModCode, double C1,
                                       double sig0) const {
  double sigma0 = sig0;
  double sigmad = -sigma0;
  double sigmanet = sigma0 + sigmad;
  double psi_0 = sigma0 / C1;
  double cap_d = 0.0;
  double psi_d = 0.0;
  double zeta = 0.0;

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Constant Capacitance model (CCM)";
  res.sigma0 = sigma0;
  res.sigma1 = 0.0;
  res.sigma2 = 0.0;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = 0.0;
  res.psi2 = 0.0;
  res.psid = psi_d;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld0d = calc_stern_thickness_nm(C1);
  return res;
}

EILModelResult TMultiBase::compute_nem(char ModCode, double sig0) const {
  double sigma0 = sig0;
  double sigmanet = sigma0;

  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "Non-electrostatic model (NEM)";
  res.sigma0 = sigma0;
  res.sigma1 = 0.0;
  res.sigma2 = 0.0;
  res.sigmad = 0.0;
  res.sigmanet = sigmanet;
  res.psi0 = 0.0;
  res.psi1 = 0.0;
  res.psi2 = 0.0;
  res.psid = 0.0;
  res.zeta = 0.0;
  res.cap_d = 0.0;
  // res.sld01 = 0.0; ....
  return res;
}

// Tournassat et al. (2016, 2018) 2D-PB basal-to-edge charge spillover model
EILModelResult TMultiBase::compute_tce(char ModCode, double I, double z_eff,
                                       double C1, double C2, double sig0,
                                       double sig1, double sig2,
                                       const double par[], double x_slip,
                                       double debye_m) const {
  (void)debye_m;
  const bool par_uninit =
      (!par || (par[MSDT_TCE_PA1] <= 0.0 && par[MSDT_TCE_PA2] <= 0.0));
  const double a1 =
      (!par_uninit && par[MSDT_TCE_PA1] > 0.0) ? par[MSDT_TCE_PA1] : 1.4;
  const double a2 =
      (!par_uninit && par[MSDT_TCE_PA2] > 0.0) ? par[MSDT_TCE_PA2] : 11.0;

  const double sigma0 = sig0;
  const double sigma_beta = sig1;
  const double sigma2 = sig2;
  const double q_edge = sigma0 + sigma_beta + sigma2;
  const double sigmad = -q_edge;
  const double sigmanet = q_edge + sigmad;

  const double I_clamped = std::clamp(I, 1.0e-6, 10.0);
  const double log10_I = std::log10(I_clamped);
  const double A1 = std::max(0.2, a1 - 1.2 * log10_I) / std::max(z_eff, 1.0);
  const double A2 = std::max(0.5, a2 + log10_I);
  const double A3 = calc_tce_spillover_A3(par, I);

  const double F_RT = pm.FRT;
  const double arg = A2 * (q_edge + A3);
  double psi_d = (A1 / F_RT) * std::asinh(arg);
  psi_d = std::clamp(psi_d, -0.8, 0.8);
  const double cap_d = (F_RT / (A1 * A2)) * std::sqrt(1.0 + arg * arg);

  const double psi_beta =
      (C2 > 1.0e-9) ? (psi_d + ((sigma0 + sigma_beta) / C2)) : psi_d;
  const double psi_0 = (C1 > 1.0e-9) ? (psi_beta + (sigma0 / C1)) : psi_beta;
  const double zeta = calc_gc_potential_at_distance(psi_d, I, x_slip, z_eff);

  const double d01 = calc_stern_thickness_nm(C1);
  const double d1d = calc_stern_thickness_nm(C2);
  EILModelResult res;
  res.modelcode = ModCode;
  res.name = "TLM/3LM for clay edge with basal charge spillover";
  res.sigma0 = sigma0;
  res.sigma1 = sigma_beta;
  res.sigma2 = sigma2;
  res.sigmad = sigmad;
  res.sigmanet = sigmanet;
  res.psi0 = psi_0;
  res.psi1 = psi_beta;
  res.psi2 = psi_d;
  res.psid = psi_d;
  res.zeta = zeta;
  res.cap_d = cap_d;
  res.sld01 = d01;
  res.sld02 = d01 + d1d;
  res.sld0d = d01 + d1d;
  return res;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
///  Calculation of new surface activity coefficient terms SACT (Kulik, 2004)
//
///  Revised by KD in April 2004 (PSI) to introduce new activity
///  coefficient terms SACT rigorously derived from Langmuir and QCA
///  isotherms (Kulik 2006, Radiochimica Acta).
///  Revised again by DK in October 2026 in ClaySorEl prolect for compatibility
///  with new data structures in Phase and MULTI.
//
///  SACT are placed into pm.lnGam[j], as other activity coefficients except
///  relative surface potentials (Coulombic terms) kept separately.
//
///  Old (obsolete) SAT calculations (Kulik 2000, 2002) are retained.
//
///  pm.lnSAC[*][3] vector is now used to keep original DUL[j] to restore
///  them after IPM-2 refinements for surface complexes.
///    Added 13.03.2008 by DK: returns int value showing (if true)
///    that some extreme values were obtained for some SACTs,
///    0 otherwise (for detecting bad PIA)
//
long int TMultiBase::SurfaceActivityCoeff(long int jb, long int je, long int,
                                          long int, long int k) {
  long int status = 0;
  long int i, ii, j, ja, ist, iss, dentt, dentsn, Cj, ka, nss;
  long int iSurf[MNST], iSite[NSURFSITES], si = 0, jsurfsolv;
  // Surf solvent surface type and site type
  double XVk, XSk[NSURFSITES], XSkC, xj, Mm, rIEPS, ISAT, thetaJ, q1theta,
      q2theta, thetaJC, XSs[NSURFSITES], GamC, GamJ, GamJC, alpF, qBet, bBet,
      cN, eF, GamS[NSURFSITES], qS[NSURFSITES],
      sjsurfsolv, thetaC, sj[NSURFSITES], XFTS_site[NSURFSITES][MNST];

  const BASE_PARAM *pa_p = base_param();

  // SACTS only apply for sorption phases without site balances [so far]
  if (pm.XF[k] <= pm.DSM) // No sorption phase retained by the IPM
    return status;
  if (pm.PHC[k] != PH_ADSSBEIL &&
      pm.XFA[k] <= pm.DSM) // no amount of sorbent remains
    return status;

  XVk = (pm.PHC[k] == PH_ADSSBEIL) ? pm.XF[k] : pm.XFA[k];
  Mm = (XVk > pm.DSM) ? (pm.FWGTS[k] / XVk)
                      : 1.0;  // molar mass of the sorbent as a whole
  ka = k - (pm.FIs - pm.FIa); // index for sorption arrays only
  // Initialization of work array: D[NSURFSITES][MNST]
  for (i = 0; i < MNST; i++) // SCM Modernization: loop over MNST surf domains
  {
    iSurf[i] = -1;
    for (ii = 0; ii < NSURFSITES; ii++) { // SCM Modernization: site types
      pm.D[ii][i] = 0.0;      // matrix for sites totals in surface domains
      XFTS_site[ii][i] = 0.0; // matrix for surf species totals on site types
      iSite[ii] = -1;         // index for site type
      sj[ii] = 0.0;           // moles of sites occupied on this site type
    }
    if (ka >= 0 && ka < pm.FIa && pm.XFTS)
      pm.XFTS[ka][i] = 0.0; // matrix for surf species totals in surface domains
  }
  // Extraction of site indices for the neutral >OH group
  for (j = jb; j < je; j++) {
    ja = j - (pm.Ls - pm.Lads);    // surf species index among sorption phases
    if (pm.SATT[ja] == SAT_SOLV) { // surface "water" OH group
      ist = pm.SATX[ja][XL_ST];    // surface domain
      if (ist < 0 || ist >= MNST)
        ist = 0;
      iSurf[ist] = j; // W-03: store global DC index j (pm.X[j] indexed below)
      for (iss = 0; iss < NSURFSITES; iss++)
        if (pm.XSMD[ja][iss] > 0) // num bonds to site type
          iSite[iss] = j;
    }
    if (pm.DCC[j] == DC_SUR_CARRIER || pm.DCC[j] == DC_SUR_MINAL ||
        pm.DCC[j] == DC_PEL_CARRIER || pm.SATT[ja] == SAT_SOLV)
      continue;
    // Counting current surfaces and sites totals
    // Get ist (index of surface type)
    ist = pm.SATX[ja][XL_ST];   // / MSPN;
    if (ist < 0 || ist >= MNST) // SCM Modernization: surf type index
      ist = 0;                  // zero surface type, actually error condition
    bool has_xsmd_binding = false;
    if (pm.XSMD) {
      for (iss = 0; iss < NSURFSITES; iss++) {
        if (pm.XSMD[ja][iss] > 0) {
          has_xsmd_binding = true;
          break;
        }
      }
    }
    for (iss = 0; iss < NSURFSITES; iss++) {
      if ((long)pm.Nfsp[ka][iss][FSIT_S_SURTYPE] != ist)
        continue;
      const bool site_has_density =
          pm.Nfsp[ka][iss][FSIT_S_DENSITY] > 0.0 ||
          (pm.MASDJ && pm.MASDJ[ja][PI_DEN] > 0.0);
      if (has_xsmd_binding) {
        if (pm.XSMD[ja][iss] > 0 && site_has_density) {
          // SCM Modernization: D[NSURFSITES][MNST]
          pm.D[iss][ist] += pm.X[j] * pm.XSMD[ja][iss]; // adding to site totals
          XFTS_site[iss][ist] +=
              pm.X[j]; // adding to species moles totals on site
        }
      } else {
        if (iss == pm.SATX[ja][XL_SI] && site_has_density) {
          pm.D[iss][ist] += pm.X[j];
          XFTS_site[iss][ist] += pm.X[j];
        }
      }
    }
    if (ka >= 0 && ka < pm.FIa && pm.XFTS)
      pm.XFTS[ka][ist] +=
          pm.X[j]; // adding to species moles totals on surface type ist
  }
  std::vector<double> raw_gam(pm.Lads > 0 ? pm.Lads : 1, 0.0);
  std::vector<double> gain_vec(pm.Lads > 0 ? pm.Lads : 1, 0.0);
  std::vector<char> active_mask(pm.Lads > 0 ? pm.Lads : 1, 0);
  for (j = jb; j < je; j++) { // Main loop for DCs - surface complexes
    double sact_gain = 0.0;
    if (pm.X[j] < std::min(pm.DcMinM, pm.lowPosNum))
      continue; // This surface DC has been killed by GEM IPM
                //        OSAT = pm.lnGmo[j]; // added 6.07.01 by KDA
    ja = j - (pm.Ls - pm.Lads); // Assuming that sorption phase(s) are the last
    // one(s) in the list of phases-solutions
    rIEPS = pa_p->IEPS; // default 1e-3 (for old SAT - 1e-9)
                        //        dent = 1;  // default - monodentate
    switch (pm.DCC[j])  // code of species class
    {
    default: // pm.lnGam[j] = 0.0;  not a surface species
      continue;
    case DC_IESC_A:
    case DC_IEWC_B:
    case DC_SCM_SPECIES:
    case DC_SUR_GROUP:            // surface group
    case DC_SUR_COMPLEX:          // surface complex
    case DC_SUR_IPAIR:            // surface ion pair
    case DC_SUR_SPECIES:          // surface species
      ist = pm.SATX[ja][XL_ST];   // Get ist (index of surface type)
      if (ist < 0 || ist >= MNST) // SCM Modernization: MNST
        ist = 0;                  // zero surface type, actually error condition
      // Get nss (number of different site types bound to this SC)
      nss = pm.SATX[ja][XL_SI];
      /// link indexes to surface type [XL_ST]; sorbent em [XL_EM]; number of
      /// different site types [XL_SI] and index of farthest EIL plane [XL_SP]
      // Cj - index of carrier endmember (-1 - whole sorbent)
      Cj = pm.SATX[ja][XL_EM];
      if (Cj < 0) { // Assigned to the whole sorbent
        XVk = (pm.PHC[k] == PH_ADSSBEIL) ? pm.XF[k]
                                         : pm.XFA[k]; // Amount of sorbent
        Mm = (XVk > pm.DSM) ? (pm.FWGTS[k] / XVk)
                            : 1.0; // molar mass of the sorbent as a whole
      } else { // Assigned to one of the sorbent end-members: TBD, does not work
        XVk = pm.X[Cj];
        if (XVk < pm.ScMinM) // pm.DSM*0.1 )
          continue;          // This end-member is zeroed off by IPM
        double xfak = (pm.PHC[k] == PH_ADSSBEIL) ? pm.XF[k] : pm.XFA[k];
        Mm = (xfak > pm.DSM) ? (pm.MM[Cj] * XVk / xfak)
                             : pm.MM[Cj]; // mol.mass (fracional?)
      }
      xj = pm.X[j]; // Current moles of this surface species
      for (iss = 0; iss < NSURFSITES; iss++) {
        sj[iss] =
            xj * pm.XSMD[ja][iss]; // moles of sites under this surface species
        XSk[iss] =
            XFTS_site[iss]
                     [ist]; // Total moles of sorbates on site & surface type
        XSs[iss] =
            pm.D[iss][ist]; // Total moles of occupied sites on site & surf type
        GamS[iss] = pm.Nfsp[ka][iss][FSIT_S_DENSITY];
        qS[iss] = pm.Nfsp[ka][iss][FSIT_S_CAPACITY];
      }
      // Extracting of SACT isotherm parameters
      if (pm.MASDJ) {
        dentt = denticity_total(ja); // total denticity of this surf species
        dentsn = denticity_num_site_types(ja); // Number of site types to bind
        GamC = pm.MASDJ[ja][PI_DEN]; // Complete coverage density (individual,
                                     // or as set for the whole surf type)
        alpF = pm.MASDJ[ja][PI_P1];  // Frumkin lateral interaction energy alpha
        qBet = cN =
            pm.MASDJ[ja][PI_P2];    // q parameter (QCA/BET) or cN in Pivovarov
        bBet = pm.MASDJ[ja][PI_P3]; // Parameter b in BET or S in Pivovarov
      } else {
        cN = 0.0;
        alpF = 1.0;
        qBet = 0.0;
        bBet = 0.0;
        dentt = 1; // bet = 1.0;
        dentsn = 1;
        GamC = pa_p->DNS; // default surface capacity 20 mkmol/m2 (12.044 1/nm2)
      }
      double f_area_st =
          pm.MASDT[ka][ist][MSDT_FSUTSA]; // area fraction of this surface type
      const double area_factor = XVk * Mm * f_area_st * pm.Aalp[k];
      if (f_area_st < 1e-6 || !std::isfinite(area_factor) ||
          area_factor <= 1e-30)
        continue; // potentially severe error - null area fraction or surface area
      // double GamJ = xj / XVk / Mm / f_area_st * 1e6 / pm.Aalp[k] / 1.66054;
      //  this species surface density, 1/nm2
      GamJ = xj * 1e6 / area_factor / 1.66054;
      // pm.SCMC[ka][ist][SCMC_EILM_CODE];
      char ST_SACT_CODE =
          pm.SCMC[ka][ist]
                 [SCMC_SACT_CODE]; // Overall SACT model code for surface type
      char SS_SACT_CODE =
          pm.SATT[ja]; // Individual SACT model code for surface species

      auto clear_sact_terms = [&](long int jj_dc, long int jj_ads) {
        pm.lnGam[jj_dc] = 0.0;
        pm.lnSACT[jj_dc] = 0.0;
        pm.lnGammF[jj_dc] = 0.0;
        pm.lnSAC[jj_ads][0] = 0.0;
        pm.lnSAC[jj_ads][1] = 0.0;
        pm.lnSAC[jj_ads][2] = 0.0;
        sact_gain = 0.0;
      };
      auto resolve_site_index = [&](long int jj_ads) {
        long int idx = (pm.SATX[jj_ads][XL_SI] >= 0 &&
                        pm.SATX[jj_ads][XL_SI] < NSURFSITES)
                           ? pm.SATX[jj_ads][XL_SI]
                           : 0;
        if (pm.XSMD) {
          for (int s_idx = 0; s_idx < NSURFSITES; s_idx++) {
            if (pm.XSMD[jj_ads][s_idx] > 0) {
              idx = s_idx;
              break;
            }
          }
        }
        return idx;
      };
      auto resolve_gam_c = [&](double primary, double fallback,
                               const char *isotherm_name) -> double {
        if (std::isfinite(primary) && primary > 1e-15)
          return primary;
        if (std::isfinite(fallback) && fallback > 1e-15) {
          if (pm.IT == 0) {
            ipm_logger->warn(
                "{}: missing/zero primary site density GamC={}; using fallback "
                "density={} (IT={} ka={} ist={} j={})",
                isotherm_name, primary, fallback, pm.IT, ka, ist, j);
          } else {
            ipm_logger->debug(
                "{}: missing/zero primary site density GamC={}; using fallback "
                "density={} (IT={} ka={} ist={} j={})",
                isotherm_name, primary, fallback, pm.IT, ka, ist, j);
          }
          return fallback;
        }
        if (pm.IT == 0) {
          ipm_logger->warn(
              "{}: zero or non-finite GamC={} (fallback={}); skipping SACT to "
              "prevent NaN (IT={} ka={} ist={} j={})",
              isotherm_name, primary, fallback, pm.IT, ka, ist, j);
        } else {
          ipm_logger->debug(
              "{}: zero or non-finite GamC={} (fallback={}); skipping SACT to "
              "prevent NaN (IT={} ka={} ist={} j={})",
              isotherm_name, primary, fallback, pm.IT, ka, ist, j);
        }
        return 0.0;
      };
      const double masdj_den = pm.MASDJ ? pm.MASDJ[ja][PI_DEN] : 0.0;

      switch (SS_SACT_CODE) // individual SACT model code for surface species
      {
      case SAT_NCOMP:
      case SACT_LAN_NCOMP: // Non-competitive individual monodentate Langmuir
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_LAN_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} k= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, pa_p->DNS, "SACT_LAN_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        sact_gain = std::max(0.0, thetaJ) / std::max(q2theta, 1e-6);
        // truncation for linear part of isotherm is not needed in this form
        pm.lnGam[j] = ISAT;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = 0;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = 0;
        break;

      case SACT_LAN_COMP: // Competitive monodentate Langmuir on a single
                          // site type
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_LAN_COMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} ka= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially error?
        }
        if (ST_SACT_CODE != SACT_LAN_COMP) {
          ipm_logger->debug("SACT_LAN_COMP Warning: ST_SACT_CODE={} must be "
                            "SACT_LAN_COMP. IT={} ka= {} ist= {}",
                            ST_SACT_CODE, pm.IT, ka, ist);
          // break; // potentially error?
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = pm.X[jsurfsolv];
        else
          sjsurfsolv = 0.0; // this controls non-competition of surf solvent
        si = resolve_site_index(ja);
        GamJC = (XSk[si] - sjsurfsolv) * 1e6 / area_factor / 1.66054;
        // Sum density of all competing surface species instead of GamJ
        // correct by subtracting =SOH surface solvent?
        thetaC = 1.0;
        GamC = resolve_gam_c(GamS[si], masdj_den, "SACT_LAN_COMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        // May be needed to make this optional
        thetaJC = GamJC / GamC; // sum of surf species coverage fraction
        q2theta = update_q2_theta(thetaJC);
        // truncated difference of species sum coverage fraction and
        // complete coverage fraction
        ISAT = log(thetaC) - log(q2theta);
        sact_gain = std::max(0.0, thetaJC) / std::max(q2theta, 1e-6);
        // SACT Langmuir competitive ratio (in ln scale)
        pm.lnGam[j] = ISAT;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = 0;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = 0;
        break;

      case SACT_LMDX_COMP: // 'M' simple mixed-denticity Langmuir isotherm
                           // (mobile rotating species, as in site-balance
                           // SC models)
        if (dentsn != 1) {
          ipm_logger->debug("SACT_LMDX_COMP Warning: dentsn={} must be 1. "
                            "IT={} ka= {} ist= {}",
                            dentsn, pm.IT, ka, ist);
          // break; // potentially error?  so far for one site type only, but
          // different surf species denticity Should also ST_SACT_CODE be
          // checked here? (for whole surftype?)
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = pm.X[jsurfsolv];
        else
          sjsurfsolv = 0.0; // this controls non-competition of surf solvent
        si = resolve_site_index(ja);
        GamJC = (XSs[si] - sjsurfsolv) * 1e6 / area_factor / 1.66054;
        // Sum covered sites of all competing surface species of various
        // denticity instead of GamJ. XSs[si] accounts for sites consumption by
        // mobile and rotating surface species of different denticity
        thetaC = 1.0;
        GamC = resolve_gam_c(GamS[si], masdj_den, "SACT_LMDX_COMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJC = GamJC / GamC; // sum of surf sites coverage fraction
        q2theta = update_q2_theta(thetaJC);
        // truncated difference of sites sum coverage fraction and
        // complete site type coverage fraction
        ISAT = log(thetaC) - log(q2theta);
        sact_gain = std::max(0.0, thetaJC) / std::max(q2theta, 1e-6);
        // SACT Langmuir competitive ratio (in ln scale)
        pm.lnGam[j] = ISAT;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = 0;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = 0;
        break;

      // Non-competitive QCA-L for 1 to 4 dentate species
      case SACT_QCA4_NCOMP: // dentt = 4;     // code '4'
      case SACT_QCA3_NCOMP: // dentt = 3;     // code '3'
      case SACT_QCA2_NCOMP: // dentt = 2;     // code '2'
      case SACT_QCA1_NCOMP: // dentt = 1;     // code '1'
      case SACT_QCA_NCOMP:  // QCA isotherm for immobilized surf species
        if (dentt <= 0) {
          // W-09: fallback to code digit when XSMD denticity sum is 0
          long int code_digit = 1;
          if (SS_SACT_CODE == SACT_QCA4_NCOMP)
            code_digit = 4;
          else if (SS_SACT_CODE == SACT_QCA3_NCOMP)
            code_digit = 3;
          else if (SS_SACT_CODE == SACT_QCA2_NCOMP)
            code_digit = 2;
          dentt = std::max(1L, code_digit);
        }
        if (dentsn != 1) {
          ipm_logger->debug("SACT_QCA_NCOMP Error: dentsn={} must "
                            "be 1. IT={} ka= {} ist= {}",
                            dentsn, pm.IT, ka, ist);
          // break; // potentially error? // so far only one site type used
        }
        si = resolve_site_index(ja);
        GamJ = xj * 1e6 / area_factor / 1.66054;
        thetaC = 1.0;
        GamC = resolve_gam_c(GamC, GamS[si], "SACT_QCA_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        q2theta = update_q2_theta(thetaJ, thetaC, dentt);
        q1theta = update_q2_theta(thetaJ, thetaC, 1);
        // truncated difference of species sum site coverage fraction and
        // complete coverage fraction
        ISAT = (dentt - 1.0) * log(q1theta) - dentt * log(q2theta);
        sact_gain = std::max(0.0, dentt * thetaJ) / std::max(q2theta, 1e-6);
        // This is QCA SACT for immobile surface species for dentt 1 to 4
        // At dentt = 1 it is Langmuir non - competitive SACT
        pm.lnGam[j] = ISAT;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = 0;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = 0;
        break;

      case SACT_FFG_COMP: // Competitive Frumkin (FFG) isotherm
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_FFG_COMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} ka= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially error?
          // Should also ST_SACT_CODE be checked here? (for whole surftype?)
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = pm.X[jsurfsolv];
        else
          sjsurfsolv = 0.0; // this controls non-competition of surf solvent
        si = resolve_site_index(ja);
        GamJ = xj * 1e6 / area_factor / 1.66054;
        GamJC = (XSk[si] - sjsurfsolv) * 1e6 / area_factor / 1.66054;
        // Sum density of all competing surface species instead of GamJ
        // correct by subtracting =SOH surface solvent?
        thetaC = 1.0;
        GamC = resolve_gam_c(GamS[si], masdj_den, "SACT_FFG_COMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        // May be needed to make this optional (use that from MASDJ)
        thetaJ = GamJ / GamC;   // surf species site coverage fraction
        thetaJC = GamJC / GamC; // sum of surf species coverage fraction
        q2theta = update_q2_theta(thetaJC);
        ISAT = log(thetaC) - log(q2theta);
        sact_gain = std::max(0.0, thetaJC) / std::max(q2theta, 1e-6);
        // Calculation of the Frumkin exponential term
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else { // W-05: intensive coverage fraction thetaJ without extensive xj
          eF = -cN * alpF * thetaJ; // Fi = Fi'/(kT) Bockris p.938
        }
        pm.lnGam[j] = ISAT + eF;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = eF;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = eF;
        break;

      case SACT_FFG_NCOMP: // Non-Competitive FFG (Frumkin) isotherm
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_FFG_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} ka= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, pa_p->DNS, "SACT_FFG_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        sact_gain = std::max(0.0, thetaJ) / std::max(q2theta, 1e-6);
        // SACT Langmuir competitive ratio (in ln scale)
        // Calculation of FFG exponential term (competitive)
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else { // changed from cN to -cN on 16.09.2005 by KD
          eF = -cN * alpF * thetaJ; // Fi = Fi'/(kT) Bockris p.938
        }
        pm.lnGam[j] = ISAT + eF;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = eF;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = eF;
        break;

      case SACT_PIV_NCOMP: // (Non)competitive Pivovarov isotherm
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_PIV_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} ka= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, pa_p->DNS, "SACT_PIV_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        sact_gain = std::max(0.0, thetaJ) / std::max(q2theta, 1e-6);
        // SACT Langmuir competitive ratio (in ln scale)
        // ISAT = log(xj0) + log(q1) * (dentt - 1) - log(q2) * dentt;
        // Calculation of the Frumkin exponential term
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else {
          // Calculation of the Pivovarov 98 exponential correction term
          //          double pivovar = xj0 / (xj0 + xj * (cN - 1));
          const double piv_den = GamC + GamJ * (cN - 1);
          double pivovar = (std::fabs(piv_den) > 1e-15) ? (GamC / piv_den) : 1.0;
          eF = cN * alpF * thetaJ * pivovar;
        }
        pm.lnGam[j] = ISAT + eF;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = eF;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = eF;
        break;

      case SACT_VIR_NCOMP: // Non-Competitive virial isotherm
        if (dentt != 1 || dentsn != 1) {
          ipm_logger->debug(
              "SACT_VIR_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. IT={} ka= {} ist= {}",
              dentt, dentsn, pm.IT, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, pa_p->DNS, "SACT_VIR_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        ISAT = 0.0;
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else { // changed from cN to -cN on 16.09.2005 by KD
          eF = -cN * alpF * thetaJ; // Fi = Fi'/(kT) Bockris p.938
        }
        pm.lnGam[j] = ISAT + eF;
        pm.lnSACT[j] = ISAT;
        pm.lnGammF[j] = eF;
        pm.lnSAC[ja][0] = ISAT;
        pm.lnSAC[ja][1] = ISAT;
        pm.lnSAC[ja][2] = eF;
        break;

      case SACT_FREU_NCOMP: // Non-competitive Freundlich isotherm TBD
        pm.lnGam[j] = 0.0;
        pm.lnSACT[j] = 0.0;
        pm.lnGammF[j] = 0.0;
        pm.lnSAC[ja][0] = 0.0;
        pm.lnSAC[ja][1] = 0.0;
        pm.lnSAC[ja][2] = 0.0;
        // sj[si]       // moles of sites under this surface species
        // XSk[si]  // Total moles of sorbates on site types
        // XSs[si]  // Total moles of occupied sites on site types
        // GamS[si] // FSIT_S_DENSITY site density parameters GammaC
        break;

      case SACT_BET_NCOMP: // Non-competitive BET for surface precipitation TBD
        ISAT = 0.0;
        eF = 0.0;
        // To be completed
        //
        //
        pm.lnGam[j] = 0.0;
        pm.lnSACT[j] = 0.0;
        pm.lnGammF[j] = 0.0;
        pm.lnSAC[ja][0] = 0.0;
        pm.lnSAC[ja][1] = 0.0;
        pm.lnSAC[ja][2] = 0.0;
        break;
        // TBD: cases for surface type isotherms with species bound to different
        // site
        // types
      case SACT_INDEF: // No SACT calculation whatsoever
        pm.lnGam[j] = 0.0;
        pm.lnSACT[j] = 0.0;
        pm.lnGammF[j] = 0.0;
        pm.lnSAC[ja][0] = 0.0;
        pm.lnSAC[ja][1] = 0.0;
        pm.lnSAC[ja][2] = 0.0;
        break;
      case SAT_SOLV: // Neutral surface site (e.g. >O0.5H@ group)
                     // applies to the whole surface type!  TBD
        /*      XSs = 0.0;   // calc total moles on all sites on surface type
              for (i = 0; i < MNST; i++)
                XSs += pm.D[i][ist];
              XSkC = XSs / XVk / Mm * 1e6 // total non-solvent surf.species
                     / pm.MASDT[ka][ist][MSDT_FSUTSA] / pm.Aalp[k] /
                     1.66054; // per nm2
              XS0 = fabs(pm.MASDJ[ja][PI_DEN]);
              SATst = pa_p->DNS * 1.66054 * pm.Aalp[k] / XS0;
              XS0 = XS0 / pm.Aalp[k] / 1.66054;
              if (pa_p->PC <= 2)
                rIEPS = pa_p->IEPS * XS0; // relative IEPS
              if (XSkC < 0.0)
                XSkC = 0.0;
              if (XSkC >= XS0) // Limits
                XSkC = XS0 - 2.0 * rIEPS;
              q1 = XS0 - XSkC;
              if ((pa_p->PC == 3 && !pm.W1) || pa_p->PC != 3) {
                q2 = rIEPS * XS0;
                if (q1 > q2)
                  q2 = q1;
              } else {
                q2 = q1;
                if (q2 <= 1e-22)
                  q2 = 1e-22;
              }
              ISAT = log(XS0) - log(q2);
              pm.lnGam[j] = ISAT + log(SATst);
              pm.lnSAC[ja][0] = ISAT;
              pm.lnSAC[ja][1] = log(SATst);
              */
        pm.lnGam[j] = 0.0;
        pm.lnSACT[j] = 0.0;
        pm.lnGammF[j] = 0.0;
        pm.lnSAC[ja][0] = 0.0;
        pm.lnSAC[ja][1] = 0.0;
        pm.lnSAC[ja][2] = 0.0;
        break;
      default:
        pm.lnGam[j] = 0.0;
        pm.lnSACT[j] = 0.0;
        pm.lnGammF[j] = 0.0;
        pm.lnSAC[ja][0] = 0.0;
        pm.lnSAC[ja][1] = 0.0;
        pm.lnSAC[ja][2] = 0.0;
        break;
      }
    }

    if (pm.PHC[k] != PH_ADSSBEIL && pm.Lads > 0 && ja >= 0 && ja < pm.Lads) {
      if (!std::isfinite(pm.lnGam[j])) {
        ipm_logger->warn(
            "SurfaceActivityCoeff: resetting non-finite lnGam={} at j={} IT={}",
            pm.lnGam[j], j, pm.IT);
        pm.lnGam[j] = 0.0;
        sact_gain = 0.0;
      }
      if (!std::isfinite(sact_gain))
        sact_gain = 0.0;
      raw_gam[static_cast<size_t>(ja)] = pm.lnGam[j];
      gain_vec[static_cast<size_t>(ja)] = sact_gain;
      active_mask[static_cast<size_t>(ja)] = 1;
    }
  } // j

  if (pm.PHC[k] != PH_ADSSBEIL && pm.Lads > 0 && pm.FitVar[4] >= 0.0 &&
      SmoothingFactor() >= 0.999) {
    auto &st = sact_relax_state;
    if (st.sp.size() != static_cast<size_t>(pm.Lads)) {
      st.sp.assign(static_cast<size_t>(pm.Lads), {});
      st.phases.assign(static_cast<size_t>(pm.FIs), {});
      st.last_it = -999;
      st.max_lag = 0.0;
    } else if (st.phases.size() != static_cast<size_t>(pm.FIs)) {
      st.phases.assign(static_cast<size_t>(pm.FIs), {});
    }
    if (st.last_it != pm.IT) {
      st.last_it = pm.IT;
      st.max_lag = 0.0;
    }
    double s_zz = 0.0, num_bb = 0.0, den_bb = 0.0, dot_rr = 0.0;
    double r_norm2 = 0.0, max_gain = 0.0;
    bool any_active = false, all_init = true, all_has_prev = true;
    for (long int jj = jb; jj < je; ++jj) {
      const long int jj_a = jj - (pm.Ls - pm.Lads);
      if (jj_a < 0 || jj_a >= pm.Lads ||
          !active_mask[static_cast<size_t>(jj_a)])
        continue;
      if (!std::isfinite(raw_gam[static_cast<size_t>(jj_a)])) {
        raw_gam[static_cast<size_t>(jj_a)] = 0.0;
        pm.lnGam[jj] = 0.0;
      }
      any_active = true;
      max_gain = std::max(max_gain, gain_vec[static_cast<size_t>(jj_a)]);
      auto &ss = st.sp[static_cast<size_t>(jj_a)];
      if (!ss.init)
        all_init = false;
      if (!ss.has_prev)
        all_has_prev = false;
      if (ss.init) {
        const double res = raw_gam[static_cast<size_t>(jj_a)] - ss.used;
        r_norm2 += res * res;
        st.max_lag = std::max(st.max_lag, std::fabs(res));
        if (ss.has_prev) {
          const double dgam = ss.used - ss.prev_used;
          const double dr = res - ss.prev_res;
          s_zz += dgam * dgam;
          num_bb += dgam * dr;
          den_bb += dr * dr;
          dot_rr += res * ss.prev_res;
        }
      }
    }
    if (any_active) {
      auto &ph = st.phases[static_cast<size_t>(k)];
      // Unlock full Newton/secant steps smoothly as residual enters the basin.
      const double cap_hi =
          (r_norm2 <= 1.0e-2) ? 1.0 : ((r_norm2 <= 0.25) ? 0.75 : 0.5);
      const double w_jac_cap = std::clamp(1.2 / (1.0 + max_gain), 0.004, cap_hi);
      double r_hist_max = 0.0;
      for (int hi = 0; hi < ph.r_hist_len; ++hi)
        r_hist_max = std::max(r_hist_max, ph.r_hist[hi]);
      double omega_k = 0.1;
      for (long int jj = jb; jj < je; ++jj) {
        const long int jj_a = jj - (pm.Ls - pm.Lads);
        if (jj_a >= 0 && jj_a < pm.Lads &&
            active_mask[static_cast<size_t>(jj_a)]) {
          omega_k = st.sp[static_cast<size_t>(jj_a)].omega;
          break;
        }
      }
      if (!all_init) {
        omega_k = w_jac_cap;
        ph.r_hist = {0.0, 0.0, 0.0, 0.0, 0.0};
        ph.r_hist_len = 0;
        ph.r_hist_pos = 0;
      } else if (all_has_prev && den_bb > 1e-22) {
        if (num_bb < -1.0e-22 && s_zz > 1.0e-22) {
          const double w_bb2 = -num_bb / den_bb;
          const double w_bb1 = -s_zz / num_bb;
          const double tau = (num_bb * num_bb) / (s_zz * den_bb);
          const double w_abb = (tau < 0.8) ? w_bb2 : w_bb1;
          omega_k = std::clamp(w_abb, 0.004, w_jac_cap);
        } else if (dot_rr < 0.0 &&
                   (ph.r_hist_len == 0 || r_norm2 > 1.05 * r_hist_max)) {
          omega_k = std::max(0.004, std::min(w_jac_cap, omega_k * 0.5));
        } else if (dot_rr >= 0.0) {
          omega_k = std::min(w_jac_cap, omega_k * 1.2);
        }
      } else {
        omega_k = std::min(omega_k, w_jac_cap);
      }
      if (all_init) {
        ph.r_hist[ph.r_hist_pos] = r_norm2;
        ph.r_hist_pos = (ph.r_hist_pos + 1) % 5;
        if (ph.r_hist_len < 5)
          ph.r_hist_len++;
      }
      double max_step = 0.0;
      for (long int jj = jb; jj < je; ++jj) {
        const long int jj_a = jj - (pm.Ls - pm.Lads);
        if (jj_a < 0 || jj_a >= pm.Lads ||
            !active_mask[static_cast<size_t>(jj_a)])
          continue;
        const auto &ss = st.sp[static_cast<size_t>(jj_a)];
        const double base = ss.init ? ss.used : 0.0;
        const double res = raw_gam[static_cast<size_t>(jj_a)] - base;
        max_step = std::max(max_step, std::fabs(omega_k * res));
      }
      const double step_lim = (!all_init) ? 3.5 : 0.5;
      const double scale = (max_step > step_lim) ? (step_lim / max_step) : 1.0;
      for (long int jj = jb; jj < je; ++jj) {
        const long int jj_a = jj - (pm.Ls - pm.Lads);
        if (jj_a < 0 || jj_a >= pm.Lads ||
            !active_mask[static_cast<size_t>(jj_a)])
          continue;
        auto &ss = st.sp[static_cast<size_t>(jj_a)];
        if (!ss.init) {
          // Warm-initialize SACT lnGam from clamped raw_gam rather than 0.0
          // to avoid large IT=0..1 chemical potential transients on SCMs.
          const double init_g =
              std::clamp(raw_gam[static_cast<size_t>(jj_a)], -10.0, 12.0);
          const double lag0 =
              std::fabs(raw_gam[static_cast<size_t>(jj_a)] - init_g);
          st.max_lag = std::max(st.max_lag, lag0);
          ss.prev_used = init_g;
          ss.prev_res = 0.0;
          ss.has_prev = false;
          ss.init = true;
          ss.omega = omega_k;
          ss.used = init_g;
        } else {
          const double base = ss.used;
          const double res = raw_gam[static_cast<size_t>(jj_a)] - base;
          ss.prev_used = base;
          ss.prev_res = res;
          ss.has_prev = true;
          ss.omega = omega_k;
          ss.used = base + scale * omega_k * res;
        }
        pm.lnGam[jj] = ss.used;
      }
    }
  }
  return status;
}

// Total denticity of surface species (binding to one or more site types)
long int TMultiBase::denticity_total(long int j) {
  long int i, dent_total = 0; //, dent_types = 0;
  for (i = 0; i < NSURFSITES; i++) {
    //   if (pm.XSMD[j][i] > 0)
    //     dentypes++;
    dent_total += pm.XSMD[j][i];
  }
  return dent_total;
}

// Number of different site types binding to this surface species
long int TMultiBase::denticity_num_site_types(long int j) {
  long int i, dent_types = 0; // , dent_total = 0;
  for (i = 0; i < NSURFSITES; i++) {
    if (pm.XSMD[j][i] > 0)
      dent_types++;
    //    dent_total += pm.XSMD[j][i];
  }
  return dent_types;
}

// Evaluating q2 difference used in SACT isotherms
// GamJS - surface density the surface species in 1/nm2 (GamJ)
// GamC - total site density or total surface density in 1/nm2 (GamC)
double TMultiBase::update_q2_gamma(double GamJS, double GamC,
                                   long int denticity) {
  if (!std::isfinite(GamC) || GamC <= 0.0)
    return 1.0;
  double delta = (denticity > 0) ? (double)denticity : 1.0;
  const BASE_PARAM *pa_p = base_param();
  double rIEPS = pa_p->IEPS * GamC; // relative IEPS
  if (rIEPS <= 0.0 || rIEPS > 0.05 * GamC)
    rIEPS = 1e-3 * GamC;
  if (!std::isfinite(GamJS) || GamJS < 0.0)
    GamJS = 0.0;
  double u = GamJS * delta;
  double Gam_lim = GamC - rIEPS;
  double q2;
  if (u > Gam_lim) {
    // SACT barrier regularization to enforce physical site capacity in IPM
    double excess = u - Gam_lim;
    double eps = rIEPS;
    double ratio = excess / eps;
    q2 = eps / (1.0 + ratio + 0.5 * ratio * ratio);
    if (q2 < 1e-12)
      q2 = 1e-12;
  } else {
    q2 = GamC - u;
  }
  return q2; // truncated difference of species and total coverage in 1/nm2
}

// Evaluating q2theta difference used in SACT isotherms of Langmuir type
// thetaS - coverage fraction by surface species or their sum (competition);
// thetaC - complete total surface coverage parameter (default 1)
// denticity - denticity of surface species (binding to one site type, default
// 1)
double TMultiBase::update_q2_theta(double thetaS, double thetaC,
                                   long int denticity) {
  if (!std::isfinite(thetaC) || thetaC <= 0.0)
    return 1.0;
  double delta = (denticity > 0) ? (double)denticity : 1.0;
  const BASE_PARAM *pa_p = base_param();
  double tIEPS = pa_p->IEPS * thetaC; // relative IEPS for theta
  if (tIEPS <= 0.0 || tIEPS > 0.05 * thetaC)
    tIEPS = 1e-3 * thetaC;
  if (!std::isfinite(thetaS) || thetaS < 0.0)
    thetaS = 0.0;
  double u = thetaS * delta;
  double theta_lim = thetaC - tIEPS;
  double q2t;
  if (u > theta_lim) {
    // SACT 'C' barrier regularization to enforce physical site capacity in IPM
    double excess = u - theta_lim;
    double eps = tIEPS;
    double ratio = excess / eps;
    q2t = eps / (1.0 + ratio + 0.5 * ratio * ratio);
    if (q2t < 1e-12)
      q2t = 1e-12;
  } else {
    q2t = thetaC - u;
  }
  return q2t; // truncated difference of thetaC and thetaJ
}
//--------------------- End of ipm_chemical2.cpp ---------------------------
