//-------------------------------------------------------------------
// $Id: s_activity2.cpp 845 2013-06-20 15:58:57Z kulik $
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

#include "node.h"

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating bulk stoichiometry of a multicomponent phase
//
void TActivity::phase_bcs(long int N, long int M, long int jb, double *A,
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
void TActivity::phase_bfc(long int k, long int jj) {
  long int ii, i, j;
  double Xx;

  if (act.PHC[k] == PH_AQUEL || act.PHC[k] == PH_GASMIX ||
      act.PHC[k] == PH_FLUID || act.PHC[k] == PH_PLASMA ||
      act.PHC[k] == PH_SIMELT || act.PHC[k] == PH_LIQUID)
    return;
  for (j = 0; j < act.L1[k]; j++) {
    Xx = act.X[j + jj];
    if (fabs(Xx) < 1e-12)
      continue;
    for (ii = arrL[j + jj]; ii < arrL[j + jj + 1]; ii++) {
      i = arrAN[ii];
      act.BFC[i] += act.A[i + (jj + j) * act.N] * Xx;
    }
  }
}

/// Returns mass of all solid phases in grams (from the BFC vector)
double TActivity::bfc_mass(void) {
  double TotalMass = 0.;
  for (long int i = 0; i < act.N; i++)
    TotalMass += act.BFC[i] * act.Awt[i];
  return TotalMass;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#define a(j, i) ((*(act.A + (i) + (j) * act.N)))
/// Calculation of dual chemical potentials, activities, and primal
/// concentrations for DCs (indexed jb to je) in a k-th phase.
// Input arrays X, XF, XFA,  input factors: Factor, MMC
//
void TActivity::CalculateConcentrationsInPhase(double X[], double XF[],
                                               double XFA[], double Factor,
                                               double MMC, double /*Dsur*/,
                                               long int jb, long int je,
                                               long int k) {
  long int j, i, ii;
  double Muj, /* DsurT=0.0,*/ SPmol, lnFmol = 4.016535;

  if (act.PHC[0] == PH_AQUEL) { // mole fraction to molality conversion
    if (!k)
      lnFmol = log(1000. / MMC); // aq species
    else
      lnFmol = log(H2O_mol_to_kg); // 4.016535; 	   // other species
  }

  for (j = jb; j < je;
       j++) { // loop over DC - with important bugfixes from 02.04.2003
    Muj = DC_DualChemicalPotential(act.U, act.A + j * act.N, act.NR, j);
    act.Fx[j] = Muj; // *pmp->RT; Fixed DK 12.03.2012

    //        if( X[j] <= act.lowPosNum )
    if (X[j] <= act.DcMinM) { // zeroing off
      act.Wx[j] = 0.0;
      //            act.VL[j] = log( lowPosNum );
      //            act.Y_w[j] = 0.0;
      act.lnGam[j] = 0.0;
      if (act.PHC[0] == PH_AQUEL)
        act.Y_m[j] = 0.0;
      switch (act.DCC[j]) // choice of expressions
      { // since 10.03.2008, changed the concept of DualTh activity
      case DC_SCP_CONDEN:
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
        break;
      case DC_AQ_ELECTRON:
      case DC_AQ_PROTON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j] + lnFmol);
        break;
      case DC_AQ_SOLVENT:
      case DC_AQ_SOLVCOM:
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
        break;
      case DC_GAS_COMP:
      case DC_GAS_H2O:
      case DC_GAS_CO2: // gases
      case DC_GAS_H2:
      case DC_GAS_N2:
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
        if (act.P > 1e-29)
          act.Y_la[j] += log10(act.P);
        break;
      case DC_SOL_IDEAL:
      case DC_SOL_MINOR:
      case DC_SOL_MAJOR:
      case DC_SOL_MINDEP:
      case DC_SOL_MAJDEP:
      case DC_SCM_SPECIES:
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
        break;
      case DC_SUR_GROUP:
        act.Y_la[j] =
            ln_to_lg * (Muj - act.G0[j]); // + lnFmol ); corr. 06.10.10 DK
        break;
      case DC_SUR_SPECIES:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      case DC_IESC_A:
      case DC_IEWC_B:
        act.Y_la[j] =
            ln_to_lg * (Muj - act.G0[j]); // + lnFmol ); corr. 06.10.10 DK
        break;
      case DC_PEL_CARRIER:
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER: // sorbent
        act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
        break;
      default:
        break; // error in DC class code
      }
      continue;
    }
    // calculation of the mole fraction
    if (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_POLYEL) {
      if (act.DCC[j] == DC_SUR_CARRIER || act.DCC[j] == DC_PEL_CARRIER ||
          act.DCC[j] == DC_SUR_MINAL) {
        if (XFA[k] > act.ScMinM)
          act.Wx[j] = X[j] / XFA[k];
        else
          act.Wx[j] = 0.0;
      } else {
        double X_surf = XF[k] - XFA[k];
        if (X_surf > act.ScMinM)
          act.Wx[j] = X[j] / X_surf;
        else
          act.Wx[j] = 0.0;
      }
    } else {
      act.Wx[j] = X[j] / XF[k];
    }
    //        if( X[j] > DcMinM )
    //            act.VL[j] = log( act.Wx[j] );     // this is used nowhere
    //            except in some scripts. Remove?
    //        else act.VL[j] = log( DcMinM );   // was lowPosNum
    act.Y_la[j] = 0.0;
    switch (act.DCC[j]) // choice of expressions
    {
    case DC_SCP_CONDEN:
      act.Wx[j] = 1;
      //            act.VL[j] = 0.0;
      if (act.LO) {                 //  bugfix DK 08.02.10
        act.Y_m[j] = X[j] * Factor; // molality
      }
      //            act.Y_w[j] = // mass % of the system
      //                          1e2 * X[j] * act.MM[j] / act.MBX;
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
      act.FVOL[k] += act.Vol[j] * X[j];
      break;
    case DC_AQ_ELECTRON:
      act.Y_m[j] = 0.0;
      act.Y_la[j] = 0.0 - act.pe;
      //            act.Y_w[j] = 0.0;
      break;
    case DC_AQ_PROTON: // in molal scale!
      act.pH = -ln_to_lg * (Muj - act.G0[j] + lnFmol);
      [[fallthrough]];
    case DC_AQ_SPECIES:
      act.IC += 0.5 * X[j] * Factor *
                (act.EZ[j] *
                 act.EZ[j]); // increment to effective molal ionic strength
                             // strength Ieff = 0.5*sum(c_i * z_i^2)
      act.Zeff +=
          X[j] * Factor * (act.EZ[j] * act.EZ[j] * act.EZ[j] * act.EZ[j]);
      //      Increment to sum(c_i * z_i^4) of effective mean-field valency
      //      z_eff = sqrt(sum(c_i * z_i^4) / sum(c_i * z_i^2))
      [[fallthrough]];
    case DC_AQ_SURCOMP:
      SPmol = X[j] * Factor; // molality
      //           act.IC += 0.5* SPmol *(act.EZ[j]*act.EZ[j]); // Bugfix
      //           DK 21.10.2011 'K' species don't count here!
      act.FVOL[k] += act.Vol[j] * X[j]; // fixed 04.02.03 KD
      act.Y_m[j] = SPmol;
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j] + lnFmol);
      act.Y_w[j] = 1e6 * X[j] * act.MM[j] / act.FWGT[k];
      if (act.DCC[j] !=
          DC_AQ_SURCOMP) { // Bugfix 21.10.2011  DK - excluding 'K' species from
                           //            total IC molality
                           //  Optimized for performance - calculation inline
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= act.NR)
            continue;
          act.IC_m[ii] += SPmol * a(j, ii); // total aqueous molality
          act.IC_wm[ii] += X[j] * a(j, ii); // total aqueous mass concentration
        }
      }
      break;
    case DC_AQ_SOLVENT: // mole fractions of solvent
    case DC_AQ_SOLVCOM:
      //            act.Y_m[j] = X[j]/XFA[k];  Replaced by DK 12.03.2012
      act.Y_m[j] = H2O_mol_to_kg;
      //            act.Y_w[j] = 1e3*X[j]*act.MM[j]/act.FWGT[k];
      act.FVOL[k] += act.Vol[j] * X[j];
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
      break;
    case DC_GAS_COMP:
    case DC_GAS_H2O:
    case DC_GAS_CO2: // gases
    case DC_GAS_H2:
    case DC_GAS_N2:
      act.FVOL[k] += act.Vol[j] * X[j];
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
      if (act.P > 1e-9)
        act.Y_la[j] += log10(act.P);
      break;
    case DC_SOL_IDEAL:
    case DC_SOL_MINOR: // solution end member
    case DC_SOL_MAJOR:
    case DC_SOL_MINDEP:
    case DC_SOL_MAJDEP:
    case DC_SCM_SPECIES:
      act.FVOL[k] += act.Vol[j] * X[j];
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]);
      if (act.LO) {                 //  bugfix DK 16.04.2012
        act.Y_m[j] = X[j] * Factor; // molality
        if (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_ADSSBEIL ||
            act.PHC[k] == PH_IONEX || act.PHC[k] == PH_ADSORPT) {
          for (i = arrL[j]; i < arrL[j + 1]; i++) {
            ii = arrAN[i];
            if (ii >= act.NR)
              continue;
            if (act.ICC[ii] == IC_ADDIT || act.ICC[ii] == IC_SSITE) {
              act.IC_m[ii] += act.Y_m[j] * a(j, ii);
              act.IC_wm[ii] += X[j] * a(j, ii);
            }
          }
        }
      }
      break;
    case DC_SUR_GROUP:            // adsorption:
      act.Y_m[j] = X[j] * Factor; // molality
                                  //            act.Y_w[j] =  // mg/g sorbent
      //                1e3 * X[j] * act.MM[j] / (MMC*XFA[k]);
      act.Y_la[j] = ln_to_lg * (Muj - act.G0[j]); // + lnFmol ); corr. 06.10.10
      act.FVOL[k] += act.Vol[j] * X[j];           // fixed 11.03.2008 KD
      if (act.LO && (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_ADSSBEIL ||
                     act.PHC[k] == PH_IONEX || act.PHC[k] == PH_ADSORPT)) {
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= act.NR)
            continue;
          if (act.ICC[ii] == IC_ADDIT || act.ICC[ii] == IC_SSITE) {
            act.IC_m[ii] += act.Y_m[j] * a(j, ii);
            act.IC_wm[ii] += X[j] * a(j, ii);
          }
        }
      }
      break;
    case DC_SUR_COMPLEX:
    case DC_SUR_IPAIR:
    case DC_SUR_SPECIES:
    case DC_IESC_A:
    case DC_IEWC_B:
      act.Y_m[j] = X[j] * Factor; // molality
      act.Y_w[j] =                // mg/g sorbent
          1e3 * X[j] * act.MM[j] / (MMC * act.XFA[k]);
      //           DsurT = MMC * act.Aalp[k] * pa->p.DNS*1.66054e-6;
      act.Y_la[j] =
          ln_to_lg *
          (Muj -
           act.G0[j]); // + lnFmol - act.GEX[j] + Dsur + DsurT/( 1.0+DsurT )
      act.FVOL[k] += act.Vol[j] * X[j]; // fixed 11.03.2008   KD
      if (act.LO && (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_ADSSBEIL ||
                     act.PHC[k] == PH_IONEX || act.PHC[k] == PH_ADSORPT)) {
        for (i = arrL[j]; i < arrL[j + 1]; i++) {
          ii = arrAN[i];
          if (ii >= act.NR)
            continue;
          if (act.ICC[ii] == IC_ADDIT || act.ICC[ii] == IC_SSITE) {
            act.IC_m[ii] += act.Y_m[j] * a(j, ii);
            act.IC_wm[ii] += X[j] * a(j, ii);
          }
        }
      }
      break;
    case DC_PEL_CARRIER:
    case DC_SUR_MINAL:
    case DC_SUR_CARRIER:          // sorbent
      act.Y_m[j] = X[j] * Factor; // molality
                                  //            act.Y_w[j] = 0.0;
      if (act.YF[0] >= act.DSM)
        //              act.Y_w[j] = // mg of sorbent per kg aq solution
        //                1e6 * X[j] * act.MM[j] / act.FWGT[0];
        act.Y_la[j] =
            ln_to_lg *
            (Muj - act.G0[j]); // - act.GEX[j] + Dsur - 1. + 1./(1.+Dsur) -
                               // DsurT + DsurT/(1+DsurT)
      act.FVOL[k] += act.Vol[j] * X[j];
      break;
    default:
      break; // error in DC class code
    };
  } // j
  if (act.PHC[k] == PH_AQUEL) {
    act.Zeff = (act.IC > 0.0 && act.Zeff > 0.0)
                   ? sqrt(act.Zeff / (2.0 * act.IC))
                   : 1.0;
  }
  // Effective aq valency z_eff = sqrt(sum(c_i * z_i^4) / sum(c_i * z_i^2))
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of derived values (concentrations etc.) on IPM iteration
///  from X,XF, and XFA vectors. Also calculates pH, pe, Eh
// This function has to be rewritten using new set of built-in
// chemical functions.
//
void TActivity::CalculateConcentrations(double X[], double XF[], double XFA[]) {
  long int k, ka, i, j, jj, jja, ist, ii;
  double Factor = 0.0, Dsur = 0.0, MMC = 0.0, VXc; //, YFk;

  //    if( act.Ls < 2 || !act.FIs )  Temporary disabled  09.03.2010 DK
  //        return;

  for (i = 0; i < act.N; i++)
    act.BFC[i] = 0.; // cleanup for phase_bfc() calculation

  for (j = 0; j < act.Ls; j++) {
    act.Wx[j] = 0.;
    //        act.VL[j] = 0.;
  }
  j = 0;
  VXc = 0.0;
  std::vector<bool> inAquel(act.NR, false);
  for (k = 0; k < act.FI; k++) { // cycle by phases
    i = j + act.L1[k];
    act.FWGT[k] = 0.0;
    if (k < act.FIs && act.FWGTS)
      act.FWGTS[k] = 0.0;
    act.FVOL[k] = 0.0;
    //   Dsur = 0.0;

    if (XF[k] > act.DSM && !(act.PHC[k] == PH_SORPTION && XFA[k] <= act.ScMinM))
      phase_bfc(k, j);

    if (k >= act.FIs || act.L1[k] == 1) { // this is a single- component phase
      act.Wx[j] = 1.0;                    // SD 04/05/2010
      if (XF[k] < act.DSM) {              // This phase to be zeroed off
        if (act.LO)
          act.Y_m[j] = 0.0;
        act.Wx[j] = 0.0;
        //                act.Y_w[j] = 0.0;
        act.Fx[j] =
            DC_DualChemicalPotential(act.U, act.A + j * act.N, act.NR, j);
        act.Y_la[j] = ln_to_lg * (act.Fx[j] - act.G0[j]); // -act.GEX[j]
        //                act.Fx[j] *= act.RT;     // el-chem potential
        goto NEXT_PHASE;
      }
      //            act.VL[j] = 0.0;
      if (act.LO && XFA[0] > 0)
        act.Y_m[j] = X[j] * 1000. / 18.01528 / XFA[0]; // molality
      //            act.Y_w[j] = // mass % in the system
      //                1e2 * X[j] * act.MM[j] / act.MBX;
      act.Fx[j] = DC_DualChemicalPotential(act.U, act.A + j * act.N, act.NR, j);
      act.Y_la[j] = ln_to_lg * (act.Fx[j] - act.G0[j]); // - act.GEX[j]
      //            act.Fx[j] *= act.RT;     // el-chem potential
      act.FWGT[k] += X[j] * act.MM[j];
      act.FVOL[k] += X[j] * act.Vol[j];
      goto NEXT_PHASE;
    }
    if (act.LO && !k) { // aqueous phase present
      act.IC = 0.;      // fix 20.06.13 DK
      act.Zeff = 0.;    // added 17.10.2026 DK
      for (ii = 0; ii < act.N; ii++) {
        act.IC_m[ii] = 0.0;
        act.IC_lm[ii] = 0.0;
        act.IC_wm[ii] = 0.0;
      }
    }
    if (XF[k] <= act.DSM ||
        (act.PHC[k] == PH_AQUEL &&
         (XFA[k] <= act.XwMinM || XF[k] <= act.DSM)) ||
        (act.PHC[k] == PH_SORPTION && XFA[k] <= act.ScMinM)) {
      for (jj = 0; jj < act.N; jj++)
        act.BF[k * act.N + jj] = 0.;

      for (jj = j; jj < i; jj++) // Loop added 10.03.01  KD (GTDEMO)
      {
        act.Wx[j] = 0.0;
        if (act.LO)
          act.Y_m[jj] = 0.0;
        //                act.Y_w[jj] = 0.0;
        act.Fx[jj] =
            DC_DualChemicalPotential(act.U, act.A + jj * act.N, act.NR, jj);
        act.Y_la[jj] = ln_to_lg * (act.Fx[jj] - act.G0[jj]);
        if (act.PHC[k] ==
            PH_AQUEL) // || act.PHC[k] == PH_SORPTION ) corr. 06.10.10 DK
          act.Y_la[jj] += 1.74438;
        if (act.PHC[k] == PH_GASMIX || act.PHC[k] == PH_PLASMA)
          act.Y_la[jj] += log10(act.P);
        //                act.Fx[jj] *= act.RT;     // el-chem potential
        act.lnGam[jj] = 0.0;
      }
      goto NEXT_PHASE;
    }
    // calculate bulk stoichiometry of a multicomponent phase
    phase_bcs(act.N, act.L1[k], j, act.A + j * act.N, act.X + j,
              act.BF + k * act.N);
    ka = k - (act.FIs - act.FIa); // array index only for sorption phases
    switch (act.PHC[k]) {
    case PH_AQUEL:
      MMC = 0.0; // molar mass of carrier
      //            Dsur = XFA[k]/XF[k] - 1.0; // Asymm.corr. - aq only!
      //            if( XFA[k] > act.lowPosNum )
      if (XFA[k] > act.XwMinM) {
        for (jj = j; jj < i; jj++)
          if (act.DCC[jj] == DC_AQ_SOLVENT || act.DCC[jj] == DC_AQ_SOLVCOM)
            MMC += act.MM[jj] * X[jj] / XFA[k];
      } else
        MMC = 18.01528; // Assuming water-solvent
      //            if( (XFA[k] > act.lowPosNum) && (MMC > act.lowPosNum) )
      if ((XFA[k] > act.XwMinM) && (MMC > act.XwMinM))
        Factor = 1000. / MMC / XFA[k]; // molality
      else
        Factor = 0.0;
      //            act.IC=0.;
      act.pe = ln_to_lg * act.U[act.N - 1];
      act.Eh = 0.000086 * act.U[act.N - 1] * act.Tc;
      [[fallthrough]];
    case PH_GASMIX:
    case PH_FLUID:
    case PH_PLASMA:
    case PH_SIMELT:
    case PH_HCARBL:
    case PH_SINCOND:
    case PH_SINDIS:
    case PH_LIQUID:
      //    case PH_IONEX:
      //   case PH_ADSORPT:
      // YFk = XF[k];
      for (jj = j; jj < i; jj++) {
        if (X[jj] > act.DcMinM) // fixed 30.08.2009 DK
          act.FWGT[k] += X[jj] * act.MM[jj];
      }
      break;
    case PH_POLYEL:
    case PH_SORPTION:   // only sorbent end-members!
      act.YFk = XFA[k]; // not XF[k] as any other phase?
      MMC = 0.0;

      if (ka >= 0 && ka < act.FIa && act.XFTS) {
        for (ist = 0; ist < MNST; ist++)
          act.XFTS[ka][ist] = 0.0;
      }
      //           if( XFA[k] < act.lowPosNum ) XFA[k] = act.lowPosNum;
      if (XFA[k] < act.ScMinM)
        XFA[k] = act.ScMinM;
      for (jj = j; jj < i; jj++) {
        jja = jj - (act.Ls - act.Lads);
        if (act.DCC[jj] == DC_SUR_CARRIER || act.DCC[jj] == DC_SUR_MINAL ||
            act.DCC[jj] == DC_PEL_CARRIER) {
          MMC += act.MM[jj] * X[jj] / XFA[k];
          // Only sorbent mass
          act.FWGT[k] += X[jj] * act.MM[jj];
        } else {
          ist = (act.SATX && jja >= 0 && jja < act.Lads) ? act.SATX[jja][XL_ST]
                                                         : 0;
          if (ist < 0 || ist >= MNST)
            ist = 0;
          if (ka >= 0 && ka < act.FIa && act.XFTS && X[jj] > act.DcMinM)
            act.XFTS[ka][ist] += X[jj];
        }
      }
      act.FWGTS[k] =
          act.FWGT[k]; // Use for surfaces and charges only act.FWGTS[k]
      act.logYFk = log(act.YFk);
      //            Dsur = XFA[k]/XF[k] - 1.0;  // Also for sorption phases
      //            if( Dsur <= -1.0 ) Dsur = -0.999999;
      break;
    case PH_ADSSBEIL: // New: sorption phase with site balances and without
                      // carrier DC
      if (XF[k] < act.ScMinM)
        // this is in error because of site mole balance, so the amount cannot
        // be zero
        break;
      act.YFk = XF[k];
      if (ka >= 0 && ka < act.FIa && act.XFTS) {
        for (ist = 0; ist < MNST; ist++)
          act.XFTS[ka][ist] = 0.0;
      }
      for (jj = j; jj < i; jj++) {
        if (X[jj] > act.DcMinM) {
          act.FWGT[k] += X[jj] * act.MM[jj];
          jja = jj - (act.Ls - act.Lads);
          ist = (act.SATX && jja >= 0 && jja < act.Lads) ? act.SATX[jja][XL_ST]
                                                         : 0;
          if (ist < 0 || ist >= MNST)
            ist = 0;
          if (ka >= 0 && ka < act.FIa && act.XFTS)
            act.XFTS[ka][ist] += X[jj];
        }
      }
      if (act.FWGTS)
        act.FWGTS[k] = virtualSorbentMass(j, i, act.N);
      act.logYFk = log(act.YFk);
      break;
    default:
      return; // Phase class code error!
    }
    // calculation of species concentrations in k-th phase
    CalculateConcentrationsInPhase(X, XF, XFA, Factor, MMC, Dsur, j, i, k);

  NEXT_PHASE:
    VXc += act.FVOL[k];
    if (act.PHC[k] == PH_AQUEL && XF[k] > act.DSM && XFA[k] > act.XwMinM) {
      for (ii = 0; ii < act.NR; ii++) {
        if (act.LO) {
          if (act.IC_m[ii] >= act.DHBM) {
            act.IC_lm[ii] = ln_to_lg * log(act.IC_m[ii]);
            inAquel[ii] = true;
          } else {
            act.IC_lm[ii] = 0;
          }
          if (act.FWGT[k] >= act.DHBM) {
            act.IC_wm[ii] *= act.Awt[ii] * 1000. / act.FWGT[k];
            if (act.IC_wm[ii] > 0.0)
              inAquel[ii] = true;
          } else {
            act.IC_wm[ii] = 0;
          }
        }
      }
    }
    j = i;
  } // k

  // Modernized/site-balance SCM: compute dissolved-equivalent molalities and
  // mass concentrations for site IComps (IC_ADDIT = 'a' and IC_SSITE = 's')
  // that were accumulated from sorption phases
  if (act.LO && act.FWGT[0] >= act.DHBM) {
    for (ii = 0; ii < act.NR; ii++) {
      if (!inAquel[ii] &&
          (act.ICC[ii] == IC_ADDIT || act.ICC[ii] == IC_SSITE)) {
        if (act.IC_m[ii] >= act.DHBM)
          act.IC_lm[ii] = ln_to_lg * log(act.IC_m[ii]);
        else
          act.IC_lm[ii] = 0.0;
        if (act.IC_wm[ii] >= act.DHBM)
          act.IC_wm[ii] *= act.Awt[ii] * 1000. / act.FWGT[0];
        else
          act.IC_wm[ii] = 0.0;
      }
    }
  }
}

// Calculation of virtual sorbent mass (g) from site IC amounts in the system
// First, we detect from DC stoichiometry which site ICs are used in this phase,
// then calculate the sorbent mass from those IC amounts and their mol masses
double TActivity::virtualSorbentMass(long int jb, long int je, long int N) {
  long int j, i;
  std::vector<long int> nDConSite(N, 0);
  std::vector<double> Btot(N, 0.0);
  std::vector<double> b_multi(N, 0.0);
  double SMASS = 0.0;
  double db = act.DHBM > 0.0 ? act.DHBM : 1e-12;
  double scale = (act.SizeFactor > 0.0) ? act.SizeFactor : 1.0;

  if (cnd && cnd->bIC) {
    if (csd && csd->xic && csd->nICb > 0) {
      for (long int ii = 0; ii < csd->nICb; ii++) {
        long int idx = csd->xic[ii];
        if (idx >= 0 && idx < N)
          b_multi[idx] = cnd->bIC[ii] * scale;
      }
    } else {
      for (long int ii = 0; ii < N; ii++)
        b_multi[ii] = cnd->bIC[ii] * scale;
    }
  }

  for (j = jb; j < je; j++) {
    // screening which site ICs are used in DCs in this phase
    for (i = 0; i < N; i++) {
      if (a(j, i) <= db)
        continue;
      if (act.ICC[i] == IC_SSITE ||
          act.ICC[i] ==
              IC_ADDIT) { // IC_ADDIT is provisorial and should be removed!
                          // Now kept here because of error E37FPun when
                          // opening a project caused by IC_SSITE
        nDConSite[i] += 1;
        if (Btot[i] < db)
          Btot[i] = b_multi[i];
      }
    }
  }
  // Now calculating the mass of sorbent in the system for the sorption phase
  for (i = 0; i < N; i++) {
    if (Btot[i] < db || nDConSite[i] == 0)
      continue;
    SMASS += Btot[i] * act.Awt[i];
  }
  return SMASS;
}

/// Calculation of surface charge densities on multi-surface sorption phase
// Revised by DK on 17.10.2026 using updated input data propagation
void TActivity::IS_EtaCalc() {
  long int k, i, ist, j = 0, ja, ka;
  double XetaS = 0., XetaW = 0., etaA, Ez, CDA, CDB, CDC;

  for (k = 0; k < act.FIs; k++) { // loop over all solution phases
    i = j + act.L1[k];
    ka = k - (act.FIs - act.FIa);
    if (act.FIa > 0 && (act.PHC[k] == PH_POLYEL || act.PHC[k] == PH_SORPTION ||
                        act.PHC[k] == PH_ADSSBEIL)) {
      if (ka >= 0 && ka < act.FIa && act.XetaA && act.XetaB && act.XetaC &&
          act.XetaD) {
        for (ist = 0; ist < MNST; ist++) { // Loop over surface types MNST
          act.XetaA[ka][ist] = 0.0;        // plane charges in eq (moles)
          act.XetaB[ka][ist] = 0.0;
          act.XetaC[ka][ist] = 0.0;
          act.XetaD[ka][ist] = 0.0; // added 12.09.05  KD
        }
      }
    }

    if (act.XF[k] <= act.DSM ||
        (act.PHC[k] == PH_AQUEL && (act.X[act.LO] <= act.XwMinM //  pa->p.XwMin
                                    || act.XF[k] <= act.DHBM)) ||
        (act.PHC[k] == PH_SORPTION &&
         act.XF[k] <= act.ScMinM) // no site balances, sorbent DC
        || (act.PHC[k] == PH_ADSSBEIL &&
            act.XF[k] <= act.ScMinM) // site balances, no sorbent DC
        )                            //  pa->p.ScMin) )
      goto NEXT_PHASE;

    switch (act.PHC[k]) { // initialization according to the phase class
    case PH_AQUEL:        // aqueous solution
      act.Yw = act.XFA[k];
      XetaW = 0.0;
      break;
    case PH_PLASMA:
    case PH_SIMELT:
    case PH_IONEX:
    case PH_ADSORPT:
      XetaS = 0.0;
      break;
    case PH_POLYEL:
    case PH_SORPTION:
    case PH_ADSSBEIL:
      if (ka >= 0 && ka < act.FIa && act.XfIEC && act.MASDT && act.XetaA) {
        for (ist = 0; ist < MNST; ist++) {
          char eil_model =
              act.SCMC ? act.SCMC[ka][ist][SCMC_EILM_CODE] : SC_NEM;
          bool is_electrostatic = (eil_model == SC_4LM || eil_model == SC_3LM ||
                                   eil_model == SC_TLM || eil_model == SC_BSM ||
                                   eil_model == SC_DDL || eil_model == SC_CCM ||
                                   eil_model == SC_TCE);
          if (!is_electrostatic)
            continue; // For SC_NEM or unused, permanent charge is kept in XfIEC
                      // and not added to XetaA

          etaA = 0.0; // Units of etaA, etaB, ... in moles (eq)
          if (fabs(act.XfIEC[ka][ist][FSIT_S_CAPACITY]) > act.DHBM) {
            etaA += act.XfIEC[ka][ist][FSIT_S_CAPACITY] // eq/kg
                    * act.FWGTS[k] / 1e3; // must be converted to eq (moles)
          } else {
            // capacity in eq/kg not given, trying to get the moles of perm
            // charge from density in 1/nm2, mass and SSA
            // W-02: convert (1/nm2)*g*(m2/g) into mol via 1/(1e-6 * N_A) = 1.660539e-6
            if (fabs(act.XfIEC[ka][ist][FSIT_S_DENSITY]) > act.DHBM)
              etaA += act.XfIEC[ka][ist][FSIT_S_DENSITY] * act.FWGTS[k] *
                      act.Aalp[k] * 1.660539e-6 *
                      act.MASDT[ka][ist][MSDT_FSUTSA]; // fraction of this domain
          }
          act.XetaA[ka][ist] += etaA; // Add moles of permanent charge to
                                      // A-plane on electrostatic surface type
        }
      }
      break;
    default:
      break;
    }
    for (; j < i; j++) { // loop over DC for calculating total phase charge
      if (act.X[j] <= act.lowPosNum * 100.)
        continue; // Skipping too low concentrations
      ja = j - (act.Ls - act.Lads);

      switch (act.DCC[j]) // select expressions for species classes
      {
      case DC_AQ_ELECTRON:
      case DC_AQ_PROTON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        XetaW += act.X[j] * act.EZ[j];
      case DC_AQ_SOLVCOM:
      case DC_AQ_SOLVENT:
        break;
      case DC_PEL_CARRIER:
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER: // charge of carrier: ???????
                           // act.XetaA[k] += act.X[j]*act.EZ[j];
        break;
      // surface species
      case DC_SUR_GROUP:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      case DC_SUR_SPECIES:
      case DC_SCM_SPECIES:
      case DC_IESC_A:
      case DC_IEWC_B:
        if (ka >= 0 && ka < act.FIa && ja >= 0 && ja < act.Lads && act.SATX &&
            act.XetaA && act.XetaB && act.XetaC) {
          //  SCM Modernization: charges from mCDc[ja][0..1]
          CDA = act.mCDc ? act.mCDc[ja][CHARGE_ON_A]
                         : 0.0; // species charge that goes into 0 plane
          CDB = act.mCDc ? act.mCDc[ja][CHARGE_ON_B]
                         : 0.0; // species charge that goes into b (1) plane
          CDC = act.mCDc ? act.mCDc[ja][CHARGE_ON_C]
                         : 0.0; // species charge that goes into c (2) plane
          //
          Ez =
              act.EZ[j]; // take formula charge if no plane charges are provided
          if (fabs(CDA) < act.DHBM && fabs(CDB) < act.DHBM &&
              fabs(CDC) < act.DHBM)
            CDA = Ez; // Only as 0-plane charge
          // FInd out to which surface type this surface species belongs
          ist = act.SATX[ja][SURSP_ALLOC_SURFTYPE];
          if (ist < 0 || ist >= MNST)
            ist = 0;
          act.XetaA[ka][ist] += act.X[j] * CDA;
          act.XetaB[ka][ist] += act.X[j] * CDB;
          act.XetaC[ka][ist] += act.X[j] * CDC;
        } else {
          XetaS += act.X[j] * act.EZ[j];
        }
        break;
      default: // Any other phase: charge balance over the phase
        XetaS += act.X[j] * act.EZ[j];
        break;
      }
    } // j
    // Charge balance for d-plane on all surface types
    if (act.FIa > 0 && (act.PHC[k] == PH_POLYEL || act.PHC[k] == PH_SORPTION ||
                        act.PHC[k] == PH_ADSSBEIL)) {
      if (ka >= 0 && ka < act.FIa && act.XetaD && act.XetaA && act.XetaB &&
          act.XetaC) {
        for (ist = 0; ist < MNST; ist++) {
          act.XetaD[ka][ist] = 0.0 - act.XetaA[ka][ist] - act.XetaB[ka][ist] -
                               act.XetaC[ka][ist];
        }
      }
    }
  NEXT_PHASE:
    j = i;
  } // k
    // compare act.Xetaf[k]+act.XetaA[k]+act.XetaB[k] and XetaS
    // Test XetaW
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of the surface potential pm[q].XpsiD[k] on diffuse.
/// layer plane on k-th sorption phase. From total charge act.Xeta[k]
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

long int TActivity::GouyChapman(long int, long int, long int k) {
  long int ka, ist, status = 0;
  double sigA = 0., sigB = 0., sigC = 0., sigD = 0., sigmaD = 0., debye_m,
         x_slip;
  double SigmA[MNST], SigmB[MNST], SigmC[MNST], SigmD[MNST];
  double psiA, psiB, psiC, psiD, psiZ, convFactor, ConvFactor[MNST];
  double PsiA[MNST], PsiB[MNST], PsiC[MNST], PsiD[MNST], PsiZ[MNST];
  double f1, f3, A, Sig, F2RT, I, Zeff, Cap, rhoW, epsW, SMASSg = 0.0;
  EILModelResult emr;

  if (act.XF[k] < act.ScMinM) // TProfil::pm->pa.p.ScMin )
    return status;            // no sorbent or sorbed component amounts

  ka = k - (act.FIs - act.FIa);
  if (ka < 0 || ka >= act.FIa || !act.SCMC || !act.MASDT || !act.XetaA ||
      !act.XetaB || !act.XetaC || !act.XetaD || !act.XpsiA || !act.XpsiB ||
      !act.XpsiC || !act.XpsiD || !act.XpsiZ || !act.XcapA || !act.XcapB ||
      !act.XcapC || !act.XcapD || !act.XcapZ)
    return status; // not a sorption phase or arrays not allocated

  // Determining the sorbent mass in grams
  if (act.PHC[k] == PH_POLYEL || act.PHC[k] == PH_SORPTION ||
      act.PHC[k] == PH_ADSSBEIL)
    SMASSg = act.FWGTS[k];
  // newly implemented for the sorbent mass, both with or without site balances
  // Now calculating charge densities in C/m2
  for (ist = 0; ist < MNST; ist++) // loop over surface types
  {
    sigA = 0.0, sigB = 0.0, sigC = 0.0, sigD = 0.0;
    convFactor = 1.;
    psiA = 0.0, psiB = 0.0, psiC = 0.0, psiD = 0.0, psiZ = 0.0; // Cleanup

    // SCM Modernization: SCMC[ka][ist][0] and MASDT [ka][ist][MSDT_FSUTSA]
    if (act.SCMC[ka][ist][0] == SC_NOT_USED ||
        act.MASDT[ka][ist][MSDT_FSUTSA] < act.DHBM)
      continue; // this surface type is not defined
    convFactor = F_CONSTANT / (act.FWGTS[k] * act.Aalp[k] *
                               act.MASDT[ka][ist][MSDT_FSUTSA]); // C/mol/(m2)
    // Calculation of charge densities (now limited to total charges > max.
    // balance residual)
    if (fabs(act.XetaA[ka][ist]) > act.DHBM)  // moles (eq)
      sigA = act.XetaA[ka][ist] * convFactor; // result in C/m2
    if (fabs(act.XetaB[ka][ist]) > act.DHBM)  // moles (eq)
      sigB = act.XetaB[ka][ist] * convFactor; // result in C/m2
    if (fabs(act.XetaC[ka][ist]) > act.DHBM)  // moles
      sigC = act.XetaC[ka][ist] * convFactor; // result in C/m2
    if (fabs(act.XetaD[ka][ist]) > act.DHBM)  // moles
      sigD = act.XetaD[ka][ist] * convFactor; // C/m2

    // Limit maximum charge densities to prevent divergence
    if (fabs(sigA) > 2.5) {
      SigmA[ist] = sigA < 0.0 ? -2.5 : 2.5;
    } else
      SigmA[ist] = sigA;
    if (fabs(sigB) > 2.5) {
      SigmB[ist] = sigB < 0.0 ? -2.5 : 2.5;
    } else
      SigmB[ist] = sigB;
    if (fabs(sigC) > 2.5) {
      SigmC[ist] = sigC < 0.0 ? -2.5 : 2.5;
    } else
      SigmC[ist] = sigC;
    if (fabs(sigD) > 2.5) {
      SigmD[ist] = sigD < 0.0 ? -2.5 : 2.5;
    } else
      SigmD[ist] = sigD;

    // W-17: per-phase effective valency mode stored in act.sMod[k][7] (TPhase::kin_t[1])
    const char zeff_mode =
        (act.sMod && act.sMod[k][7] != '\0') ? act.sMod[k][7] : ZEFF_AUTO;
    const char eil_code = act.SCMC[ka][ist][SCMC_EILM_CODE];
    F2RT = act.FRT / 2.;
    I = act.IC;
    const double tce_a3_bias =
        (eil_code == SC_TCE) ? calc_tce_spillover_A3(act.MASDT[ka][ist], I)
                             : 0.0;
    const double sigma_d_guess =
        (eil_code == SC_DDL || eil_code == SC_CCM)
            ? (-SigmA[ist])
            : -(SigmA[ist] + SigmB[ist] + SigmC[ist] + tce_a3_bias);
    Zeff = calc_effective_valency(zeff_mode, sigma_d_guess);
    rhoW = act.denW[0];
    epsW = act.epsW[0];
    // Calculation of Debye length in metres
    debye_m = calc_debye_length(I);
    x_slip =
        act.XcapZ[ka][ist] * debye_m; // slip plane shift factor f * debye_m

    // Calculating EIL models for this surface type (domain)
    switch (eil_code) {
    case SC_NEM: // Non-electrostatic, charge densities on zero plane
      // calculated, but potentials and Coulomb terms are zeros
      emr = compute_nem(SC_NEM, SigmA[ist]);
      break;
    case SC_4LM: // Four-layer model
      emr = compute_flm(SC_4LM, I, Zeff, act.XcapA[ka][ist], act.XcapB[ka][ist],
                        act.XcapC[ka][ist], SigmA[ist], SigmB[ist], SigmC[ist],
                        x_slip, debye_m, zeff_mode);
      break;
    case SC_3LM: // Three-layer EIL model for CD-MUSIC (classic + distance-resolved)
      emr = compute_cd_music(SC_3LM, I, Zeff, act.XcapA[ka][ist],
                             act.XcapB[ka][ist], SigmA[ist], SigmB[ist],
                             SigmC[ist], x_slip, debye_m, zeff_mode);
      break;
    case SC_TLM: // Triple-layer model
      emr = compute_tlm(SC_TLM, I, Zeff, act.XcapA[ka][ist], act.XcapB[ka][ist],
                        SigmA[ist], SigmB[ist], SigmC[ist], x_slip, debye_m,
                        zeff_mode);
      break;
    case SC_BSM: // Basic Stern model (W-04: passes SigmB[ist], maps B & C to psi_d)
      emr = compute_bsm(SC_BSM, I, Zeff, act.XcapA[ka][ist], SigmA[ist],
                        SigmB[ist], SigmC[ist], x_slip, debye_m, zeff_mode);
      break;
    case SC_CCM: // Constant-capacitance model
      emr = compute_ccm(SC_CCM, act.XcapA[ka][ist], SigmA[ist]);
      break;
    case SC_DDL: // Double-layer model
      emr = compute_ddl(SC_DDL, I, Zeff, SigmA[ist], x_slip, zeff_mode);
      break;
    case SC_TCE: // Tournassat 2013, 2016 clay edge potential model with charge
                 // spillover + TLM/3LM/BSM
      emr = compute_tce(SC_TCE, I, Zeff, act.XcapA[ka][ist], act.XcapB[ka][ist],
                        SigmA[ist], SigmB[ist], SigmC[ist], act.MASDT[ka][ist],
                        x_slip, debye_m);
      break;
    default:
      continue;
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

    act.XpsiA[ka][ist] = emr.psi0;
    act.XpsiB[ka][ist] = emr.psi1;
    act.XpsiC[ka][ist] = emr.psi2;
    act.XpsiD[ka][ist] = emr.psid;
    act.XpsiZ[ka][ist] = emr.zeta;  // zeta potential
    act.XcapD[ka][ist] = emr.cap_d; // Eff. capacitance density of diffuse layer
    act.XdlA[ka][ist] =
        emr.sld01; // Effective thickness of 0-1 A EIL layer, nm
    act.XdlB[ka][ist] =
        emr.sld02; // Effective thickness of 0-2 B EIL layer, nm
    act.XdlC[ka][ist] =
        emr.sld0d; // Effective thickness of 0-d C EIL layer, nm
    double xdl_d = (emr.dlth > 0.0)
                       ? emr.dlth
                       : calc_diffuse_exclusion_nm(emr.psid, debye_m, Zeff);
    if (eil_code != SC_NEM && eil_code != SC_CCM && act.SorMc && k >= 0 &&
        k < act.FIs) {
      const double f_don_max = act.SorMc[k * 16 + 10];
      const double n_deb = act.SorMc[k * 16 + 15];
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
    act.XdlD[ka][ist] = xdl_d; // W-18: d_ex / pore-confined Donnan / Debye length (nm)
    if (act.XdlZ)
      act.XdlZ[ka][ist] =
          (eil_code == SC_NEM || eil_code == SC_CCM)
              ? emr.sld0d
              : (emr.sld0d + x_slip * 1.0e9); // W-18: cumulative 0-slipplane thickness, nm
  } // ist   end of loop over surface types

  return status;
}
// Added on 18.10.2026  by DK in ClaySorEl project
// Dynamic relative permittivity of water via Malmberg & Maryott (1956)
// polynomial.
double TActivity::calc_water_permittivity(double T_kelvin, double P_bar) const {
  double T_C = T_kelvin - 273.15;
  double epsW1, epsW2, epsW;
  epsW1 = 87.740 - 0.40008 * T_C + 9.398e-4 * (T_C * T_C) -
          1.410e-6 * (T_C * T_C * T_C);
  // for P > 1 bar, get water permittivity from SUPCRT
  if (P_bar > 1.0) {
    epsW2 = act.epsW[0];
    epsW = epsW2;
  } else
    epsW = epsW1;
  return epsW;
}

// Calculates Debye screening length (kappa^-1) in meters from ionic strength I
// (mol/L).
double TActivity::calc_debye_length(double I) const {
  double EPS_0 = 8.8541878128e-12;
  double FARADAY = 96485.3321;
  double RT = act.RT;
  double I_m3 = I * 1000.0;
  //  double Rho = act.FWGT[0] / act.FVOL[0]; // density of aq phase
  double rhoW = act.denW[0]; // density of water at T,P
  double epsW =
      calc_water_permittivity(act.Tc, act.Pc); // permittivity of water at T,P
  double debye_m;                              // Debye length in m
  debye_m =
      std::sqrt((EPS_0 * epsW * RT) / (2.0 * FARADAY * FARADAY * I_m3 * rhoW));
  // debye_m = std::sqrt((EPS_0 * epsW * RT) /
  //                 (2.0 * FARADAY * FARADAY * I_m3 * Rho));
  return debye_m;
}

// Calculates effective electrolyte valency z_eff according to act.sMod[k][7]
double TActivity::calc_effective_valency(char zeff_mode, double sigma_d) const {
  if (zeff_mode == ZEFF_FIX1)
    return 1.0;
  if (act.PHC[0] != PH_AQUEL || act.L1[0] <= 0 || !act.Y_m || !act.EZ ||
      !act.DCC) {
    return (std::isfinite(act.Zeff) && act.Zeff >= 1.0) ? act.Zeff : 1.0;
  }
  double sum_mz2 = 0.0, sum_mz4 = 0.0, sum_mz3 = 0.0, sum_mz1 = 0.0;
  double sum_ct_z2 = 0.0, sum_ct_z1 = 0.0;
  const int sig_sign = (sigma_d > 1e-12) ? 1 : ((sigma_d < -1e-12) ? -1 : 0);
  for (long int j = 0; j < act.L1[0]; ++j) {
    if (act.DCC[j] != DC_AQ_PROTON && act.DCC[j] != DC_AQ_SPECIES)
      continue;
    const double m = act.Y_m[j];
    const double z = act.EZ[j];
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
    return (std::isfinite(act.Zeff) && act.Zeff >= 1.0) ? act.Zeff : 1.0;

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
double TActivity::calc_stern_thickness_nm(double C, double eps_stern) const {
  if (!std::isfinite(C) || C <= 1e-9)
    return 0.0;
  constexpr double EPS_0 = 8.8541878128e-12;
  return (EPS_0 * eps_stern / C) * 1.0e9;
}

// W-18: Nonlinear Poisson-Boltzmann anion-exclusion diffuse thickness in nm
double TActivity::calc_diffuse_exclusion_nm(double psi_d, double debye_m,
                                            double z_eff) const {
  if (!std::isfinite(debye_m) || debye_m <= 0.0)
    return 0.0;
  const double debye_nm = debye_m * 1.0e9;
  const double ze = (std::isfinite(z_eff) && z_eff > 1.0e-9) ? z_eff : 1.0;
  const double arg = 0.5 * ze * act.FRT * std::fabs(psi_d);
  if (arg < 1.0e-6)
    return debye_nm;
  return 2.0 * debye_nm * (1.0 - std::exp(-std::min(arg, 50.0)));
}

// W-18: Effective Donnan layer thickness (nm) for domain (k, ka, ist), capped
// by available aqueous volume act.FVOL[0] (cm3 = 1e-6 m3).
double TActivity::calc_donnan_thickness_nm(long int k, long int ka,
                                           long int ist, double debye_m,
                                           double n_debye,
                                           double max_pore_frac) const {
  if (!std::isfinite(debye_m) || debye_m <= 0.0 || k < 0 || k >= act.FIs ||
      ka < 0 || ka >= act.FIa || ist < 0 || ist >= MNST)
    return 0.0;
  const double d_unconf_nm = std::max(0.0, n_debye) * debye_m * 1.0e9;
  const double mass_g = (act.FWGTS && act.FWGTS[k] > 0.0)
                            ? act.FWGTS[k]
                            : ((act.FWGT && act.FWGT[k] > 0.0) ? act.FWGT[k] : 0.0);
  const double f_area = (act.MASDT) ? act.MASDT[ka][ist][MSDT_FSUTSA] : 1.0;
  const double aalp = (act.Aalp) ? act.Aalp[k] : 0.0;
  const double area_m2 = mass_g * aalp * f_area;
  const double Vw_m3 = (act.FVOL && act.FVOL[0] > 0.0) ? act.FVOL[0] * 1.0e-6 : 0.0;
  if (area_m2 <= 1.0e-18 || Vw_m3 <= 0.0 || !std::isfinite(max_pore_frac) ||
      max_pore_frac <= 0.0)
    return d_unconf_nm;
  const double d_pore_cap_nm = (max_pore_frac * Vw_m3 / area_m2) * 1.0e9;
  return std::min(d_unconf_nm, d_pore_cap_nm);
}

// Calculates capacitance density of the diffuse layer from ionic strength I
// W-06: include z_eff in sqrt(4*A^2*I_m3 + z_eff^2*Sig^2) and use act.denW[0]
// instead of solution density Rho for consistency with calc_psi_d_from_sigma_d.
double TActivity::calc_cap_d_from_sigma_d(double sigma_d, double I,
                                          double z_eff) const {
  double I_m3 = I * 1000.0;
  double EPS_0 = 8.8541878128e-12;
  double rhoW = act.denW[0]; // W-06: water density denW[0] instead of solution Rho
  double epsW =
      calc_water_permittivity(act.Tc, act.Pc); // permittivity of water at T,P
  double RT = act.RT;
  double Sig = sigma_d;
  double ze = (std::isfinite(z_eff) && z_eff > 1e-9) ? z_eff : 1.0;
  double A = 0.0;
  if (I > 1e-12) {
    A = std::sqrt(2.0 * EPS_0 * epsW * RT * rhoW);
  }
  double Cap_d =
      act.FRT / 2.0 * std::sqrt(4.0 * A * A * I_m3 + ze * ze * Sig * Sig);
  return Cap_d;
}

// Inverted Gouy-Chapman relation generalized for mixed aqueous electrolytes
// with effective valency z_eff.
double TActivity::calc_psi_d_from_sigma_d(double sigma_d, double I,
                                          double z_eff) const {
  double I_m3 = std::max(I, 1e-12) * 1000.0;
  double EPS_0 = 8.8541878128e-12;
  double RT = act.RT;
  double F_RT = act.FRT; // FARADAY / (R_GAS * T);
  double rhoW = act.denW[0];
  double eps_r = calc_water_permittivity(act.Tc, act.Pc);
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
void TActivity::calc_grahame_multiion(double sigma_d, double I, double &psi_d,
                                      double &cap_d,
                                      double z_eff_fallback) const {
  const double epsW = calc_water_permittivity(act.Tc, act.Pc);
  constexpr double EPS_0 = 8.8541878128e-12;
  const double debye_m = calc_debye_length(std::max(I, 1e-12));
  const double cap_d_0 = (debye_m > 1e-18) ? (EPS_0 * epsW / debye_m) : 0.0;
  if (std::fabs(sigma_d) < 1e-8) {
    cap_d = cap_d_0;
    psi_d = (cap_d > 1e-12) ? (-sigma_d / cap_d) : 0.0;
    return;
  }
  bool has_ions = false;
  if (act.PHC[0] == PH_AQUEL && act.L1[0] > 0 && act.Y_m && act.EZ && act.DCC) {
    for (long int j = 0; j < act.L1[0]; ++j) {
      if ((act.DCC[j] == DC_AQ_PROTON || act.DCC[j] == DC_AQ_SPECIES) &&
          act.Y_m[j] > 1e-18 && std::fabs(act.EZ[j]) > 1e-6) {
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

  const double rhoW = act.denW[0];
  const double F_RT = act.FRT;
  const double K_G = 2000.0 * EPS_0 * epsW * rhoW * act.RT;
  const double target = std::fabs(sigma_d);
  const double s_psi = (sigma_d > 0.0) ? -1.0 : 1.0;

  auto eval_phi = [&](double phi, double &f_val, double &cd_val) {
    double S = 0.0, dS = 0.0;
    for (long int j = 0; j < act.L1[0]; ++j) {
      if (act.DCC[j] != DC_AQ_PROTON && act.DCC[j] != DC_AQ_SPECIES)
        continue;
      const double m = act.Y_m[j];
      const double z = act.EZ[j];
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
double TActivity::calc_gc_potential_at_distance(double psi_d, double I,
                                                double x_dist,
                                                double z_eff) const {
  if (std::abs(psi_d) < 1e-7)
    return 0.0;
  // double F_RT = FARADAY / (R_GAS * T);
  double F_RT = act.FRT;
  double gamma_0 = std::tanh(z_eff * F_RT * psi_d / 4.0);
  double debye_len = calc_debye_length(I);
  double ratio = gamma_0 * std::exp(-x_dist / debye_len);
  ratio = std::clamp(ratio, -0.9999999, 0.9999999);
  double psi_x = (4.0 / (z_eff * F_RT)) * std::atanh(ratio);
  return psi_x;
}

EILModelResult TActivity::compute_flm(char ModCode, double I, double z_eff,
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

EILModelResult TActivity::compute_tlm(char ModCode, double I, double z_eff,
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

EILModelResult TActivity::compute_cd_music(char ModCode, double I, double z_eff,
                                           double C1, double C2, double sig0,
                                           double sig1, double sig2,
                                           double x_slip, double debye_m,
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

EILModelResult TActivity::compute_bsm(char ModCode, double I, double z_eff,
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

EILModelResult TActivity::compute_ddl(char ModCode, double I, double z_eff,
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

EILModelResult TActivity::compute_ccm(char ModCode, double C1,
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

EILModelResult TActivity::compute_nem(char ModCode, double sig0) const {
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
EILModelResult TActivity::compute_tce(char ModCode, double I, double z_eff,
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

  const double F_RT = act.FRT;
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
///  SACT are placed into act.lnGam[j], as other activity coefficients except
///  relative surface potentials (Coulombic terms) kept separately.
//
///  Old (obsolete) SAT calculations (Kulik 2000, 2002) are retained.
//
///  act.lnSAC[*][3] vector is now used to keep original DUL[j] to restore
///  them after IPM-2 refinements for surface complexes.
///    Added 13.03.2008 by DK: returns int value showing (if true)
///    that some extreme values were obtained for some SACTs,
///    0 otherwise (for detecting bad PIA)
//
long int TActivity::SurfaceActivityCoeff(long int jb, long int je, long int,
                                         long int, long int k) {
  long int status = 0;
  long int i, ii, j, ja, ist, iss, dentt, dentsn, Cj, ka, nss;
  long int iSurf[MNST], iSite[NSURFSITES], si = 0, jsurfsolv;
  // Surf solvent surface type and site type
  double XS0, xj0, XVk, XSk[NSURFSITES], XSkC, xj, Mm, rIEPS, ISAT, thetaJ,
      q1theta, q2theta, thetaJC, XSs[NSURFSITES], SATst, xjn, q1, q2, GamC,
      GamJ, GamJC, alpF, qBet, bBet, cN, eF, lnGamjo, lnDiff, lnFactor,
      GamS[NSURFSITES], qS[NSURFSITES], sjsurfsolv, thetaC, sj[NSURFSITES],
      XFTS_site[NSURFSITES][MNST];
  // const BASE_PARAM *pa_p = base_param();

  // SACTS only apply for sorption phases without site balances [so far]
  if (act.XF[k] <= act.DSM) // No sorption phase retained by the IPM
    return status;
  if (act.PHC[k] != PH_ADSSBEIL &&
      act.XFA[k] <= act.DSM) // no amount of sorbent remains
    return status;

  XVk = (act.PHC[k] == PH_ADSSBEIL) ? act.XF[k] : act.XFA[k];
  Mm = (XVk > act.DSM) ? (act.FWGTS[k] / XVk)
                       : 1.0;   // molar mass of the sorbent as a whole
  ka = k - (act.FIs - act.FIa); // index for sorption arrays only
  // Initialization of work array: D[NSURFSITES][MNST]
  for (i = 0; i < MNST; i++) // SCM Modernization: loop over MNST surf domains
  {
    iSurf[i] = -1;
    for (ii = 0; ii < NSURFSITES; ii++) { // SCM Modernization: site types
      act.D[ii][i] = 0.0;     // matrix for sites totals in surface domains
      XFTS_site[ii][i] = 0.0; // matrix for surf species totals on site types
      iSite[ii] = -1;         // index for site type
      sj[ii] = 0.0;           // moles of sites occupied on this site type
    }
    if (ka >= 0 && ka < act.FIa && act.XFTS)
      act.XFTS[ka][i] = 0.0; // matrix for surf species totals in surface domains
  }
  // Extraction of site indices for the neutral >OH group
  for (j = jb; j < je; j++) {
    ja = j - (act.Ls - act.Lads);   // surf species index among sorption phases
    if (act.SATT[ja] == SAT_SOLV) { // surface "water" OH group
      ist = act.SATX[ja][XL_ST];    // surface domain
      if (ist < 0 || ist >= MNST)
        ist = 0;
      iSurf[ist] = j; // W-03: store global DC index j (act.X[j] indexed below)
      for (iss = 0; iss < NSURFSITES; iss++)
        if (act.XSMD[ja][iss] > 0) // num bonds to site type
          iSite[iss] = j;
    }
    if (act.DCC[j] == DC_SUR_CARRIER || act.DCC[j] == DC_SUR_MINAL ||
        act.DCC[j] == DC_PEL_CARRIER || act.SATT[ja] == SAT_SOLV)
      continue;
    // Counting current surfaces and sites totals
    // Get ist (index of surface type)
    ist = act.SATX[ja][XL_ST];  // / MSPN;
    if (ist < 0 || ist >= MNST) // SCM Modernization: surf type index
      ist = 0;                  // zero surface type, actually error condition
    bool has_xsmd_binding = false;
    if (act.XSMD) {
      for (iss = 0; iss < NSURFSITES; iss++) {
        if (act.XSMD[ja][iss] > 0) {
          has_xsmd_binding = true;
          break;
        }
      }
    }
    for (iss = 0; iss < NSURFSITES; iss++) {
      if ((long)act.Nfsp[ka][iss][FSIT_S_SURTYPE] != ist)
        continue;
      if (has_xsmd_binding) {
        if (act.XSMD[ja][iss] > 0 && act.Nfsp[ka][iss][FSIT_S_DENSITY] > 0.0) {
          // SCM Modernization: D[NSURFSITES][MNST]
          act.D[iss][ist] +=
              act.X[j] * act.XSMD[ja][iss]; // adding to site totals
          XFTS_site[iss][ist] +=
              act.X[j]; // adding to species moles totals on site
        }
      } else {
        if (iss == act.SATX[ja][XL_SI] &&
            act.Nfsp[ka][iss][FSIT_S_DENSITY] > 0.0) {
          act.D[iss][ist] += act.X[j];
          XFTS_site[iss][ist] += act.X[j];
        }
      }
    }
    if (ka >= 0 && ka < act.FIa && act.XFTS)
      act.XFTS[ka][ist] +=
          act.X[j]; // adding to species moles totals on surface type ist
  }
  for (j = jb; j < je; j++) { // Main loop for DCs - surface complexes
    lnGamjo = act.lnGmo[j];   // bugfix 16.03.2008 DK
    if (act.X[j] < std::min(act.DcMinM, act.lowPosNum))
      continue; // This surface DC has been killed by GEM IPM
                //        OSAT = act.lnGmo[j]; // added 6.07.01 by KDA
    ja =
        j - (act.Ls - act.Lads); // Assuming that sorption phase(s) are the last
    // one(s) in the list of phases-solutions
    rIEPS = act.IEPS;   // default 1e-3 (for old SAT - 1e-9)
                        //        dent = 1;  // default - monodentate
    switch (act.DCC[j]) // code of species class
    {
    default: // act.lnGam[j] = 0.0;  not a surface species
      continue;
    case DC_IESC_A:
    case DC_IEWC_B:
    case DC_SCM_SPECIES:
    case DC_SUR_GROUP:            // surface group
    case DC_SUR_COMPLEX:          // surface complex
    case DC_SUR_IPAIR:            // surface ion pair
    case DC_SUR_SPECIES:          // surface species
      ist = act.SATX[ja][XL_ST];  // Get ist (index of surface type)
      if (ist < 0 || ist >= MNST) // SCM Modernization: MNST
        ist = 0;                  // zero surface type, actually error condition
      // Get nss (number of different site types bound to this SC)
      nss = act.SATX[ja][XL_SI];
      /// link indexes to surface type [XL_ST]; sorbent em [XL_EM]; number of
      /// different site types [XL_SI] and index of farthest EIL plane [XL_SP]
      // Cj - index of carrier endmember (-1 - whole sorbent)
      Cj = act.SATX[ja][XL_EM];
      if (Cj < 0) { // Assigned to the whole sorbent
        XVk = (act.PHC[k] == PH_ADSSBEIL) ? act.XF[k]
                                          : act.XFA[k]; // Amount of sorbent
        Mm = (XVk > act.DSM) ? (act.FWGTS[k] / XVk)
                             : 1.0; // molar mass of the sorbent as a whole
      } else { // Assigned to one of the sorbent end-members: TBD, does not work
        XVk = act.X[Cj];
        if (XVk < act.ScMinM) // act.DSM*0.1 )
          continue;           // This end-member is zeroed off by IPM
        double xfak = (act.PHC[k] == PH_ADSSBEIL) ? act.XF[k] : act.XFA[k];
        Mm = (xfak > act.DSM) ? (act.MM[Cj] * XVk / xfak)
                              : act.MM[Cj]; // mol.mass (fracional?)
      }
      xj = act.X[j]; // Current moles of this surface species
      for (iss = 0; iss < NSURFSITES; iss++) {
        sj[iss] +=
            xj * act.XSMD[ja][iss]; // moles of sites under this surface species
        XSk[iss] =
            XFTS_site[iss]
                     [ist]; // Total moles of sorbates on site & surface type
        XSs[iss] =
            act.D[iss]
                 [ist]; // Total moles of occupied sites on site & surf type
        GamS[iss] = act.Nfsp[ka][iss][FSIT_S_DENSITY];
        qS[iss] = act.Nfsp[ka][iss][FSIT_S_CAPACITY];
      }
      // Extracting of SACT isotherm parameters
      if (act.MASDJ) {
        dentt = denticity_total(ja); // total denticity of this surf species
        dentsn = denticity_num_site_types(ja); // Number of site types to bind
        GamC = act.MASDJ[ja][PI_DEN]; // Complete coverage density (individual,
                                      // or as set for the whole surf type)
        alpF = act.MASDJ[ja][PI_P1]; // Frumkin lateral interaction energy alpha
        qBet = cN =
            act.MASDJ[ja][PI_P2];    // q parameter (QCA/BET) or cN in Pivovarov
        bBet = act.MASDJ[ja][PI_P3]; // Parameter b in BET or S in Pivovarov
      } else {
        cN = 0.0;
        alpF = 1.0;
        qBet = 0.0;
        bBet = 0.0;
        dentt = 1; // bet = 1.0;
        dentsn = 1;
        GamC = act.DNS; // default surface capacity 20 mkmol/m2 (12.044 1/nm2)
      }
      double f_area_st =
          act.MASDT[ka][ist][MSDT_FSUTSA]; // area fraction of this surface domain
      const double area_factor = XVk * Mm * f_area_st * act.Aalp[k];
      if (f_area_st < 1e-6 || !std::isfinite(area_factor) ||
          area_factor <= 1e-30)
        continue; // potentially severe error - null area fraction or surface area
      // double GamJ = xj / XVk / Mm / f_area_st * 1e6 / act.Aalp[k] / 1.66054;
      //  this species surface density, 1/nm2
      GamJ = xj * 1e6 / area_factor / 1.66054;
      // act.SCMC[ka][ist][SCMC_EILM_CODE];
      char ST_SACT_CODE =
          act.SCMC[ka][ist]
                  [SCMC_SACT_CODE]; // Overall SACT model code for surface domain
      char SS_SACT_CODE =
          act.SATT[ja]; // Individual SACT model code for surface species

      // W-07: port clear_sact_terms, resolve_site_index, resolve_gam_c from TMultiBase
      auto clear_sact_terms = [&](long int jj_dc, long int jj_ads) {
        act.lnGam[jj_dc] = 0.0;
        act.lnSACT[jj_dc] = 0.0;
        act.lnGammF[jj_dc] = 0.0;
        if (act.lnSAC) {
          act.lnSAC[jj_ads][0] = 0.0;
          act.lnSAC[jj_ads][1] = 0.0;
          act.lnSAC[jj_ads][2] = 0.0;
        }
      };
      auto resolve_site_index = [&](long int jj_ads) {
        long int idx = (act.SATX[jj_ads][XL_SI] >= 0 &&
                        act.SATX[jj_ads][XL_SI] < NSURFSITES)
                           ? act.SATX[jj_ads][XL_SI]
                           : 0;
        if (act.XSMD) {
          for (int s_idx = 0; s_idx < NSURFSITES; s_idx++) {
            if (act.XSMD[jj_ads][s_idx] > 0) {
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
          gems_logger->debug(
              "{}: missing/zero primary site density GamC={}; using fallback "
              "density={} (ka={} ist={} j={})",
              isotherm_name, primary, fallback, ka, ist, j);
          return fallback;
        }
        gems_logger->warn(
            "{}: zero or non-finite GamC={} (fallback={}); skipping SACT to "
            "prevent NaN (ka={} ist={} j={})",
            isotherm_name, primary, fallback, ka, ist, j);
        return 0.0;
      };
      const double masdj_den = act.MASDJ ? act.MASDJ[ja][PI_DEN] : 0.0;

      switch (SS_SACT_CODE) // individual SACT model code for surface species
      {
      case SAT_NCOMP:
      case SACT_LAN_NCOMP: // Non-competitive individual monodentate Langmuir
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_LAN_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, act.DNS, "SACT_LAN_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        // truncation for linear part of isotherm is not needed in this form
        act.lnGam[j] = ISAT;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = 0;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = 0;
        break;

      case SACT_LAN_COMP: // Competitive monodentate Langmuir on a single
                          // site type
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_LAN_COMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially error?
          // Should also ST_SACT_CODE be checked here? (for whole surftype?)
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = act.X[jsurfsolv];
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
        // SACT Langmuir competitive ratio (in ln scale)
        act.lnGam[j] = ISAT;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = 0;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = 0;
        break;

      case SACT_LMDX_COMP: // 'M' simple mixed-denticity Langmuir isotherm
                           // (mobile rotating species, as in site-balance
                           // SC models)
        if (dentsn != 1) {
          gems_logger->debug("SACT_LMDX_COMP Warning: dentsn={} must be 1. "
                             "k= {} ist= {}",
                             dentsn, ka, ist);
          // break; // potentially error?  so far for one site type only, but
          // different surf species denticity Should also ST_SACT_CODE be
          // checked here? (for whole surftype?)
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = act.X[jsurfsolv];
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
        // SACT Langmuir competitive ratio (in ln scale)
        act.lnGam[j] = ISAT;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = 0;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = 0;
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
          gems_logger->debug("SACT_QCA_NCOMP Error: dentsn={} must "
                             "be 1. k= {} ist= {}",
                             dentsn, ka, ist);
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
        // This is QCA SACT for immobile surface species for dentt 1 to 4
        // At dentt = 1 it is Langmuir non - competitive SACT
        act.lnGam[j] = ISAT;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = 0;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = 0;
        break;

      case SACT_FFG_COMP: // Competitive Frumkin (FFG) isotherm
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_FFG_COMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially error?
          // Should also ST_SACT_CODE be checked here? (for whole surftype?)
        }
        jsurfsolv = iSurf[ist]; // index of surface solvent species
        if (jsurfsolv >= 0)
          sjsurfsolv = act.X[jsurfsolv];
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
        // Calculation of the Frumkin exponential term
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else { // W-05: intensive coverage fraction thetaJ without extensive xj
          eF = -cN * alpF * thetaJ; // Fi = Fi'/(kT) Bockris p.938
        }
        act.lnGam[j] = ISAT + eF;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = eF;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = eF;
        break;

      case SACT_FFG_NCOMP: // Non-Competitive FFG (Frumkin) isotherm
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_FFG_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, act.DNS, "SACT_FFG_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        // SACT Langmuir competitive ratio (in ln scale)
        // Calculation of FFG exponential term (competitive)
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else { // changed from cN to -cN on 16.09.2005 by KD
          eF = -cN * alpF * thetaJ; // Fi = Fi'/(kT) Bockris p.938
        }
        act.lnGam[j] = ISAT + eF;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = eF;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = eF;
        break;

      case SACT_PIV_NCOMP: // (Non)competitive Pivovarov isotherm
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_PIV_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, act.DNS, "SACT_PIV_NCOMP");
        if (GamC <= 1e-15) {
          clear_sact_terms(j, ja);
          break;
        }
        thetaJ = GamJ / GamC; // surf species site coverage fraction
        thetaC = 1.0;
        q2theta = update_q2_theta(thetaJ);
        ISAT = log(thetaC) - log(q2theta); // SACT Langmuir individual
        // SACT Langmuir competitive ratio (in ln scale)
        // ISAT = log(xj0) + log(q1) * (dentt - 1) - log(q2) * dentt;
        // Calculation of the Frumkin exponential term
        if (fabs(alpF) < 1e-9 || fabs(cN) < 1e-9)
          eF = 0.0;
        else {
          // Calculation of the Pivovarov 98 exponential correction term
          const double piv_den = GamC + GamJ * (cN - 1);
          double pivovar = (std::fabs(piv_den) > 1e-15) ? (GamC / piv_den) : 1.0;
          eF = cN * alpF * thetaJ * pivovar;
        }
        act.lnGam[j] = ISAT + eF;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = eF;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = eF;
        break;

      case SACT_VIR_NCOMP: // Non-Competitive virial isotherm
        if (dentt != 1 || dentsn != 1) {
          gems_logger->debug(
              "SACT_VIR_NCOMP Warning: dentt={} and dentsn={} must "
              "both be 1. k= {} ist= {}",
              dentt, dentsn, ka, ist);
          // break; // potentially severe error
        }
        GamC = resolve_gam_c(GamC, act.DNS, "SACT_VIR_NCOMP");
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
        act.lnGam[j] = ISAT + eF;
        act.lnSACT[j] = ISAT;
        act.lnGammF[j] = eF;
        act.lnSAC[ja][0] = ISAT;
        act.lnSAC[ja][1] = ISAT;
        act.lnSAC[ja][2] = eF;
        break;

      case SACT_FREU_NCOMP: // Non-competitive Freundlich isotherm TBD
        act.lnGam[j] = 0.0;
        act.lnSACT[j] = 0.0;
        act.lnGammF[j] = 0.0;
        act.lnSAC[ja][0] = 0.0;
        act.lnSAC[ja][1] = 0.0;
        act.lnSAC[ja][2] = 0.0;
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
        act.lnGam[j] = 0.0;
        act.lnSACT[j] = 0.0;
        act.lnGammF[j] = 0.0;
        act.lnSAC[ja][0] = 0.0;
        act.lnSAC[ja][1] = 0.0;
        act.lnSAC[ja][2] = 0.0;
        break;
        // TBD: cases for surface type isotherms with species bound to different
        // site
        // types
      case SACT_INDEF: // No SACT calculation whatsoever
        act.lnGam[j] = 0.0;
        act.lnSACT[j] = 0.0;
        act.lnGammF[j] = 0.0;
        act.lnSAC[ja][0] = 0.0;
        act.lnSAC[ja][1] = 0.0;
        act.lnSAC[ja][2] = 0.0;
        break;
      case SAT_SOLV: // Neutral surface site (e.g. >O0.5H@ group)
                     // applies to the whole surface type!  TBD
        /*      XSs = 0.0;   // calc total moles on all sites on surface type
              for (i = 0; i < MNST; i++)
                XSs += act.D[i][ist];
              XSkC = XSs / XVk / Mm * 1e6 // total non-solvent surf.species
                     / act.MASDT[ka][ist][MSDT_FSUTSA] / act.Aalp[k] /
                     1.66054; // per nm2
              XS0 = fabs(act.MASDJ[ja][PI_DEN]);
              SATst = pa_p->DNS * 1.66054 * act.Aalp[k] / XS0;
              XS0 = XS0 / act.Aalp[k] / 1.66054;
              if (pa_p->PC <= 2)
                rIEPS = pa_p->IEPS * XS0; // relative IEPS
              if (XSkC < 0.0)
                XSkC = 0.0;
              if (XSkC >= XS0) // Limits
                XSkC = XS0 - 2.0 * rIEPS;
              q1 = XS0 - XSkC;
              if ((pa_p->PC == 3 && !act.W1) || pa_p->PC != 3) {
                q2 = rIEPS * XS0;
                if (q1 > q2)
                  q2 = q1;
              } else {
                q2 = q1;
                if (q2 <= 1e-22)
                  q2 = 1e-22;
              }
              ISAT = log(XS0) - log(q2);
              act.lnGam[j] = ISAT + log(SATst);
              act.lnSAC[ja][0] = ISAT;
              act.lnSAC[ja][1] = log(SATst);
              */
        act.lnGam[j] = 0.0;
        act.lnSACT[j] = 0.0;
        act.lnGammF[j] = 0.0;
        act.lnSAC[ja][0] = 0.0;
        act.lnSAC[ja][1] = 0.0;
        act.lnSAC[ja][2] = 0.0;
        break;
      default:
        act.lnGam[j] = 0.0;
        act.lnSACT[j] = 0.0;
        act.lnGammF[j] = 0.0;
        act.lnSAC[ja][0] = 0.0;
        act.lnSAC[ja][1] = 0.0;
        act.lnSAC[ja][2] = 0.0;
        break;
      }
    }
    // Raw lnGam[j] = lnSACT + lnGammF without artificial -0.2 shift or
    // status=101 SIA abort
  } // j
  return status;
}

// Total denticity of surface species (binding to one or more site types)
long int TActivity::denticity_total(long int j) {
  long int i, dent_total = 0; //, dent_types = 0;
  for (i = 0; i < NSURFSITES; i++) {
    //   if (act.XSMD[j][i] > 0)
    //     dentypes++;
    dent_total += act.XSMD[j][i];
  }
  return dent_total;
}

// Number of different site types binding to this surface species
long int TActivity::denticity_num_site_types(long int j) {
  long int i, dent_types = 0; // , dent_total = 0;
  for (i = 0; i < NSURFSITES; i++) {
    if (act.XSMD[j][i] > 0)
      dent_types++;
    //    dent_total += act.XSMD[j][i];
  }
  return dent_types;
}

// Evaluating q2 difference used in SACT isotherms
// GamJS - surface density the surface species in 1/nm2 (GamJ)
// GamC - total site density or total surface density in 1/nm2 (GamC)
double TActivity::update_q2_gamma(double GamJS, double GamC,
                                  long int denticity) {
  double delta = (denticity > 0) ? (double)denticity : 1.0;
  double rIEPS = act.IEPS * GamC; // relative IEPS
  if (rIEPS <= 0.0 || rIEPS > 0.05 * GamC)
    rIEPS = 1e-3 * GamC;
  if (GamJS < 0.0)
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
double TActivity::update_q2_theta(double thetaS, double thetaC,
                                  long int denticity) {
  double delta = (denticity > 0) ? (double)denticity : 1.0;
  double tIEPS = act.IEPS * thetaC; // relative IEPS for theta
  if (tIEPS <= 0.0 || tIEPS > 0.05 * thetaC)
    tIEPS = 1e-3 * thetaC;
  if (thetaS < 0.0)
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
//--------------------- End of s_activity2.cpp ---------------------------
