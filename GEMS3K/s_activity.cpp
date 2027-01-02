//-------------------------------------------------------------------
// $Id: s_activity.cpp 771 2012-12-13 13:07:43Z kulik $
//
/// \file s_activity.cpp
/// Implementation of chemistry-specific functions (concentrations,
/// activity coefficients, adsorption models etc.)
/// for the IPM convex programming Gibbs energy minimization algorithm
//
// Copyright (c) 2014  D.Kulik, A.Leal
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
#include "activities.h"
#include "ms_multi.h"
#include "node.h"
#include "v_service.h"

// These methods largely duplicate same-named methods from the TNode class
//   (see node_activities.cpp)

void TActivity::setTemperature(double T) {
  if (T > 0. && T < 1e9) {
    ACTIVITY *ap = GetActivityDataPtr();
    ap->TK = T;
    ap->RT = T * R_CONSTANT;
  }
}

// set pressure (in units of Pa)
void TActivity::setPressure(double P) {
  if (P >= 0. && P < 1e12) {
    ACTIVITY *ap = GetActivityDataPtr();
    ap->P = P / bar_to_Pa;
  }
}

// compute standard Gibbs energies (so far only P,T interpolation)
void TActivity::updateStandardGibbsEnergies() {
  bool norm = false;
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->tpp_G[j] = cno->DC_G0(j, ap->P, ap->TK, norm);
  }
}

void TActivity::updateStandardVolumes() {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->Vol[j] = cno->DC_V0(j, ap->P, ap->TK) * bar_to_Pa * 10.;
  }
}

void TActivity::updateStandardEnthalpies() {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->H0[j] = cno->DC_H0(j, ap->P, ap->TK);
  }
}

void TActivity::updateStandardEntropies() {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->S0[j] = cno->DC_S0(j, ap->P, ap->TK);
  }
}

void TActivity::updateStandardHeatCapacities() {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->Cp0[j] = cno->DC_Cp0(j, ap->P, ap->TK);
  }
}

void TActivity::updateThermoData(bool norm) {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->tpp_G[j] = cno->DC_G0(j, ap->P, ap->TK, norm);
    ap->Vol[j] = cno->DC_V0(j, ap->P, ap->TK) * 10. * bar_to_Pa;
    ap->H0[j] = cno->DC_H0(j, ap->P, ap->TK);
    ap->S0[j] = cno->DC_S0(j, ap->P, ap->TK);
    ap->Cp0[j] = cno->DC_Cp0(j, ap->P, ap->TK);
  }
}

// set speciation (in units of moles)
void TActivity::setSpeciation(const double *n) {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->Y[j] = n[j] * ap->SizeFactor;
    ap->X[j] = n[j] * ap->SizeFactor;
    //        ap.XY[j] *= ScFact;
    //        ap.XU[j] *= ScFact;
  }
  this->TotalPhasesAmounts(ap->X, ap->XF, ap->XFA);
  this->TotalPhasesAmounts(ap->Y, ap->YF, ap->YFA);
}

// compute concentrations in all phases
void TActivity::updateConcentrations() {
  ACTIVITY *ap = GetActivityDataPtr();
  this->CalculateConcentrations(ap->X, ap->XF, ap->XFA);
}

// compute activity coefficients
void TActivity::updateActivityCoefficients() {
  //   ACTIVITY* ap = atp->GetActivityDataPtr();
  /* long int retCode = */ this->CalculateActivityCoefficients(LINK_UX_MODE);
  //   if(retCode)
  // Errors
}

// compute primal chemical potentials
void TActivity::updateChemicalPotentials() {
  ACTIVITY *ap = GetActivityDataPtr();
  this->PrimalChemicalPotentials(ap->F, ap->Y, ap->YF, ap->YFA);
}

// compute primal activities
void TActivity::updateActivities() {
  ACTIVITY *ap = GetActivityDataPtr();
  for (long int j = 0; j < csd->nDC; j++) {
    ap->lnAct[j] = ap->F[j] - ap->tpp_G[j] / ap->RT;
  }
}

void TActivity::updateChemicalData() {
  updateConcentrations();
  updateActivityCoefficients();
  updateChemicalPotentials();
  updateActivities();
}

//-------------------------------------------------------------
// setting defaults in TActivity class data
void TActivity::set_def() { ; }

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Internal memory allocation for IPM performance optimization
/// (since version 2.2.0)
//
void TActivity::Alloc_A_B(long int newN) {
  if (AA && BB && (newN == sizeN))
    return;
  Free_A_B();
  AA = new double[newN * newN];
  BB = new double[newN];
  sizeN = newN;
}

void TActivity::Free_A_B() {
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

#define a(j, i) ((*(act.A + (i) + (j) * act.N)))
/// Building an index list of non-zero elements of the matrix act.A
void TActivity::Build_compressed_xAN() {
  long int ii, jj, k;

  // Calculate number of non-zero elements in A matrix
  k = 0;
  for (jj = 0; jj < act.L; jj++)
    for (ii = 0; ii < act.N; ii++)
      if (fabs(a(jj, ii)) > 1e-12)
        k++;

  // Free old memory allocation
  Free_compressed_xAN();

  // Allocate memory
  arrL = new long int[act.L + 1];
  arrAN = new long int[k];

  // Set indexes in the index arrays
  k = 0;
  for (jj = 0; jj < act.L; jj++) {
    arrL[jj] = k;
    for (ii = 0; ii < act.N; ii++)
      if (fabs(a(jj, ii)) > 1e-12) {
        arrAN[k] = ii;
        k++;
      }
  }
  arrL[jj] = k;
}
#undef a

void TActivity::Free_compressed_xAN() {
  if (arrL) {
    delete[] arrL;
    arrL = 0;
  }
  if (arrAN) {
    delete[] arrAN;
    arrAN = 0;
  }
}

void TActivity::Free_internal() {
  Free_compressed_xAN();
  Free_A_B();
}

/// Internal memory allocation for IPM performance optimization
void TActivity::Alloc_internal() {
  // optimization 08/02/2007
  Alloc_A_B(act.N);
  Build_compressed_xAN();
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating value of dual chemical potential of j-th dependent component
///     performance optimized version  (February 2007)
double TActivity::DC_DualChemicalPotential(double U[], double AL[], long int N,
                                           long int j) {
  long int i, ii;
  double Nu = 0.0;
  for (i = arrL[j]; i < arrL[j + 1]; i++) {
    ii = arrAN[i];
    if (ii >= N)
      continue;
    Nu += U[ii] * (AL[ii]);
  }
  return Nu;
}
//    for( long int i=0; i<N; i++ )  // obsolete straightforward loop
//         Nu += U[i]*AL[i];
//
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating total amounts of phases
//
void TActivity::TotalPhasesAmounts(double X[], double XF[], double XFA[]) {
  long int jj, j, i, k;
  double XFw, XFs, x;

  j = 0;
  for (k = 0; k < act.FI; k++) { // cycle by phases
    i = j + act.L1[k];
    XFw = 0.0;
    XFs = 0.0; // calculating mole amount of carrier (solvent/sorbent)
    for (jj = j; jj < i; jj++) {
      x = X[jj];
      if (act.DCCW[jj] == DC_ASYM_CARRIER && act.FIs)
        XFw += x;
      else
        XFs += x;
    }
    XF[k] = XFw + XFs;
    if (k < act.FIs)
      XFA[k] = XFw;
    j = i;
  }
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Corrections to primal chemical potentials F0[j]
///  of j-th species in k-th phase among IPM main iterations.
///  Returns double value of corrected chem. potential.
///  If error, returns +7777777 J/mole.
//  Last modif. 05 Jan 2000 by DK to include BSM EDL model.
double TActivity::DC_PrimalChemicalPotentialUpdate(long int j, long int k) {
  long int ja = 0, ist, jc = -1, ka = 0;
  double F0 = 0.0, Fold, Mk = 0.0;
  double FactSur, FactSurT;
  double psiA, psiB, psiC, CDA, CDB, CDC, Ez, CoulombA = 0.0, CoulombB = 0.0,
                                              CoulombC = 0.0;
  // double FactSur, FactSurT;

  Fold = act.F0[j]; // No old sorption models in this implementation!
  if (act.FIa > 0 && j < act.Ls && j >= act.Ls - act.Lads) {
    ka = k - (act.FIs - act.FIa);
    ja = j - (act.Ls - act.Lads);
    if (act.SATX[ja][XL_EM] >= 0)
      jc = -1;
    // Workaround 08.02.2011 by DK to prevent crash on inconsistent sorption DC
    if (jc >= act.L1[k])
      jc = -1;
  }
  if (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_POLYEL) {
    if (k < act.FIs && act.XFA[k] > 1e-12) {
      if (jc < 0) // phase (carrier) molar mass g/mkmol
        Mk = act.FWGTS[k] / act.XFA[k] * 1e-6;
      else
        Mk = act.MM[jc] * (act.X[jc] / act.XFA[k]) * 1e-6;
      // DC carrier molar mass g/mkmol
    }
  }
  switch (act.DCC[j]) { // analyse species class code
  case DC_SCP_CONDEN:
  case DC_AQ_PROTON:
  case DC_AQ_ELECTRON:
  case DC_AQ_SPECIES:
  case DC_AQ_SURCOMP:
  case DC_GAS_COMP:
  case DC_GAS_H2O:
  case DC_GAS_CO2:
  case DC_GAS_H2:
  case DC_GAS_N2:
  case DC_AQ_SOLVENT:
  case DC_AQ_SOLVCOM:
  case DC_SOL_IDEAL:
  case DC_SOL_MINOR:
  case DC_SOL_MAJOR:
  case DC_SOL_MINDEP:
  case DC_SOL_MAJDEP:
    F0 = act.lnGmM[j];
    break;
    // adsorption
  case DC_SUR_GROUP:
  case DC_SUR_COMPLEX:
  case DC_SUR_IPAIR:
  case DC_SUR_SPECIES:
  case DC_SCM_SPECIES:
  case DC_IESC_A:
  case DC_IEWC_B:
    if (!act.Lads || !act.FIa) // Foolproof - to prevent crash  DK 22.12.2009
      break;
    F0 = act.lnGmM[j]; // + act.lnGam[j];
                       // Surface type to which this surface species belongs
    ist = act.SATX[ja][SURSP_ALLOC_SURFTYPE];
    // reading out the computed surface plane potentials
    psiA = act.XpsiA[ka][ist];
    psiB = act.XpsiB[ka][ist];
    psiC = act.XpsiC[ka][ist];
    // Getting surface species formula charge
    Ez = double(act.EZ[j]);
    if (act.mCDc) {
      // SCM Modernization: charges from mCDc[ja][0..1]
      CDA = act.mCDc[ja][CHARGE_ON_A]; // sp.charge on A (0) plane
      CDB = act.mCDc[ja][CHARGE_ON_B]; // sp.charge on B (beta) plane
      CDC = act.mCDc[ja][CHARGE_ON_C]; // sp.charge on C (gamma) plane
      // Contributions to Coulomb term of chemical potential
      CoulombA += psiA * CDA * act.FRT;
      CoulombB += psiB * CDB * act.FRT;
      CoulombC += psiC * CDC * act.FRT;
      act.CTerms[j] = CoulombA + CoulombB +
                      CoulombC; // Collecting Coulomb terms for surface species
    } else {
      CoulombA += psiA * Ez * act.FRT; // Charge distro array not provided
      act.CTerms[j] = CoulombA; // Collecting Coulomb terms for surface species
    }
    // Internal bracketing of Coulomb term (safety overflow guard; ~770 mV at 25 C for |z|=1,
    // ~385 mV for |z|=2) without premature saturation within physical EDL potential ranges.
    if (act.CTerms[j] > 30.0)
      act.CTerms[j] = 30.0;
    else if (act.CTerms[j] < -30.0)
      act.CTerms[j] = -30.0;

    F0 += act.CTerms[j];
    if (act.lnSAC) // W-07: store Coulomb term in lnSAC[][3] (matches ipm_chemical.cpp)
      act.lnSAC[ja][3] = act.CTerms[j];

    if (act.PHC[k] == PH_SORPTION ||
        act.PHC[k] == PH_POLYEL) { // only sorption phases w/o site balances
      if (/*Mk > 1e-9 &&*/ jc < 0) // Mk is carrier molar mass in g/mkmol
      { // W-01: include surface-domain area fraction
        // act.MASDT[ka][ist][MSDT_FSUTSA] into FactSur; FactSurT log term unused
        const double f_area_st =
            (act.MASDT && ka >= 0 && ka < act.FIa && ist >= 0 && ist < MNST)
                ? act.MASDT[ka][ist][MSDT_FSUTSA]
                : 1.0;
        FactSur = act.FWGTS[k] / act.XFA[k] * act.Aalp[k] * f_area_st *
                  act.DNS * 1.66054 / 1e6; //  moles/moles
        // FactSur is adsorbed amount at st. surf. density per mole of sorbent
        F0 -= FactSur / (1. + FactSur); // Eq (5.8)
      }
    }
    break;
  case DC_PEL_CARRIER:
  case DC_SUR_MINAL:           // constant charge of carrier - not completed
  case DC_SUR_CARRIER:         // Mk is carrier molar mass in g/mkmol
    F0 = act.lnGmM[j];         // May be obsolete!!! 4.11.2026
    if (!act.Lads || !act.FIa) // Foolproof - to prevent crash DK 22.12.2009
      break;
    if (act.PHC[k] == PH_SORPTION ||
        act.PHC[k] == PH_POLYEL) { // only sorption phases w/o site balances
      // FactSur = Mk * (pm.Aalp[k]) * pa_p->DNS * 1.66054;
      FactSur =
          act.FWGTS[k] / act.XFA[k] * act.Aalp[k] * act.DNS * 1.66054 / 1e6;
      F0 -= FactSur / (1. + FactSur);
      F0 += FactSur; // Eq (5.9)
    }
    break;
  default:
    break;
  }
  F0 += act.lnGam[j];
  // No smoothing factor either (internal in GEMIPM3)
  //    if( k >= act.FIs )
  return F0;
  // Smoothing procedure for highly non-ideal systems
  //    if( act.sMod[k][SGM_MODE] != SM_IDEAL )  // check this condition for
  //    sublattice SS models!
  // || act.sMod[k][SCM_TYPE] != SC_NNE )  // changed, 14.07.2009 (TW)
  //    {
  //        double SmoSensT = 1e-5;   // to be adjusted
  //        dF0 = F0 - Fold;
  //        if( act.X[j] > min( act.lowPosNum, act.DcMinM ) && fabs( dF0 ) >=
  //        SmoSensT )
  //       	    F0 = Fold + dF0 * SmoothingFactor();    //
  //       Changed 18.06.2008 DK
  //    }
  //    return F0;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of DC primal chemical potential F.
/// From moles of DC Y[], total moles of phase YF[] and DC partial
/// molar Gibbs energy gT (obtained from act.G[]) which includes
/// activity coefficient terms.
/// On error returns F = +7777777.
double TActivity::DC_PrimalChemicalPotential(
    double G,      ///< gT0+gEx
    double logY,   ///< ln x
    double logYF,  ///< ln Xa
    double asTail, ///< asymmetry non-log term or 0 for symmetric phases
    double logYw,  ///< ln Xv
    char DCCW      ///< generalized species class code
) {
  double F;
  switch (DCCW) {
  case DC_SINGLE:
    F = G;
    break;
  case DC_ASYM_SPECIES:
    F = G + logY - logYw + asTail;
    break;
  case DC_ASYM_CARRIER:
    F = G + logY - logYF + asTail + 1.0 - 1.0 / (1.0 - asTail);
    break;
  case DC_SYMMETRIC:
    F = G + logY - logYF;
    break;
  default:
    F = 7777777.;
  }
  return F;
}

// Kernel functions of IPM - rewritten by DK for adsorption
//
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// VJ - Update of primal chemical potentials
//
void TActivity::PrimalChemicalPotentials(double F[], double Y[], double YF[],
                                         double YFA[]) {
  long int i, j, k;
  double NonLogTerm = 0., v, /*Yw,*/ Yf, YFk, logXw = 0.0,
         logYFk = 0.0; //, aqsTail; // v is debug variable

  for (j = 0; j < act.L; j++)
    F[j] = 0;

  j = 0;
  for (k = 0; k < act.FI; k++) { // loop over phases
    i = j + act.L1[k];
    NonLogTerm = 0.;
    // Skip vanished phases, but keep aqueous phase active whenever YF[0] > DSM
    // even if water Y[LO] <= XwMinM so remaining solutes retain valid +101 RT
    // chemical potentials matching GX() and drain into gas/solids.
    if (act.L1[k] == 1L && YF[k] < act.PhMinM)
      goto NEXT_PHASE;
    if (YF[k] <= act.DSM)
      goto NEXT_PHASE;

    YFk = 0.0;
    Yf = YF[k]; // calculate number of moles of carrier
    if (act.FIs && k < act.FIs)
      YFk = YFA[k];
    if (Yf >= 1e6) { // error - will result in zerodivide!
      Error(
          "E13IPM: PrimalChemicalPotentials():",
          std::string("Broken phase amount from primal approximation: Phase " +
                      char_array_to_string(act.SF[k], 20) +
                      "  Yf= " + std::to_string(Yf)));
      //           Yf = act.YFk;
    }
    if (act.PHC[k] == PH_AQUEL && Y[act.LO] <= act.XwMinM) {
      logXw = -101.0;
      NonLogTerm = 0.0;
    } else if ((act.PHC[k] == PH_AQUEL && YFk >= act.XwMinM) ||
               (act.PHC[k] == PH_SORPTION && YFk >= act.ScMinM) ||
               (act.PHC[k] == PH_POLYEL && YFk >= act.ScMinM)) {
      logXw = log(YFk);
      if (k >= act.FIs || act.sMod[k][SPHAS_TYP] != SM_AQPITZ) {
        NonLogTerm = 1. - YFk / Yf;
      }
#ifdef NOMUPNONLOGTERM
      NonLogTerm = 0.0;
#endif
    }
    if (act.L1[k] > 1) {
      logYFk = log(Yf);
    }
    if (act.PHC[k] == PH_AQUEL) { // ln moles of solvent in aqueous phase
                                  // Yw = YFk;
                                  // aqsTail = NonLogTerm;
    }
    for (; j < i; j++) { //  cycle by DC
      if (Y[j] < act.DcMinM)
        continue; // exception by minimum DC quantity
                  // calculate chemical potential of j-th DC
      v = DC_PrimalChemicalPotential(act.G[j], log(Y[j]), logYFk, NonLogTerm,
                                     logXw, act.DCCW[j]);
      F[j] = v;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  //    if( Yw >= DSM ) // act.lowPosNum*1e3 )
  //       logXw = log(Yw);
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of a species contribution to the total Gibbs energy G(X)
/// of the system. On error returns +7777777.
//
double TActivity::DC_GibbsEnergyContribution(
    double G,     ///< gT0+gEx
    double x,     ///< x - mole amount of species
    double logXF, ///< ln Xa - mole amount of phase
    double logXw, ///< ln Xv - mole amount of the solvent/sorbent
    char DCCW     /// generalized species class code
) {
  double Gi;

  switch (DCCW) {
  case DC_ASYM_SPECIES:
    Gi = x * (G + log(x) - logXw);
    break;
  case DC_ASYM_CARRIER:
  case DC_SYMMETRIC:
    Gi = x * (G + log(x) - logXF);
    break;
  case DC_SINGLE:
    Gi = G * x;
    break;
  default:
    Gi = 7777777.;
  }
  return Gi;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of the total Gibbs energy of the system G(X)
/// and copying of Y, YF vectors into X,XF, respectively.
///  Parameter LM is the IPM step size for calculation of new
///  quantities of all species (vector X[]) using the direction
///  of descent (MU[] vector). If LM == 0, this function
///  just copies vector Y[] into X[].
///  \return of G(X) in moles.
//
double TActivity::GX(double /*LM*/) {
  long int i, j, k;
  double x, XF, XFw, FX, Gi; // debug variable
                             //    double const1= act.lowPosNum*10.,
                             //           const2 = act.lowPosNum*1000.;
                             /*
                                 if( LM < act.lowPosNum )     // copy vector Y into X
                                     for(i=0;i<act.L;i++)
                                         act.X[i]=act.Y[i];
                                 else  // calculate new values of X
                                     for(i=0;i<act.L;i++ )
                                     {  // gradient vector act.MU - the direction of descent!
                                         act.X[i]=act.Y[i]+LM*act.MU[i];
                             //            if( act.X[i] <  act.lowPosNum )   // this is the Ls set cutoff
                             !!!!!!!!!!                            if( act.X[i] <  act.DcMinM )
                             act.X[i]=0.;
                                     }
                                 // calculate new total quantities of phases
                                 TotalPhasesAmounts( act.X, act.XF, act.XFA );
                             */
  // calculating G(X)
  FX = 0.;
  j = 0;
  for (k = 0; k < act.FI; k++) { // loop for phases
    i = j + act.L1[k];
    act.logXw = -101.;
    XFw = 0.0; // calculating mole amount of the solvent/sorbent
    if (act.FIs && k < act.FIs)
      XFw = act.XFA[k];
    //       if( XFw > const1 )
    if ((act.PHC[k] == PH_AQUEL && XFw >= act.XwMinM) ||
        (act.PHC[k] == PH_SORPTION && XFw >= act.ScMinM) ||
        (act.PHC[k] == PH_POLYEL && XFw >= act.ScMinM))
      act.logXw = log(XFw);

    XF = act.XF[k];
    if (!(act.FIs && k < act.FIs)) {
      if (XF < act.PhMinM)
        goto NEXT_PHASE;
    } else if (XF < act.DSM && act.logXw < -100.)
      goto NEXT_PHASE;

    act.logYFk = log(XF);

    for (; j < i; j++) { // DCs (species)
      x = act.X[j];
      if (x < act.DcMinM)
        continue;
      // calculating increment of G(x)
      // Gi = DC_GibbsEnergyContribution( act.G[j], x, act.logYFk, act.logXw,
      //                     act.DCCW[j] );
      // call replaced here by inline variant for higher performance
      switch (act.DCCW[j]) {
      case DC_ASYM_SPECIES:
        Gi = x * (act.G[j] + log(x) - act.logXw);
        break;
      case DC_ASYM_CARRIER:
      case DC_SYMMETRIC:
        Gi = x * (act.G[j] + log(x) - act.logYFk);
        break;
      case DC_SINGLE:
        Gi = act.G[j] * x;
        break;
      default:
        Gi = 7777777.;
      }
      FX += Gi;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  return (FX);
}

/// Conversion of g(T,P) value for DCs into the uniform cj scale.
/// \param k - index of phase, \param j - index DC in phase
/// \return if error code, returns 777777777.
//
double TActivity::ConvertGj_toUniformStandardState(double g0, long int j,
                                                   long int k) {
  double G, YOF = 0;

  G = g0 / act.RT;
  if (act.YOF)
    YOF = act.YOF[k]; // should be already normalized (J/mol/RT)
  // Calculation of standard concentration scaling terms
  switch (act.DCC[j]) { // Aqueous electrolyte
  case DC_AQ_PROTON:
  case DC_AQ_ELECTRON:
  case DC_AQ_SPECIES:
  case DC_AQ_SURCOMP:
    G += act.ln5551;
    // calculate molar mass of solvent
    [[fallthrough]];
  case DC_AQ_SOLVCOM:
  case DC_AQ_SOLVENT:
    if (noZero(YOF))
      G += YOF; // In GEMS3K, YOF[k] is the only way to influence G directly

    break;
  case DC_GAS_COMP: // gases except H2O and CO2
  case DC_GAS_H2O:  // index to switch off?
  case DC_GAS_CO2:
  case DC_GAS_H2:
  case DC_GAS_N2:
  case DC_SOL_IDEAL:
  case DC_SOL_MINOR:
  case DC_SOL_MAJOR: // changed by DK on 4.12.2006
  case DC_SOL_MINDEP:
  case DC_SOL_MAJDEP:
  case DC_SCM_SPECIES:
    if (act.PHC[k] == PH_GASMIX || act.PHC[k] == PH_FLUID ||
        act.PHC[k] == PH_PLASMA) {
      //        if( act.Pparc[j] != 1.0 && act.Pparc[j] > 1e-30 )
      //           G += log( act.Pparc[j] ); // log partial pressure/fugacity
      //        else
      G += log(act.P); // log general pressure (changed 04.12.2006)
    }
    // non-electrolyte condensed mixtures
    [[fallthrough]];
  case DC_SCP_CONDEN: // single-component phase
  case DC_SUR_MINAL:
  case DC_SUR_CARRIER:
  case DC_PEL_CARRIER:
    if (noZero(YOF))
      G += YOF;
    break;
  case DC_SUR_GROUP:
  case DC_SUR_COMPLEX:
  case DC_SUR_IPAIR:
  case DC_SUR_SPECIES:
  case DC_IESC_A:
  case DC_IEWC_B:
    if (act.PHC[k] != PH_ADSSBEIL)
      G += act.ln5551;
    break;
  default: // error - returning 7777777
    return 7777777.;
  }
  return G;
}

/// Converting DC class codes into generic internal codes of IPM
//
void TActivity::ConvertDCC() {
  long int i, j, k, iRet = 0;
  char DCCW;

  j = 0;
  for (k = 0; k < act.FI; k++) { // phase loop
    i = j + act.L1[k];
    if (act.L1[k] == 1) {
      act.DCCW[j] = DC_SINGLE;
      goto NEXT_PHASE;
    }
    for (; j < i; j++) {  // DC loop
      switch (act.DCC[j]) // select v_j expression
      {
      case DC_SCP_CONDEN:
        DCCW = DC_SINGLE;
        break;
      case DC_GAS_COMP:
      case DC_GAS_H2O:
      case DC_GAS_CO2:
      case DC_GAS_H2:
      case DC_GAS_N2:
      case DC_SOL_IDEAL:
      case DC_SOL_MINOR:
      case DC_SOL_MAJOR:
      case DC_SOL_MINDEP:
      case DC_SOL_MAJDEP:
      case DC_SCM_SPECIES:
        DCCW = DC_SYMMETRIC;
        break;
      case DC_AQ_PROTON:
      case DC_AQ_ELECTRON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        DCCW = DC_ASYM_SPECIES;
        break;
      case DC_AQ_SOLVCOM:
      case DC_AQ_SOLVENT:
        DCCW = DC_ASYM_CARRIER;
        break;
      case DC_SUR_GROUP:
        // W-08: treat '@' consistently with other surface species in PH_ADSSBEIL
        if (act.PHC[k] == PH_ADSSBEIL)
          DCCW = DC_SYMMETRIC;
        else
          DCCW = DC_ASYM_SPECIES;
        break;
        // Remapping
      case DC_IESC_A:
      case DC_IEWC_B:
      case DC_SUR_SPECIES:
      case DC_SUR_IPAIR:
      case DC_SUR_COMPLEX:
        if (act.PHC[k] == PH_ADSSBEIL)
          DCCW = DC_SYMMETRIC;
        else
          DCCW = DC_ASYM_SPECIES;
        act.DCC[j] = DC_SUR_SPECIES;
        break;
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER:
      case DC_PEL_CARRIER:
        DCCW = DC_ASYM_CARRIER;
        break;
      default:
        if (isdigit(act.DCC[j])) {
          if (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_POLYEL ||
              act.PHC[k] == PH_ADSSBEIL) {
            DCCW = DC_ASYM_SPECIES;
            break;
          }
        }
        DCCW = DC_SINGLE;
        iRet++; // error the class code
      }
      act.DCCW[j] = DCCW;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  ErrorIf(iRet > 0, "E19IPM: ConvertDCC()",
          "Invalid DC class code. Memory corruption?");
}

/// Get the index of volume IC ("Vv") for the volume balance constraint
long int TActivity::getXvolume() {
  long int ii, ret = -1;
  for (ii = act.N - 1; ii >= 0; ii--) {
    if (act.ICC[ii] == IC_VOLUME) {
      ret = ii;
      break;
    }
  }
  return ret;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of (logarithmic) stability indexes logSI for all phases
//
void TActivity::StabilityIndexes(void) {
  long int L1k, k, j, jb = 0;
  double ln_ax_dual, gamma_primal, x_estimate, StabIndex, logSI;
  double lnFmol =
      log(H2O_mol_to_kg); // may not work with mixed-solvent electrolyte
  double lnPc = 0., Xw = 1., lnXw = 0., lnFugPur = 0., YFk;
  bool fRestore;
  char sModPT = SM_UNDEF;

  if (act.P > 1e-29)
    lnPc = log(act.P);
  if (act.PHC[0] == PH_AQUEL &&
      act.YFA[0] >= act.XwMinM) // number of moles of solvent
  {
    Xw = act.YFA[0] / act.YF[0];
    lnXw = log(Xw);
  }
  jb = 0;
  for (k = 0; k < act.FI; k++) {
    L1k = act.L1[k]; // Number of components in the phase
    YFk = act.YF[k];
    StabIndex = 0.;
    fRestore = false;

    const bool is_mode_a_sorp =
        (act.PHC[k] == PH_SORPTION || act.PHC[k] == PH_POLYEL);
    long int ka_sorp = -1;
    double lnXfa_k = 0.0;
    double Mk_carr = 0.0;
    double FactSur_carr = 0.0;
    if (is_mode_a_sorp && act.FIa > 0 && act.Lads > 0) {
      ka_sorp = k - (act.FIs - act.FIa);
      if (k < act.FIs && act.YFA[k] > act.DSM && YFk > act.DSM) {
        lnXfa_k = log(act.YFA[k] / YFk);
      }
      if (k < act.FIs && act.XFA[k] > 1e-12 && act.FWGTS && act.FWGTS[k] > 0.0) {
        Mk_carr = act.FWGTS[k] / act.XFA[k];
      } else {
        double sum_mm = 0.0;
        long int n_carr = 0;
        for (long int jj = jb; jj < jb + L1k; ++jj) {
          if (act.DCC[jj] == DC_SUR_CARRIER || act.DCC[jj] == DC_PEL_CARRIER ||
              act.DCC[jj] == DC_SUR_MINAL) {
            sum_mm += act.MM[jj];
            ++n_carr;
          }
        }
        if (n_carr > 0)
          Mk_carr = sum_mm / static_cast<double>(n_carr);
      }
      if (Mk_carr > 0.0 && act.Aalp && act.Aalp[k] > 0.0) {
        FactSur_carr = Mk_carr * act.Aalp[k] * act.DNS * 1.66054e-6;
      }
    }

    // When aqueous phase is dry/eliminated (YFA[0] < XwMinM) and charge balance is
    // active, u[Zz] is an arbitrary gauge when NR = N - 1. Find the unique
    // electroneutral gauge shift delta_uZ in log-space before clamping.
    bool aq_dry_use_shift = false;
    bool aq_dry_skip_charged = false;
    double aq_dry_delta_uZ = 0.0;
    if (k == 0 && act.PHC[0] == PH_AQUEL && act.YFA[0] < act.XwMinM && act.E &&
        act.Ls >= L1k && act.EZ) {
      struct DryAqIon {
        double L;
        double z;
      };
      std::vector<DryAqIon> ions;
      ions.reserve(static_cast<size_t>(L1k));
      bool has_pos = false, has_neg = false;
      double m_pos = -1e300, m_neg = -1e300;
      for (j = jb; j < jb + L1k; j++) {
        const double zj = act.EZ[j];
        if (!noZero(zj))
          continue;
        double g = act.Gamma[j];
        if (YFk <= act.DSM && act.K2 && !essentiallyEqual(act.GamFs[j], 1.0) &&
            essentiallyEqual(act.Gamma[j], 1.0)) {
          g = act.GamFs[j];
        }
        if (g < 1e-33 || g > 1e33)
          g = 1.0;
        double Lj = lg_to_ln * act.Y_la[j];
        switch (act.DCC[j]) {
        case DC_AQ_ELECTRON:
        case DC_AQ_PROTON:
        case DC_AQ_SPECIES:
        case DC_AQ_SURCOMP:
          Lj -= lnFmol - lnXw;
          break;
        default:
          break;
        }
        Lj -= log(g);
        if (!std::isfinite(Lj))
          continue;
        ions.push_back({Lj, zj});
        if (zj > 0.0) {
          has_pos = true;
          m_pos = std::max(m_pos, Lj / zj);
        } else {
          has_neg = true;
          m_neg = std::max(m_neg, Lj / (-zj));
        }
      }
      if (has_pos && has_neg) {
        auto eval_g = [&](double d, double &g_val, double &g_deriv) {
          double max_p = -1e300, max_n = -1e300;
          for (const auto &ion : ions) {
            const double t = ion.L + ion.z * d + log(fabs(ion.z));
            if (ion.z > 0.0)
              max_p = std::max(max_p, t);
            else
              max_n = std::max(max_n, t);
          }
          double sp = 0.0, sn = 0.0, dp = 0.0, dn = 0.0;
          for (const auto &ion : ions) {
            if (ion.z > 0.0) {
              const double w =
                  exp(ion.L + ion.z * d + log(ion.z) - max_p);
              sp += w;
              dp += ion.z * w;
            } else {
              const double w =
                  exp(ion.L + ion.z * d + log(-ion.z) - max_n);
              sn += w;
              dn += (-ion.z) * w;
            }
          }
          const double log_sp = max_p + log(sp);
          const double log_sn = max_n + log(sn);
          g_val = log_sp - log_sn;
          g_deriv = (dp / sp) + (dn / sn);
        };
        double d = 0.5 * (m_neg - m_pos);
        double gv = 0.0, gd = 1.0;
        eval_g(d, gv, gd);
        double lo = d, hi = d;
        if (gv < 0.0) {
          double step = std::max(1.0, fabs(gv));
          for (int it = 0; it < 60; ++it) {
            hi = lo + step;
            eval_g(hi, gv, gd);
            if (gv >= 0.0)
              break;
            lo = hi;
            step *= 2.0;
          }
        } else if (gv > 0.0) {
          double step = std::max(1.0, fabs(gv));
          for (int it = 0; it < 60; ++it) {
            lo = hi - step;
            eval_g(lo, gv, gd);
            if (gv <= 0.0)
              break;
            hi = lo;
            step *= 2.0;
          }
        }
        d = 0.5 * (lo + hi);
        for (int it = 0; it < 30; ++it) {
          eval_g(d, gv, gd);
          if (fabs(gv) < 1e-11 ||
              (hi - lo) < 1e-12 * (1.0 + fabs(d)))
            break;
          if (gv < 0.0)
            lo = d;
          else
            hi = d;
          double d_new = (gd > 1e-12) ? (d - gv / gd) : 0.5 * (lo + hi);
          if (!std::isfinite(d_new) || d_new <= lo || d_new >= hi)
            d_new = 0.5 * (lo + hi);
          d = d_new;
        }
        if (std::isfinite(d)) {
          aq_dry_use_shift = true;
          aq_dry_delta_uZ = d;
        }
      } else {
        aq_dry_skip_charged = true;
      }
    }

    for (j = jb; j < jb + L1k;
         j++) { // calculation for all components in all phases
      gamma_primal = act.Gamma[j]; // primal (external) activity coefficient
      if (YFk <= act.DSM) {
        if (!act.K2 &&
            !essentiallyEqual(gamma_primal,
                              1.0)) // can insert because gamma is available
          fRestore = true;
        if (act.K2 && !essentiallyEqual(act.GamFs[j], 1.0) &&
            essentiallyEqual(act.Gamma[j], 1.0)) {
          gamma_primal =
              act.GamFs[j]; // taking saved gamma if the phase was removed
          fRestore = true;
        }
        if (L1k > 1 && act.sMod)
          sModPT = act.sMod[k][SPHAS_TYP];
        if (sModPT == SM_IDEAL)
          fRestore = true; // can always insert a simple ideal solution phase
      } else
        fRestore = true;
      if (gamma_primal < 1e-33 || gamma_primal > 1e33)
        gamma_primal = 1.;

      ln_ax_dual = lg_to_ln * act.Y_la[j]; // DualTh activity
      if (k == 0 && j < act.Ls && act.EZ) {
        if (aq_dry_skip_charged && noZero(act.EZ[j])) {
          ln_ax_dual = -214.0;
        } else if (aq_dry_use_shift) {
          ln_ax_dual += aq_dry_delta_uZ * act.EZ[j];
        }
      }
      if (ln_ax_dual < -777.)
        ln_ax_dual = -777.;
      lnFugPur = act.fDQF[j]; // Pure gas fugacity or end-member DQF parameter

      switch (act.DCC[j]) // choice of corrections for estimated mole fractions
      {
      case DC_AQ_ELECTRON:
      case DC_AQ_PROTON:
      case DC_AQ_SPECIES:
      case DC_AQ_SURCOMP:
        ln_ax_dual -= lnFmol - lnXw;
        break;
      case DC_AQ_SOLVENT:
      case DC_AQ_SOLVCOM:
        break;
      case DC_GAS_COMP:
      case DC_GAS_H2O:
      case DC_GAS_CO2:
      case DC_GAS_H2:
      case DC_GAS_N2:
        ln_ax_dual -= lnPc;
        ln_ax_dual -= lnFugPur;
        break;
      case DC_SCP_CONDEN:
      case DC_SOL_IDEAL:
      case DC_SOL_MINOR:
      case DC_SOL_MAJOR:
      case DC_SOL_MINDEP:
      case DC_SOL_MAJDEP:
      case DC_SCM_SPECIES:
        ln_ax_dual -= lnFugPur;
        break;
      case DC_SUR_GROUP:
      case DC_IESC_A:
      case DC_IEWC_B:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      case DC_SUR_SPECIES:
        if (act.PHC[k] == PH_ADSSBEIL) {
          ln_ax_dual -= lnFugPur;
          if (fabs(act.F0[j]) < 80.0)
            gamma_primal = exp(act.F0[j]);
        } else if (is_mode_a_sorp) {
          double f_area_st = 1.0;
          if (ka_sorp >= 0 && ka_sorp < act.FIa && act.MASDT && act.SATX &&
              j < act.Ls && j >= act.Ls - act.Lads) {
            const long int ja = j - (act.Ls - act.Lads);
            const long int ist = act.SATX[ja][SURSP_ALLOC_SURFTYPE];
            if (ist >= 0 && ist < MNST)
              f_area_st = act.MASDT[ka_sorp][ist][MSDT_FSUTSA];
          }
          const double FactSur_j = FactSur_carr * f_area_st;
          ln_ax_dual -= lnFugPur;
          if (act.lnGmM)
            ln_ax_dual -= act.lnGmM[j];
          if (YFk > act.DSM && act.CTerms && j < act.Ls)
            ln_ax_dual -= act.CTerms[j];
          ln_ax_dual += FactSur_j / (1.0 + FactSur_j); // inverse of Eq (5.8)
          ln_ax_dual += lnXfa_k;                       // x_j/YFA[k] -> x_j/YF[k]
        } else {
          ln_ax_dual -= lnFmol;
        }
        break;
      case DC_PEL_CARRIER:
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER: // sorbent
        ln_ax_dual -= lnFugPur;
        if (is_mode_a_sorp) {
          if (act.lnGmM)
            ln_ax_dual -= act.lnGmM[j];
          ln_ax_dual -= (FactSur_carr - FactSur_carr / (1.0 + FactSur_carr)); // inverse of Eq (5.9)
        }
        break;
      default:
        break; // error in DC class code
      }
      x_estimate =
          exp(ln_ax_dual) / gamma_primal; // estimate of DC concentration
      StabIndex += x_estimate;            // Increment to stability index
      act.NMU[j] =
          log(x_estimate); // may be used for something more constructive
      act.EMU[j] =
          x_estimate; // stored the estimated mole fraction of phase component
    } // for j
    logSI = log10(StabIndex);
    if (fabs(logSI) < log10(act.DSM))
      logSI = 0.;
    act.Falp[k] = logSI; // NormDoubleRound( logSI, 3 );
    if (L1k > 1 && fRestore == false && YFk < act.DSM)
      act.Falp[k] = -1.; // provisional - to indicate impossibility to restore
    jb += act.L1[k];
  } // for k
}

//--------------------- End of s_activity.cpp ---------------------------
