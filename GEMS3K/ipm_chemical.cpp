//-------------------------------------------------------------------
// $Id$
//
/// \file ipm_chemical.cpp
/// Implementation of chemistry-specific functions (concentrations,
/// activity coefficients, adsorption models etc.)
/// for the IPM convex programming Gibbs energy minimization algorithm
//
// Copyright (c) 1992-2012  D.Kulik, S.Dmytriyeva, K.Chudnenko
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
#include "v_detail.h"
#include "v_service.h"

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of max.moles of surface species for SACT stabilization
///  to improve IPM-2 convergence at high SACT values.
///  xj0 values are placed as upper kinetic constraints
//
void TMultiBase::XmaxSAT_IPM2() {
  long int i, j, ja, k, jb, je = 0, ist = 0, iss, si = 0, Cj, iSite[NSURFSITES],
                            ka = 0, isi[NSURFSITES], nsi = 0, dentt = 1,
                            dentsn = 1;
  double XS0, xj0, XVk, XSk[NSURFSITES], sj[NSURFSITES], XSkC, xj, Mm, rIEPS,
      xjn, GamJ, f_area_st, GamC;

  if (!pm.DUL || !pm.FIa || !pm.Lads) // not possible to install upper kinetic constraints!
    return;

  for (k = 0; k < pm.FIs; k++) { // loop over phases
    jb = je;
    je += pm.L1[k];
    if (!(pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL))
      continue;
    ka = k - (pm.FIs - pm.FIa);

    if (pm.XFA[k] < pm.DSM) // No sorbent retained by the IPM
      continue;
    if (pm.XF[k] - pm.XFA[k] <
        std::min(pm.lowPosNum, pm.DcMinM)) // may need qd_real in subtraction!
      continue;                            // No surface species

    double XFTS_site[NSURFSITES][MNST] = {};
    for (iss = 0; iss < NSURFSITES; iss++) {
      iSite[iss] = -1;
      isi[iss] = -1;
    }
    // Extraction of surface type indices and per-site species mole totals
    for (j = jb; j < je; j++) {
      ja = j - (pm.Ls - pm.Lads);
      if (pm.SATT[ja] != SAT_SOLV) {
        if (pm.DCC[j] == DC_PEL_CARRIER || pm.DCC[j] == DC_SUR_MINAL ||
            pm.DCC[j] == DC_SUR_CARRIER)
          continue;
        ist = pm.SATX[ja][XL_ST];
        if (ist >= 0 && ist < MNST && pm.X[j] > 0.0) {
          bool has_xsmd = false;
          if (pm.XSMD) {
            for (iss = 0; iss < NSURFSITES; iss++) {
              if (pm.XSMD[ja][iss] > 0) {
                has_xsmd = true;
                XFTS_site[iss][ist] += pm.X[j];
              }
            }
          }
          if (!has_xsmd) {
            long int si_j = (pm.SATX[ja][XL_SI] >= 0 &&
                             pm.SATX[ja][XL_SI] < NSURFSITES)
                                ? pm.SATX[ja][XL_SI]
                                : 0;
            XFTS_site[si_j][ist] += pm.X[j];
          }
        }
        continue;
      }
      ist = pm.SATX[ja][XL_ST];
      if (ist >= 0 && ist < MNST) {
        iSite[ist] = j; // To be checked !!!
        if (pm.X[j] > 0.0) {
          long int si_j = (pm.SATX[ja][XL_SI] >= 0 &&
                           pm.SATX[ja][XL_SI] < NSURFSITES)
                              ? pm.SATX[ja][XL_SI]
                              : 0;
          XFTS_site[si_j][ist] += pm.X[j];
        }
      }
    }

    for (j = jb; j < je; j++) { // Loop over DCs
      if (pm.X[j] <= std::min(pm.lowPosNum, pm.DcMinM))
        continue; // This surface DC has been killed by the IPM
      Mm = 0.0;
      rIEPS = base_param()->IEPS;
      ja = j - (pm.Ls - pm.Lads);

      switch (pm.DCC[j]) // code of species class
      {
      default: // pm.lnGam[j] = 0.0;
        continue;
      // case DC_SUR_GROUP:
      // case DC_IEWC_B:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
      // case DC_IESC_A:
      case DC_SUR_SPECIES:
        // Calculate ist - index of surface type
        ist = pm.SATX[ja][XL_ST];
        if (ist < 0 || ist >= MNST)
          ist = 0;
        nsi = pm.SATX[ja][XL_SI]; // number of different site types involved
        if (nsi < 0 || nsi >= NSURFSITES)
          nsi = 0; // potentially error
        // Cj - index of carrier DC
        Cj = pm.SATX[ja][XL_EM];
        if (Cj < 0) { // Assigned to the whole sorbent - the only option for now
          XVk = pm.XFA[k];
          Mm = pm.FWGT[k] / XVk; // molar mass of the sorbent in g/mol
        } else { // Assigned to one of the sorbent end-members, not used so far
          XVk = pm.X[Cj];
          if (XVk < pm.DSM / 10.0)
            continue; // This end-member is zeroed off by IPM
          Mm = pm.MM[Cj] * XVk / pm.XFA[k]; // mol.mass
        }
        xj = pm.X[j]; // Current moles of this surf.species
        for (int is = 0; is < NSURFSITES; is++) {
          XSk[is] = XFTS_site[is][ist];
          sj[is] =
              xj * pm.XSMD[ja][is]; // moles of sites under this surface species
        }
        f_area_st =
            pm.MASDT[ka][ist][MSDT_FSUTSA]; // SSA fraction for surf type
        if (f_area_st < 1e-6 || !std::isfinite(f_area_st) ||
            pm.Aalp[k] <= 0.0 || XVk <= 0.0 || Mm <= 0.0)
          continue;
        // Tot.moles of sorbates on site types on surf.type
        dentt = denticity_total(ja); // total denticity of this surf species
        dentsn = denticity_num_site_types(ja); // Number of site types to bind
        //            a=1.0;  Frumkin factor - reserved for extension to FFG
        //            isotherm
        GamC = pm.MASDJ[ja][PI_DEN]; // GammaC in 1/nm2
        if (!std::isfinite(GamC) || GamC <= 1e-15)
          continue;
        switch (pm.SATT[ja]) { // SACT isotherm type
        case SACT_LAN_COMP:
        case SACT_FFG_COMP:
        case SACT_LMDX_COMP:
          if (dentt != 1 || dentsn != 1) {
            ipm_logger->debug(
                "SACT_LAN_COMP Warning: dentt={} and dentsn={} must "
                "both be 1. IT={} ka= {} ist= {}",
                dentt, dentsn, pm.IT, ka, ist);
            // break; // potentially error?
          }
          // case SAT_COMP: // Competitive surface species on a surface site
          GamJ = xj * 1e6 / (XVk * Mm * f_area_st * pm.Aalp[k]) / 1.66054;
          if (iSite[ist] < 0)
            xjn = 0.0;
          else
            xjn = pm.X[iSite[ist]]; // neutral site does not compete!
                                    // Find surf site index
          si = (nsi >= 0 && nsi < NSURFSITES) ? nsi : 0;
          for (int iss = 0; iss < NSURFSITES; iss++) {
            if (pm.XSMD[ja][iss] <= 0) // bonds to this site type
              continue;
            si = iss; // index of site type used
            break;
          }
          // SCM Modernization: Expected moles of sites
          XS0 = GamC / 1e6 * XVk * Mm * f_area_st * pm.Aalp[k] * 1.66054;
          // expected total of competing surf species in moles
          XSkC = XSk[si] - xj - xjn; // occupied by the competing species
          if (XSkC < 0.0)
            XSkC = rIEPS;
          xj0 = XS0 - XSkC; // expected moles of this sorbate
          if (xj0 < rIEPS) {
            xj0 = rIEPS; // ensuring that it will not zero off
            // pm.DLL[j] = xj0;
          }
          if (xj0 > XSkC) {
            xj0 = XSkC - rIEPS;
            pm.DUL[j] = xj0;
          }
          break;
        case SACT_LAN_NCOMP:
        case SACT_QCA_NCOMP:
        case SACT_QCA1_NCOMP:
        case SACT_QCA2_NCOMP:
        case SACT_QCA3_NCOMP:
        case SACT_QCA4_NCOMP:
        case SACT_FFG_NCOMP:
        case SACT_PIV_NCOMP:
        case SACT_VIR_NCOMP:
        case SACT_FREU_NCOMP:
        case SACT_BET_NCOMP:
          // case SAT_NCOMP: // Non-competitive surface species
          GamJ = xj * 1e6 / (XVk * Mm * f_area_st * pm.Aalp[k]) / 1.66054;
          // SCM Modernization: Expected max moles of surf species
          xj0 = GamC / 1e6 * XVk * Mm * f_area_st * pm.Aalp[k] * 1.66054;
          pm.DUL[j] = xj0 - rIEPS;
          break;
        case SAT_SOLV: // Neutral surface site (e.g. >O0.5H@ group)
          GamJ = xj * 1e6 / (XVk * Mm * f_area_st * pm.Aalp[k]) / 1.66054;
          XS0 = GamC / 1e6 * XVk * Mm * f_area_st * pm.Aalp[k] * 1.66054;
          pm.DUL[j] = XS0 - rIEPS;
          if (pm.DUL[j] <= rIEPS)
            pm.DUL[j] = rIEPS;
          break;
          // New methods added by KD 13.04.04
        // case SAT_INDEF: // No SAT calculation
        case SACT_INDEF:
        default: // pm.lnGam[j] = 0.0;
          break;
        }
      }
    } // j
  } // k
}

/* // clearing pm.DUL constraints!
void TMultiBase::XmaxSAT_IPM2_reset()
{
    long int j, ja, k, jb, je=0;

  if(!pm.DUL )   // no upper kinetic constraints!
      return;

  for( k=0; k<pm.FIs; k++ )
  { // loop on phases
     jb = je;
     je += pm.L1[k];
     if( pm.PHC[k] != PH_SORPTION )
          continue;

    for( j=jb; j<je; j++ )
    { // Loop for DC
      ja = j - ( pm.Ls - pm.Lads );
      if( pm.lnSAC && ja >= 0 && ja < pm.Lads )
          pm.DUL[j] = pm.lnSAC[ja][3];  // temp. storing initial DUL constr.
    }  // j
  } // k
}
*/
// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating value of dual chemical potential of j-th dependent component
///     performance optimized version  (February 2007)
double TMultiBase::DC_DualChemicalPotential(double U[], double AL[], long int N,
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

///  This overloaded method sets kinetic constraints according to given
///  concentration units. InitState: true - reset constraints (only SIA mode)
/// false - use kinetic constraints as they are.
//
void TMultiBase::Set_DC_limits(bool InitState) {
  double XFL, XFU, XFS = 0., XFM, MWXW, MXV, XL = 0., XU = 0.;
  long int jb, je, j, k, MpL;
  char tbuf[300];

  if (!pm.PLIM)
    return; // no metastability limits to be set

  if (InitState == true) {
    CalculateConcentrations(pm.X, pm.XF, pm.XFA);
    for (k = 0; k < pm.FI; k++)
      XFS += pm.XF[k]; // calculate sum of moles in all phases
  }
  if (XFS < pm.DSM)
    return; // this is automatic initial guess
  jb = 0;
  for (k = 0; k < pm.FI; k++) { // cycle over phases
    je = jb + pm.L1[k];
    //        XFM=0.;
    MWXW = 0.;
    MXV = 0.;
    XFL = 0.;
    XFU = 1e6;
    //        if( pm.XF[k] < pm.DSM )
    //            goto NEXT_PHASE;
    XFM = pm.FWGT[k]; // Mass of a phase
    if ((InitState == true) && (pm.XF[k] >= pm.DSM)) {
      MWXW = XFM / pm.XF[k];       // current molar mass of phase
      MXV = pm.FVOL[k] / pm.XF[k]; // current molar volume of phase
    }
    // Check codes for phase DC
    MpL = 0;
    for (j = jb; j < je; j++)
      if (pm.RLC[j] != NO_LIM)
        MpL = 1;

    if (k < pm.FIs) { // Temporary workaround - DK  13.12.2007
      if (pm.RFLC[k] == NO_LIM && !MpL) { // check type restrictions on phase
        goto NEXT_PHASE;
      }
      if (InitState == true) {
        switch (pm.RFSC[k]) { // check scale restrictions on phase in all system
        case QUAN_MOL:
          XFL = pm.PLL[k];
          XFU = pm.PUL[k];
          break;
        case CON_MOLAL:
          XFL = pm.PLL[k] * pm.GWAT / H2O_mol_to_kg;
          XFU = pm.PUL[k] * pm.GWAT / H2O_mol_to_kg;
          break;
        case CON_MOLFR:
          XFL = pm.PLL[k] * XFS;
          XFU = pm.PUL[k] * XFS;
          break;
        case CON_WTFR:
          if (MWXW < 1e-15)
            break; // Temp.fix
          XFL = pm.PLL[k] * pm.MBX / MWXW;
          XFU = pm.PUL[k] * pm.MBX / MWXW;
          break;
        case CON_VOLFR:
          if (MXV < 1e-15)
            break; // Temp.fix
          XFL = pm.PLL[k] * pm.VXc / MXV;
          XFU = pm.PUL[k] * pm.VXc / MXV;
          break;
        default:
          XFL = 0.0;
          XFU = 1e6;
          break; // do more?
        }
        if (XFU < 0.0)
          XFU = 0.0;
        if (XFU > 1e6)
          XFU = 1e6;
        if (XFL < 0.0)
          XFL = 0.0;
        if (XFL > 1e6)
          XFL = 1e6;
        pm.PLL[k] = XFL;
        pm.PUL[k] = XFU;
      }
    }
    for (j = jb; j < je; j++) { // loop over DCs
      if (pm.RLC[j] == NO_LIM)
        continue;
      if (InitState == false) {
        XU = pm.DUL[j];
        XL = pm.DLL[j];
      } else {             // Initial guess == true
        switch (pm.RSC[j]) // get initial limits
        {
        case QUAN_MOL:
          XU = pm.DUL[j];
          XL = pm.DLL[j];
          break;
        case CON_MOLAL:
          XU = pm.DUL[j] * pm.GWAT / H2O_mol_to_kg;
          XL = pm.DLL[j] * pm.GWAT / H2O_mol_to_kg;
          break;
        case CON_MOLFR:
          XU = pm.DUL[j] * XFU;
          XL = pm.DLL[j] * XFL;
          break;
        case CON_WTFR:
          if (pm.MM[j] > 1e-15) {
            XU = pm.DUL[j] * XFU * MWXW / pm.MM[j];
            XL = pm.DLL[j] * XFL * MWXW / pm.MM[j];
          }
          break;
        case CON_VOLFR:
          if (pm.Vol[j] > 1e-15) {
            XU = pm.DUL[j] * XFU * MXV / pm.Vol[j];
            XL = pm.DLL[j] * XFL * MXV / pm.Vol[j];
          }
          break;
        default:; // do more
        }
        // check combine
        if (XU < 0.0)
          XU = 0.0;
        if (XU > 1e6)
          XU = 1e6;
        if (XL < 0.0)
          XL = 0.0;
        if (XL > 1e6)
          XL = 1e6;
        if (XU > XFU) {
          //               JJ = j;
          //                KK = k;
          sprintf(tbuf,
                  "Inconsistent upper DC metastability limits j=%ld k=%ld "
                  "XU=%g XFU=%g",
                  j, k, XU, XFU);
          Error("E11IPM: Set_DC_limits(): ", tbuf);
          //                XU = XFU; // - pm.lowPosNum;
        }
        if (XL < XFL) {
          //                JJ = j;
          //                KK = k;
          sprintf(tbuf,
                  "Inconsistent lower DC metastability limits j=%ld k=%ld "
                  "XL=%g XFL=%g",
                  j, k, XL, XFL);
          Error("E12IPM: Set_DC_limits(): ", tbuf);
          //                XL = XFL; // - pm.lowPosNum;
        }
        pm.DUL[j] = XU;
        pm.DLL[j] = XL;
      }
    } // j
  NEXT_PHASE:
    jb = je;
  } // k
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculating total amounts of phases
//
void TMultiBase::TotalPhasesAmounts(double X[], double XF[], double XFA[]) {
  long int jj, j, i, k;
  double XFw, XFs, x;

  j = 0;
  for (k = 0; k < pm.FI; k++) { // cycle by phases
    i = j + pm.L1[k];
    XFw = 0.0;
    XFs = 0.0; // calculating mole amount of carrier (solvent/sorbent)
    for (jj = j; jj < i; jj++) {
      x = X[jj];
      if (pm.DCCW[jj] == DC_ASYM_CARRIER && pm.FIs)
        XFw += x;
      else
        XFs += x;
    }
    XF[k] = XFw + XFs;
    if (k < pm.FIs)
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
double TMultiBase::DC_PrimalChemicalPotentialUpdate(long int j, long int k) {
  long int ja = 0, ist, jc = -1, ka = 0;
  double F0 = 0.0, Fold, dF0, Mk = 0.0, Ez;
  double psiA, psiB, psiC, CDA = 0.0, CDB = 0.0, CDC = 0.0, CoulombA = 0.0,
                           CoulombB = 0.0, CoulombC = 0.0;
  double FactSur = 0.0;
  const BASE_PARAM *pa_p = base_param();

  Fold = pm.F0[j];
  if (pm.FIa > 0 && j < pm.Ls && j >= pm.Ls - pm.Lads) {
    ka = k - (pm.FIs - pm.FIa);
    ja = j - (pm.Ls - pm.Lads);
    if (pm.SATX[ja][XL_EM] >= 0)
      jc = -1;
    // alloc to sorbent ems so far not used jc = pm.SATX[ja][XL_EM]+;
    // Workaround 08.02.2011 by DK to prevent crash on inconsistent sorption DC
    if (jc >= pm.L1[k])
      jc = -1;
  }
  if (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL) {
    if (k < pm.FIs && pm.XFA[k] > 1e-12) {
      if (jc < 0) // whole phase (carrier) molar mass, g/mkmol
        Mk = pm.FWGTS[k] / pm.XFA[k] * 1e-6; // was pm.FWGT[k]
      else
        Mk = pm.MM[jc] * pm.X[jc] / pm.XFA[k] * 1e-6;
      // DC carrier molar mass g/mkmol
    }
  }
  if (j < pm.Ls) // Cleaning Coulomb term
    pm.CTerms[j] = 0.0;
  switch (pm.DCC[j]) { // analyse species class code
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
    F0 = pm.lnGmM[j];
    break;
  // adsorption
  case DC_SUR_GROUP:
  case DC_SUR_COMPLEX:
  case DC_SUR_IPAIR:
  case DC_SUR_SPECIES:
  case DC_SCM_SPECIES:
  case DC_IESC_A:
  case DC_IEWC_B:
    if (!pm.Lads || !pm.FIa) // Foolproof - to prevent crash
      break;
    F0 = pm.lnGmM[j]; /* + pm.lnGam[j]; */
    // Surface type to which this surface species belongs
    ist = pm.SATX[ja][SURSP_ALLOC_SURFTYPE];
    // reading out the computed surface plane potentials
    psiA = pm.XpsiA[ka][ist];
    psiB = pm.XpsiB[ka][ist];
    psiC = pm.XpsiC[ka][ist];
    // Getting surface species formula charge
    Ez = double(pm.EZ[j]);
    if (pm.mCDc) {
      // SCM Modernization: charges from mCDc[ja][0..1]
      CDA = pm.mCDc[ja][CHARGE_ON_A]; // sp.charge on A (0) plane
      CDB = pm.mCDc[ja][CHARGE_ON_B]; // sp.charge on B (beta) plane
      CDC = pm.mCDc[ja][CHARGE_ON_C]; // sp.charge on C (gamma) plane
      // Contributions to Coulomb term of chemical potential
      CoulombA += psiA * CDA * pm.FRT;
      CoulombB += psiB * CDB * pm.FRT;
      CoulombC += psiC * CDC * pm.FRT;
      pm.CTerms[j] = CoulombA + CoulombB +
                     CoulombC; // Collecting Coulomb terms for surface species
    } else {
      CoulombA += psiA * Ez * pm.FRT; // Charge distro array not provided
      pm.CTerms[j] = CoulombA; // Collecting Coulomb terms for surface species
    }
    // Internal bracketing of Coulomb term (safety overflow guard; ~770 mV at 25 C for |z|=1,
    // ~385 mV for |z|=2) without premature saturation within physical EDL potential ranges.
    if (pm.CTerms[j] > 30.0)
      pm.CTerms[j] = 30.0;
    else if (pm.CTerms[j] < -30.0)
      pm.CTerms[j] = -30.0;

    F0 += pm.CTerms[j];
    pm.lnSAC[ja][3] = pm.CTerms[j];

    if (pm.PHC[k] == PH_SORPTION ||
        pm.PHC[k] == PH_POLYEL) {  // only sorption phases w/o site balances
      if (/*Mk > 1e-9 &&*/ jc < 0) // Mk is carrier molar mass in g/mkmol
      { // W-01: include surface-domain area fraction
        // pm.MASDT[ka][ist][MSDT_FSUTSA] into FactSur; FactSurT log term unused
        const double f_area_st =
            (pm.MASDT && ka >= 0 && ka < pm.FIa && ist >= 0 && ist < MNST)
                ? pm.MASDT[ka][ist][MSDT_FSUTSA]
                : 1.0;
        FactSur = pm.FWGTS[k] / pm.XFA[k] * pm.Aalp[k] * f_area_st *
                  pa_p->DNS * 1.66054 * 1e-6; //  moles/moles
        // FactSur is adsorbed amount at st. surf. density per mole of sorbent
        F0 -= FactSur / (1. + FactSur); // Eq (5.8)
      }
    }
    break;
  case DC_PEL_CARRIER:
  case DC_SUR_MINAL:   // constant charge of carrier - not completed
  case DC_SUR_CARRIER: // pm.FWGTS[k] / pm.XFA[k] is carrier mol mass g/mol
    F0 = pm.lnGmM[j];  // May be obsolete!!! 4.11.2026
    if (!pm.Lads || !pm.FIa) // Foolproof - to prevent crash DK 22.12.2009
      break;
    if (pm.PHC[k] == PH_SORPTION ||
        pm.PHC[k] == PH_POLYEL) { // only sorption phases w/o site balances
      // FactSur = Mk * (pm.Aalp[k]) * pa_p->DNS * 1.66054;
      FactSur =
          pm.FWGTS[k] / pm.XFA[k] * pm.Aalp[k] * pa_p->DNS * 1.66054 * 1e-6;
      F0 -= FactSur / (1. + FactSur);
      F0 += FactSur; // Eq (5.9)
    }
    break;
  default:
    break;
  }
  F0 += pm.lnGam[j];

  if (k >= pm.FIs)
    return F0;
  // Smoothing procedure for highly non-ideal systems
  if (pm.sMod[k][SGM_MODE] != SM_IDEAL || phaseIsSublatticeSS(k) ||
      pm.PHC[k] == PH_ADSSBEIL || pm.PHC[k] == PH_SORPTION ||
      pm.PHC[k] == PH_POLYEL || pm.PHC[k] == PH_ADSORPT)
  {
    double SmoSensT = 1e-5; // to be adjusted
    dF0 = F0 - Fold;
    double sf = SmoothingFactor();
    if (phaseIsSublatticeSS(k) && pm.FitVar[4] >= 0.0 && sf >= 0.999 &&
        k < static_cast<long int>(sublat_relax_state.phases.size()) &&
        sublat_relax_state.phases[static_cast<size_t>(k)].relaxed_valid) {
      const auto &ph = sublat_relax_state.phases[static_cast<size_t>(k)];
      const long int jc = j - ph.jb;
      if (jc >= 0 && jc < static_cast<long int>(ph.F0_relaxed.size()) &&
          pm.X[j] > std::min(pm.lowPosNum, pm.DcMinM) &&
          fabs(dF0) >= SmoSensT) {
        F0 = ph.F0_relaxed[static_cast<size_t>(jc)];
      }
      return F0;
    }
    if (phaseIsGeneralNonIdeal(k) && pm.FitVar[4] >= 0.0 && sf >= 0.999 &&
        k < static_cast<long int>(nonideal_relax_state.phases.size()) &&
        nonideal_relax_state.phases[static_cast<size_t>(k)].relaxed_valid) {
      const auto &ph = nonideal_relax_state.phases[static_cast<size_t>(k)];
      const long int jc = j - ph.jb;
      if (jc >= 0 && jc < static_cast<long int>(ph.F0_relaxed.size()) &&
          pm.X[j] > std::min(pm.lowPosNum, pm.DcMinM) &&
          fabs(dF0) >= SmoSensT) {
        F0 = ph.F0_relaxed[static_cast<size_t>(jc)];
      }
      return F0;
    }
    if (k == 0 && pm.PHC[k] == PH_AQUEL && pm.FitVar[4] >= 0.0 &&
        sf >= 0.999 && aq_relax_state.phase.omega_eff < 0.999) {
      sf = aq_relax_state.phase.omega_eff;
    }
    if (pm.X[j] > std::min(pm.lowPosNum, pm.DcMinM) && fabs(dF0) >= SmoSensT) {
      // Note: When sf >= 0.999 (Pa_DGC == 0), EDL potentials (XpsiA/B/C) are already
      // adaptively relaxed per plane in CalculateActivityCoefficients() so F0 stays
      // thermodynamically consistent with the active potentials.
      F0 = Fold + dF0 * sf; // Changed 18.06.2008 DK
    }
    if (phaseIsSublatticeSS(k) && pm.FitVar[4] >= 0.0 && sf < 0.999 &&
        pm.Wx && pm.Wx[j] > 1.0e-16 && pm.X[j] > pm.DcMinM * 100.0) {
      sublat_relax_state.max_lag =
          std::max(sublat_relax_state.max_lag, (1.0 - sf) * std::fabs(dF0));
    }
    if (k == 0 && pm.PHC[k] == PH_AQUEL && pm.FitVar[4] >= 0.0 &&
        sf < 0.999 && aq_relax_state.phase.omega_eff < 0.999 &&
        (j == pm.LO ||
         pm.X[j] > std::max(pm.DcMinM * 100.0, pm.XF[0] * 1.0e-12))) {
      aq_relax_state.max_lag =
          std::max(aq_relax_state.max_lag, (1.0 - sf) * std::fabs(dF0));
    }
  }
  // Add smoothing in case of SATC application in sorption models?
  return F0;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of DC primal chemical potential F.
/// From moles of DC Y[], total moles of phase YF[] and DC partial
/// molar Gibbs energy gT (obtained from pm.G[]) which includes
/// activity coefficient terms.
/// On error returns F = +7777777.
double TMultiBase::DC_PrimalChemicalPotential(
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
void TMultiBase::PrimalChemicalPotentials(double F[], double Y[], double YF[],
                                          double YFA[]) {
  long int i, j, k;
  double NonLogTerm = 0., v, Yf; // v is debug variable

  for (j = 0; j < pm.L; j++)
    F[j] = 0;

  j = 0;
  for (k = 0; k < pm.FI; k++) { // loop over phases
    i = j + pm.L1[k];
    NonLogTerm = 0.;
    // Skip vanished phases, but keep aqueous phase active whenever YF[0] > DSM
    // even if water Y[LO] <= XwMinM so remaining solutes retain valid +101 RT
    // chemical potentials matching GX() and drain into gas/solids.
    if (pm.L1[k] == 1L && YF[k] < pm.PhMinM)
      goto NEXT_PHASE;
    if (YF[k] <= pm.DSM)
      goto NEXT_PHASE;

    pm.YFk = 0.0;
    Yf = YF[k]; // calculate number of moles of carrier
    if (pm.FIs && k < pm.FIs)
      pm.YFk = YFA[k];
    if (Yf >= 1e6) { // error - will result in zerodivide!
      Error(
          "E13IPM: PrimalChemicalPotentials():",
          std::string("Broken phase amount from primal approximation: Phase " +
                      char_array_to_string(pm.SF[k], 20) +
                      "  Yf= " + std::to_string(Yf)));
      //           Yf = pm.YFk;
    }
    if (pm.PHC[k] == PH_AQUEL && Y[pm.LO] <= pm.XwMinM) {
      pm.logXw = -101.0;
      NonLogTerm = 0.0;
      pm.Yw = 0.0;
      pm.aqsTail = 0.0;
    } else if ((pm.PHC[k] == PH_AQUEL && pm.YFk >= pm.XwMinM) ||
               (pm.PHC[k] == PH_SORPTION && pm.YFk >= pm.ScMinM) ||
               (pm.PHC[k] == PH_POLYEL && pm.YFk >= pm.ScMinM)) {
      pm.logXw = log(pm.YFk);

      if (k >= pm.FIs || pm.sMod[k][SPHAS_TYP] != SM_AQPITZ) {
        NonLogTerm = 1. - pm.YFk / Yf;
      }
#ifdef NOMUPNONLOGTERM
      NonLogTerm = 0.0;
#endif
    }
    if (pm.L1[k] > 1) {
      pm.logYFk = log(Yf);
    }
    if (pm.PHC[k] == PH_AQUEL && Y[pm.LO] > pm.XwMinM) {
      pm.Yw = pm.YFk;
      pm.aqsTail = NonLogTerm;
    }
    for (; j < i; j++) { //  cycle by DC
      if (Y[j] < std::min(pm.DcMinM, pm.lowPosNum))
        continue; // exception by minimum DC quantity
                  // calculate chemical potential of j-th DC
      v = DC_PrimalChemicalPotential(pm.G[j], log(Y[j]), pm.logYFk, NonLogTerm,
                                     pm.logXw, pm.DCCW[j]);
      F[j] = v;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  if (pm.Yw >= pm.DSM) // pm.lowPosNum*1e3 )
    pm.logXw = log(pm.Yw);
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of a species contribution to the total Gibbs energy G(X)
/// of the system. On error returns +7777777.
//
double TMultiBase::DC_GibbsEnergyContribution(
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
double TMultiBase::GX(double LM) {
  long int i, j, k;
  double x, XF, XFw, FX, Gi; // debug variable
                             //    double const1= pm.lowPosNum*10.,
                             //           const2 = pm.lowPosNum*1000.;

  if (LM < pm.lowPosNum) // copy vector Y into X
    for (i = 0; i < pm.L; i++)
      pm.X[i] = pm.Y[i];
  else // calculate new values of X
    for (i = 0; i < pm.L;
         i++) { // gradient vector pm.MU - the direction of descent!
      pm.X[i] = pm.Y[i] + LM * pm.MU[i];
      //            if( pm.X[i] <  pm.lowPosNum )   // this is the Ls set cutoff
      //            !!!!!!!!!!
      if (pm.X[i] < pm.DcMinM)
        pm.X[i] = 0.;
    }
  // calculate new total quantities of phases
  TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);

  // calculating G(X)
  FX = 0.;
  j = 0;
  for (k = 0; k < pm.FI; k++) { // loop for phases
    i = j + pm.L1[k];
    pm.logXw = -101.;
    XFw = 0.0; // calculating mole amount of the solvent/sorbent
    if (pm.FIs && k < pm.FIs)
      XFw = pm.XFA[k];
    //       if( XFw > const1 )
    if ((pm.PHC[k] == PH_AQUEL && XFw >= pm.XwMinM) ||
        (pm.PHC[k] == PH_SORPTION && XFw >= pm.ScMinM) ||
        (pm.PHC[k] == PH_POLYEL && XFw >= pm.ScMinM))
      pm.logXw = log(XFw);
    /*   */
    XF = pm.XF[k];
    if (!(pm.FIs && k < pm.FIs)) {
      if (XF < pm.PhMinM)
        goto NEXT_PHASE;
    } else if (XF < pm.DSM && pm.logXw < -100.)
      goto NEXT_PHASE;

    pm.logYFk = log(XF);

    for (; j < i; j++) { // DCs (species)
      x = pm.X[j];
      if (x < pm.DcMinM)
        continue;
      // calculating increment of G(x)
      // Gi = DC_GibbsEnergyContribution( pm.G[j], x, pm.logYFk, pm.logXw,
      //                     pm.DCCW[j] );
      // call replaced here by inline variant for higher performance
      switch (pm.DCCW[j]) {
      case DC_ASYM_SPECIES:
        Gi = x * (pm.G[j] + log(x) - pm.logXw);
        break;
      case DC_ASYM_CARRIER:
      case DC_SYMMETRIC:
        Gi = x * (pm.G[j] + log(x) - pm.logYFk);
        break;
      case DC_SINGLE:
        Gi = pm.G[j] * x;
        break;
      default:
        Gi = 7777777.;
      }
      FX += Gi;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  ipm_logger->trace("GX  {}", FX);
  return (FX);
}

double TMultiBase::DirectionalDerivativeGX(double LM) {
  if (LM < pm.lowPosNum) {
    for (long int i = 0; i < pm.L; ++i)
      pm.X[i] = pm.Y[i];
  } else {
    for (long int i = 0; i < pm.L; ++i) {
      pm.X[i] = pm.Y[i] + LM * pm.MU[i];
      if (pm.X[i] < pm.DcMinM)
        pm.X[i] = 0.0;
    }
  }
  TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);

  double dG = 0.0;
  long int j = 0;
  for (long int k = 0; k < pm.FI; ++k) {
    const long int i = j + pm.L1[k];
    double logXw = -101.0;
    double XFw = 0.0;
    if (pm.FIs && k < pm.FIs)
      XFw = pm.XFA[k];
    if ((pm.PHC[k] == PH_AQUEL && XFw >= pm.XwMinM) ||
        (pm.PHC[k] == PH_SORPTION && XFw >= pm.ScMinM) ||
        (pm.PHC[k] == PH_POLYEL && XFw >= pm.ScMinM))
      logXw = log(XFw);

    const double XF = pm.XF[k];
    if (!(pm.FIs && k < pm.FIs)) {
      if (XF < pm.PhMinM) {
        j = i;
        continue;
      }
    } else if (XF < pm.DSM && logXw < -100.0) {
      j = i;
      continue;
    }
    const double logYFk = log(XF);

    double mu_XF = 0.0;
    double mu_Xw = 0.0;
    double X_asym = 0.0;
    double X_sym = 0.0;
    for (long int jj = j; jj < i; ++jj) {
      const double x = pm.X[jj];
      if (x < pm.DcMinM)
        continue;
      const double mu = pm.MU[jj];
      mu_XF += mu;
      if (pm.DCCW[jj] == DC_ASYM_CARRIER && pm.FIs)
        mu_Xw += mu;
      switch (pm.DCCW[jj]) {
      case DC_ASYM_SPECIES:
        X_asym += x;
        dG += mu * (pm.G[jj] + log(x) - logXw + 1.0);
        break;
      case DC_ASYM_CARRIER:
      case DC_SYMMETRIC:
        X_sym += x;
        dG += mu * (pm.G[jj] + log(x) - logYFk + 1.0);
        break;
      case DC_SINGLE:
        dG += mu * pm.G[jj];
        break;
      default:
        break;
      }
    }
    if (logXw > -100.0 && X_asym > 0.0 && XFw > 0.0)
      dG -= mu_Xw * (X_asym / XFw);
    if (X_sym > 0.0 && XF > 0.0)
      dG -= mu_XF * (X_sym / XF);
    j = i;
  }
  return dG;
}

double TMultiBase::DirectionalDerivativeGX_Sublat(double LM) {
  if (LM < pm.lowPosNum) {
    for (long int i = 0; i < pm.L; ++i)
      pm.X[i] = pm.Y[i];
  } else {
    for (long int i = 0; i < pm.L; ++i) {
      pm.X[i] = pm.Y[i] + LM * pm.MU[i];
      if (pm.X[i] < pm.DcMinM)
        pm.X[i] = 0.0;
    }
  }
  TotalPhasesAmounts(pm.X, pm.XF, pm.XFA);

  double dG = 0.0;
  const double y_min = std::min(pm.lowPosNum, pm.DcMinM);
  long int j = 0;
  for (long int k = 0; k < pm.FI; ++k) {
    const long int i = j + pm.L1[k];
    const double YF = pm.YF[k];
    const double XF = pm.XF[k];
    double YFw = 0.0;
    double XFw = 0.0;
    if (pm.FIs && k < pm.FIs) {
      YFw = pm.YFA[k];
      XFw = pm.XFA[k];
    }
    const bool has_w =
        ((pm.PHC[k] == PH_AQUEL && XFw >= pm.XwMinM && YFw >= pm.XwMinM) ||
         ((pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL) &&
          XFw >= pm.ScMinM && YFw >= pm.ScMinM));

    if (!(pm.FIs && k < pm.FIs)) {
      if (XF < pm.PhMinM || YF < pm.PhMinM) {
        j = i;
        continue;
      }
    } else if ((XF < pm.DSM || YF < pm.DSM) && !has_w) {
      j = i;
      continue;
    }

    const double dlnXF = (LM < pm.lowPosNum || YF <= 0.0 || XF <= 0.0)
                             ? 0.0
                             : std::log1p((XF - YF) / YF);
    const double dlnXw =
        (!has_w || LM < pm.lowPosNum) ? 0.0 : std::log1p((XFw - YFw) / YFw);

#ifdef NOMUPNONLOGTERM
    const bool use_tail = false;
#else
    const bool use_tail =
        has_w && (k >= pm.FIs || pm.sMod[k][SPHAS_TYP] != SM_AQPITZ);
#endif
    double d_asTail = 0.0;
    double d_invTail = 0.0;
    if (use_tail && LM >= pm.lowPosNum && XF > 0.0 && YF > 0.0 &&
        XFw > 0.0 && YFw > 0.0) {
      d_asTail = (YFw / YF) - (XFw / XF);
      d_invTail = (YF / YFw) - (XF / XFw);
    }

    for (long int jj = j; jj < i; ++jj) {
      const double y = pm.Y[jj];
      const double mu = pm.MU[jj];
      const double w = pm.W[jj];
      if (y <= y_min || w <= 0.0 || mu == 0.0)
        continue;
      // Subtract sum_j mu_j * (Au)_j = 0 so F_j(0) - (Au)_j = -MU[j] / W[j],
      // eliminating bulk pm.G[j] cancellation against machine-epsilon sum A*mu.
      double df = -mu / w;
      if (LM >= pm.lowPosNum) {
        const double rel = (LM * mu) / y;
        if (rel <= -1.0 + 1e-15)
          return +1.0e300;
        const double dlnx = std::log1p(rel);
        switch (pm.DCCW[jj]) {
        case DC_ASYM_SPECIES:
          df += dlnx - dlnXw + d_asTail;
          break;
        case DC_ASYM_CARRIER:
          df += dlnx - dlnXF + d_asTail + d_invTail;
          break;
        case DC_SYMMETRIC:
          df += dlnx - dlnXF;
          break;
        case DC_SINGLE:
          break;
        default:
          break;
        }
      }
      dG += mu * df;
    }
    j = i;
  }
  return dG;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Conversion of g(T,P) value for DCs into the uniform cj scale.
/// \param k - index of phase, \param j - index DC in phase
/// \return if error code, returns 777777777.
//
double TMultiBase::ConvertGj_toUniformStandardState(double g0, long int j,
                                                    long int k) {
  double G, YOF = 0;

  G = g0 / pm.RT;
  if (pm.YOF)
    YOF = pm.YOF[k]; // should be already normalized (J/mol/RT)
  // Calculation of standard concentration scaling terms
  switch (pm.DCC[j]) { // Aqueous electrolyte
  case DC_AQ_PROTON:
  case DC_AQ_ELECTRON:
  case DC_AQ_SPECIES:
  case DC_AQ_SURCOMP:
    G += pm.ln5551;
    // calculate molar mass of solvent
    [[fallthrough]];
  case DC_AQ_SOLVCOM:
  case DC_AQ_SOLVENT:
    if (testTSyst()) // TSyst::sm->GetSY()->PYOF != S_OFF )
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
    if (pm.PHC[k] == PH_GASMIX || pm.PHC[k] == PH_FLUID ||
        pm.PHC[k] == PH_PLASMA) {
      //        if( pm.Pparc[j] != 1.0 && pm.Pparc[j] > 1e-30 )
      //           G += log( pm.Pparc[j] ); // log partial pressure/fugacity
      //        else
      G += log(pm.P); // log general pressure (changed 04.12.2006)
    }
    // non-electrolyte condensed mixtures
    [[fallthrough]];
  case DC_SCP_CONDEN: // single-component phase
  case DC_SUR_MINAL:
  case DC_SUR_CARRIER:
  case DC_PEL_CARRIER:
    if (testTSyst()) // TSyst::sm->GetSY()->PYOF != S_OFF )
      if (noZero(YOF))
        G += YOF;
    break;
  case DC_SUR_GROUP:
  case DC_SUR_COMPLEX:
  case DC_SUR_IPAIR:
  case DC_IESC_A:
  case DC_IEWC_B:
  case DC_SUR_SPECIES:
    if (pm.PHC[k] != PH_ADSSBEIL)
      G += pm.ln5551;
    break;
  default: // error - returning 7777777
    return 7777777.;
  }
  return G;
}

/// Converting DC class codes into generic internal codes of IPM
//
void TMultiBase::ConvertDCC() {
  long int i, j, k, iRet = 0;
  char DCCW;

  j = 0;
  for (k = 0; k < pm.FI; k++) { // phase loop
    i = j + pm.L1[k];
    if (pm.L1[k] == 1) {
      pm.DCCW[j] = DC_SINGLE;
      goto NEXT_PHASE;
    }
    for (; j < i; j++) { // DC loop
      switch (pm.DCC[j]) // select v_j expression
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
        // Remapping
      case DC_SUR_GROUP:
        // W-08: treat '@' consistently with other surface species in PH_ADSSBEIL
        if (pm.PHC[k] == PH_ADSSBEIL)
          DCCW = DC_SYMMETRIC;
        else
          DCCW = DC_ASYM_SPECIES;
        break;
      case DC_IESC_A:
      case DC_IEWC_B:
      case DC_SUR_COMPLEX:
      case DC_SUR_SPECIES:
      case DC_SUR_IPAIR:
        if (pm.PHC[k] == PH_ADSSBEIL)
          DCCW = DC_SYMMETRIC;
        else
          DCCW = DC_ASYM_SPECIES;
        //       pm.DCC[j] = DC_SUR_SPECIES;
        break;
      case DC_SUR_MINAL:
      case DC_SUR_CARRIER:
      case DC_PEL_CARRIER:
        DCCW = DC_ASYM_CARRIER;
        break;
      default:
        if (isdigit(pm.DCC[j])) {
          if (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ||
              pm.PHC[k] == PH_ADSSBEIL) {
            DCCW = DC_ASYM_SPECIES;
            break;
          }
        }
        DCCW = DC_SINGLE;
        iRet++; // error the class code
      }
      pm.DCCW[j] = DCCW;
    } // j
  NEXT_PHASE:
    j = i;
  } // k
  ErrorIf(iRet > 0, "E19IPM: ConvertDCC()",
          "Invalid DC class code. Memory corruption?");
}

/// Get the index of volume IC ("Vv") for the volume balance constraint
long int TMultiBase::getXvolume() {
  long int ii, ret = -1;
  for (ii = pm.N - 1; ii >= 0; ii--) {
    if (pm.ICC[ii] == IC_VOLUME) {
      ret = ii;
      break;
    }
  }
  return ret;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of Karpov stability criteria for a DC
// Modified for kinetic constraints 05.11.2007, 16.04.2012 by DK
//
double TMultiBase::KarpovCriterionDC(
    double *dNuG,  // logarithmic Nu[j]-c[j] difference - is modified here
    double logYF,  // ln Xa   (Xa is mole amount of the whole phase)
    double asTail, // asymmetry correction (0 for symmetric phases)
    double logYw,  // ln Xw   (Xw is mole amount of solvent)
    double Wx,     // primal mole fraction of this DC
    char DCCW      // Generic class code of DC
) {
  double Fj = 0.0; // output phase stability criterion

  if (logYF > -76. && Wx > 1e-33) // Check thresholds!
    switch (DCCW)                 // expressions for fj
    {
    default: // error code would be needed here !!!
      *dNuG = -228.;
    case DC_SINGLE:
      //            Wx = 1.0;
    case DC_SYMMETRIC:
      break;
    case DC_ASYM_SPECIES:
      *dNuG += logYw - logYF - asTail;
      break;
    case DC_ASYM_CARRIER:
      *dNuG += 1.0 / (1.0 - asTail) - asTail - 1.0;
    }
  if (*dNuG < 13.8155 && *dNuG > -228.)
    Fj = exp(*dNuG); // dual estimate of mole fraction
  if (*dNuG >= 13.8155)
    *dNuG = 13.8155;
  if (*dNuG <= -228.)
    *dNuG = -228.;
  Fj -= Wx; // If primal Wx = 0 then this DC is not in L_S set
  return Fj;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of Karpov stability criteria for all phases
// Modifications for metastability-controlled components: DK 16.04.2012
//
void TMultiBase::KarpovsPhaseStabilityCriteria() {
  bool KinConstr, fRestore;
  long int k, j, ii;
  double *EMU, *NMU, YF, Nu, dNuG, Wx, Yj, Fj, sumWx, NonLogTerm = 0.;
  const BASE_PARAM *pa_p = base_param();

  EMU = pm.EMU;
  NMU = pm.NMU;
  for (ii = 0; ii < pm.L; ii++)
    EMU[ii] = NMU[ii] = 0.0;
  j = 0;
  for (k = 0; k < pm.FI; k++) { // phases
    ii = j + pm.L1[k];
    pm.Falp[k] = 0.0; // pm.YMET = 0.0; // metastability parameter obsolete
    pm.logXw = -76.;
    pm.logYFk = -76.;

    pm.YFk = 0.0;
    YF = pm.YF[k]; // moles of carrier
    if (pm.FIs && k < pm.FIs)
      pm.YFk = pm.YFA[k];
    //        if( pm.PHC[k] == PH_AQUEL ) {
    if (pm.YFk >
        1e-33) // amount of phase or carrier cannot be less than 1e-33 mol!
    {
      pm.logXw = log(pm.YFk);
      if (k >= pm.FIs || pm.sMod[k][SPHAS_TYP] != SM_AQPITZ) {
        NonLogTerm = 1. - pm.YFk / YF;
      }
#ifdef NOMUPNONLOGTERM
      NonLogTerm = 0.0;
#endif
    } else {
      pm.logXw = -76.;
      NonLogTerm = 0.0;
    }
    //        }
    if (pm.L1[k] > 1 && YF > 1e-33)
      pm.logYFk = log(YF);
    else
      pm.logYFk = -76.;
    if (pm.PHC[k] == PH_AQUEL) // number of moles of solvent
    {
      pm.Yw = pm.YFk;
      pm.aqsTail = NonLogTerm;
    }
    // The code below streamlined on 16.04.2012 by DK
    sumWx = 0.0;
    fRestore = false;
    for (; j < ii; j++) {
      KinConstr = false;
      Nu = DC_DualChemicalPotential(pm.U, pm.A + j * pm.N, pm.NR, j);
      dNuG = Nu - pm.G[j]; // this is -s_j (6pot paper 1)
      Wx = 0.0;
      Yj = pm.Y[j];
      if (YF > pm.DSM) // if-else rearranged 24.08.2012 DK
      {
        if (Yj > pm.DcMinM)
          Wx = Yj / YF; // calculating primal mole fraction of DC
      } else { // if phase is removed then a saved copy of activity coefficients
               // is used
               //   dNuG += pm.fDQF[j];   // bugfix 28.08.2012 DK
        if (pm.K2 && approximatelyZero(pm.lnGam[j]) && noZero(pm.GamFs[j]))
          dNuG -= pm.GamFs[j];
        if (noZero(pm.GamFs[j])) {
          fRestore = true;
          Wx = pow(10., (pm.Y_la[j] - pm.GamFs[j] / lg_to_ln));
        }
        if (pm.L1[k] > 1 && pm.sMod) {
          if (pm.sMod[k][SPHAS_TYP] == SM_IDEAL) {
            Wx = pow(10., pm.Y_la[j]);
            fRestore = true; // can always insert a simple ideal solution phase
          }
        }
      }
      if ((pm.DUL[j] < 1e6 && Yj >= (pm.DUL[j] - pa_p->DKIN)) ||
          (pm.DLL[j] > 0 && Yj <= (pm.DLL[j] + pa_p->DKIN)))
        KinConstr = true; // DC with the amount lying on the non-trivial kinetic
                          // constraint
      // calculating Karpov stability criteria for DCs
      Fj = KarpovCriterionDC(&dNuG, pm.logYFk, NonLogTerm, pm.logXw, Wx,
                             pm.DCCW[j]);
      NMU[j] = dNuG;    // dNuG is stored for all DCs, not only those in L_S set
      EMU[j] = Fj + Wx; // fix dual mole fraction estimate DK 13.04.2012
      if (KinConstr == false)
        sumWx += EMU[j];
      else
        sumWx += Wx; // under active kinetic constraint, only primal mole
                     // fraction is valid!
    } // j
    j = ii;
    //        if( pm.L1[k] == 1 )
    pm.Falp[k] =
        sumWx - 1.; // generalized Karpov critetion with metastable components
    if (fabs(pm.Falp[k]) < pm.DSM)
      pm.Falp[k] = 0.;
    if (pm.L1[k] > 1 && YF <= pm.DSM && fRestore == false)
      pm.Falp[k] = -1.; // provisional - set to
  } // k
}

//===================================================================
/// Speciation cleanup subroutine if CleanupStatus is not zero
/// \param  AmountCorrectionThreshold - the maximum DC amount correction that
/// can be cleaned ( 1e-5 )
/// \param  MjuDiffCutoff - normalized chem.pot. difference threshold (dMu = ln
/// a - ln a,dual)
//
/// \return 0 if no subsequent refinement of mass balance is needed;
///         1 if species amounts were cleaned up to more than requested overall
///         mass balance accuracy
///        -1 if cleanup has been done and the degeneration of the chemical
///        system occurred
///         2 solution is seriously distorted and full PhaseSelect3() loop is
///         necessary
///
long int TMultiBase::SpeciationCleanup(double AmountCorrectionThreshold,
                                       double MjuDiffCutoff) {
  long int NeedToImproveMassBalance = 0, L1k, L1kZeroDCs, k, j, jb = 0;
  double MjuPrimal, MjuDual, MjuDiff, Yj, YjDiff = 0., YjCleaned;
  double CutoffDistortionMBR = 0.1 * pm.DHBM;
  bool KinConstr, Degenerated = false;
  const BASE_PARAM *pa_p = base_param();

  PrimalChemicalPotentials(pm.F, pm.Y, pm.YF, pm.YFA);
  jb = 0;
  for (k = 0; k < pm.FI; k++) {
    if ((pm.YF[k] >= pm.DcMinM)) // Only in phase present in mass balance!
    {                            // (acc. to definition of the L_S set)
      L1k = pm.L1[k];            // Number of components in the phase
      L1kZeroDCs = 0;
      for (j = jb; j < jb + L1k; j++) {
        Yj = YjCleaned = pm.Y[j];
        KinConstr = false;
        // Detecting the DC having the non-trivial kinetic constraint
        // Fixing a very small component constrained from below
        if (pm.DUL[j] < 1e6 &&
            Yj >= pm.DUL[j]) // Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
        {
          pm.Y[j] = pm.DUL[j];
          KinConstr = true;
        }
        if (pm.DLL[j] > 0 &&
            Yj <= pm.DLL[j]) // Yj <=( pm.DLL[j] + pa->p.DKIN ) )
        {                    // Fixing a small component constrained from above
          pm.Y[j] = pm.DLL[j];
          KinConstr = true;
        }
        if (KinConstr == true) {
          YjDiff = fabs(pm.Y[j] - Yj);
          if (YjDiff > CutoffDistortionMBR)
            NeedToImproveMassBalance = 1;
          if (YjDiff > AmountCorrectionThreshold)
            NeedToImproveMassBalance = 2;
          continue; // skipping DC if it has active non-trivial metastability
                    // constraint
        }
        //               else
        if (Yj >= pm.DcMinM) { // we check in the Ls set only, except
                               // metastability constraints
          if ((pm.DUL[j] < 1e6 && Yj > pm.DUL[j] - pa_p->DKIN) ||
              (pm.DLL[j] > 0 && Yj < pm.DLL[j] + pa_p->DKIN))
            continue; // we don't clean xDC sitting too close to metast.
                      // constraints
          MjuPrimal = pm.F[j]; // normalized
          MjuDual = pm.Fx[j];  // /pmp->RT; Fixed DK 12.03.2012
          MjuDiff = MjuPrimal - MjuDual;
          if (fabs(MjuDiff) > MjuDiffCutoff) {
            if (L1k == 1 && MjuDiff > 0.) { // Pure phase
              YjCleaned = 0.0; // Cleaning out a "phantom" pure phase
            }
            if (L1k > 1) { // Component of a solution phase
                           // The species is present in a larger or smaller
                           // amount than necessary
              bool isSorptionPhase = (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ||
                                      pm.PHC[k] == PH_ADSSBEIL || pm.PHC[k] == PH_ADSORPT ||
                                      pm.PHC[k] == PH_IONEX);
              if (phaseIsSublatticeSS(k)) {
                // Skip decoupled 1-site Yj/exp(MjuDiff) cleanup on multi-site SS;
                // IPM sublattice relaxation + convergence gate already equilibrate trace endmembers.
              } else if (!isSorptionPhase || Yj <= AmountCorrectionThreshold || (pm.YF[k] > 0.0 && Yj / pm.YF[k] <= 0.05)) {
                YjCleaned = Yj / exp(MjuDiff);
                if (isSorptionPhase && fabs(YjCleaned - Yj) > AmountCorrectionThreshold) {
                  if (YjCleaned > Yj)
                    YjCleaned = Yj + AmountCorrectionThreshold;
                  else
                    YjCleaned = (Yj > AmountCorrectionThreshold) ? Yj - AmountCorrectionThreshold : 0.0;
                }
              }
            }
          }
        } else { // component has been zeroed off - primal chemical potential not defined
          if (L1k == 1)
            continue; // L1kZeroDCs++; No way to improve for pure substance
          else // possibly lost DC in a solution or sorption phase (only estimated mole fraction available)
            YjCleaned = pm.EMU[j] * pm.YF[k];
        }

        YjDiff = YjCleaned - Yj;
        if (fabs(YjDiff) > CutoffDistortionMBR) {
          NeedToImproveMassBalance = 1;
          if (fabs(YjDiff) >
              AmountCorrectionThreshold) { // Correction was too large
            NeedToImproveMassBalance = 2;
            // Temporary: only correction of the size of threshold
            if (YjDiff > 0.)
              pm.Y[j] += AmountCorrectionThreshold;
            else
              pm.Y[j] -= AmountCorrectionThreshold;
          } else { // Reasonable correction
            pm.Y[j] = YjCleaned;
          }
        } else { // Correction that does not affect the mass balance
          pm.Y[j] = YjCleaned;
        }
        if (pm.Y[j] < pm.DcMinM) { // Corrected amount is too small - DC amount
                                   // is zeroed off
          pm.Y[j] = 0.;
          //                   DCremoved++;
          L1kZeroDCs++;
        }
      } // for j
      if ((pm.L1[k] - L1kZeroDCs <= 1 && k < pm.FIs) ||
          (pm.L1[k] - L1kZeroDCs == 0 && k >= pm.FIs)) {
        Degenerated = true;
        NeedToImproveMassBalance = 1;
      }
    }
    jb += pm.L1[k];
  }
  if (NeedToImproveMassBalance) { // diagnostics to be implemented
    if (Degenerated && NeedToImproveMassBalance == 1)
      NeedToImproveMassBalance = -1;
    if (Degenerated &&
        NeedToImproveMassBalance == 2) { // Diagnostic output here
      NeedToImproveMassBalance = -2;
    }
  }
  return NeedToImproveMassBalance;
}

//====================================================================================
/// New simplified PSSC() algorithm   DK 01.05.2010.
/// PhaseSelection() part only looks for phases to be inserted, also checks if
/// some solution phases are unstable. Removal of unstable phases is done
/// afterwards in SpeciationCleanup subroutine if CleanupStatus is not zero. As
/// phase stability criterion, uses (log) phase stability (saturation) index
/// computed from DualTh activities of components and activity coefficients
/// \return 1L if Ok; 0 if one more IPM loop should be done;
///          -1L if 3 loops did not fix the problem
//
long int TMultiBase::PhaseSelectionSpeciationCleanup(long int &kfr,
                                                     long int &kur,
                                                     long int CleanupStatus) {
  double logSI, PhaseAmount = 0., AmThExp, AmountThreshold = 0.;
  double YFcleaned, Yj, YjDiff, YjCleaned = 0., MjuPrimal, MjuDual, MjuDiff;
  double CutoffDistortionMBR = 0.1 * pm.DHBM;
  bool KinConstrDC, KinConstrPh;
  bool MassBalanceViolation = false;
  bool NeedToImproveMassBalance = false;
  long int L1k, L1kZeroDCs, k, j, jb = 0, status, DCinserted = 0, DCremoved = 0,
                                  PHinserted = 0, PHremoved = 0;
  double MjuDiffCutoff = 1e-3; // InsValue;
  const BASE_PARAM *pa_p = base_param();
  if (pa_p->GAS > 1e-6)
    MjuDiffCutoff = pa_p->GAS;
  AmThExp = abs(pa_p->PRD);
  if (noZero(AmThExp) && AmThExp < 4.) {
    AmThExp = 4.;
  }
  AmountThreshold = pow(10., -AmThExp);

  kfr = -1;
  kur = -1;
  if (!pm.K2)
    for (j = 0; j < pm.L; j++) { // only after the first GEM run
      pm.GamFs[j] = pm.Gamma[j]; // storing a copy of the activity coefficients
    }
  for (j = 0; j < pm.L; j++)
    pm.XY[j] = pm.Y[j]; // Storing a copy of the new speciation vector

  PrimalChemicalPotentials(pm.F, pm.Y, pm.YF, pm.YFA);
  StabilityIndexes(); // Calculation of phase stability criteria
  (pm.K2)++;

  for (k = 0; k < pm.FI; k++) {
    L1k = pm.L1[k]; // Number of components in the phase
    KinConstrPh = false;
    /*
         if( pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL )
         {
             KinConstrDC = false;
             bool AllSC_Suppr = true;
             // Examining if surface species all have been suppressed to zero on
       this sorption phase switch( pm.DCC[j] )
             {
                case DC_SUR_GROUP:
                case DC_SSC_A0: case DC_SSC_A1: case DC_SSC_A2: case DC_SSC_A3:
       case DC_SSC_A4: case DC_WSC_A0: case DC_WSC_A1: case DC_WSC_A2: case
       DC_WSC_A3: case DC_WSC_A4: case DC_SUR_COMPLEX: case DC_SUR_IPAIR: case
       DC_IESC_A: case DC_IEWC_B: ln_ax_dual -= lnFmol; if( pm.DUL[j] > 0. )
                        AllSC_Suppr = false;

                    break;
                case DC_PEL_CARRIER: case DC_SUR_MINAL: case DC_SUR_CARRIER: //
       sorbent
                     // Detecting the DC having the non-trivial kinetic
       constraint if( pm.DUL[j] < 1e6 ) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
                        KinConstrDC = true;
                     if( pm.DLL[j] > 0.0 ) // && Yj <= ( pm.DLL[j] + pa->p.DKIN
       ) ) KinConstrDC = true; break; default: break; // error in DC class code
             }
             || KinConstrPh == true )
             goto NextPhase;  // Temporary workaround
         }
  */
    //      else
    //      { // Non - sorption phases
    for (j = jb; j < jb + L1k;
         j++) { // Checking if a DC in phase is under kinetic control
                //          Yj = pm.Y[j];
      KinConstrDC = false;
      // Detecting the DC having the non-trivial kinetic constraint
      if (pm.DUL[j] < 1e6) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
        KinConstrDC = true;
      if (pm.DLL[j] > 0.0) // && Yj <= ( pm.DLL[j] + pa->p.DKIN ) )
        KinConstrDC = true;
      if (KinConstrDC == true) // Bug fixed 21.07.2010 DK
        KinConstrPh = true;
    } //  j
    //      }
    if (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ||
        pm.PHC[k] == PH_ADSSBEIL || pm.PHC[k] == PH_ADSORPT ||
        pm.PHC[k] == PH_IONEX || KinConstrPh == true)
      goto NextPhase; // Sorption and ion exchange phases cannot be eliminated

    PhaseAmount = pm.XF[k];
    logSI = pm.Falp[k];
    if (logSI > -pa_p->DFM && logSI < pa_p->DF &&
        PhaseAmount < pm.DSM) { // Phase is stable and present in zero or less
                                // than DS amount - zeroing off
      bool RemFlagDC = false;
      for (j = jb; j < jb + L1k; j++) {
        if (noZero(pm.Y[j])) {
          DCremoved++;
          RemFlagDC = true;
        }
        pm.Y[j] = 0.;
      }
      if (RemFlagDC == true)
        PHremoved++;
      goto NextPhase;
    }
    if (logSI >= pa_p->DF)      // 2 - INSERTION CASE
    {                           // this phase is stable or over-stable
      if (PhaseAmount < pm.DSM) // pm.DFYsM )
      { // phase appears to be lost - insertion of all components of the phase
        if (L1k > 1)
          DC_RaiseZeroedOff(jb, jb + L1k, k);
        else
          pm.Y[jb] = pm.DFYsM; // Spec. value for pure phase insertion
        DCinserted += L1k;
        PHinserted++;
        kfr = k;
        MassBalanceViolation = true;
      } // otherwise (if present), the phase is cleaned up
      goto NextPhase;
    }
    if (logSI <= -pa_p->DFM) // 3 - ELIMINATION CASE
    {
      //         bool Incomplete = false;
      if (PhaseAmount >= pm.DcMinM) { // this phase is present - checking
                                      // elimination if unstable
        kur = k;
        if (PhaseAmount <= AmountThreshold) { // can be zeroed off
          for (j = jb; j < jb + L1k; j++) {
            if (pm.Y[j] >= pm.DcMinM)
              DCremoved++;
            pm.Y[j] = 0.;
          }
        } else { // Phase amount too high - elimination may break the mass
                 // balance
          MassBalanceViolation = true;
          for (j = jb; j < jb + L1k; j++) {
            if (pm.Y[j] >= pm.DcMinM)
              DCremoved++;
            pm.Y[j] = 0.;
          }
        }
        PHremoved++;
      }
      goto NextPhase;
    }
  NextPhase:
    jb += pm.L1[k];
  } // k
  // First loop over phases finished

  // Speciation Cleanup mode (PRD: amount threshold exponent)
  if (CleanupStatus && pa_p->PRD) // && MassBalanceViolation == false )
                                  // temporarily disabled DK 13.04.2012
  { //  not done if insertion or elimination of some phases requires another IPM
    //  loop
    jb = 0;
    for (k = 0; k < pm.FI; k++) // Speciation Cleanup loop on phases
    {
      L1k = pm.L1[k]; // Number of components in the phase
      KinConstrPh = false;
      YFcleaned = 0.0;
      for (j = jb; j < jb + L1k;
           j++) { // Checking if a DC in phase is under kinetic control
        Yj = pm.Y[j];
        KinConstrDC = false;
        // Detecting the DC having the non-trivial kinetic constraint
        if (pm.DUL[j] < 1e6) // && Yj >= ( pm.DUL[j] - pa->p.DKIN ) )
        {
          if (Yj >= pm.DUL[j])
            // Fixing a very small component constrained from above
            pm.Y[j] = pm.DUL[j];
          KinConstrDC = true;
        }
        if (pm.DLL[j] > 0) // && Yj <= ( pm.DLL[j] + pa->p.DKIN ) )
        {
          if (Yj < pm.DLL[j])
            // Fixing a small component constrained from below
            pm.Y[j] = pm.DLL[j];
          KinConstrDC = true;
        }
        if (KinConstrDC == true) {
          YjDiff = fabs(pm.Y[j] - Yj);
          if (YjDiff > CutoffDistortionMBR)
            NeedToImproveMassBalance = true;
          if (YjDiff > AmountThreshold)
            MassBalanceViolation = true;
          KinConstrPh = true;
        }
        YFcleaned += pm.Y[j]; // Added by DK 27.08.2012
      } //  j
      if (approximatelyZero(YFcleaned)) // No cleanup in the eliminated phase!
        goto NextPhaseC;                // Added by DK 27.08.2012
      PhaseAmount = pm.XF[k];           // bugfix 04.04.2011 DK
      logSI = pm.Falp[k];               // phase stability criterion
      if (!KinConstrPh &&
          (logSI >= pa_p->DF || logSI <= -pa_p->DFM) // DK 13.04.2012
          && !((pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ||
                pm.PHC[k] == PH_ADSSBEIL || pm.PHC[k] == PH_ADSORPT ||
                pm.PHC[k] == PH_IONEX) &&
               PhaseAmount < pm.DSM))
        goto NextPhaseC; // Already done in previous part
      //       PhaseAmount = pm.XF[k];                         // bugfix
      //       04.04.2011 DK
      if (/* logSI > -pa->p.DFM && */ PhaseAmount >=
          pm.DSM) { // Cleaning up a phase which is present in mass balance
        // bool Degenerated = false;
        L1kZeroDCs = 0;
        for (j = jb; j < jb + L1k; j++) {
          Yj = YjCleaned = pm.Y[j];
          if ((pm.DUL[j] < 1e6 && essentiallyEqual(Yj, pm.DUL[j])) ||
              (pm.DLL[j] > 0 && essentiallyEqual(Yj, pm.DLL[j])))
            continue; // metastability-controlled DCs were already fixed
          if (Yj >= pm.DcMinM) { // we check here in the Ls set only, except
                                 // metastability constraints
            if ((pm.DUL[j] < 1e6 && Yj > pm.DUL[j] - pa_p->DKIN) ||
                (pm.DLL[j] > 0 && Yj < pm.DLL[j] + pa_p->DKIN))
              continue;          // we don't clean xDC sitting close to metast.
                                 // constraints
            MjuPrimal = pm.F[j]; // normalized
            MjuDual = pm.Fx[j];  // /pmp->RT; Fixed DK 12.03.2012
            MjuDiff = MjuPrimal - MjuDual;
            if (fabs(MjuDiff) > MjuDiffCutoff) {
              if (MjuDiff < -608.) {
                gems_logger->warn(
                    "MjuDiff clamped for DC j={}: {:.6e} -> -608 (overflow "
                    "guard in PhaseSelectionSpeciationCleanup)",
                    j, MjuDiff);
                MjuDiff = -608.;
              } else if (MjuDiff > 609.) {
                gems_logger->warn(
                    "MjuDiff clamped for DC j={}: {:.6e} -> 609 (overflow "
                    "guard in PhaseSelectionSpeciationCleanup)",
                    j, MjuDiff);
                MjuDiff = 609.;
              }
              bool isSorptionPhase = (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL ||
                                      pm.PHC[k] == PH_ADSSBEIL || pm.PHC[k] == PH_ADSORPT ||
                                      pm.PHC[k] == PH_IONEX);
              if (phaseIsSublatticeSS(k)) {
                // Skip decoupled 1-site Yj/exp(MjuDiff) cleanup on multi-site SS;
                // IPM sublattice relaxation + convergence gate already equilibrate trace endmembers.
              } else if (!isSorptionPhase || Yj <= AmountThreshold || (PhaseAmount > 0.0 && Yj / PhaseAmount <= 0.05)) {
                YjCleaned =
                    Yj / exp(MjuDiff); // also applies to a DC in a solution phase
                if (isSorptionPhase && fabs(YjCleaned - Yj) > AmountThreshold) {
                  if (YjCleaned > Yj)
                    YjCleaned = Yj + AmountThreshold;
                  else
                    YjCleaned = (Yj > AmountThreshold) ? Yj - AmountThreshold : 0.0;
                }
                if (L1k == 1) {        // Pure phase
                  if (logSI <= -0.4343 * MjuDiffCutoff &&
                      YjCleaned < AmountThreshold)
                    YjCleaned = 0.;
                  if (logSI >= pa_p->DF &&
                      YjCleaned < pm.DFYsM) { // over-stable phase in too small
                                              // amount - insertion and next IPM
                                              // loop (experimental)
                    YjCleaned = pm.DFYsM;
                    kfr = k;
                    MassBalanceViolation = true;
                  }
                }
              }
            }
          } else { // component has been zeroed off - primal chemical potential not defined
            if (L1k == 1)
              continue; // L1kZeroDCs++; No way to improve for pure substance
            else { // possibly lost DC in a solution or sorption phase (only estimated mole fraction available)
              YjCleaned = pm.EMU[j] * pm.YF[k];
              if (YjCleaned >= pm.DcMinM) {
                DCinserted++;
              }
            }
          }
          YjDiff = YjCleaned - Yj;
          if (fabs(YjDiff) > CutoffDistortionMBR) {
            NeedToImproveMassBalance = true;
            if (fabs(YjDiff) > AmountThreshold) { // Correction was too large -
                                                  // next IPM loop required
              kur = k;
              MassBalanceViolation = true;
              // Provisional: only correction up to the amount threshold
              if (YjDiff > 0.)
                pm.Y[j] += AmountThreshold;
              else
                pm.Y[j] -= AmountThreshold;
            } else { // Reasonable correction - no balance violation expected
              pm.Y[j] = YjCleaned;
            }
          } else { // Correction that does not affect the mass balance at all
            pm.Y[j] = YjCleaned;
          }
          if (pm.Y[j] < pm.DcMinM) { // Corrected amount is too small - DC
                                     // amount is zeroed off
            pm.Y[j] = 0.;
            DCremoved++;
            L1kZeroDCs++;
          }

        } // for j
        if (L1k - L1kZeroDCs <= 1 && L1k > 1) {
          if (L1k - L1kZeroDCs)
            ; // Degenerated = true;
          else
            PHremoved++;
          NeedToImproveMassBalance = true;
        }
        if (L1k - L1kZeroDCs == 0 && L1k == 1) {
          PHremoved++;
          NeedToImproveMassBalance = true;
        }
        //        goto NextPhaseC;
      }
    NextPhaseC:
      jb += pm.L1[k];
    } // k
  }

  STEP_POINT("PSSC()");

  // Analysis of phase selection and cleanup status
  // PZ    // Indicator of PhaseSelection() status (since r1594):
  //            0 untouched, 1 phase(s) inserted, 2 insertion done after 5 major
  //            IPM loops
  // W1     // Indicator of SpeciationCleanup() status (since r1594) 0
  // untouched,
  //           -1 phase(s) removed, 1 some DCs inserted
  // K2     // Number of IPM loops performed ( >1 up to 3 because of
  // PhaseSelection() )
  status = 1L;
  CleanupStatus = 0;
  if (!PHinserted) { // No phases were inserted back to mass balance - only
                     // cleanup
    status = 1L;
    if (DCinserted) { // some DC in multicomponent phases were restored
      CleanupStatus = 1L;
    } else if (NeedToImproveMassBalance) {
      CleanupStatus = -1L;
    }
    if (MassBalanceViolation) {
      if (pm.K2 < 6)
        status =
            0L; // attempt will be done to improve by doing one more IPM loop
      else
        status = -1L; // five loops done, violation persistent - bail out
    }
    if (PHremoved || DCremoved)
      CleanupStatus = -1L;
  } else { // phases were inserted - go to another IPM loop
    if (pm.K2 < 6)
      status = 0L;
    else
      status = -1L;
  }
  if (status == -1L) { // changes in Y vector are not accepted - restore (too
                       // many IPM loops)
    for (j = 0; j < pm.L; j++)
      pm.Y[j] = pm.XY[j];
  }
  ipm_logger->debug("CleanupStatus= {}", CleanupStatus);
  return status;
}

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
/// Calculation of (logarithmic) stability indexes logSI for all phases
//
void TMultiBase::StabilityIndexes(void) {
  long int L1k, k, j, jb = 0;
  double ln_ax_dual, gamma_primal, x_estimate, StabIndex, logSI;
  double lnFmol =
      log(H2O_mol_to_kg); // may not work with mixed-solvent electrolyte
  double lnPc = 0., Xw = 1., lnXw = 0., lnFugPur = 0., YFk;
  bool fRestore;
  char sModPT = SM_UNDEF;

  if (pm.P > 1e-29)
    lnPc = log(pm.P);
  if (pm.PHC[0] == PH_AQUEL &&
      pm.YFA[0] >= pm.XwMinM) // number of moles of solvent
  {
    Xw = pm.YFA[0] / pm.YF[0];
    lnXw = log(Xw);
  }
  jb = 0;
  for (k = 0; k < pm.FI; k++) {
    L1k = pm.L1[k]; // Number of components in the phase
    YFk = pm.YF[k];
    StabIndex = 0.;
    fRestore = false;

    const bool is_mode_a_sorp =
        (pm.PHC[k] == PH_SORPTION || pm.PHC[k] == PH_POLYEL);
    long int ka_sorp = -1;
    double lnXfa_k = 0.0;
    double Mk_carr = 0.0;
    double FactSur_carr = 0.0;
    if (is_mode_a_sorp && pm.FIa > 0 && pm.Lads > 0) {
      ka_sorp = k - (pm.FIs - pm.FIa);
      if (k < pm.FIs && pm.YFA[k] > pm.DSM && YFk > pm.DSM) {
        lnXfa_k = log(pm.YFA[k] / YFk);
      }
      if (k < pm.FIs && pm.XFA[k] > 1e-12 && pm.FWGTS && pm.FWGTS[k] > 0.0) {
        Mk_carr = pm.FWGTS[k] / pm.XFA[k];
      } else {
        double sum_mm = 0.0;
        long int n_carr = 0;
        for (long int jj = jb; jj < jb + L1k; ++jj) {
          if (pm.DCC[jj] == DC_SUR_CARRIER || pm.DCC[jj] == DC_PEL_CARRIER ||
              pm.DCC[jj] == DC_SUR_MINAL) {
            sum_mm += pm.MM[jj];
            ++n_carr;
          }
        }
        if (n_carr > 0)
          Mk_carr = sum_mm / static_cast<double>(n_carr);
      }
      if (Mk_carr > 0.0 && pm.Aalp && pm.Aalp[k] > 0.0) {
        FactSur_carr = Mk_carr * pm.Aalp[k] * base_param()->DNS * 1.66054e-6;
      }
    }

    // When aqueous phase is dry/eliminated (YFA[0] < XwMinM) and charge balance is
    // active, u[Zz] is an arbitrary gauge when NR = N - 1. Find the unique
    // electroneutral gauge shift delta_uZ in log-space before clamping so
    // incipient ion estimates remain gauge-invariant without exp() overflow.
    bool aq_dry_use_shift = false;
    bool aq_dry_skip_charged = false;
    double aq_dry_delta_uZ = 0.0;
    if (k == 0 && pm.PHC[0] == PH_AQUEL && pm.YFA[0] < pm.XwMinM && pm.E &&
        pm.Ls >= L1k && pm.EZ) {
      struct DryAqIon {
        double L;
        double z;
      };
      std::vector<DryAqIon> ions;
      ions.reserve(static_cast<size_t>(L1k));
      bool has_pos = false, has_neg = false;
      double m_pos = -1e300, m_neg = -1e300;
      for (j = jb; j < jb + L1k; j++) {
        const double zj = pm.EZ[j];
        if (!noZero(zj))
          continue;
        double g = pm.Gamma[j];
        if (YFk <= pm.DSM && pm.K2 && !essentiallyEqual(pm.GamFs[j], 1.0) &&
            essentiallyEqual(pm.Gamma[j], 1.0)) {
          g = pm.GamFs[j];
        }
        if (g < 1e-33 || g > 1e33)
          g = 1.0;
        double Lj = lg_to_ln * pm.Y_la[j];
        switch (pm.DCC[j]) {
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
      gamma_primal = pm.Gamma[j]; // primal (external) activity coefficient
      if (YFk <= pm.DSM) {
        if (!pm.K2 &&
            !essentiallyEqual(gamma_primal,
                              1.0)) // can insert because gamma is available
          fRestore = true;
        if (pm.K2 && !essentiallyEqual(pm.GamFs[j], 1.0) &&
            essentiallyEqual(pm.Gamma[j], 1.0)) {
          gamma_primal =
              pm.GamFs[j]; // taking saved gamma if the phase was removed
          fRestore = true;
        }
        if (L1k > 1 && pm.sMod)
          sModPT = pm.sMod[k][SPHAS_TYP];
        if (sModPT == SM_IDEAL)
          fRestore = true; // can always insert a simple ideal solution phase
      } else
        fRestore = true;
      if (gamma_primal < 1e-33 || gamma_primal > 1e33)
        gamma_primal = 1.;

      ln_ax_dual = lg_to_ln * pm.Y_la[j]; // DualTh activity
      if (k == 0 && j < pm.Ls && pm.EZ) {
        if (aq_dry_skip_charged && noZero(pm.EZ[j])) {
          ln_ax_dual = -214.0;
        } else if (aq_dry_use_shift) {
          ln_ax_dual += aq_dry_delta_uZ * pm.EZ[j];
        }
      }
      if (ln_ax_dual < -214.0)
        ln_ax_dual = -214.0;
      lnFugPur = pm.fDQF[j]; // Pure gas fugacity or end-member DQF parameter

      switch (pm.DCC[j]) // choice of corrections for estimated mole fractions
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
      case DC_SUR_SPECIES:
      case DC_SUR_COMPLEX:
      case DC_SUR_IPAIR:
        if (pm.PHC[k] == PH_ADSSBEIL) {
          ln_ax_dual -= lnFugPur;
          if (fabs(pm.F0[j]) < 80.0)
            gamma_primal = exp(pm.F0[j]);
        } else if (is_mode_a_sorp) {
          double f_area_st = 1.0;
          if (ka_sorp >= 0 && ka_sorp < pm.FIa && pm.MASDT && pm.SATX &&
              j < pm.Ls && j >= pm.Ls - pm.Lads) {
            const long int ja = j - (pm.Ls - pm.Lads);
            const long int ist = pm.SATX[ja][SURSP_ALLOC_SURFTYPE];
            if (ist >= 0 && ist < MNST)
              f_area_st = pm.MASDT[ka_sorp][ist][MSDT_FSUTSA];
          }
          const double FactSur_j = FactSur_carr * f_area_st;
          ln_ax_dual -= lnFugPur;
          if (pm.lnGmM)
            ln_ax_dual -= pm.lnGmM[j];
          if (YFk > pm.DSM && pm.CTerms && j < pm.Ls)
            ln_ax_dual -= pm.CTerms[j];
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
          if (pm.lnGmM)
            ln_ax_dual -= pm.lnGmM[j];
          ln_ax_dual -= (FactSur_carr - FactSur_carr / (1.0 + FactSur_carr)); // inverse of Eq (5.9)
        }
        break;
      default:
        break; // error in DC class code
      }

      if (ln_ax_dual < -608.) {
        gems_logger->warn("ln_ax_dual clamped for DC j={}: {:.6e} -> -608 "
                          "(overflow guard in StabilityIndexes)",
                          j, ln_ax_dual);
        ln_ax_dual = -608.;
      } else if (ln_ax_dual > 609.) {
        gems_logger->warn("ln_ax_dual clamped for DC j={}: {:.6e} -> 609 "
                          "(overflow guard in StabilityIndexes)",
                          j, ln_ax_dual);
        ln_ax_dual = 609.;
      }
      /* For IEEE-compatible type double, overflow is guaranteed if 709.8 < arg,
      and underflow is guaranteed if arg < -708.4 if( ln_ax_dual < -708.4 ||
      ln_ax_dual >  709.8 ) { Error( "E14IPM: StabilityIndexes():",
                 std::string("For double overflow or underflow is guaranteed
      exp(")+std::to_string(ln_ax_dual)+").");
      }*/
      x_estimate =
          exp(ln_ax_dual) / gamma_primal; // estimate of DC concentration
      StabIndex += x_estimate;            // Increment to stability index
      pm.NMU[j] =
          log(x_estimate); // may be used for something more constructive
      pm.EMU[j] =
          x_estimate; // stored the estimated mole fraction of phase component
    } // for j
    logSI = log10(StabIndex);
    if (fabs(logSI) < log10(pm.DSM))
      logSI = 0.;
    pm.Falp[k] = logSI; // NormDoubleRound( logSI, 3 );
    if (L1k > 1 && fRestore == false && YFk < pm.DSM)
      pm.Falp[k] = -1.; // provisional - to indicate impossibility to restore
    jb += pm.L1[k];
  } // for k
}

//=================================================================== old
//===========================
/// Checking Karpov phase stability criteria Fa for phases and DCs.
///  Using Selekt2() algorithm by Karpov & Chudnenko (1989)
///  modified by DK in 1995 and in 2007, 2012
///  RaiseStatus: if 1 then zeroed-off DCs are raised to constant in solution
///  phases present in eq state, otherwise (0) this is skipped assuming that
///  SpeciationCleanup will be done.
///  \return 0, if some phases were inserted and a new IPM loop is needed
///             (up to 3 loops possible);
///           1, if the IPM solution is final and consistent, no phases were
///           inserted
///          -1, if the IPM solution is inconsistent after 3 Selekt2() loops
///  In this case, the index of most problematic phase is passed through kfr or
///  kur parameter (parameter value -1 means that no problematic phases were
///  found)
//
long int TMultiBase::PhaseSelect(long int &kfr, long int &kur,
                                 long int RaiseStatus) //  rLoop )
{
  long int k, j, jb, kf, ku;
  double F1, F2, *F0; // , sfactor;
  const BASE_PARAM *pa_p = base_param();
  int rLoop = -1;
  //    sfactor = calcSfactor();
  if (!pm.K2)
    for (j = 0; j < pm.L; j++) { // only after the first GEM run
      pm.GamFs[j] =
          pm.lnGam[j]; // Storing a copy of the ln activity coefficients term
    }

  KarpovsPhaseStabilityCriteria(); // calculation of Karpov phase stability
                                   // criteria (in pm.Falp)
  F0 = pm.Falp;

  (pm.K2)++;
  kf = -1;
  ku = -1;         // Index for phase diagnostics
  F1 = pa_p->DF;   // Fixed 29.10.2007  DK
  const double eff_DFM = std::max(pa_p->DFM, 1e-4);
  F2 = -eff_DFM; // Guard pre-2007 tiny DFM values from noise elimination

  auto can_exclude_phase = [&](long int kk) -> bool {
    if (pm.PHC[kk] == PH_SORPTION || pm.PHC[kk] == PH_POLYEL ||
        pm.PHC[kk] == PH_ADSSBEIL || pm.PHC[kk] == PH_ADSORPT ||
        pm.PHC[kk] == PH_IONEX)
      return false;
    if (pm.PHC[kk] == PH_AQUEL && pm.YFA[kk] >= pm.XwMinM && F0[kk] > -1e-2)
      return false;
    return true;
  };

  for (k = 0; k < pm.FI; k++) {
    if (F0[k] > F1 && pm.YF[k] < pm.DSM) //  pa->p.DS )
    { // stable phase not in mass balance - to be inserted
      F1 = F0[k];
      kf = k;
    }
    if (can_exclude_phase(k) && F0[k] < F2 &&
        pm.YF[k] >= pm.DSM) // pa->p.DS )  // Fixed 2.11.2007
    { // unstable phase in mass balance - to be excluded
      F2 = F0[k];
      ku = k;
    }
  }
  kfr = kf;
  kur = ku;
  if (kfr < 0 && kur < 0) { // No phases to insert/exclude or no Fa distortions
                            // found Successful end of iterations of SELEKT2()
    return 1L;
  }

  if ((F2 < -eff_DFM) && (ku >= 0)) {
    if (pm.K2 > 4) // Three Selekt2() loops have already been done!
      return -1L;  // Persistent presence of unstable phase(s) - bad system!

    // Excluding problematic phases
    do { // excluding all phases with  F2 < DF*sfactor
      for (jb = 0, k = 0; k < ku; k++)
        jb += pm.L1[k];

      DC_ZeroOff(jb, jb + pm.L1[ku], ku); // Zeroing the phase off
      pm.FI1--;
      // find a new phase to exclude, if any exists
      F2 = -eff_DFM;
      ku = -1;
      for (k = 0; k < pm.FI; k++)
        if (can_exclude_phase(k) && F0[k] < F2 && pm.YF[k] >= pm.DSM) {
          F2 = F0[k];
          ku = k;
        }
    } while ((F2 <= -eff_DFM) && (ku >= 0));
  } // if ku

  // Inserting problematic phases
  if (F1 > pa_p->DF && kf >= 0) {
    if (pm.K2 > 4)
      return -1L; // Persistent absence of stable phase(s) - bad system!

    // There is a phase for which DF*sfactor threshold is exceeded
    do { // insert this phase and set Y[j] for its components
      // with account for asymmetry and non-ideality
      for (jb = 0, k = 0; k < kf; k++)
        jb += pm.L1[k];

      DC_RaiseZeroedOff(jb, jb + pm.L1[kf], kf);

      pm.FI1++; // check phase rule

      if (pm.FI1 >= pm.NR + 1)
        break; // No more phases can be inserted

      // find a new phase to insert, if any exists
      F1 = pm.lowPosNum; // was about 1e-16
      kf = -1;
      for (k = 0; k < pm.FI; k++)
        if (F0[k] > F1 && pm.YF[k] < pm.DSM) {
          F1 = F0[k];
          kf = k;
        }
    } while (F1 > pa_p->DF && kf >= 0);
    // end of insertion cycle
  } // if kf changed SD 03/02/2009

  if (RaiseStatus) { // Raise zeros in DC amounts in phases-solutions in the
                     // case if some phases were inserted or excluded      -
                     // this option is probably not needed at all!
                     //        double RaiseZeroVal = pm.DHBM;  // Added 29.10.07
                     //        by DK
    jb = 0;
    for (k = 0; k < pm.FIs; k++) {
      if ((pm.YF[k] >= pm.DSM) ||
          (pm.pNP && rLoop < 0)) // Only in phase present in mass balance!
      { // (acc. to definition of L_S set) PIA only if initial!
        pm.YF[k] = 0.;
        for (j = jb; j < jb + pm.L1[k]; j++) {
          if (pm.Y[j] < std::min(pm.lowPosNum, pm.DcMinM)) // fixed 30.08.2009
            pm.Y[j] = RaiseDC_Value(j);                    // bugfix 29.10.07
          pm.YF[k] += pm.Y[j]; // calculate new amounts of phases
        }
      }
      jb += pm.L1[k];
    }
  }

  STEP_POINT("Selekt2 procedure");

  if (pm.K2 >
      1) { // more then the first step - but the IPM solution has not improved
           //      double RaiseZeroVal = pm.DHBM*0.1;   // experimental
    for (j = 0; j < pm.L; j++)
      if (fabs(pm.Y[j] - pm.XY[j]) > RaiseDC_Value(j)) //
        goto S6;
    // pm.PZ=2; // No significant change has been done by Selekt2()
    return 1L;
  }
S6: // copy of X vector has been changed by Selekt2() algorithm - store
  for (j = 0; j < pm.L; j++)
    pm.XY[j] = pm.Y[j];

  return 0L; // Another loop is needed
}

/// New function to improve on raising zero values in PhaseSelect() and after
/// SolveSimplex()
double TMultiBase::RaiseDC_Value(const long int j) {
  double RaiseZeroVal = pm.DFYsM;

  switch (pm.DCC[j]) {
  case DC_AQ_PROTON:
  case DC_AQ_ELECTRON:
  case DC_AQ_SPECIES:
  case DC_AQ_SURCOMP:
    RaiseZeroVal = pm.DFYaqM;
    break;
  case DC_SCM_SPECIES:
  case DC_SOL_IDEAL:
  case DC_GAS_COMP:
  case DC_GAS_H2O:
  case DC_GAS_CO2:
  case DC_GAS_H2:
  case DC_GAS_N2:
    RaiseZeroVal = pm.DFYidM;
    break;
  case DC_AQ_SOLVENT:
  case DC_AQ_SOLVCOM:
    RaiseZeroVal = pm.DFYwM;
    break;
  case DC_SOL_MINOR:
  case DC_SOL_MINDEP:
    RaiseZeroVal = pm.DFYhM;
    break;
  case DC_SOL_MAJOR:
  case DC_SOL_MAJDEP:
    RaiseZeroVal = pm.DFYrM;
    break;
    // adsorption
  case DC_SUR_GROUP:
  case DC_SUR_COMPLEX:
  case DC_SUR_IPAIR:
  case DC_SUR_SPECIES:
  case DC_IESC_A:
  case DC_IEWC_B:
    RaiseZeroVal = pm.DFYaqM;
    break;
  case DC_PEL_CARRIER:
  case DC_SUR_MINAL:
  case DC_SUR_CARRIER:
    RaiseZeroVal = pm.DFYrM;
    break;
  case DC_SCP_CONDEN:
    RaiseZeroVal = pm.DFYcM;
    break;
  default:
    break;
  }
  return RaiseZeroVal;
}

//--------------------- End of ipm_chemical.cpp ---------------------------
