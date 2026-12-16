# GEMS3K & xGEMS Modernized Sorption API and DCH / IPM / DBR I/O Schema Reference

*Code-verified developer reference for branch `no_tsorpmod_intermed` (`GEMS3K`, `xGEMS`, `GEMSGUI`), covering `TNode` C++ APIs, `ChemicalEngine` / `ChemicalEngineDicts` C++ & Python APIs, and GEMS3K JSON & key-value text serialization (`*.lst`, `DCH`, `IPM`, `DBR`), including diffuse-layer `z_eff` mode (`W-17`) and optional pore-confined Donnan volume coupling (`W-18`).*

---

## 1. Architecture, Sorption Phase Modes, & Indexing Conventions

### 1.1 Three Sorption Phase Regimes (Unified EIL/SACT Kernel)

| Property | Mode A — Elemental-Stoichiometry (`'x'` / `PH_SORPTION`) | Mode B — Modernized Site-Balance (`'z'` / `PH_ADSSBEIL`) | Mode C — Legacy Site-Balance (`'q'`/`'i'`/`'y'`) |
|---|---|---|---|
| **Phase class (`PHC[k]`)** | `'x'` (`PH_SORPTION`) — sorbent+sorbates without site balances, with SACT & EIL | `'z'` (`PH_ADSSBEIL`) — surface complexation with site balances & EIL | `'q'` (`PH_ADSORPT`), `'i'` (`PH_IONEX`), `'y'` (`PH_POLYEL`) — legacy MINSORB / ClaySor |
| **Sorbent carrier** | Explicit mineral/solid-solution carrier DC (`DC_SUR_CARRIER` / `DC_SUR_MINAL`) | Optional virtual carrier mass via `Sigw[k]` / `Sigg[k]` or explicit carrier | Implicit site-balance mass (virtual) |
| **Active site saturation** | SACT isotherms (`'L'`, `'C'`, `'M'`, `'Q'`, `'1'..'4'`, `'F'`, `'R'`, `'P'`, `'f'`, `'B'`, `'W'`) | Persistent `'q'` site ICs or `SCMT` SACT | Ideal Langmuir (`'q'`) / Vanselow–Gaines–Thomas (`'i'`) |
| **EIL & TCE spillover** | Full 6+1 suite (`N`, `4`, `3`, `T`, `S`, `D`, `C`, `E`, `U`) | Full 6+1 suite (`N`, `4`, `3`, `T`, `S`, `D`, `C`, `E`, `U`) | Bypassed (potentials = 0) |
| **Asymmetric reference state** | Carrier–sorbate asymmetric mixing (`f_0` includes `DNS` site density scaling, ref. `pa->DNS`) | Symmetric / site-balance mole fraction (`DC_SYMMETRIC` when `PH_ADSSBEIL`) | Legacy ClaySor standard state |

> **Important standard-state note for parameter fitting:** In Mode A (`PH_SORPTION`), the intrinsic standard molar Gibbs energy of a surface species referenced to `pa->DNS` (default `12.05 nm^-2`) vs. site density $\Gamma_{C,\text{site}}$ shifts by $\Delta G^\circ_{\text{ref}} = R T \ln(\Gamma_{C,\text{site}} / \text{DNS})$, whereas surface reaction perturbations $\Delta G^\circ_j = -R T \ln(10) \, \Delta \log_{10} K_j$ always use exact $\Delta G^\circ / \Delta \log K$ proportionality regardless of mode. Note also that in `DCH` files `ccPH` maps all sorption phase classes to the generic sorption export flag `'z'` (`GoethitH+-dch.json` shows `'z'` in `ccPH`).

### 1.2 Global vs. Sorption-Subset Indexing & Fixed Compile-Time Bounds

- `FIs` (`pm.FIs`): Number of multicomponent phases (`0 <= k < FIs`).
- `FIa` (`pm.FIa`): Number of sorption phases, always placed **at the end** of the multicomponent phases block:
  $$k \in [\text{FIs} - \text{FIa},\; \text{FIs} - 1] \quad\Longleftrightarrow\quad ka = k - (\text{FIs} - \text{FIa}) \in [0,\; \text{FIa} - 1].$$
- `Ls` (`pm.Ls`): Total DCs in multicomponent phases; `Lads` (`pm.Lads`): Total DCs belonging to sorption phases, always placed **at the end** of the `0 .. Ls-1` block:
  $$j \in [\text{Ls} - \text{Lads},\; \text{Ls} - 1] \quad\Longleftrightarrow\quad ja = j - (\text{Ls} - \text{Lads}) \in [0,\; \text{Lads} - 1].$$
- **Compile-time maxima (`m_const_base.h`):**
  - `MNST = 4` (`FIat = 4`): Maximum **surface types (domains)** per sorption phase ($0 \le \text{ist} < 4$).
  - `NSURFSITES = 8`: Maximum **surface site types** per sorption phase ($0 \le \text{iss} < 8$).
  - `NFSIT = 4`, `NMSDT = 4`, `NCIEC = 2`, `NSCMC = 2`, `DNFCN = 4`, `SorMc` stride = `16`.

### 1.3 Physical Units Summary (API vs. Files)

| Quantity | `TNode` & `xGEMS` Python/C++ API | `IPM` File (`pm.*`) | `DBR` File |
|---|---|---|---|
| **Specific surface area (`SSA`)** | `m^2 / g` (`Get_SSA`, `sorbentSpecificSurfaceArea`) | `Aalp[k]` in **`m^2 / g`** | `aPH[k]` in **`m^2 / kg`** (`Aalp * 1000`) |
| **Sorbent mass** | `g` (`Get_Mass_s(k)`, `sorbentMassGrams(k)`) | `FWGTS[k]` in `g` | `mPS[k]` / phase mass in `kg` |
| **Standard Gibbs energy (`G0`)** | `J / mol` (`setStandardMolarGibbsEnergy`) | internal normalized / `dCH->G0` in `J / mol` | — |
| **Site density (`GamCs`, `GamC`)** | `nm^-2` (sites / nm²) | `Nfsp[ka][iss][0]`, `MASDJ[ja][0]` in `nm^-2` | — |
| **Specific site capacity (`CapCs`)** | `mol / kg` sorbent | `Nfsp[ka][iss][1]` in `mol / kg` | — |
| **Capacitances (`C1`, `C2`, `C3`, `C_dl`)** | `F / m^2` | `XcapA/B/C/D[ka][ist]` in `F / m^2` | — |
| **Slip-plane fraction (`fzpSpd`)** | dimensionless in `[0, 1]` | `XcapZ[ka][ist]` | — |
| **Permanent charge density / IEC** | `pEtaD`: `C / m^2`; `pEtaQ`: `eq / kg` (or `mol_c/kg`) | `XfIEC[ka][ist][0..1]` | — |
| **Tournassat TCE params (`A1`, `A2`, `A3`)** | `A1`: V (or dimless); `A2`: `m^2 / C`; `A3`: `C / m^2` | `MASDT[ka][ist][1..3]` | — |
| **Layer potentials (`psi_A..Z`)** | `V` (`Get_psi_A..Z`, `surfacePotentialA..Z`) | `XpsiA..D,Z[ka][ist]` in `V` | — |
| **Plane charges (`eta_A..D`)** | `mol` charge on domain (`Get_eta_A..D`, `surfaceChargeMolA..D`) | `XetaA..D[ka][ist]` in `mol` | — |
| **EIL & Donnan thicknesses (`h_A..spz`)** | `nm` (`Get_h_A/B/C/dl/spz`, `Calc_DonnanThickness_nm`) | `XdlA..D,Z[ka][ist]` in `nm` | — |
| **Donnan volume (`Calc_DonnanVolume_m3`)** | `m^3` (`donnanVolumeM3`, `donnan_volume_m3`) | computed on demand from `area_m2 * d_nm * 1e-9` | `vPS[0]` aqueous phase volume in `m^3` |

---

## 2. `GEMS3K` `TNode` C++ Sorption API (`node.h`)

All methods below are members of `TNode` (`GEMS3K/node.h`). Most scalar getters also provide a void-reference overload (e.g., `Get_C1(double& val, ka, ist)`). Note: calling any `Set_*` mutator clears `load_thermodynamic_data = false` so the next `GEM_run()` / `reequilibrate()` re-applies updated parameters cleanly.

### 2.1 System Counts, Globals, & Index Converters

| Method Signature | Returns / Action |
|---|---|
| `long int Get_Lads() const` | Total sorption DC count `pmm->Lads`. |
| `long int Get_FIa() const` | Number of sorption phases `pmm->FIa`. |
| `long int Get_FIat() const` | Max surface domains per phase `pmm->FIat` (`MNST = 4`). |
| `long int Get_Lads_ka(long int ka) const` | Count of sorption DCs belonging to sorption phase `ka`. |
| `double Get_Zeff() const` | Global aqueous quartic RMS mean-field valency $z_{\text{eff}}^{(4)}$. |
| `long int k2ka(long int k) const` / `k2ka(const std::string& phase_name) const` | Phase index `k` (or name) $\to$ sorption phase index `ka` (`-1` if not sorption). |
| `long int ka2k(long int ka) const` | Sorption phase index `ka` $\to$ general phase index `k`. |
| `long int j_ka2ja(long int j, long int ka = -1) const` / `(species_name, ka)` | General DC index `j` (or name) $\to$ sorption DC index `ja` (`-1` on mismatch). |
| `long int ja2j(long int ja) const` | Sorption DC index `ja` $\to$ general DC index `j`. |
| `long int Get_ist(long int ja) const` | Surface domain index `ist` from `SATX[ja][XL_ST]`. |
| `long int Get_iss(long int ja) const` | Primary site type index `iss` from `SATX[ja][XL_SI]`. |
| `long int Get_nst(long int ja) const` | Count of distinct site types (`iss`) with nonzero denticity (`XSMD[ja][iss] > 0`); falls back to `1` if `XSMD` sum is `0` for non-carrier species (`W-09`). |
| `long int ja2ist(long int ja) const` | Unique surface domain `ist` across all bound sites of `ja` (`-1` if inconsistent). |

### 2.2 Sorption Input Parameter Setters & Getters (Phase / Tier 1 / Tier 2 / Tier 3)

| Tier | Setter | Getter | Underlying `MULTI` Field & Meaning |
|---|---|---|---|
| **Phase** | `Set_SSA(double val, long int k)` / `Set_SSA_ka(val, ka)` | `Get_SSA(k)` / `Get_SSA_ka(ka)` | `Aalp[k]` — Specific surface area (`m^2/g`). |
| **Phase (`W-17`)** | `Set_ZeffMode(char code, long int ka)` | `Get_ZeffMode(ka)` | `sMod[k][7]` — Diffuse-layer $z_{\text{eff}}$ / Grahame mode (`'N','4','3','2','1','C','G'`). |
| **Phase (`W-18`)** | `Set_DonnanPoreFrac(double max_pore_frac, long int ka, double n_debye = 0.0)` | `Get_DonnanPoreFrac(ka)`, `Get_DonnanDebyeMult(ka)` | `SorMc[k*16 + 10]` (`f_Don_max`), `SorMc[k*16 + 15]` (`n_debye`). Setting `max_pore_frac > 0` caps `XdlD[ka][ist]` by $f_{\text{Don,max}} V_w / A_{\text{dom}}$ inside `GouyChapman()`. |
| **Tier 1 (Domain)** | `Set_EIL_code(char code, long int ka, long int ist)` | `Get_EIL_code(ka, ist)` | `SCMC[ka][ist][0]` — EIL model code (`'N','4','3','T','S','D','C','E','U'`). |
| **Tier 1** | `Set_SACT_code(char code, long int ka, long int ist)` | `Get_SACT_code(ka, ist)` | `SCMC[ka][ist][1]` — Domain-level SACT default code (`'I','L','C','M','Q','1'..'4','F','R','P','f','B','W'`). |
| **Tier 1** | `Set_fAsurt(double val, long int ka, long int ist)` | `Get_fAsurt(ka, ist)` | `MASDT[ka][ist][0]` — Domain area fraction $f_{A,\text{st}} \in [0, 1]$. |
| **Tier 1** | `Set_A1Tour` / `Set_A2Tour` / `Set_A3Tour(double val, ka, ist)` | `Get_A1Tour` / `Get_A2Tour` / `Get_A3Tour(ka, ist)` | `MASDT[ka][ist][1..3]` — Tournassat spillover $A_1, A_2, A_3$. |
| **Tier 1** | `Set_C1` / `Set_C2` / `Set_C3(double val, ka, ist)` | `Get_C1` / `Get_C2` / `Get_C3(ka, ist)` | `XcapA` / `XcapB` / `XcapC[ka][ist]` — Stern capacitances (`F/m^2`). |
| **Tier 1** | `Set_fzpSpd(double val, long int ka, long int ist)` | `Get_fzpSpd(ka, ist)` | `XcapZ[ka][ist]` — Slip-plane location factor $f_{\zeta} \in [0, 1]$. |
| **Tier 1** | `Set_pEtaD(double val, long int ka, long int ist)` | `Get_pEtaD(ka, ist)` | `XfIEC[ka][ist][0]` — Permanent charge density $\sigma_0^{\text{perm}}$ (`C/m^2`). |
| **Tier 1** | `Set_pEtaQ(double val, long int ka, long int ist)` | `Get_pEtaQ(ka, ist)` | `XfIEC[ka][ist][1]` — Permanent CEC / IEC (`eq/kg`). |
| **Tier 2 (Site)** | `Set_GamCs(double val, long int ka, long int iss)` | `Get_GamCs(ka, iss)` | `Nfsp[ka][iss][0]` — Site density $\Gamma_{C,s}$ (`nm^-2`). |
| **Tier 2** | `Set_CapCs(double val, long int ka, long int iss)` | `Get_CapCs(ka, iss)` | `Nfsp[ka][iss][1]` — Specific site capacity (`mol/kg`). |
| **Tier 2** | `Set_iss2ist(long int ist, long int ka, long int iss)` | `Get_iss2ist(ka, iss)` | `Nfsp[ka][iss][2]` — Parent surface domain index `ist`. |
| **Tier 3 (Species)** | `Set_SATT(char code, long int ja)` | `Get_SATT(ja)` | `SATT[ja]` — Per-species SACT override (`'S'` marks solvent/carrier). |
| **Tier 3** | `Set_GamC(double val, long int ja)` | `Get_GamC(ja)` | `MASDJ[ja][0]` — Species max coverage density (`nm^-2`). |
| **Tier 3** | `Set_isoP1` / `Set_isoP2` / `Set_isoP3(double val, ja)` | `Get_isoP1` / `Get_isoP2` / `Get_isoP3(ja)` | `MASDJ[ja][1..3]` — Frumkin $\alpha$, $q$ (QCA/BET/Pivovarov), $b$/$S$. |
| **Tier 3** | `Set_dent(long int/int/double val, ja, iss)` | `Get_dent(ja, iss)` | `XSMD[ja][iss]` — Denticity on site `iss`. |
| **Tier 3** | `Set_zjA` / `Set_zjB` / `Set_zjC(double val, ja)` | `Get_zjA` / `Get_zjB` / `Get_zjC(ja)`, `Get_bzj(ja)` | `mCDc[ja*4 + 0..3]` — Charge allocation $\Delta z_A, \Delta z_B, \Delta z_C$ and balancing charge (slot 3). |

### 2.3 Sorption Output-Only Getters & Donnan Evaluators

| Method Signature | Underlying Field / Formula & Units |
|---|---|
| `Get_Mass_s(k)` / `Get_Mols_s(k)` | `FWGTS[k]` (`g`), `XFA[k]` (`mol` carrier). |
| `Get_C_dl(ka, ist)` | `XcapD[ka][ist]` — Differential diffuse-layer capacitance (`F/m^2`). |
| `Get_h_A/B/C/dl/spz(ka, ist)` | `XdlA/B/C/D/Z[ka][ist]` — Effective EIL layer thicknesses (`nm`). Note: `XdlD` stores nonlinear PB exclusion thickness $d_{\text{ex}}$ (or its `W-18` pore-confined Donnan cap when `f_Don_max > 0`); `XdlZ` stores distance to zeta slip plane from $0$-plane (or $d$-plane in slip-plane formula). |
| `Calc_DonnanThickness_nm(ka, ist, n_debye = 2.0, max_pore_frac = 1.0)` | Computes $d_{\text{Don}} = \min\!\left(n_{\text{Debye}}\,\lambda_D,\; \frac{f_{\text{Don,max}} V_w}{A_{\text{dom}}}\right)\times 10^9$ (`nm`) at current $I$, $T$, $\varepsilon_W$, $V_w = \text{FVOL}[0]$ without mutating `MULTI`. |
| `Calc_DonnanVolume_m3(ka, ist, n_debye = 2.0, max_pore_frac = 1.0)` | Returns $V_{\text{Don}} = A_{\text{dom}} \cdot d_{\text{Don}} \cdot 10^{-9}$ (`m^3`), where $A_{\text{dom}} = m_s \cdot \text{SSA} \cdot f_{A,\text{st}}$ (`m^2`). |
| `Get_eta_A/B/C/D(ka, ist)` | `XetaA/B/C/D[ka][ist]` — Total interfacial charge (`mol`) on plane `0`, `1/beta`, `2`, `d`. |
| `Get_psi_A/B/C/D/Z(ka, ist)` | `XpsiA/B/C/D/Z[ka][ist]` — Interfacial electrostatic potentials (`V`). |
| `Get_Xfts(ka, ist)` | `XFTS[ka][ist]` — Total moles of surface species summed over domain `(ka, ist)`. |
| `Get_Dfts(iss, ist)` | `D[iss][ist]` — Total occupied site moles on site `iss` / domain `ist`. |
| `Get_lnGam_ja(ja)` (`Get_lnGam(ja)`) | `lnSAC[ja][0]` — Total $\ln \gamma_j$ for surface species `ja`. |
| `Get_lnSACT_ja(ja)` / `Get_lnSACT(j)` | `lnSAC[ja][1]` / `lnSACT[j]` — SACT configurational/interaction term. |
| `Get_lnExpF_ja(ja)` / `Get_lnExpF(j)` | `lnSAC[ja][2]` / `lnGammF[j]` — Frumkin / exponential term. |
| `Get_lnCoul_ja(ja)` / `Get_lnCoul(j)` | `lnSAC[ja][3]` / `CTerms[j]` — Electrostatic Coulomb work $\sum_p \Delta z_p F \psi_p / (RT)$. |

---

## 3. `xGEMS` C++ & Python API (`ChemicalEngine` & `ChemicalEngineDicts`)

`xGEMS` wraps `TNode` in two interfaces (declared in `xGEMS/ChemicalEngine.hpp`, `xGEMS/ChemicalEngineMaps.hpp`, and `python/src/xgems/PyxGEMS.pyi`):
1. **`xgems.ChemicalEngine`**: Zero-based index and string-name accessors (low overhead inside optimization loops).
2. **`xgems.ChemicalEngineDicts`** (`ChemicalEngineMaps` in C++): Dictionary-keyed wrappers (`Dict[str, Dict[int, ...]]` / `Dict[str, Dict[str, ...]]`).

### 3.1 Essential Calibration Methods on `ChemicalEngine`

- **Initialization & Equilibration:**
  - `engine = xgems.ChemicalEngine(lst_path)`
  - `engine.setColdStart()` (re-evaluates initial approximation before `reequilibrate(False)` when parameters or bulk shifts change appreciably)
  - `status = engine.reequilibrate(False)` — Typical converged IPM status codes: `2` (`OK_GEM_DONE`) or `6` (`OK_PEC_DONE` / acceptable accuracy, check both `{2, 6}` vs strict `2`).
- **Standard Molar Gibbs Energy ($G^\circ$ in J/mol):**
  - `g0 = engine.standardMolarGibbsEnergy(name_or_idx)` / `_i(idx)`
  - `engine.setStandardMolarGibbsEnergy(name_or_idx, value_J_mol)` / `_i(idx, value_J_mol)`
- **Species Mole Bounds (Suppressing Precipitating / Inactive Species):**
  - `engine.setSpeciesUpperLimit(name_or_idx, limit_mol)` / `_i(idx, limit_mol)` (e.g. `1e-20`)
  - `engine.setSpeciesLowerLimit(name_or_idx, limit_mol)` / `_i(idx, limit_mol)`
- **Aqueous & Phase Readout:**
  - `engine.temperature()` (`K`), `engine.pressure()` (`Pa`), `engine.pH()`, `engine.ionicStrength()` (`molal`), `engine.effectiveElectrolyteValency()` (`Get_Zeff()`), `engine.phaseVolume(0)` (`m^3` of aqueous solution), `engine.speciesAmounts()`, `engine.elementAmounts()`.

### 3.2 Sorption API Mapping (`TNode` $\leftrightarrow$ `ChemicalEngine` $\leftrightarrow$ `ChemicalEngineDicts`)

| Category | `ChemicalEngine` Method | `ChemicalEngineDicts` Method |
|---|---|---|
| **Counts / Indices** | `numSorptionSpecies()`, `numSorptionPhases()`, `numSurfaceTypes()`, `numSurfaceSiteTypes()`, `numSorptionSpeciesInPhase(ka\|phase)`, `indexSorptionPhase(iphase\|phase)`, `indexPhaseFromSorptionPhase(ka)`, `indexSorptionSpecies(idx\|name, ka\|phase)`, `indexSpeciesFromSorptionSpecies(ja)` | `sorption_phase_names()` (via `phases()` / keys in dicts) |
| **Phase SSA & Mass** | `sorbentSpecificSurfaceArea(ka\|phase)`, `setSorbentSpecificSurfaceArea(ka\|phase, val)`, `sorbentMassGrams(iphase\|phase)`, `phaseCarrierMoles(iphase\|phase)` | — (`ChemicalEngine` base methods inherited by `ChemicalEngineDicts`) |
| **`z_eff` Mode (`W-17`)** | `zeffMode(ka)`, `setZeffMode(ka, code)` | `zeff_modes()`, `set_zeff_mode(phase, code)` |
| **Donnan Pore Coupling (`W-18`)** | `donnanPoreFraction(ka)` / `donnan_pore_fraction(ka)`, `donnanDebyeMultiplier(ka)` / `donnan_debye_multiplier(ka)`, `setDonnanPoreFraction(ka, frac, n_debye=0.0)` / `set_donnan_pore_fraction(...)`, `donnanThicknessNm(ka, ist, n_debye=2.0, max_pore_frac=1.0)` / `donnan_thickness_nm(...)`, `donnanVolumeM3(ka, ist, n_debye=2.0, max_pore_frac=1.0)` / `donnan_volume_m3(...)` | `donnan_pore_fractions()`, `donnan_debye_multipliers()`, `set_donnan_pore_fraction(phase, frac, n_debye=0.0)`, `donnan_thicknesses_nm(n_debye=2.0, max_pore_frac=1.0)`, `donnan_volumes_m3(n_debye=2.0, max_pore_frac=1.0)` |
| **Tier 1 (Domain)** | `surfaceTypeAreaFraction(ka, ist)`, `tournassatA1/2/3(ka, ist)`, `capacitanceC1/2/3(ka, ist)`, `slipPlaneFraction(ka, ist)`, `permanentChargeDensity/Capacity(ka, ist)`, `eilModelCode(ka, ist)`, `sactModelCode(ka, ist)` + matching `set*` | `surface_type_area_fractions()`, `tournassat_A1/A2/A3()`, `capacitances_C1/C2/C3()`, `slip_plane_fractions()`, `permanent_charge_densities/capacities()`, `eil_model_codes()`, `sact_model_codes()` + matching `set_*` |
| **Tier 2 (Site)** | `siteDensity(ka, iss)`, `siteCapacity(ka, iss)`, `siteSurfaceType(ka, iss)` + matching `set*` | `site_densities()`, `site_capacities()`, `site_surface_types()` + matching `set_*` |
| **Tier 3 (Species)** | `sorptionSpeciesSurfaceType(ja)`, `sorptionSpeciesSiteType(ja)`, `sorptionSpeciesDenticityCount(ja)`, `indexSurfaceTypeForSorptionSpecies(ja)`, `surfaceSpeciesChargeA/B/C(ja)`, `surfaceSpeciesChargeBalance(ja)`, `maxCoverageDensity(ja)`, `sactIsothermParam1/2/3(ja)`, `surfaceSpeciesDenticity(ja, iss)`, `surfaceSpeciesSactCode(ja)` + matching `set*` | `sorption_species_surface_types()`, `sorption_species_site_types()`, `sorption_species_denticity_counts()`, `sorption_species_denticities()`, `sorption_species_charges_A/B/C()`, `sorption_species_charge_balances()`, `sorption_species_max_coverage_densities()`, `sorption_species_sact_param1/2/3()`, `sorption_species_sact_codes()` + matching `set_*` |
| **Outputs & Activity** | `diffuseLayerCapacitance(ka, ist)`, `eilThicknessA/B/C(ka, ist)`, `diffuseLayerThickness(ka, ist)`, `slipPlaneThickness(ka, ist)`, `surfaceChargeMolA/B/C/D(ka, ist)`, `surfacePotentialA/B/C/D/Z(ka, ist)`, `surfaceTypeSpeciesMoles(ka, ist)`, `occupiedSurfaceSitesMoles(iss, ist)`, `sorptionSpeciesLnActivityCoeff(ja)`, `sorptionSpeciesLnSact(ja)`, `sorptionSpeciesLnExpF(ja)`, `sorptionSpeciesLnCoulomb(ja)` | `diffuse_layer_capacitances()`, `eil_thicknesses_A/B/C()`, `surface_charges_mol_A/B/C/D()`, `surface_potentials_A/B/C/D/Z()`, `surface_type_species_moles()`, `occupied_surface_sites_moles()`, `sorption_species_ln_activity_coeffs()`, `sorption_species_ln_sact()`, `sorption_species_ln_exp_f()`, `sorption_species_ln_coulomb()` |

---

## 4. GEMS3K I/O Schema Reference (`*.lst`, `DCH`, `IPM`, `DBR`)

### 4.1 File Set Entry (`*-dat.lst`) & Serialization Formats

A GEMS3K problem is launched via a `.lst` index file naming one `DCH`, one `IPM`, and one or more `DBR` files:

- **JSON format (`-j`):** ` -j "<name>-dch.json" "<name>-ipm.json"  "<name>-dbr-0-0000.json"`
  - Each JSON file is a single-element array wrapping `_key`, `set`, and the payload object (`dch`, `ipm`, or `dbr`):
    ```json
    [
      {
        "_key": "GoethitH+-ipm",
        "set": "GoethitH+",
        "ipm": { "ID_key": "...", ... }
      }
    ]
    ```
- **Key-value text format (`-t`):** `-t "<name>-dch.dat" "<name>-ipm.dat"  "<name>-dbr-0-0000.dat"`
  - Tags use angle brackets `<KeyName>` followed by whitespace-separated scalars or arrays, with `#` comment lines. Field names are identical to the JSON keys below (`ms_multi_format.cpp`).

### 4.2 `DCH` (DataCH — Chemical System Dimensions & Standard-State Tables)

| Key | Shape / Type | Units / Description |
|---|---|---|
| `nIC`, `nDC`, `nPH`, `nPS`, `nDCs` | scalar ints | Counts of independent components, dependent components, phases, multicomponent phases (`FIs`), and condensed/non-gas DCs (`nICb..nPSb` subset dimensions). |
| `nTp`, `nPp`, `iGrd`, `fAalp`, `mLook` | scalar ints | Lookup grid counts (`T`, `P`), grid flag, `Aalp` surface area flag (`1` when sorption present), `0` = direct values / `1` = lookup. |
| `xic`, `xdc`, `xph` | `[nIC]`, `[nDC]`, `[nPH]` | Index maps to full project order. |
| `ICNL`, `ccIC`, `ICmm` | `[nIC]` | Element symbols, class codes (`'e'` element, `'s'` site IC in legacy Mode B/C, `'h'` H, `'o'` O, `'a'` extra, `'z'` Zz), molar masses (`kg/mol`). |
| `DCNL`, `ccDC`, `DCmm` | `[nDC]` | Species names, class codes (`'W'` H2O, `'T'` H+, `'S'` aq, `'G'` gas, `'Z'` sorption species, `'O'` sorbent carrier, `'M'`/`'I'` solids), molar masses (`kg/mol`). |
| `PHNL`, `ccPH`, `nDCinPH` | `[nPH]` | Phase names, class codes (`'a'` aq, `'g'` gas, `'z'` sorption, `'s'` solid), number of DCs in each phase (sum = `nDC`). |
| `A` | `[nDC * nIC]` | Formula stoichiometry matrix, row-major (`DC` major, `IC` minor). |
| `Ttol`, `TKval`, `Ptol`, `Pval`, `Psat` | tolerances + `[nTp]` / `[nPp]` | Temperature (`K`) and pressure (`Pa`) grids. |
| `denW`, `denWg`, `epsW`, `epsWg` | `[nTp*nPp]` (x2 coeffs/derivatives) | Water density (`kg/m^3`) and relative permittivity ($\varepsilon_W$) at grid points. |
| `V0`, `G0` | `[nDC * nTp * nPp]` | Standard molar volumes (`m^3/mol` or `J/(bar·mol)` scaled to `m^3/mol`, e.g. `1.8068e-5` for H2O) and Gibbs energies (`J/mol`). Optional `H0`, `S0`, `Cp0`, `A0`, `U0`, `DD` if full thermodynamic tables exported. |

### 4.3 `IPM` (Internal GEM-IPM-3 Work Structure — Sorption-Focused Keys)

Multidimensional C arrays in `TMULTI` are flattened row-major in both JSON and text `.ipm` files:

| Key | `TMULTI` Array & Flat Shape | Units / Role / Selector Enum Values (`m_const_base.h`) |
|---|---|---|
| `ID_key`, `PAalp`, `PSigm` | header strings/chars | System ID key; `'+'`/`'-'` switches enabling specific surface area (`Aalp`) and interfacial properties (`Sigw`/`Sigg`). |
| `Lads`, `FIa`, `FIat` | scalar ints | Total sorption DCs (`Lads`), sorption phases (`FIa`), max surface domains (`FIat = 4 = MNST`). |
| `pa_DNS`, `pa_IEPS` | floats | Reference site density (`12.05 nm^-2`) and SACT barrier width `IEPS` (default `1e-3`). |
| `sMod` | `char[FIs][8]` (list of `FIs` 8-char strings) | Activity/EIL phase model selectors. Slot `sMod[k][7]` (`W-17`) selects diffuse-layer $z_{\text{eff}}$ / Grahame mode (`ZEFF_MODES`): `'N'` (`ZEFF_AUTO`, quartic default), `'4'` ($z_{\text{eff}}^{(4)}$), `'3'` ($z_{\text{eff}}^{(3)}$), `'2'` ($z_{\text{eff}}^{(2)}$), `'1'` ($z_{\text{eff}}=1$), `'C'` (counterion-selective), `'G'` (exact multi-ion Grahame PB solver). |
| `SorMc` | `double[FIs * 16]` (`[FIs][16]`) | Phase-level kinetics & sorption scalars (`16` slots per phase `k`, populated in GEM-Selektor from Phase Page 4 `Asur..fRes2`). **`SorMc[k*16 + 10]` (`W-18`, Phase `Vpor[2]`)**: `f_Don_max` max pore water fraction (default `1.0` in GUI / `0.0` disabled in raw GEMS3K). **`SorMc[k*16 + 15]` (`W-18`, Phase `psdC[3]`)**: `n_debye` Debye multiplier override (default `0.0` uses nonlinear PB $d_{\text{ex}}$). |
| `SCMC` | `char[FIa]` of strings (length `MNST*2 = 8`) | `[FIa][4][2]` flattened per phase: 2 chars per domain `ist=0..3`. Char 0 (`SCMC_EILM_CODE`): `'N'` (`SC_NEM`), `'4'` (`SC_4LM`), `'3'` (`SC_3LM`), `'T'` (`SC_TLM`), `'S'` (`SC_BSM`), `'D'` (`SC_DDL`), `'C'` (`SC_CCM`), `'E'` (`SC_TCE`), `'U'` (`SC_UNUSED`). Char 1 (`SCMC_SACT_CODE`): `'I'` (`SACT_INDEF`), `'L'` (`SACT_LAN_NCOMP`), `'C'` (`SACT_LAN_COMP`), `'M'` (`SACT_LMDX_COMP`), `'Q'`/`'1'..'4'` (`SACT_QCA*`), `'F'`/`'R'` (`SACT_FFG_NCOMP`/`SACT_FFG_COMP`), `'P'` (`SACT_PIV_NCOMP`), `'f'` (`SACT_FREU_NCOMP`), `'B'` (`SACT_BET_NCOMP`), `'W'` (`SACT_VIR_NCOMP`). |
| `MASDT` | `double[FIa * 4 * 4]` | `[ka][ist][0..3]`: `[0]=f_SA` (`MSDT_FSUTSA`), `[1]=A1` (`MSDT_TCE_PA1`), `[2]=A2` (`MSDT_TCE_PA2`), `[3]=A3` (`MSDT_TCE_PA3`). |
| `C1`, `C2`, `C3`, `CZ`, `CD` | `double[FIa * 4]` each | `XcapA`, `XcapB`, `XcapC`, `XcapZ` (`f_zeta`), `XcapD` (`C_dl` output) `[ka][ist]` (`F/m^2`, `CZ` dimensionless). |
| `XfIEC` | `double[FIa * 4 * 2]` | Permanent surface charge density (`[0]`, `C/m^2`) and IEC (`[1]`, `eq/kg`). |
| `Nfsp` | `double[FIa * 8 * 4]` | Tier 2 `[ka][iss][0..3]`: `[0]=GamCs` (`nm^-2`), `[1]=CapCs` (`mol/kg`), `[2]=iss2ist` (`ist`), `[3]=reserved`. |
| `SATC` | `int[Lads * 4]` | `[ja][0..3]`: `[0]=ka` sorption phase idx, `[1]=site/legacy code`, `[2]=iss` primary site, `[3]=ist` domain. |
| `MASDJ` | `double[Lads * 4]` | `[ja][0..3]`: `[0]=GamC` (`nm^-2`), `[1]=isoP1`, `[2]=isoP2`, `[3]=isoP3`. |
| `XSMD` | `int[Lads * 8]` | `XSMD[ja][iss]` denticity allocation across `8` site types (`0` for non-site/carrier). |
| `mCDc` | `double[Lads * 4]` | `mCDc[ja][0..3]` per-formula charges $\Delta z_A, \Delta z_B, \Delta z_C$ and balancing charge (slot 3). |
| `SACT`, `DCads` | `char[Lads]` | Per-species `SATT[ja]` SACT override (or `'S'` for carrier) and `DCC3[ja]` sorption species class code. |
| `Aalp`, `Sigw`, `Sigg`, `YOF` | `double[FI]` | Phase specific surface area (`m^2/g`), virtual sorbent mass/area parameters, reference free energy offset. |
| `lnGmf`, `DLL`, `DUL`, `B` | `[L]`, `[L]`, `[L]`, `[N]` | Fixed activity offsets (e.g., $\ln(1000)=6.907755$ reference offset on Mode A surface DCs), lower/upper bounds (`mol`), bulk composition vector `B` (`mol`). |

### 4.4 `DBR` (DataBR — Node Boundary & Equilibrium Result Exchange)

| Key | Shape / Units | Description |
|---|---|---|
| `NodeHandle`, `NodeTypeHY`, `NodeTypeMT`, `NodeStatusFMT`, `NodeStatusCH`, `IterDone` | scalar ints | Node metadata & convergence status (`NodeStatusCH`: `1`/`2` = OK). |
| `TK`, `P`, `Vs`, `Vi`, `Ms`, `Mi`, `Hs`, `Hi`, `Gs`, `IS`, `pH`, `pe`, `Eh`, `Tm`, `dt` | scalar floats | Temperature (`K`), Pressure (`Pa`), volumes (`m^3`), masses (`kg`), enthalpy/Gibbs (`J`), ionic strength (`molal`), `pH`, `pe`, `Eh` (`V`), time/step (`s`). |
| `bIC`, `rMB`, `uIC`, `bSP` | `[nICb]` (`mol`, `J/mol`) | Bulk IC moles (`bIC`), mass-balance residuals (`rMB`), dual chemical potentials (`uIC`), bulk solid-phase ICs (`bSP`). |
| `xDC`, `gam`, `dll`, `dul` | `[nDCb]` (`mol`, `-`) | DC equilibrium moles (`xDC`), activity coefficients (`gam`), runtime bounds (`dll`, `dul`). |
| **`aPH`** | **`[nPHb]` (`m^2 / kg` sorbent!)** | **Specific surface area per phase in `DBR` — note `aPH = 1000 * Aalp` (`20 m^2/g -> 20000 m^2/kg`).** |
| `xPH`, `vPS`, `mPS`, `xPA`, `amru`, `amrl`, `omPH`, `bPS` | phase/multicomp arrays | Phase moles (`xPH`), multicomponent phase volumes (`vPS`, `m^3`), masses (`mPS`, `kg`), carrier moles (`xPA`), bounds (`amru/l`), stability indices (`omPH`), bulk compositions (`bPS`). |

---

## 5. Minimal Runnable C++ (`TNode`) & Python (`xgems`) Recipes

### 5.1 C++ (`TNode`): Set $z_{\text{eff}}$ Mode (`W-17`), Pore-Confined Donnan Coupling (`W-18`), & Read EIL State

```cpp
#include "GEMS3K/node.h"
#include <iostream>

int main() {
    TNode node;
    if (node.GEM_init("Goethite-Kersten-dat/GoethitH+-dat.lst") != 0) return 1;

    const long int ka = node.k2ka("Goethite_2an");
    node.Set_ZeffMode('G', ka);                 // Exact Grahame solver (W-17)
    node.Set_DonnanPoreFrac(0.25, ka, 2.0);     // Cap Donnan volume <= 25% of Vw (W-18)
    node.GEM_run(false);

    std::cout << "pH=" << node.Get_pH()
              << " psi_D(V)=" << node.Get_psi_D(ka, 0)
              << " h_dl(nm)=" << node.Get_h_dl(ka, 0)
              << " V_Don(m3)=" << node.Calc_DonnanVolume_m3(ka, 0, 2.0, 0.25)
              << "\n";
    return 0;
}
```

### 5.2 Python (`xgems`): Modify Capacitance, Donnan Coupling, & $G^\circ$, Then Equilibrate

```python
import math, xgems

eng = xgems.ChemicalEngine("eil_scms/tests/ClaySorEl/Mon2tce01-HES/Mon2tce01-dat.lst")
ka = eng.indexSorptionPhase("Mont2tce")
eng.setCapacitanceC1(ka, 1, 3.10)              # Domain 1 inner Helmholtz capacitance (F/m^2)
eng.setDonnanPoreFraction(ka, 0.20, 2.0)       # W-18: max 20% pore water fraction, 2*lambda_D
eng.setStandardMolarGibbsEnergy("=SwOH2+", eng.standardMolarGibbsEnergy("=SwOH2+") - 8.314462618 * eng.temperature() * math.log(10.0) * 0.15)
eng.setColdStart()
status = eng.reequilibrate(False)
print(f"status={status}, pH={eng.pH():.4f}, psi_D(mV)={1e3*eng.surfacePotentialD(ka, 1):.2f}, d_Don(nm)={eng.donnanThicknessNm(ka, 1, 2.0, 0.20):.3f}")
```
