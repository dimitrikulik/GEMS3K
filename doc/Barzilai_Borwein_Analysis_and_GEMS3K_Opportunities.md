# Barzilai–Borwein Two-Point Step-Size Methods: Analysis of the 1988 Paper and Opportunities in GEMS3K

**Date:** 2026-12-28

**Scope:** Theoretical analysis of [Barzilai & Borwein (1988)](./1988_Barzilai_Borwein_IMAJNA_Two-Point_Step_Size_Gradient_Methods_Article.pdf) and code-verified audit of `GEMS3K` solver and relaxation routines. Initial audit and design proposal; Phase 1–4 implementation and benchmark summaries are appended in Section 6.

---

## Executive Summary

**Core question:** *Can Barzilai & Borwein's two-point step-size gradient method replace GEMS3K's Interior Point Method (`InteriorPointsMethod`) because it is simpler and potentially more efficient?*

### Verdict

- **No — not as a direct replacement for the core GEM IPM-3 primal-dual solver.** Inside `InteriorPointsMethod()`, GEMS3K solves a linearly constrained convex subproblem ($\min_x G(x)$ subject to exact mass balances $Ax = b$ and $\mathrm{DLL}_j \le x_j \le \mathrm{DUL}_j$) where species amounts $x_j$ span **30+ orders of magnitude** ($10^{-30}$ to $10^2\ \text{mol}$), producing unscaled Hessian condition numbers $\kappa \sim 10^{15}\text{–}10^{32}$. Because the number of independent components $N$ is small (typically $5\text{–}35$), Karpov's affine-scaling Newton step (`WeightMultipliers(false)` + `assembleNormalEquations` + $N \times N$ linear solve) already runs in $O(LN + N^3/3)$ — typically microseconds — while preserving exact mass balance and positivity. Unscaled Euclidean BB steps would immediately violate $Ax = b$ and stall on trace species.
- **Yes — with major performance and convergence upside in the outer non-ideal fixed-point loops and step-size selection.** The real bottleneck on hard non-ideal systems (EDL/SACT sorption, sublattice solid solutions, high-$I$ Pitzer/SIT/HKF brines, dry-out) is *not* the frozen-$\ln\gamma$ linear IPM step. It is the **outer Picard fixed-point iteration** (`CalculateActivityCoefficients(LINK_UX_MODE)` after `GX(LM1)`), which ignores cross-derivatives $\partial \ln\gamma / \partial x$ and $\partial \psi / \partial x$. That outer problem is an unconstrained, **non-symmetric Jacobian** root-finding problem $r(z) = \Phi(z) - z = 0$ — the exact class of problem Barzilai & Borwein (1988, p. 142) explicitly highlighted as amenable to two-point secant step sizes.
- **For `MassBalanceRefinement()` (MBR): keep the $N \times N$ affine-scaling projection in the interior, harden its linear algebra, and add a Dual Semismooth Newton + Preconditioned BB fallback for bound-jammed cases (Section 5).** Unclipped MBR steps satisfy $c^{(k+1)} = (1 - \lambda_k) c^{(k)}$ and eliminate the entire mass-balance residual in **1 iteration**, so raw primal Projected BB / SPG should *not* replace it. However, code inspection uncovered **four concrete MBR bottlenecks/bugs**: **(i)** a latent stale-`pm.PCI` bug when `Z == -1`, **(ii)** missing diagonal equilibration $D^{-1/2} R D^{-1/2}$ on squared weights $w_j = d_j^2$ ($\kappa \sim 10^{32}$), **(iii)** single-species bound jamming (`LM < 1e-6` → `E03IPM` and costly `SIA -> AIA` fallback), and **(iv)** unnormalized `PSTALL` exit logic. Equilibrated linear/smooth-barrier weights plus an unconstrained dual box-projection solver in $u \in \mathbb{R}^N$ (Semismooth Newton + Preconditioned ABBmin) eliminate `LM` jamming and dramatically strengthen warm-start (SIA) robustness.

Furthermore, a line-by-line audit shows that GEMS3K's existing BB-inspired relaxers leave significant speed and robustness on the table: they use **only BB2** (never alternating BB1/BB2), smear the secant step size with exponential moving averages (`0.5/0.5` or `0.6/0.4`), hard-cap $\omega \le 0.5$, react prematurely to BB's natural non-monotonicity, or omit vector BB entirely (sublattice solid solutions and aqueous species).

### Summary of Ranked Opportunities

| Priority | Opportunity | Target Files / Routines | Current Method | Proposed BB / AA Upgrade | Expected Impact | Risk |
| :---: | :--- | :--- | :--- | :--- | :--- | :---: |
| **P1** | **Upgrade EDL & SACT relaxers to ABBmin** | [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp) (`relaxEDLPotentials`), [`ipm_chemical2.cpp`](../GEMS3K/ipm_chemical2.cpp) (`SurfaceActivityCoeff`) | BB2 only, `0.5/0.5` EMA smear on $\omega$, hard cap `0.5`, reactive `rev_streak` halving | Unsmoothed Alternating BB1/BB2 (ABBmin), smooth unlock to $\omega \to 1.0$ in basin, 3–5 step non-monotone window | Major reduction in tail iterations on `PH_SORPTION`, `PH_POLYEL`, `PH_ADSSBEIL` | Low |
| **P1** | **Phase-scoped vector ABBmin / AA for sublattice SS** | [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp) (`computeSublatticeSmoothingFactor`), [`ipm_chemical.cpp`](../GEMS3K/ipm_chemical.cpp), [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) | Static worst-case scalar $\omega_{\text{sys}} \in [0.08, 0.5]$ applied *globally* to all non-ideal phases; 60–200 stall workaround | Phase-scoped vector ABBmin (and optional safeguarded $\text{AA}(m \le 2)$) on active end-member $F_0$ residuals | Eliminates global throttling and 60–200 post-PCI stall iterations (e.g. CASH+) | Low–Med |
| **P1** | **Vector ABBmin replacing scalar `aq_relax_state`** | [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp) (`CalculateActivityCoefficients`), [`ms_multi.h`](../GEMS3K/ms_multi.h) | 1D scalar secant on single species (`H2O@` or `track_dom`); `0.6/0.4` smear; cap `0.75`; species-switch corruption bug | True vector ABBmin over active aqueous species with per-species `prev_used` and `prev_res` | Fixes `track_dom` switching bug; faster brine/dry-out convergence | Low |
| **P2** | **Coupled $[\frac{F}{RT}\psi, \ln\gamma_{\text{SACT}}]$ vector BB/AA** | [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp), [`ipm_chemical2.cpp`](../GEMS3K/ipm_chemical2.cpp) | Two independent, uncoupled BB2 loops for EDL potentials and SACT in Mode A (`PH_SORPTION`, `PH_POLYEL`) | Unified phase-level scaled vector ABBmin or safeguarded $\text{AA}(m \le 2)$ in dimensionless $RT$ units | Eliminates cross-loop oscillation between `GouyChapman` and `SurfaceActivityCoeff` | Med |
| **P2** | **1D Secant / Illinois `OptimizeStepSize`** | [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) (`OptimizeStepSize`), [`ipm_chemical.cpp`](../GEMS3K/ipm_chemical.cpp) (`DirectionalDerivativeGX`) | Up to 200 Golden Section `GX()` evals + 14–20 bisection steps after `1e-13` cancellation | Unit-step check $\lambda_0 = \min(1.0, 0.95\,\mathrm{LM})$, then 1D secant (1D BB) / Illinois root-finding on $G'(\lambda)=0$ | Broad speedup across all models (1–4 evals vs 15–200); eliminates `1e-13` cancellation for all phases | Med |
| **P3** | **Unified `PhaseBBRelaxer` & dual $u$-space research** | [`ms_multi.h`](../GEMS3K/ms_multi.h), [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp), [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) | Open-loop `AG`/`DGC` sigmoid curves; 4 duplicated relax structs; no adaptive relaxation for Berman/Margules/NRTL/fluid models | Reusable opt-in per-phase vector ABBmin helper; optional exploratory dual $u \in \mathbb{R}^N$ BB/AA | Cleaner architecture; guards strongly non-ideal non-sublattice models; future large-$N$ scalability | Med–High |
| **P1** | **MBR bugfix & linear algebra hardening** (Opp. 7) | [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) (`MassBalanceRefinement`, `StepSizeEstimate`, `MakeAndSolveSystemOfLinearEquations`) | Stale `pm.PCI` when `Z == -1`; unscaled quadratic $AWA^\top$; fixed $\lambda \le 1$; unnormalized `PSTALL` returning `iRet = 0` | Return `LM = 1.0` for `Z == -1`; exact $D^{-1/2} R D^{-1/2}$ equilibration; linear/harmonic weights option; exact 1D $\lambda^*$ under Tikhonov; normalized `PSTALL` | Fixes subtle post-IPM / warm-start bug; cuts $\kappa(R)$ and spurious `E03IPM`/`E05IPM` failures | Very Low |
| **P2** | **Dual Semismooth Newton + Preconditioned BB MBR fallback** (Opp. 8) | [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) (`MassBalanceRefinement`) | Single scalar `LM = 0.95 min_j lambda_j` jams on 1 species near `DLL`/`DUL`, triggering `E03IPM` → `SIA -> AIA` fallback | Unconstrained dual box-projection in $u \in \mathbb{R}^N$ solved by equilibrated Semismooth Newton + Preconditioned ABBmin (GLL) | Eliminates bound jamming, protects warm starts, avoids expensive `SIA -> AIA` fallbacks | Med |

---

## 1. Mathematical Analysis of Barzilai & Borwein (1988)

Source: J. Barzilai and J. M. Borwein, *"Two-Point Step Size Gradient Methods"*, *IMA Journal of Numerical Analysis* **8** (1988), 141–148 ([PDF](./1988_Barzilai_Borwein_IMAJNA_Two-Point_Step_Size_Gradient_Methods_Article.pdf)).

### 1.1 Derivation of BB2 (Eq. 5) and BB1 (Eq. 6)

Consider minimizing $f : \mathbb{R}^n \to \mathbb{R}$ with gradient $g_k = \nabla f(x_k)$, or more generally solving a nonlinear system $g(x) = 0$. Starting from the quasi-Newton update $x_{k+1} = x_k - S_k g_k$, Barzilai & Borwein restrict the inverse-Jacobian approximation to a scalar multiple of the identity, $S_k = \alpha_k I$, and fit the two-point secant equation using $\Delta x = x_k - x_{k-1}$ and $\Delta g = g_k - g_{k-1}$ in least squares:

1. **BB2 — Eq. (5), minimizing $\|\Delta x - \alpha \Delta g\|_2^2$:**

   $$\alpha_k^{\text{BB2}} = \frac{\langle \Delta x, \Delta g \rangle}{\langle \Delta g, \Delta g \rangle}$$

2. **BB1 — Eq. (6), minimizing $\|\alpha^{-1}\Delta x - \Delta g\|_2^2$:**

   $$\alpha_k^{\text{BB1}} = \frac{\langle \Delta x, \Delta x \rangle}{\langle \Delta x, \Delta g \rangle}$$

The resulting iteration (Eq. 4) is simply:

$$x_{k+1} = x_k - \alpha_k g_k$$

By the Cauchy–Schwarz inequality, whenever $\langle \Delta x, \Delta g \rangle > 0$:

$$0 < \alpha_k^{\text{BB2}} \le \alpha_k^{\text{BB1}}, \qquad \tau_k := \frac{\alpha_k^{\text{BB2}}}{\alpha_k^{\text{BB1}}} = \frac{\langle \Delta x, \Delta g \rangle^2}{\langle \Delta x, \Delta x \rangle \langle \Delta g, \Delta g \rangle} = \cos^2 \theta_k \in (0, 1]$$

where $\theta_k$ is the angle between $\Delta x$ and $\Delta g$. Thus:

- **BB2** produces the **shorter (more conservative)** step, preferentially damping the largest eigenvalues of the Jacobian (stiff/oscillatory modes).
- **BB1** produces the **longer (more aggressive)** step, preferentially eliminating the smallest eigenvalues (slow asymptotic tails).

#### Fixed-Point Residual Sign Convention (Used in GEMS3K Relaxers)

For a fixed-point problem $z = \Phi(z)$ with residual $r(z) = \Phi(z) - z = 0$, setting $g(z) = -r(z)$ gives $\Delta g = -\Delta r$ and the damped fixed-point update $z_{k+1} = z_k + \omega_k r_k$:

$$\omega_k^{\text{BB2}} = -\frac{\langle \Delta z, \Delta r \rangle}{\langle \Delta r, \Delta r \rangle}, \qquad \omega_k^{\text{BB1}} = -\frac{\langle \Delta z, \Delta z \rangle}{\langle \Delta z, \Delta r \rangle}$$

In 1D, both formulas reduce identically to the **secant method** ($\omega_k = -\Delta z / \Delta r$). Crucially, page 142 of the paper notes explicitly:

> *"Note also that these algorithms are applicable to the solution of the equation $g(x) = 0$, where $g : \mathbb{R}^n \to \mathbb{R}^n$, with a Jacobian that is not necessarily symmetric."*

This directly validates applying BB step sizes to coupled chemical-potential, EDL electrostatic, and SACT fixed-point loops, whose cross-Jacobians are inherently non-symmetric.

### 1.2 Benchmark & Convergence Properties (Sections 3–4)

On the 4D quadratic problem $f(x) = \frac{1}{2}\langle x, Ax\rangle - \langle b, x\rangle$ with $A = \operatorname{diag}(20, 10, 2, 1)$, $b = (1,1,1,1)$, started at the origin with stopping criterion $\|g_k\|_2 < 10^{-8}$:

| Method | Paper Reference | Final Iteration $k$ | Final $\lVert g_k \rVert_2$ | Extra Cost per Step |
| :--- | :---: | :---: | :---: | :--- |
| Classical steepest descent (Eq. 7) | Table 1 (p. 143) | **183** | $8.62 \times 10^{-9}$ | Requires matrix-vector product $\langle g_k, A g_k\rangle$ (or exact 1D line search) |
| BB2 two-point step (Eq. 5) | Table 2 (p. 144) | **27** (26 steps from $k=2$) | $2.21 \times 10^{-10}$ | Dot products only (no $A g_k$, no line search) |
| BB1 two-point step (Eq. 6) | Table 3 (p. 145) | **26** (25 steps from $k=2$) | $1.77 \times 10^{-10}$ | Dot products only (no $A g_k$, no line search) |

In the 2D quadratic analysis (Section 4, pp. 143–147) with $Q = \operatorname{diag}(1, \lambda)$, $\lambda \ge 1$, Barzilai & Borwein prove three remarkable properties:

1. **Non-monotonicity is intrinsic, not a bug:** For $\lambda \ge 2$, the squared-gradient ratio $G_k = \|g_{k+1}\|^2 / \|g_k\|^2$ regularly *exceeds 1* (spiking roughly every 5–6 iterations in Table 2/3 as the step sweeps across eigenmodes).
2. **R-superlinear convergence of order $\sqrt{2}$:** Asymptotically $\|g_k\|^2 \le C \lambda^{-2^{k/2}}$ (starting from a steepest-descent step; the theoretical linear fixed-point solution $m_k = \frac{1}{2}$ noted by Yuan is numerically unstable).
3. **Eigenvalue clustering matters more than $\kappa$ alone:** Surprisingly, in 2D, convergence *improves* as $\lambda$ increases.

### 1.3 Key Design Insight & Post-1988 Extensions (Section 5 + Modern Literature)

Section 5 (pp. 147–148) emphasizes two points that directly expose weaknesses in GEMS3K's current relaxers:

- **Step-size choice matters no less than search direction:** Forcing strict monotone descent ($\|g_{k+1}\| \le \|g_k\|$) on ill-conditioned problems traps the algorithm in tiny zig-zagging steps.
- **Simple non-monotone safeguard:** When $\|g\|$ increases, allow $N = 2\text{–}3$ BB iterations before comparing against a steepest-descent fallback step.

Modern numerical optimization adds four essential refinements that any production GEMS3K upgrade should adopt:

1. **Alternating BB / Adaptive BBmin (ABBmin)** (Dai & Fletcher, 2005; Zhou, Gao & Dai, 2006):
   Pure BB2 biases toward the largest eigenvalue (safe, but slow tails); pure BB1 can overshoot on stiff modes. ABB switches dynamically using the spectral cosine ratio $\tau_k = \omega_k^{\text{BB2}} / \omega_k^{\text{BB1}}$:

   $$\omega_k^{\text{ABB}} = \begin{cases} \omega_k^{\text{BB2}}, & \text{if } \tau_k < \tau_{\text{thresh}}\ (\text{e.g. } 0.8), \\ \omega_k^{\text{BB1}}, & \text{otherwise.} \end{cases}$$

   (Or ABBmin, taking $\min\{\omega_j^{\text{BB2}}\}$ over a tiny window when $\tau_k < \tau_{\text{thresh}}$.)
2. **Non-Monotone Line Search / Window (GLL / Raydan)** (Grippo et al., 1986; Raydan, 1997):
   Compare $\|r_k\|$ against $\max_{0 \le j \le M} \|r_{k-j}\|$ with window $M \approx 4\text{–}8$ rather than penalizing a single upward tick.
3. **Diagonal Scaling / Preconditioning:**
   BB step sizes are invariant to orthogonal transformations, *not* to arbitrary diagonal rescaling. Mixing quantities with different units (e.g., $\psi$ in Volts vs. $\ln\gamma_{\text{SACT}}$ in dimensionless $RT$ units) **must** be scaled first — e.g., multiplying $\psi$ by $F/(RT) \approx 38.94\ \text{V}^{-1}$ at 298.15 K.
4. **Connection to Anderson Acceleration (AA)** (Walker & Ni, 2011):
   $\text{AA}(m=1)$ computes the optimal rank-1 least-squares residual combination $r_k - \gamma_0 \Delta r$ and updates $z_{k+1} = z_k - \gamma_0 \Delta z + \beta_k (r_k - \gamma_0 \Delta r)$, which generalizes BB2's scalar approximation to a multi-dimensional secant projection. Using ABBmin for the mixing parameter $\beta_k$ inside safeguarded $\text{AA}(m = 2\text{–}3)$ captures coupled multi-mode Jacobians that no scalar step $\omega I$ can resolve.

---

## 2. Structural Comparison: Barzilai–Borwein vs. GEMS3K's GEM IPM-3

### 2.1 What `InteriorPointsMethod()` Actually Solves

In [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp#L1147-L1420), GEMS3K implements Karpov et al.'s (1997) affine-scaling primal-dual Interior Point Method (IPM-3). Each main iteration executes:

1. `PrimalChemicalPotentials(pm.F, pm.Y, pm.YF, pm.YFA)` — evaluates $F_j(y) = G_j^{\text{frozen}} + \ln x_j(y)$ using **frozen** `pm.G[j]` (holding $\ln\gamma_j$ and $\psi$ constant).
2. `WeightMultipliers(false)` ([`ipm_main.cpp:1696`](../GEMS3K/ipm_main.cpp#L1696)) — builds diagonal scaling weights $W_j$ (proportional to species mole amounts $x_j$ inside the barrier).
3. `assembleNormalEquations(...)` & `MakeAndSolveSystemOfLinearEquations(N, false)` ([`ipm_main.cpp:1872, 2014`](../GEMS3K/ipm_main.cpp#L1872)) — forms the $N \times N$ symmetric positive-definite normal-equation matrix $R = A W A^\top$ and solves for the dual potential vector $u \in \mathbb{R}^N$, yielding the projected primal step $\Delta y = \mu$ (`pm.MU`) satisfying $A \mu = 0$.
4. `DikinsCriterion(N, false)` ([`ipm_main.cpp:2165`](../GEMS3K/ipm_main.cpp#L2165)) — computes `pm.PCI`.
5. `StepSizeEstimate(false)` ([`ipm_main.cpp:2216`](../GEMS3K/ipm_main.cpp#L2216)) — computes maximum feasible step `LM` respecting box bounds $\mathrm{DLL}_j \le y_j + \lambda \mu_j \le \mathrm{DUL}_j$ and positivity.
6. `OptimizeStepSize(LM)` ([`ipm_main.cpp:1485-1583`](../GEMS3K/ipm_main.cpp#L1485-L1583)) — searches $[0, \mathrm{LM}]$ for the monotone minimizer of `GX(lambda)`.
7. `FX1 = GX(LM1)` — updates $(x, X_F)$.
8. `CalculateActivityCoefficients(LINK_UX_MODE)` — updates $\ln\gamma(x)$, EDL potentials $\psi(x)$, SACT terms, and `pm.F0[j]` / `pm.G[j]` via an **outer Picard fixed-point step**.

### 2.2 Direct Comparison

| Dimension | Raw Barzilai–Borwein (1988) | GEMS3K `InteriorPointsMethod()` | Outer Non-Ideal Loop (`CalculateActivityCoefficients`) |
| :--- | :--- | :--- | :--- |
| **Problem class** | Unconstrained $\min f(x)$ or $g(x) = 0$ | $\min G(x)$ s.t. $Ax = b$, $\mathrm{DLL} \le x \le \mathrm{DUL}$ | Fixed-point $z = \Phi(z)$ for $(\ln\gamma, \psi, F_0)$ |
| **Jacobian symmetry** | Symmetric or **non-symmetric** | SPD Hessian $H \approx \operatorname{diag}(1/x_j)$ (frozen $\ln\gamma$) | **Non-symmetric** cross-coupled Jacobian |
| **Variable scaling** | Assumes moderate $\kappa$ (Euclidean) | $x_j \in [10^{-30}, 10^2]\ \text{mol}$ ($\kappa \sim 10^{15}\text{–}10^{32}$) | Moderate: $\psi$ in V, $\ln\gamma$ / $F_0$ in $RT$ units |
| **Constraint handling** | None natively (needs projection) | Exact nullspace projection $A\mu = 0$ | Unconstrained (after `GouyChapman` / `TSolMod`) |
| **Per-iteration cost** | $O(L)$ dot products | $O(LN + N^3/3)$; tiny for $N \approx 5\text{–}35$ | $O(L_{\text{nonideal}})$ + EDL Newton + `GX` |
| **Can BB replace it?** | — | **NO** (scaling + exact $Ax=b$ break raw BB) | **YES — this is the ideal BB / AA target!** |

### 2.3 Note on Dual Potential Space ($u \in \mathbb{R}^N$)

Unlike primal moles $x \in \mathbb{R}^L$, the dual chemical potentials $u \in \mathbb{R}^N$ are **unconstrained** and **low-dimensional** ($N \ll L$). Mathematically, preconditioned BB or Anderson acceleration in dual $u$-space is completely well-posed. However, because forming and factoring $R = A W A^\top$ is already microseconds for typical geochemical systems ($N \approx 5\text{–}35$), replacing the inner Cholesky/LU solve with BB would rarely beat exact Newton — *except* as a possible future research path for very large systems or tightly coupled outer-inner $(u, \psi, \ln\gamma)$ fixed-point acceleration (see Opportunity 6).

---

## 3. Code-Verified Audit of Current GEMS3K Relaxation & Step-Size Subsystems

The state structures reside in [`ms_multi.h:942-1002`](../GEMS3K/ms_multi.h#L942-L1002) (`EDLPsiRelaxState`, `SactRelaxState`, `SublatRelaxState`, `AqRelaxState`). Each solver subsystem currently implements a different ad-hoc relaxation strategy:

| Subsystem | Location | Current Strategy | Identified Limitations vs. BB Theory |
| :--- | :--- | :--- | :--- |
| **EDL potentials** (`PH_SORPTION`, `PH_POLYEL`, `PH_ADSSBEIL`) | [`ipm_chemical3.cpp:258-475`](../GEMS3K/ipm_chemical3.cpp#L258-L475) (`relaxEDLPotentials`) | Coherent **BB2 only** (`-num_bb / den_bb`) across 3 planes; Mode B adds safeguarded $\text{AA}(m \le 2)$ | (1) **Never uses BB1** (`(dx,dx)/(dx,df)`); (2) **50/50 EMA smear** (`0.5 * omega_ist + 0.5 * w_bb`) corrupts the two-point secant property; (3) **Hard ceiling `kOmegaMax = 0.5`** prevents taking full $\omega = 1.0$ steps in the converged basin (forces $0.5^k$ linear tail); (4) Mode B caps `beta_aa` in `[0.05, 0.25]`; (5) `rev_streak >= 3` halves `step_cap` without a true GLL non-monotone residual window. |
| **SACT activity terms** (`PH_SORPTION`, `PH_POLYEL`) | [`ipm_chemical2.cpp:2316-2425`](../GEMS3K/ipm_chemical2.cpp#L2316-L2425) (`SurfaceActivityCoeff`) | Phase-coherent **BB2 only** across active surface species | (1) **BB2 only**, no BB1 alternation; (2) **50/50 EMA smear** (`0.5 * omega_k + 0.5 * w_bb`); (3) **Hard ceiling `w_jac_cap <= 0.5`** and `step_lim = 0.5`; (4) **Uncoupled** from `relaxEDLPotentials` despite strong $\psi \leftrightarrow \ln\gamma_{\text{SACT}}$ coupling. |
| **Sublattice solid solutions** | [`ipm_chemical3.cpp:131-256`](../GEMS3K/ipm_chemical3.cpp#L131-L256), [`ipm_chemical.cpp:616-645`](../GEMS3K/ipm_chemical.cpp#L616-L645), [`ipm_main.cpp:1338-1385`](../GEMS3K/ipm_main.cpp#L1338-L1385) | **Static worst-case Picard damping** `clamp(1.15 / max_g_sys, 0.08, 0.5)` from $M_s(1-y)$ and $0.5\lVert W \rVert/RT$ | (1) **Zero BB / secant adaptivity**; (2) **Global blast radius:** `sublat_relax_state.omega_sys` is applied in `DC_PrimalChemicalPotentialUpdate` to *every* non-ideal phase in the system, throttling aqueous/gas/other solid solutions; (3) Slow tail forced a **60–200 post-PCI stall escape** (`sublat_stall_cnt >= 60`, `sublat_post_pci_cnt >= 200`). |
| **Aqueous phase activity** (`PH_AQUEL`) | [`ipm_chemical3.cpp:1126-1236`](../GEMS3K/ipm_chemical3.cpp#L1126-L1236) (`aq_relax_state`) | **1D scalar secant** on either `H2O@` (`pm.LO`) or dominant solute (`track_dom`) | (1) **Species-switching bug:** `prev_used_lo` / `prev_res_lo` do *not* store the tracked species index; when `track_dom` flips between `H2O@` and a solute (or between two solutes), `du = used_track - prev_used_lo` and `dr = res_track - prev_res_lo` subtract incompatible species; (2) **60/40 EMA smear** (`0.6 * omega + 0.4 * omega_sec`) and cap `0.75`; (3) Misses multi-ion out-of-phase oscillations. |
| **General non-ideal smoothing** | [`ipm_chemical3.cpp:480-585`](../GEMS3K/ipm_chemical3.cpp#L480-L585) (`SetSmoothingFactor`, `SmoothingFactor`) | Open-loop `AG`/`DGC` sigmoids of `IT`, `1/IT`, or `1/CD` | Blind to local curvature $\partial \ln\gamma / \partial x$. When `Pa_AG=1, Pa_DGC=0`, non-sublattice strongly non-ideal phases (Berman, Margules, NRTL, Wilson, Van Laar, PRSV/CORK fluids) have no adaptive relaxation. |
| **1D descent step-size search** | [`ipm_main.cpp:1485-1583`](../GEMS3K/ipm_main.cpp#L1485-L1583) (`OptimizeStepSize`), [`ipm_chemical.cpp:873-975`](../GEMS3K/ipm_chemical.cpp#L873-L975) (`DirectionalDerivativeGX`) | Golden Section (up to **200 `GX()` calls**) + 14–20 bisection steps on `DirectionalDerivativeGX` after `1e-13` cancellation | (1) Expensive per IPM iteration (each `GX()` loops over all $L$ species computing `log`); (2) Doesn't try the affine-scaling Newton unit step $\lambda = \min(1.0, 0.95\,\mathrm{LM})$ first; (3) Derivative fallback is restricted to `!has_sact_phase` (for EDL, sublattice, or aqueous relaxation), even though `pm.G` is frozen during `OptimizeStepSize` for *all* phase types. |
| **Mass-balance refinement (MBR)** | [`ipm_main.cpp:807-1146`](../GEMS3K/ipm_main.cpp#L807-L1146) (`MassBalanceRefinement`) | Quadratic/linear-weight normal-equation Newton with Tikhonov fallback $\lambda \in \{10^{-12}, 10^{-9}, 10^{-6}\}$ | (1) **Stale `pm.PCI` bug** when `Z == -1` (`StepSizeEstimate(true)` reads discarded `DikinsCriterion`); (2) **Unscaled quadratic weights** $w_j = d_j^2$ ($\kappa \sim 10^{32}$) in primary solve; (3) **Single-species `LM` jamming** (`LM < 1e-6` → `E03IPM` → `SIA -> AIA`); (4) **Unnormalized `PSTALL`** exits silently with `iRet = 0`. See [Section 5](#5-deep-dive-massbalancerefinement-mbr--analysis-and-bb--dual-projection-opportunities). |

---

## 4. Prioritized Improvement Opportunities

### Opportunity 1 (P1 — High Impact, Low Risk): Upgrade EDL & SACT Relaxers to Unsmoothed ABBmin with Basin-Unlocked $\omega \to 1.0$

**Targets:** [`relaxEDLPotentials()`](../GEMS3K/ipm_chemical3.cpp#L258-L475), [`SurfaceActivityCoeff()`](../GEMS3K/ipm_chemical2.cpp#L2316-L2425).

#### Mathematical Formulation

At each iteration, accumulate all three inner products over the active residual vector ($r = \Phi(z) - z$, $\Delta z = z_k - z_{k-1}$, $\Delta r = r_k - r_{k-1}$):

$$s_{zz} = \langle \Delta z, \Delta z \rangle, \qquad s_{zr} = \langle \Delta z, \Delta r \rangle, \qquad s_{rr} = \langle \Delta r, \Delta r \rangle$$

When $s_{zr} < 0$ (proper dissipative secant curvature) and not on a charge-saturated plateau:

$$\omega_{\text{BB2}} = -\frac{s_{zr}}{s_{rr}}, \qquad \omega_{\text{BB1}} = -\frac{s_{zz}}{s_{zr}}, \qquad \tau_k = \frac{\omega_{\text{BB2}}}{\omega_{\text{BB1}}} = \frac{s_{zr}^2}{s_{zz} s_{rr}}$$

Select the **adaptive alternating BB step (ABBmin)**:

$$\omega_k = \begin{cases} \operatorname{clamp}(\omega_{\text{BB2}}, \omega_{\min}, \omega_{\max}), & \tau_k < \tau_{\text{thresh}}\ (\approx 0.8), \\ \operatorname{clamp}(\omega_{\text{BB1}}, \omega_{\min}, \omega_{\max}), & \tau_k \ge \tau_{\text{thresh}}. \end{cases}$$

#### Concrete Code Changes (EDL & SACT)

1. **Remove the `0.5 * omega + 0.5 * w_bb` EMA smear** so the two-point secant step responds immediately to fresh local curvature instead of dragging stale damping from 4–5 iterations earlier.
2. **Lift the hard `0.5` ceiling smoothly to `1.0`** (and optionally `1.1–1.2` only when $\|r_k\|$ decays monotonically and is already small, e.g. $\|r_k\| < 10^{-2}$, to accelerate linear tails where $J \approx \rho I$ with $\rho \in (0, 1)$).
3. **Replace the reactive `rev_streak >= 3` check with a non-monotone GLL window ($M = 4\text{–}6$):** only shrink `step_cap` when $\|r_k\|_2 > 1.05 \max_{j=1..M} \|r_{k-j}\|_2$, avoiding fighting BB's natural every-5-step spikes.
4. **Mode B (`PH_ADSSBEIL`):** feed the ABBmin step $\beta_k$ into the existing safeguarded $\text{AA}(m \le 2)$ update, lifting `beta_aa`'s ceiling from `0.25` up to `0.85–1.0` when `r_aa_norm2` is strictly contracting.
5. **Preserve existing safety guards:** keep the charge-saturation plateau check (`is_saturated_plateau` in `relaxEDLPotentials`), finite guards, and `max_psi_lag` / `max_lag` convergence gates.

---

### Opportunity 2 (P1 — Very High Impact, Low–Medium Risk): Phase-Scoped Vector ABBmin / $\text{AA}(m \le 2)$ for Sublattice Solid Solutions

**Targets:** [`computeSublatticeSmoothingFactor()`](../GEMS3K/ipm_chemical3.cpp#L131-L256), [`DC_PrimalChemicalPotentialUpdate()`](../GEMS3K/ipm_chemical.cpp#L616-L645), [`InteriorPointsMethod()`](../GEMS3K/ipm_main.cpp#L1338-L1385).

**Why this is likely the single biggest convergence win for sublattice models:** Currently, `computeSublatticeSmoothingFactor()` computes a static worst-case Picard bound $\omega_{\text{sys}} = \operatorname{clamp}(1.15 / \max g_{\text{sys}}, 0.08, 0.5)$ from site multiplicities and $0.5|W|/RT$, and `DC_PrimalChemicalPotentialUpdate()` applies it **globally to every non-ideal phase in the system**. Even near convergence where local curvature is mild, $\omega_{\text{sys}}$ stays pinned low, forcing `ipm_main.cpp:1360–1383` to rely on a 60–200 post-PCI stall escape!

#### Proposed Sublattice Relaxation Design

1. **Scope strictly per phase `k`** (`phaseIsSublatticeSS(k)`), leaving aqueous, gas, sorption, and unrelated solid-solution phases completely unthrottled.
2. **Keep `computeSublatticeSmoothingFactor()` as the *initial* safe bound $\omega_{k,0}$** (for iterations 0–1 or as a shock fallback when $|r_j|$ spikes drastically).
3. **Switch to per-phase vector ABBmin** (and optionally safeguarded $\text{AA}(m \le 2)$) on the active end-member residual vector:

   $$r_j = F_{0,j}^{\text{raw}} - F_{0,j}^{\text{used}}, \qquad \Delta z_j = F_{0,j}^{\text{used}, k} - F_{0,j}^{\text{used}, k-1}, \qquad \Delta r_j = r_j^k - r_j^{k-1}$$

   for active end-members (`pm.Wx[j] > 1e-16 && pm.X[j] > pm.DcMinM * 100.0`). Optionally weight inner products by $\sqrt{W_{x,j}}$ (or unit weights with active-set intersection mask so newly activated/deactivated species never inject bogus $\Delta z_j$ differences!).
4. Allow $\omega_k \in [0.05, 1.0]$ smoothly via ABBmin with a 4–6 step non-monotone window. Keep `sublat_relax_state.max_lag` tracking the true pre-step residual $\max_j |r_j|$ for convergence gating.

**Expected payoff:** Eliminates both the cross-phase throttling penalty and the 60–200 post-PCI stall iterations on strongly reciprocal/ternary sublattice phases (e.g., CASH+, Berman/CEF/MBW systems).

---

### Opportunity 3 (P1 — High Impact, Low Risk): Replace Scalar `aq_relax_state` Secant with True Vector ABBmin

**Targets:** [`ms_multi.h:989-1002`](../GEMS3K/ms_multi.h#L989-L1002) (`AqRelaxState`), [`ipm_chemical3.cpp:1126-1236`](../GEMS3K/ipm_chemical3.cpp#L1126-L1236).

**Bug fixed automatically:** The current code sets `track_dom = (fabs(res_lo) < 1e-6 && max_raw_dF0 > 1e-3)` and computes:

```cpp
const double du = used_track - aq_relax_state.prev_used_lo;
const double dr = res_track  - aq_relax_state.prev_res_lo;
```

without storing which species index `prev_used_lo` belonged to. Whenever the dominant solute changes or flips between `H2O@` and an ion, `du` and `dr` are meaningless differences of *different* species' chemical potentials.

#### Proposed Aqueous Relaxation Design

1. Store per-species vectors `prev_used[je]`, `prev_res[je]`, and `prev_active[je]` for phase `k == 0` (`PH_AQUEL`).
2. Compute inner products $s_{zz}, s_{zr}, s_{rr}$ strictly over the **intersection** of active species (`prev_active[j] && curr_active[j]`, where `curr_active[j]` is `j == pm.LO || pm.X[j] > active_cut`).
3. Use unsmoothed **ABBmin** (removing the `0.6/0.4` smear) and allow $\omega$ to climb smoothly up to `1.0` when `mono_streak` is healthy and shock conditions are absent.
4. Keep the existing `recovering` check (never throttle when `raw_F0_lo` relaxes back toward 0 from a near-dry-out spike) and `extreme_shock` cap (`2.0 / max_step_dF0`).

---

### Opportunity 4 (P2 — High Impact on Mode A Sorption, Medium Risk): Coupled $[\frac{F}{RT}\psi, \ln\gamma_{\text{SACT}}]$ Vector BB / AA

**Targets:** [`relaxEDLPotentials()`](../GEMS3K/ipm_chemical3.cpp#L258-L475), [`SurfaceActivityCoeff()`](../GEMS3K/ipm_chemical2.cpp#L2316-L2425) for `PH_SORPTION` and `PH_POLYEL`.

**Why coupling helps:** In Mode A sorption, `GouyChapman()` updates electrostatic potentials $\psi_{0,1,2}$ (in Volts) and `SurfaceActivityCoeff()` updates $\ln\gamma_{\text{SACT}}$ (in dimensionless $RT$ units). Both enter the same chemical potential sum `pm.F0[j]` via `CTerms + lnGam`, so their residuals are strongly cross-coupled. Running two separate uncoupled BB2 scalars lets one loop over-step while the other lags behind.

#### Dimensionally Consistent Scaling (Preconditioned BB)

Form a single per-phase state vector in **identical dimensionless $RT$ energy units**:

$$z_k = \begin{bmatrix} \frac{F}{RT}\,\psi_{0,1,2}^{(k)} \\ \ln\gamma_{\text{SACT}}^{(k)} \end{bmatrix}, \qquad r_k = \begin{bmatrix} \frac{F}{RT}\,(\psi^{\text{raw}} - \psi^{\text{used}}) \\ \ln\gamma^{\text{raw}} - \ln\gamma^{\text{used}} \end{bmatrix}$$

(Note: at $298.15\ \text{K}$, $F/(RT) \approx 38.94\ \text{V}^{-1}$, so a $25\ \text{mV}$ potential shift corresponds to $\approx 1.0\ RT$, matching a $\Delta\ln\gamma \approx 1.0$ SACT shift.) Apply a single phase-level ABBmin step $\omega_k$ — or safeguarded $\text{AA}(m \le 2)$ — to the unified vector $z_k$.

**Key safety note:** Because `GouyChapman` and `SurfaceActivityCoeff` run sequentially for each sorption phase `k`, evaluate the combined vector update *after both* have produced raw values for phase `k` in `CalculateActivityCoefficients(LINK_UX_MODE)`, keeping `PH_ADSSBEIL` on its existing pure-EDL path (since its SACT terms are zeroed).

---

### Opportunity 5 (P2 — Broad Speedup Across All Models, Medium Risk): Safeguarded 1D Secant / Illinois `OptimizeStepSize()`

**Targets:** [`OptimizeStepSize()`](../GEMS3K/ipm_main.cpp#L1485-L1583), [`DirectionalDerivativeGX()`](../GEMS3K/ipm_chemical.cpp#L873-L975), [`DirectionalDerivativeGX_Sublat()`](../GEMS3K/ipm_chemical.cpp#L949).

**Current cost and weakness:** `OptimizeStepSize(LM)` runs a Golden Section search on $[0, \mathrm{LM}]$ requiring **up to 200 evaluations of `GX()`** (each scanning all $L$ species with `log` calls). Worse, on systems with trace EDL or sublattice species, the difference `FX1 - FX2` falls below `|FX| * 1e-13` (catastrophic cancellation against bulk solvent `H2O@`), triggering a fallback bisection loop on `DirectionalDerivativeGX` — but only when `!has_sact_phase && (hasActiveEDLSorption() || has_sublat || has_aq_relax)`.

#### Proposed BB-Style 1D Algorithm

Because `pm.G` is frozen during the entire line search, $g(\lambda) := \frac{d}{d\lambda} G(y + \lambda \mu)$ is exact and **cancellation-free** for *all* phase types (including SACT phases):

1. **Try the affine-scaling Newton unit step first:** set $\lambda_{\text{hi}} = \min(1.0, 0.95\,\mathrm{LM})$ (or capped at `0.95 * LM` when `LM < 1.0`, and optionally checking `LM > 1` only if $g(\lambda_{\text{hi}}) < 0$). Evaluate $g(0)$ and $g(\lambda_{\text{hi}})$.
   - If $g(0) \ge 0$, return $0$ (no descent direction).
   - If $g(\lambda_{\text{hi}}) \le 0$ and $\lambda_{\text{hi}} \le 1.0$, accept $\lambda_{\text{hi}}$ immediately (**1–2 evals total!**).
2. **Bracket & solve $g(\lambda) = 0$ with safeguarded 1D secant (the 1D BB formula) / Illinois fallback:**

   $$\lambda_{\text{sec}} = \lambda_k - g(\lambda_k)\,\frac{\lambda_k - \lambda_{k-1}}{g(\lambda_k) - g(\lambda_{k-1})}$$

   If $\lambda_{\text{sec}}$ falls outside the open bracket $(a, b)$ or fails to shrink the bracket satisfactorily, fall back to a bisection/Illinois step. Stop when $|b - a| \le \text{tol} \cdot \max(1.0, b)$ or $|g(\lambda)| \le 10^{-8}|g(0)|$ (typically **2–4 evaluations** instead of 15–200).
3. **Pre-implementation check:** Verify `DirectionalDerivativeGX` accuracy against finite differences for asymmetric carrier/solvent phases near dry-out (`X[LO] ~ XwMinM`) and for `pm.PHC[k] == PH_SORPTION` / `PH_POLYEL` before removing the Golden Section fallback path (retain Golden Section as a guard if a non-finite derivative is ever returned).

---

### Opportunity 6 (P3 — Architectural Cleanup & Research Path): Reusable `PhaseBBRelaxer` and Optional Dual $u$-Space Acceleration

1. **Unified reusable helper (`PhaseBBRelaxer` / `SpectralRelaxer`):**
   Currently `ms_multi.h` duplicates four separate structs (`EDLPsiRelaxState`, `SactRelaxState`, `SublatRelaxState`, `AqRelaxState`) with slightly different EMA smears, caps, and reset logic. Factoring out one compact, header-defined ABBmin + optional $\text{AA}(m \le 2)$ helper (with active-mask intersection, GLL non-monotone window, shock clamping, and plateau guard) simplifies maintenance and makes it trivial to enable **opt-in adaptive curvature relaxation** for *any* strongly non-ideal model (Berman, Margules, NRTL, Wilson, Van Laar, PRSV/CORK fluids) when `SetSmoothingFactor()` is inactive (`Pa_AG = 1, Pa_DGC = 0`) and oscillation is detected (`dot_rr < 0`).
2. **Exploratory dual $u$-space / outer-inner acceleration:**
   For future large-scale reactive-transport or very-high-$N$ problems where outer activity updates and inner IPM iterations fight each other, wrapping the outer fixed-point map $(u, \psi, \ln\gamma) \mapsto \Phi(u, \psi, \ln\gamma)$ in a restarted Anderson / ABBmin accelerator on the unconstrained dual variables $u \in \mathbb{R}^N$ plus scaled $(\frac{F}{RT}\psi, \ln\gamma)$ could achieve superlinear convergence of the *entire coupled problem* — directly fulfilling Barzilai & Borwein's vision without sacrificing exact mass balance $Ax = b$ or positivity.

---

## 5. Deep Dive: `MassBalanceRefinement()` (MBR) — Analysis and BB / Dual-Projection Opportunities

Unlike the main `InteriorPointsMethod()` loop (which minimizes Gibbs energy at fixed mass balance), [`MassBalanceRefinement()`](../GEMS3K/ipm_main.cpp#L807-L1146) solves the **feasibility restoration problem**: given an infeasible primal vector $y^{(0)}$ — either after a cold start (simplex + `DC_RaiseZeroedOff`), a warm start (SIA with modified bulk composition $b$, thermodynamic data, or two-sided metastability bounds `DLL`/`DUL`), or post-IPM/PSSC cleanup ([`ipm_main.cpp:165, 500`](../GEMS3K/ipm_main.cpp#L165)) — move $y$ into the feasible polytope

$$\mathcal{F} = \{\, y \in \mathbb{R}^L : A y = b,\;\; \mathrm{DLL}_j \le y_j \le \mathrm{DUL}_j \,\}$$

while keeping species strictly interior so the subsequent IPM step remains well-conditioned.

### 5.1 Mathematical Structure and Why Unclipped Steps Converge in One Shot

Tracing the full MBR call chain:

1. [`MetastabilityLagrangeMultiplier()`](../GEMS3K/ipm_main.cpp#L1661-L1694) nudges active species violating `DLL[j]` or `DUL[j]` strictly inside the box using `DKIN` (or the midpoint when `DUL - DLL <= 2*DKIN`).
2. [`MassBalanceResiduals()`](../GEMS3K/ipm_main.cpp#L1431-L1445) computes the residual vector $c = b - Ay \in \mathbb{R}^N$.
3. [`WeightMultipliers(true)`](../GEMS3K/ipm_main.cpp#L1696-L1760) forms squared boundary-distance weights $w_j = d_j^2$, where

   $$d_j = \begin{cases} y_j - \mathrm{DLL}_j, & \text{`NO_LIM` or `LOWER_LIM`,} \\ \mathrm{DUL}_j - y_j, & \text{`UPPER_LIM`,} \\ \min(y_j - \mathrm{DLL}_j,\; \mathrm{DUL}_j - y_j), & \text{`BOTH_LIM`.} \end{cases}$$

4. [`assembleNormalEquations(..., true, ...)`](../GEMS3K/ipm_main.cpp#L1872-L1946) and [`MakeAndSolveSystemOfLinearEquations(N, true)`](../GEMS3K/ipm_main.cpp#L2014-L2157) assemble $R = A W A^\top$ ($W = \operatorname{diag}(w_j)$) and solve $R u_{\text{efd}} = c$. When singular or when `LM < 1e-6`, [`solveMBRWithRegularization()`](../GEMS3K/ipm_main.cpp#L1948-L2001) switches to **linear** weights ($w_j = d_j$), symmetrically equilibrates $M = D^{-1/2} R D^{-1/2}$, and applies Tikhonov damping $\lambda \in \{10^{-12}, 10^{-9}, 10^{-6}\}$.
5. [`DikinsCriterion(N, true)`](../GEMS3K/ipm_main.cpp#L2165-L2213) computes the step direction $\mu = W A^\top u_{\text{efd}}$ (`pm.MU[j]`), and [`StepSizeEstimate(true)`](../GEMS3K/ipm_main.cpp#L2216-L2270) computes the maximum scalar step $\lambda = 0.95 \min_j \lambda_j$ keeping all species inside $[\mathrm{DLL}_j, \mathrm{DUL}_j]$.
6. MBR updates $y \leftarrow y + \min(\lambda, 1)\, \mu$ and repeats up to `pa_p->DP` times. `CalculateActivityCoefficients(LINK_UX_MODE)` is called **only once on exit**, so MBR has **no nonlinear $\ln\gamma$ / EDL / SACT fixed-point cycling**.

Notice that step 4–5 computes the exact solution of the **weighted minimum-norm feasibility projection**:

$$\min_{\Delta y \in \mathbb{R}^L} \frac{1}{2} \sum_{j:\,y_j > y_{\min}} \frac{\Delta y_j^2}{w_j} \quad \text{subject to} \quad A\,\Delta y = c$$

Its KKT conditions yield $A \mu = A W A^\top u_{\text{efd}} = c$. Therefore, for any exact (unregularized) solve, the residual contracts linearly and uniformly along every IC simultaneously:

$$c^{(k+1)} = b - A\bigl(y^{(k)} + \lambda_k \mu^{(k)}\bigr) = (1 - \lambda_k)\, c^{(k)}$$

- When **unclipped** ($\lambda_k = 1$), MBR eliminates the **entire** mass-balance residual in **1 iteration** (even from a large bulk perturbation $\Delta b$).
- In **reactive transport / SIA warm starts**, avoiding MBR failure is critical: any non-zero `eRet` in [`GEM_IPM()`](../GEMS3K/ipm_main.cpp#L193-L199) or post-cleanup MBR ([`ipm_main.cpp:545-550`](../GEMS3K/ipm_main.cpp#L545-L550)) triggers `FORCED_AIA` (`pm.MK = 2`), discarding the warm start and running a full cold-start simplex + IPM solve.

### 5.2 Code-Verified Bottlenecks and Subtle Bugs in Current MBR

1. **Latent stale-`pm.PCI` bug when `Z == -1`:**
   In [`ipm_main.cpp:899, 915, 922, 928`](../GEMS3K/ipm_main.cpp#L915-L929), MBR calls `DikinsCriterion(N, true)` and **discards the return value** — `pm.PCI` is never updated inside MBR. Yet [`StepSizeEstimate(true)`](../GEMS3K/ipm_main.cpp#L2251-L2255) executes:

   ```cpp
   if (Z == -1)
     LM = (!std::isfinite(pm.PCI) || pm.PCI < 0.0) ? 0.0 : pm.PCI;
   ```

   When all components move strictly away from bounds (`Z == -1`, e.g., a pure bulk addition $\Delta b > 0$ on a warm start where $\mu_j \ge 0$ for `LOWER_LIM` species), MBR uses the **stale** `pm.PCI` from before the call! On the second post-IPM MBR call ([`ipm_main.cpp:500`](../GEMS3K/ipm_main.cpp#L500)), `pm.PCI` was just set to `pm.DXM * 0.999999` ([`ipm_main.cpp:1416`](../GEMS3K/ipm_main.cpp#L1416)) — typically $10^{-5}$ or even $< 10^{-6}$ — forcing minuscule steps or spurious `E03IPM` failures instead of taking the exact unit step `LM = 1.0`.
2. **Extreme conditioning from squared weights ($w_j = d_j^2$) without diagonal equilibration:**
   Squaring $d_j$ across 15–18 orders of magnitude of species amounts spreads $w_j$ over **30–36 orders of magnitude**, wiping out IEEE-754 double precision in $R = A W A^\top$. While [`solveMBRWithRegularization()`](../GEMS3K/ipm_main.cpp#L1948-L2001) symmetrically equilibrates $M = D^{-1/2} R D^{-1/2}$, the primary solve in [`MakeAndSolveSystemOfLinearEquations(N, true)`](../GEMS3K/ipm_main.cpp#L2014-L2157) passes raw unscaled `AA` to Cholesky/LU. This triggers avoidable Cholesky fallbacks to LU, noisy `Uefd`, and severe step clipping whenever major ICs (`H`, `O`) coexist with trace elements or sorption site ICs. In addition, the `BOTH_LIM` rule $w_j = \min((y_j - \mathrm{DLL}_j)^2, (\mathrm{DUL}_j - y_j)^2)$ has a non-smooth derivative kink at the midpoint of the interval.
3. **Single-blocking-species jamming (`LM` clipping → `E03IPM`):**
   Because `StepSizeEstimate(true)` applies one global step $\lambda = 0.95 \min_j \lambda_j$ to all $L$ species, **a single** minor species near `DLL` or `DUL` with a small residual clearance can choke `LM` down to $10^{-8}$ and freeze the entire system — aborting with `E03IPM` (`LM < 1e-6`) and forcing `SIA -> AIA` even though plenty of free capacity exists in other species to satisfy $Ay = b$.
4. **Unnormalized `PSTALL` detector and silent `iRet = 0` exit:**
   Lines [`1012–1085`](../GEMS3K/ipm_main.cpp#L1012-L1085) track raw unnormalized `fabs(pm.C[II])` across failing ICs starting at index `I`, require strict monotone decay (`cur_maxResidual < prev_maxResidual * 0.999`), and on `stalled || stalledIter >= 10` set `iRet = 0` and break out *even when `any_failing == true`*. This mixes major-IC and trace-IC scales, can silently pass an unconverged mass balance into `InteriorPointsMethod()`, and would prematurely abort any non-monotone acceleration (such as BB).
5. **Suboptimal step cap (`LM = min(LM, 1.0)`) during Tikhonov regularization:**
   When $A \mu = c$ holds exactly, $\lambda = 1.0$ is optimal. When [`solveMBRWithRegularization()`](../GEMS3K/ipm_main.cpp#L1948-L2001) adds $\lambda_{\text{Tik}} I$, however, $A\mu \neq c$ along small singular directions; hard-clamping `LM <= 1.0` leaves unnecessary residual along regularized modes instead of taking the exact 1D least-squares step along $\mu$.

### 5.3 Can Barzilai–Borwein Improve MBR? Comparing Three Candidate Approaches

| Approach | Formulation | Handles Bound Jamming? | Preserves 30-Decade Scaling? | Cost / Typical Iters ($N \le 35$) | Verdict |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **A. Primal Projected BB / SPG** (Birgin et al., 2000; Dai & Fletcher, 2005) | $\min_{y \in \mathcal{B}} \frac{1}{2}\lVert D_b^{-1}(Ay - b)\rVert_2^2$ with $P_{\mathcal{B}}(y - \alpha A^\top D_b^{-2}(Ay-b))$ | Yes (clips blocked $y_j$) | **Poor** (Euclidean projection destroys trace-species ratios) | High (10–50× more iters than 1–3 exact $N\times N$ solves) | **Not recommended** as primary MBR solver |
| **B. Dual Box-Projection: Semismooth Newton + Preconditioned BB (ABBmin)** (Qi & Sun, 1993) | Unconstrained convex dual $\Psi(u)$, $u \in \mathbb{R}^N$, $y_j(u) = \operatorname{clamp}(y_j^{(0)} + w_j(A^\top u)_j, \mathrm{DLL}_j^{\text{int}}, \mathrm{DUL}_j^{\text{int}})$ | **Yes** (clamps blocked species, free species take full step!) | **Exact** (weights $w_j$ preserve speciation relative to $y^{(0)}$) | **1–4 iters** (Newton) + factorization-free ABBmin globalizer | **Recommended (Opp. 8)** — solves jamming & protects SIA warm starts |
| **C. Hardened Affine-Scaling MBR** | Existing MBR + `Z == -1` fix + $D^{-1/2} R D^{-1/2}$ equilibration + linear/harmonic weights + exact 1D $\lambda^*$ | No (still scalar `LM`) | **Yes** (especially with $w_j = d_j$) | **1–3 iters** when unclipped | **Recommended immediately (Opp. 7)** — lowest risk |

#### Mathematical Derivation of Approach B (Dual Box-Projection with Semismooth Newton + Preconditioned ABBmin)

Consider projecting the current iterate $y^{(0)}$ onto the slightly contracted interior box $\mathcal{B}^{\text{int}} = \prod_j [\mathrm{DLL}_j^{\text{int}}, \mathrm{DUL}_j^{\text{int}}]$ (where $\mathrm{DLL}_j^{\text{int}} = \mathrm{DLL}_j + \epsilon_j$, $\mathrm{DUL}_j^{\text{int}} = \mathrm{DUL}_j - \epsilon_j$ with tiny species-scaled $\epsilon_j$, ensuring strict interiority for IPM) subject to exact mass balance $Ay = b$:

$$\min_{y \in \mathcal{B}^{\text{int}}} \frac{1}{2} \sum_{j=1}^L \frac{(y_j - y_j^{(0)})^2}{w_j} \quad \text{subject to} \quad A y = b$$

Introducing unconstrained Lagrange multipliers $u \in \mathbb{R}^N$ yields a **strictly separable** primal recovery map:

$$y_j(u) = \operatorname{clamp}\!\bigl(y_j^{(0)} + w_j (A^\top u)_j,\;\; \mathrm{DLL}_j^{\text{int}},\;\; \mathrm{DUL}_j^{\text{int}}\bigr)$$

and an **unconstrained, convex, continuously differentiable ($C^1$)** dual minimization problem in low dimension $\mathbb{R}^N$ ($N \approx 5\text{–}35$):

$$\min_{u \in \mathbb{R}^N} \Psi(u) \qquad \text{with exact gradient} \quad \nabla \Psi(u) = A y(u) - b = -c(u) \in \mathbb{R}^N$$

and piecewise-constant Clarke generalized Hessian:

$$H(u) = A W_{\text{free}}(u) A^\top \in \mathbb{R}^{N \times N}, \qquad \bigl(W_{\text{free}}(u)\bigr)_{jj} = \begin{cases} w_j, & \mathrm{DLL}_j^{\text{int}} < y_j^{(0)} + w_j(A^\top u)_j < \mathrm{DUL}_j^{\text{int}}, \\ 0, & \text{otherwise (clamped).} \end{cases}$$

Why this formulation matches GEMS3K and Barzilai–Borwein exceptionally well:

- **Zero single-species `LM` jamming:** Species that hit $\mathrm{DLL}_j^{\text{int}}$ or $\mathrm{DUL}_j^{\text{int}}$ clamp cleanly and leave the active free set $W_{\text{free}}$, while *every* remaining free species moves immediately to close $c(u) = 0$.
- **Superlinear/finite convergence:** Equilibrated Semismooth Newton ($H(u)\,\Delta u = c(u)$) typically finishes in **1–4 iterations** (finite termination once the active set stabilizes!).
- **Natural role for Preconditioned BB (ABBmin + GLL non-monotone line search):** Whenever $H(u)$ is singular/severely ill-conditioned (e.g., all major carriers of an IC temporarily clamped) or when active-set cycling occurs, **unconstrained preconditioned ABBmin in $\mathbb{R}^N$** (with diagonal preconditioner $P = \operatorname{diag}(D_b^{-2})$ or $\operatorname{diag}(H + \delta I)^{-1}$) takes a cheap, factorization-free step that keeps descending $\Psi(u)$ — seamlessly bridging to the next valid Newton active set instead of crashing with `E03IPM` or `E05IPM`!
- **Infeasibility certificate:** If $\min_u \Psi(u)$ converges with $\|\nabla \Psi(u^*)\| = \|c(u^*)\| > \text{tol}$ (e.g., contradictory two-sided `DLL`/`DUL` bounds relative to bulk composition $b$), MBR has a rigorous mathematical proof of infeasibility rather than a heuristic `LM < 1e-6` error.

### 5.4 Summary of MBR Opportunities (Opportunities 7 & 8)

#### Opportunity 7 (P1 — Immediate, Very Low Risk): Hardening Existing `MassBalanceRefinement()`

1. **Fix `Z == -1` stale-`pm.PCI` bug** in [`StepSizeEstimate(true)`](../GEMS3K/ipm_main.cpp#L2251-L2255): return `LM = 1.0` directly when `Z == -1` (since exact unclipped Newton satisfies $A\mu = c$ at unit step).
2. **Add exact symmetric diagonal equilibration** $M = D^{-1/2} R D^{-1/2}$ (zero approximation error!) to [`MakeAndSolveSystemOfLinearEquations(N, true)`](../GEMS3K/ipm_main.cpp#L2014-L2157), reusing the pattern already validated in [`solveMBRWithRegularization()`](../GEMS3K/ipm_main.cpp#L1948-L2001).
3. **Evaluate linear / smooth-barrier weights** ($w_j = d_j$ or harmonic $w_j = ((y_j - \mathrm{DLL}_j)^{-1} + (\mathrm{DUL}_j - y_j)^{-1})^{-1}$ for `BOTH_LIM`) to cut $\kappa(R)$ from $\sim 10^{32}$ to $\sim 10^{16}$ and remove the `BOTH_LIM` midpoint kink.
4. **Exact 1D least-squares step under Tikhonov regularization:** when [`solveMBRWithRegularization()`](../GEMS3K/ipm_main.cpp#L1948-L2001) runs, compute

   $$\lambda^* = \frac{\langle D_b^{-1} c,\; D_b^{-1} A\mu \rangle}{\|D_b^{-1} A\mu\|_2^2}$$

   (clamped to $[0, 0.95\,\lambda_{\max}]$) rather than capping at `1.0`.
5. **Normalize `PSTALL`:** measure $\max_{0 \le i < Z,\, B_i \ge \text{DcMinM}} |C_i| / \mathrm{tol}_i$ across all active ICs and gate silent `iRet = 0` exits so genuinely broken mass balances surface cleanly (or hand off to Opportunity 8).

#### Opportunity 8 (P2 — High Robustness Impact on SIA / Reactive Transport, Medium Risk): Dual Box-Projection Fallback (Semismooth Newton + Preconditioned ABBmin)

Deploy Approach B as an automatic fallback whenever standard MBR hits `LM < 1e-6`, `sRet == 1`, or stalls with failing active ICs — before ever throwing `E03IPM` / `E05IPM` or triggering `FORCED_AIA`. Note the **safety precaution** for solution phases: apply species-scaled interior margins $\epsilon_j > 0$ only to active species (`y_j > y_min`) and preserve `pm.RLC[j]` semantics (`NO_LIM` has $\mathrm{DLL}_j^{\text{int}} = \epsilon_j$, $\mathrm{DUL}_j^{\text{int}} = +\infty$). Once validated on two-sided kinetic bound suites and reactive-transport warm-start benchmarks, evaluate promoting Dual Box-Projection to the primary MBR solver for warm starts with `DLL`/`DUL` bounds.

---

## 6. Verification, Benchmarking & Phased Rollout Plan

Four-phase incremental implementation and validation plan (Phases 1–4 implemented and benchmarked below):

1. **Phase 1 (Quick wins, lowest risk):**
   - Apply MBR bugfix and linear algebra hardening: `Z == -1` fix, exact $D^{-1/2} R D^{-1/2}$ equilibration in `MakeAndSolveSystemOfLinearEquations(N, true)`, exact 1D $\lambda^*$ under Tikhonov, and normalized `PSTALL` (Opportunity 7).
   - Fix `aq_relax_state` `track_dom` species-switching bug with true per-species vector ABBmin (Opportunity 3).
   - Upgrade `relaxEDLPotentials` and `SurfaceActivityCoeff` to unsmoothed ABBmin, basin-unlocked $\omega \to 1.0$, and GLL non-monotone window (Opportunity 1).
2. **Phase 2 (Sublattice breakthrough):**
   - Replace global static `sublat_relax_state.omega_sys` with phase-scoped vector ABBmin (and optional safeguarded $\text{AA}(m \le 2)$) (Opportunity 2).
3. **Phase 3 (Step-size speedup & MBR jamming immunity):**
   - Benchmark and deploy safeguarded 1D secant / Illinois `OptimizeStepSize` using `DirectionalDerivativeGX` (Opportunity 5), keeping Golden Section fallback on non-finite values.
   - Add Dual Box-Projection (Semismooth Newton + Preconditioned ABBmin in $u \in \mathbb{R}^N$) as MBR fallback on `LM < 1e-6` / singular / stalled cases (Opportunity 8).
4. **Phase 4 (Coupled Mode A & cleanup):**
   - Refactor into a unified `PhaseBBRelaxer` helper, couple $[\frac{F}{RT}\psi, \ln\gamma_{\text{SACT}}]$ in Mode A sorption (Opportunity 4), and evaluate opt-in relaxation for Berman/Margules/NRTL/fluid models (Opportunity 6).

### Required Regression Metrics (Before vs. After Each Phase)

Track across existing `GEMS3K` `ctest`, `xGEMS` tests, and hard benchmark suites (`AluSioMSA`, `GoeFerMSA`, `ClaySorp`, `ClaySorEl`, sublattice CASH+/solid solutions, high-$I$ Pitzer/SIT brines, aqueous dry-out, and **MBR warm-start perturbations** with augmented $b$, updated thermo data, and tight two-sided `DLL`/`DUL` bounds):

- Total IPM iterations (`pm.IT`, `pm.ITG`), MBR iterations (`pm.ITF`), and wall-clock time per `GEM_run()`.
- `SIA -> AIA` fallback rate (`pm.MK == 2`), `E03IPM`/`E05IPM` error counts, and MBR matrix condition number (`pm.CondNum` / `pm.CondNumDiag` under `GEMS3K_BENCHMARK_DIAGNOSTICS`).
- Number of `GX()` and `DirectionalDerivativeGX()` evaluations inside `OptimizeStepSize()`.
- Convergence residuals: `pm.PCI`, mass-balance residuals (`max_i |C_i| / tol_i`), `edl_psi_state.max_psi_lag`, `sact_relax_state.max_lag`, `sublat_relax_state.max_lag`, `aq_relax_state.max_lag`.
- Exact thermodynamic parity: species mole amounts `X[j]`, phase totals `XF[k]`, dual potentials `U[i]`, surface potentials `XpsiA/B/C`, and `lnGam[j]` within existing regression tolerances.

### Phase 1 Implementation & Measured Benchmark Summary (2026-12-28)

Phase 1 (Opportunities 7, 3, and 1) is implemented across [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp), [`ms_multi.h`](../GEMS3K/ms_multi.h), [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp), and [`ipm_chemical2.cpp`](../GEMS3K/ipm_chemical2.cpp) (uncommitted).

- **Regression tests (all passing):**
  - `GEMS3K/build` `ctest`: **3/3 passed** (`pstall_default_reset` 0.53 s, `sorption_api_test` 0.66 s, `dlime_dryout_test` 2.22 s; total 3.42 s).
  - `xgems/build` `ctest`: **2/2 passed** (`test_systems` 0.37 s, `test_sorption_api` 0.19 s; total 0.56 s).
- **Apples-to-apples benchmark (`HEAD ed40ecc` vs. Phase 1 via freshly built `PyxGEMS`):**
  - **19 non-`CASHNK1` systems:** total iterations **6,900 → 5,211 (−24.5%)**, wall time **102.16 → 74.57 ms (−27.0%)**.
  - **Largest gains:** `Mon2tlNi01_7_iso` **1,546 → 395** (3.9× faster), `Mon2tlBNi01_biden` **1,066 → 609** (1.75×), `Mon2tce01-HES` **463 → 231** (2.0×), `Mon2tceNi01-dat` **215 → 112** (1.9×), `Exp_Stk1` **226 → 76** (3.0×; +1% warm-start SIA improved `rc 6 → 2`), `Dsi-lime_5` **158 → 133**, `D-lime-dry4_21` **63 → 53**.
  - **Equilibrated MBR ablation note:** Adding a `[0.25×, 4×]` per-step rate limiter on ABBmin sharply hurt performance (`8,015` vs. `5,211` non-`CASHNK1` iters), confirming unsmoothed ABBmin is superior.
  - **Known Phase 2 follow-up (`CASHNK1/1TCi+CH`):** Diagonal equilibration in MBR solves `1TCi+CH` in 1 iteration to `rel_res = 1.99e-16`, but that slightly different feasible initial point triggers a longer trajectory (`193 → 762` iters, identical `G` within `3.3e-6 J`, `pH` within `1.8e-7`) under the legacy static global `sublat_relax_state.omega_sys`. Replacing global sublattice damping with phase-scoped vector ABBmin/AA is **Phase 2**.
  - **Minor EDL/SACT variance:** `Mon2tlmNi01_monod` (`250 → 415`), `ClaySorEl-Mon2tlmNi-dat` (`182 → 316`), `ClaySorp-Mont2tl01-dat` (`57 → 136`), `GoeFerMSA-GoeWatA-dat` (`377 → 436`), `AluSioMSA-Gibbsite-dat` (`774 → 792`); thermodynamic parity holds (`dG <= 2.4e-4 J`, `dpH <= 5.6e-4` across sorption systems).

### Phase 2 Implementation & Measured Benchmark Summary (2026-12-28)

Phase 2 (Opportunity 2: phase-scoped vector ABBmin for sublattice solid solutions) is implemented across [`ms_multi.h`](../GEMS3K/ms_multi.h), [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp), and [`ipm_chemical.cpp`](../GEMS3K/ipm_chemical.cpp) (uncommitted, on top of Phase 1 commit `b4c7dda`).

- **Design chosen from ablation (`var2A` vs. `var2B` vs. `var2C`):**
  - Replaced global `sublat_relax_state.omega_sys` with per-phase `SublatPhaseRelaxState` (`omega`, `omega_anal`, 5-step GLL ring buffer, `SublatSpeciesRelaxState` vector, `F0_relaxed`), factored out `computeSublatticePhaseStiffness()` and added `relaxSublatticePhase()`, and scoped `DC_PrimalChemicalPotentialUpdate()` strictly per sublattice phase (leaving `PH_AQUEL` and non-sublattice phases untouched).
  - Pure phase-scoped vector ABBmin (`var2A`, basin-unlocked to `1.0`) outperformed both `ABBmin + AA(m <= 2)` (`var2B`: `24,510` vs. `19,240` total iters across the 6 target sweeps) and Jacobian-capped `var2C` (`19,646` total iters; wider fine `ApSr` spans `0.0579/0.0705` vs. `0.0371/0.0388`). Unused AA fields were removed.
  - Note: `CASHNK1/1TCi+CH` ships with legacy `pa_DGC = -0.0007` (explicitly bypassing adaptive relaxers when `SmoothingFactor() < 0.999`), so Phase 2 accelerates default-tolerance (`pa_AG = 1, pa_DGC = 0`) sweeps while keeping legacy `pa_DGC < 0` behavior unchanged.
- **Regression tests (all passing):**
  - `GEMS3K/build` `ctest`: **3/3 passed**.
  - `xgems/build` `ctest`: **2/2 passed**.
  - All 23 Phase 1 sorption and `dlime` runs matched `b4c7dda` **identically** (zero iteration or thermodynamic drift).
- **Apples-to-apples Phase 1 (`b4c7dda`) vs. Phase 2 (`var2A`) on `Apatite` & `CASHNK1` default tolerances (`pa_AG = 1, pa_DGC = 0, pa_DK = 1e-5`):**
  - `ApSr_Def_SIA` (61 pts): total **1,600 → 1,350 (−16%)**, median **23 → 8 (2.9× faster)**, max **166 → 109**, time **61.2 → 51.4 ms**, plateau `lgKd` span **0.0367 → 0.0341**, `max|dKd|` **0.0108 → 0.0096**, `med|dKd|` **0.0049 → 0.0017**.
  - `ApCa_Def_SIA` (51 pts): total **5,747 → 2,765 (−52%)**, median **91 → 27 (3.4× faster)**, max **350 → 233**, time **176.3 → 88.7 ms (2.0× faster)**, plateau `lgKd` span **0.0561 → 0.0602**, `max|dKd|` **0.1135 → 0.0445 (2.6× tighter)**.
  - `ApSr_Def_AIA` (61 pts): total **5,580 → 5,942**, median **90 → 83 (−8%)**, span **0.0296 → 0.0341**, `max|dKd|` **0.0279**.
  - `ApCa_Def_AIA` (51 pts): total **5,839 → 6,660**, max **572 → 368 (−36%)**, span **0.0593 → 0.0675**, `max|dKd|` **0.0748**.
  - `CASH_Def_AIA` (41 pts): total **2,699 → 2,080 (−23%)**, median **66 → 50**, max **69 → 59**, time **50.0 → 40.2 ms**.
  - `CASH_Def_SIA` (41 pts): total **480 → 443 (−8%)**, max **68 → 49**, time **12.1 → 11.4 ms**.
  - **Combined 6 default-tolerance sweeps:** total iterations **21,945 → 19,240 (−2,705, −12.3%)**; fine `0.025` Apatite grids (121 pts each) converged 100% (`ApSr_fine_AIA/SIA` spans `0.0371/0.0388`, `ApCa_fine_AIA/SIA` spans `0.1023/0.1162`, `ApCa_fine_SIA` median `44` iters).

### Phase 3 Implementation & Measured Benchmark Summary (2026-12-28)

Phase 3 (Opportunities 5 and 8) is implemented across [`ipm_chemical.cpp`](../GEMS3K/ipm_chemical.cpp), [`ms_multi.h`](../GEMS3K/ms_multi.h), and [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp) (uncommitted, on top of Phase 2 commit `94cd4fc`).

- **Changes implemented:**
  - **Opportunity 5 — Safeguarded 1D secant / Illinois `OptimizeStepSize()`:** probes the affine-scaling unit step $\lambda_{\text{unit}} = \min(1.0, 0.95\,\mathrm{LM})$ (and $\min(0.95\,\mathrm{LM}, 2.0)$ when `LM > 1.0`) using cancellation-free `DirectionalDerivativeGX_Sublat()` for all phase types, with guarded secant/Illinois root-finding on $dG/d\lambda = 0$ and automatic Golden Section fallback near aqueous dry-out (`YFA[0] <= 10 * XwMinM`) or on non-finite/unbounded steps. Also guarded `mu_Xw * (X_asym / XFw)` with `logXw > -100.0` in `DirectionalDerivativeGX()`.
  - **Opportunity 8 — Dual Box-Projection MBR fallback (`solveMBRDualBoxProjection()`):** unconstrained convex dual in $u \in \mathbb{R}^N$ solved by diagonally equilibrated Semismooth Newton + GLL non-monotone Armijo with factorization-free Preconditioned ABBmin fallback; enforces electroneutrality (`kChargeTol = 1e-10`) when charge balance is active and freezes charged species when `shouldDeactivateChargeBalance()` sets `N < pm.N`.
- **Regression tests (all passing):**
  - `GEMS3K/build` `ctest`: **3/3 passed** (`pstall_default_reset` 0.53 s, `sorption_api_test` 0.66 s, `dlime_dryout_test` **1.34 s**, down from 2.15 s).
  - `xgems/build` `ctest`: **2/2 passed** (`test_systems` 0.40 s, `test_sorption_api` 0.19 s).
- **Apples-to-apples benchmark (`HEAD ed40ecc` → Phase 2 `94cd4fc` → Phase 3):**
  - **All 23 sorption + `CASHNK1` + `dlime` runs:** total iterations **7,672 → 8,259 → 3,988 (−48.0% vs. `ed40ecc`)**, total wall time **118.51 → 137.75 → 53.37 ms (−55.0%, 2.22× faster)**.
  - **Headline sorption & CASHNK1 gains (vs. `ed40ecc`):** `Mon2tlNi01_7_iso` **1,546 → 107** (`25.93 → 1.46 ms`, **17.8×**), `Mon2tlBNi01_biden` **1,066 → 107** (`17.29 → 1.48 ms`, **11.7×**), `Mon2tce01-HES` **463 → 100** (**4.6×**), `GoeFerMSA-GoeWatA-dat` **377 → 109** (`4.32 → 1.47 ms`, **2.9×**), `Mon2tlmNi01_monod` **250 → 100** (**3.1×**), `Mon3tceNi01-dat` **206 → 88** (**3.2×**), `AluSioMSA-Gibbsite-dat` **774 → 715**, `CASHNK1/1TCi+CH` **193 → 160** (**4.25 → 3.09 ms**), `CASH_Orig_AIA` (41 pts, `pa_DGC = -0.0007`) **24,580 → 7,048** (`514.4 → 127.0 ms`, **4.1×**).
  - **Apatite default-tolerance sweeps (Phase 2 → Phase 3):**
    - `ApSr_Def_SIA` (61 pts): **1,350 → 549** (`med = 6`, `51.4 → 22.7 ms`, `span = 0.0302`, `max|dKd| = 0.0055`, `med|dKd| = 0.0002`).
    - `ApCa_Def_SIA` (51 pts): **2,765 → 444** (**12.9×** vs. Phase 1 `5,747`, `med = 6`, `88.7 → 18.5 ms`, `span = 0.0375`, `max|dKd| = 0.0061`).
    - `ApCa_Def_AIA` (51 pts): **6,660 → 4,427** (`max: 368 → 100`, `span = 0.0382`, `max|dKd| = 0.0083`, **7.1× tighter** vs. Phase 1).
    - `ApSr_Def_AIA` (61 pts): **5,942 → 5,530** (`max: 295 → 111`, `184.2 → 144.0 ms`, `span = 0.0335`, `max|dKd| = 0.0066`).
  - **Fine `0.025` Apatite grids (121 pts each):** `ApSr_fine_AIA` **13,864 → 11,143** (`max: 336 → 111`, `span = 0.0369`), `ApSr_fine_SIA` **4,523 → 711** (`med = 5`, `span = 0.0290`, `max|dKd| = 0.0105`), `ApCa_fine_AIA` **16,999 → 10,516** (`max: 368 → 104`, `span = 0.0417`), `ApCa_fine_SIA` **8,479 → 700** (`med = 5`, `span = 0.0371`, `max|dKd| = 0.0074`).
  - **Secondary note:** `Dsi-lime_5` increased iterations (`133 → 304`, `1.62 → 3.77 ms`, identical `G` to `3.59e-6 J` and `pH` to `9.08e-7`), and `CASH_Def_SIA` worst point at `step = 3` (Portlandite boundary) showed `dG = 1.22e-2 J` (`it_S = 10`).

### Phase 4 Implementation & Measured Benchmark Summary (2026-12-28)

Phase 4 (unified `PhaseBBRelaxer` helper, Opportunity 4 coupled Mode A relaxation, and Opportunity 6 opt-in non-ideal phase relaxation) is implemented across [`phase_bb_relaxer.h`](../GEMS3K/phase_bb_relaxer.h), [`ms_multi.h`](../GEMS3K/ms_multi.h), [`ipm_chemical3.cpp`](../GEMS3K/ipm_chemical3.cpp), [`ipm_chemical2.cpp`](../GEMS3K/ipm_chemical2.cpp), [`ipm_chemical.cpp`](../GEMS3K/ipm_chemical.cpp), [`ipm_main.cpp`](../GEMS3K/ipm_main.cpp), and [`ipm_simplex.cpp`](../GEMS3K/ipm_simplex.cpp) (uncommitted, on top of Phase 3 commit `b8a0a00`).

- **Changes implemented:**
  - **Unified [`phase_bb_relaxer.h`](../GEMS3K/phase_bb_relaxer.h):** extracted `GLLResidualWindow` (5-step GLL ring buffer), `BBInnerProducts`, `ABBMinConfig`, `computeABBMinOmega()`, and `PhaseBBRelaxer`, refactoring all four existing relaxers (`edl_psi_state`, `sact_relax_state`, `sublat_relax_state`, `aq_relax_state`) onto the shared header.
  - **Opportunity 4 — Coupled Mode A $[\frac{F}{RT}\psi,\, \ln\gamma_{\text{SACT}}]$ relaxation (`relaxModeACoupledPhase()`):** selected **`var4B`** (safeguarded coupled $\text{AA}(m \le 2)$ in unified $RT$ units with per-block mixing and trust-region fallback to independent per-block ABBmin) after ablating against single-scalar `var4A`. Preserves backward-compatible `SurfaceActivityCoeff()` signature via optional defaulted parameters (`skip_relax`, `out_max_gain`, `out_active_mask`).
  - **Opportunity 6 — Opt-in general non-ideal phase relaxation (`relaxGeneralNonIdealPhase()`):** per-phase vector ABBmin for non-sublattice `SM_BERMAN`, `SM_REDKIS`, `SM_MARGB`, `SM_MARGT`, `SM_VANLAAR`, `SM_GUGGENM`, `SM_REGULAR`, `SM_NRTLLIQ`, `SM_WILSLIQ`, and fluid EoS models (`SM_CGFLUID`, `SM_PRFLUID`, `SM_SRFLUID`, `SM_PR78FL`, `SM_CORKFL`, `SM_STFLUID`). Remains strictly dormant ($\omega = 1.0$) on smooth runs and activates only on large sign reversals, persistent oscillations, or severe $\ln\gamma$ shocks; gated by `nonideal_relax_state.max_lag <= 1e-2`.
- **Regression tests (all passing):**
  - `GEMS3K/build` `ctest`: **3/3 passed** (`pstall_default_reset` 0.55 s, `sorption_api_test` 0.65 s, `dlime_dryout_test` 1.35 s; total 2.56 s).
  - `xgems/build` `ctest`: **2/2 passed** (`test_systems` 0.38 s, `test_sorption_api` 0.19 s; total 0.57 s).
  - Installed to both `/usr/local` and `GEMS3K/install` (required for `xgems/build`).
- **Measured benchmarks (Phase 3 `b8a0a00` → Phase 4 `var4B`):**
  - **Refactor parity:** Mode B (`ClaySorEl`), `CASHNK1`, `Apatite` (all 9 sweeps in `bench_phase2.py`), and `dlime` matched Phase 3 **byte-for-byte identically** (0 drift in iterations, `G`, `pH`, or `psiA`).
  - **23-run `bench_phase1.py` suite:** total iterations **3,988 → 3,976 (−12)**; `GoeWatA` dropped **109 → 97** (`dG = 1.58e-7 J`).
  - **Mode A pH titration sweeps (11 pts each, `var4A` vs. `var4B` ablation):**
    - `GoeWatA` (`PH_SORPTION`, EDL `'3'` + SACT `'C'`): base **1,839** (`max = 222`, `21.04 ms`) → `var4A` **3,741** (single-scalar cap poisoning) → **`var4B` 1,355 (−484, −26.3%, `max = 168`, `16.89 ms`)**, strictly faster on **11/11 points** (`d = -0.010`: **222 → 114**, `1.95×`; `d = -0.001`: **168 → 92**, `1.83×`; `d = +0.002`: **185 → 111**, `1.67×`; `max|dG| = 4.80e-7 J`).
    - `Gibbsite_dgc0` (`pa_DGC = 0`, EDL `'3'` + SACT `'C'`): base **1,738** (`max = 233`) → `var4A` **9,896** (`-1.53 J` basin excursion at `d = -0.010`) → **`var4B` 1,687 (−51, −2.9%, `max = 193`)**, **4.79× faster** than `Gibbsite_orig` (`8,079`), with **`max|G - G_orig| = 1.46e-6 J`** across all 11 points.
    - `GoethitH+` (`789`), `Mont2tl01` (`965`), `Mont2tlNi01` (`970`), and `Gibbsite_orig` (`8,079`): unchanged (`+0` iters, `max|dG| = 0`).
  - **Non-sublattice non-ideal models (Opportunity 6):**
    - `solvus2` (Van Laar, 9 pts): **716 → 716** (`max|dG| = 0`, dormant); `solvus2_w3` (3× `PMc`): **694 → 694** (`max|dG| = 0`).
    - `mines24` (PRSV + Van Laar): **266 → 264** (`dG = 4.64e-11 J`); `Export` (Guggenheim): **173 → 172** (`dG = 7.83e-10 J`).
    - `CemHyds` (Guggenheim, 5-T sweep): **1,119 → 1,109** (`max: 290 → 283`, `55.76 → 54.68 ms`, `max|dG| = 3.21e-10 J`).
    - `CemHyds_w4` (4× Guggenheim, 5-T sweep): **1,612 → 1,575** (`max: 484 → 410`, `82.78 → 73.69 ms`). At `278.15 K`: **484 → 307 (−37%, identical `G`)**. At `333.15 K`: reached exact mass-balanced (`max|db| = 0.00`) lower-energy `aq_gen + Rutile` equilibrium (`G = -788.28 vs. -684.54 J`, matching `353.15 K` branch).
  - **Residual note:** On `GoeWatA` at `d = +0.005` (`pH 11.64`), `psiA` stopped at `-0.0965 V` vs. `-0.0901 V` baseline (`G` identical to `1.3e-8 J`, `pH` within `2e-6`) because the Mode A `PH_SORPTION` gate checks `max_psi_lag <= 1e-4` without the Mode B `edl_pci` check.

---

## References

1. Barzilai, J., & Borwein, J. M. (1988). Two-point step size gradient methods. *IMA Journal of Numerical Analysis*, **8**(1), 141–148. ([Local PDF](./1988_Barzilai_Borwein_IMAJNA_Two-Point_Step_Size_Gradient_Methods_Article.pdf))
2. Grippo, L., Lampariello, F., & Lucidi, S. (1986). A nonmonotone line search technique for Newton's method. *SIAM Journal on Numerical Analysis*, **23**(4), 707–716.
3. Raydan, M. (1997). The Barzilai and Borwein gradient method for the large scale unconstrained minimization problem. *SIAM Journal on Optimization*, **7**(1), 26–33.
4. Birgin, E. G., Martínez, J. M., & Raydan, M. (2000). Nonmonotone spectral projected gradient methods on convex sets. *SIAM Journal on Optimization*, **10**(4), 1196–1211.
5. Dai, Y.-H., & Fletcher, R. (2005). Projected Barzilai–Borwein methods for large-scale box-constrained quadratic programming. *Numerische Mathematik*, **100**(1), 21–47.
6. Zhou, B., Gao, L., & Dai, Y.-H. (2006). Gradient methods with adaptive step-sizes. *Computational Optimization and Applications*, **35**(1), 69–86.
7. Qi, L., & Sun, J. (1993). A nonsmooth version of Newton's method. *Mathematical Programming*, **58**(1–3), 353–367.
8. Walker, H. F., & Ni, P. (2011). Anderson acceleration for fixed-point iterations. *SIAM Journal on Numerical Analysis*, **49**(4), 1715–1735.
9. Karpov, I. K., Chudnenko, K. V., & Kulik, D. A. (1997). Modeling chemical mass transfer in geochemical processes: Thermodynamic relations, conditions of equilibria, and numerical algorithms. *American Journal of Science*, **297**(8), 767–806.
10. Kulik, D. A., Wagner, T., Dmytrieva, S. V., Kosakowski, G., Hingerl, F. F., Chudnenko, K. V., & Berner, U. R. (2013). GEM-Selektor geochemical modeling package: revised algorithm and GEMS3K numerical kernel for coupled simulation codes. *Computational Geosciences*, **17**(1), 1–24.
