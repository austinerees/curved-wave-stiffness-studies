# Frozen Scientific Hypotheses and Quantitative Acceptance Criteria

**Phase / Gate:** Phase 3 / Gate G3 (Tasks 1.2, 4, and 8)  
**Status:** FROZEN PRIOR TO PRINCIPAL SIMULATIONS  
**Archive:** `D:\JNAMT\05_Mathematical_Formulation\Hypotheses_and_Acceptance_Criteria.md`

---

## 1. Governance of Hypothesis Testing

All preliminary claims in Proposal 1 are treated strictly as falsifiable scientific hypotheses. Each hypothesis is assigned quantitative acceptance thresholds frozen prior to executing the main numerical experiments and will be classified distinctly as **Supported**, **Rejected**, or **Inconclusive**. Thresholds are never adjusted retrospectively.

---

## 2. Five-Regime Derivative & Numerical Verification Tolerance Hierarchy (Task 4)

Because complex-step differentiation requires complex-analytic execution paths and fails across logical wet/dry branches, `abs()`, and real-only root-finders, derivative verification tolerances are stratified into five mathematical smoothness regimes using the dimensionless relative error norm
$$\varepsilon_J = \frac{\|\mathbf{J}_{\text{analytic}} - \mathbf{J}_{\text{ref}}\|_F}{\max\bigl(\|\mathbf{J}_{\text{ref}}\|_F,\, \text{scale}_J\bigr)}:$$

| Regime ID | Configuration Class | Independent Reference Derivative Method | Frozen Acceptance Criterion ($\varepsilon_J$) |
|---|---|---|---:|
| **R1** | Closed-form analytic benchmarks (box barge in calm water & sinusoidal wave; fully submerged analytic panels) | Exact closed-form analytical derivative + analytic-branch complex-step ($h = 10^{-30}$) | $\varepsilon_J \le 1.0 \times 10^{-12}$ |
| **R2** | Smooth fixed-topology subproblems (interior wetted panels without active clipping-branch switches) | Complex-step differentiation on analytic panel integrand ($h = 10^{-30}$) | $\varepsilon_J \le 1.0 \times 10^{-13}$ |
| **R3** | Smooth moving-boundary configurations on curved waves (including $p|_{\Gamma_\eta} = 0$ and $p|_{\Gamma_\eta} \neq 0$ with active recomputed curved-wave clipping) | Step-converged real central finite differences ($\Delta q$ sweep $10^{-2} \to 10^{-9}$) with fully recomputed wave-hull clipping | $\varepsilon_J \le 5.0 \times 10^{-7}$ (consistent with $O(\Delta q^2)$ vs round-off V-curve minimum + sub-panel curve quadrature) |
| **R4** | Near-tangency configurations ($\|\mathbf{n}\times\mathbf{n}_\eta\| \in [10^{-3}, 5\times 10^{-2}]$, e.g., incipient transom or deck-edge grazing) | Fully recomputed directional finite differences + condition-number audit | $\varepsilon_J \le 5.0 \times 10^{-4}$ with bounded finite entries (zero NaN/Inf) |
| **R5** | Nonsmooth topology-changing configurations (exact vertex/deck-edge/transom kink crossing where left and right derivatives differ physically) | Separate one-sided directional derivatives ($D^+\mathbf{R}$, $D^-\mathbf{R}$) | $\min\bigl(\|\mathbf{J}_{\text{an}} - D^+\|, \|\mathbf{J}_{\text{an}} - D^-\|\bigr)/\text{scale} \le 5.0 \times 10^{-3}$; damped line-search globalization prevents divergence |

---

## 3. Primary Research Hypotheses and Decision Rules

### Hypothesis H1 — Analytical Tangent Stiffness Accuracy and Free-Trim Solver Performance
- **Statement:** Retaining both the wave-slope interior pressure-gradient derivatives and (when $p|_{\Gamma_\eta} \neq 0$) the moving-waterline Leibniz contour transport term yields an analytical tangent stiffness matrix satisfying the frozen tolerances across Regimes R1–R5, and reduces median damped-Newton equilibrium iterations (to scaled residual $\|\tilde{\mathbf{r}}\|_\infty \le 10^{-10}$) relative to a conventional flat-waterplane calm-water stiffness approximation across steep regular waves ($H/\lambda \in [0.04, 0.10]$).
- **Outcomes:**
  - **Supported:** Regimes R1–R5 tolerances pass AND median Newton iteration count (or non-convergence failure rate) across the steep-wave test matrix decreases by $\ge 25\%$ relative to the flat-waterplane stiffness approximation.
  - **Rejected:** Analytical Jacobian fails R1–R3 tolerances (indicating missing mathematical terms or implementation error) OR flat-waterplane stiffness requires fewer or equal iterations across $\ge 80\%$ of steep-wave cases without convergence failures.
  - **Inconclusive:** R1–R5 pass, but iteration-count improvement lies between $0\%$ and $25\%$.

### Hypothesis H2 — Curved-Wave Sub-Panel Quadrature Convergence and Smoothness
- **Statement:** Adaptive curved-wave level-set sub-panel quadrature achieves systematic spatial convergence of observed order $p_{\text{obs}} \ge 1.8$ across 4 systematically refined mesh levels on smooth canonical curved geometries (Sphere, Inclined Cylinder, Triaxial Ellipsoid, Modified Wigley Hull) and reduces wave-phase righting-arm roughness ($\| \Delta^2_{\psi} GZ \|_\infty$ across fine crest-phase sweeps) relative to coarse/standard 2D station-strip integration at comparable discretization cost on hulls with overhanging transoms or strong flare.
- **Outcomes:**
  - **Supported:** $p_{\text{obs}} \ge 1.8$ on all smooth canonical curved benchmarks (with calm-water and wave-balanced Box Barge exact to $\le 10^{-12}$ relative error) AND second-difference phase-roughness metric decreases by $\ge 50\%$ relative to 21-station 2D strip integration on transomed hulls (`KCS` / `ONR Tumblehome`).
  - **Rejected:** $p_{\text{obs}} < 1.5$ on smooth canonical benchmarks OR phase roughness is larger than or indistinguishable from 21-station 2D strip integration.
  - **Inconclusive:** $1.5 \le p_{\text{obs}} < 1.8$ or roughness reduction lies between $10\%$ and $50\%$.

### Hypothesis H3 — Quantitative Engineering Significance of Modelling Choices in Nonlinear Restoring Manifolds and SGISC Metrics
- **Statement:** Across benchmark vessels with strong flare (`KCS`) or tumblehome (`ONR Tumblehome`), single-factor variations among (a) 2D station vs. 3D curved-surface integration, (b) fixed-trim vs. free-trim equilibrium, (c) quasi-static wave head ($p_{\text{QS}}$) vs. Froude–Krylov pressure ($p_{\text{FK,Wh}}$ / $p_{\text{FK,Airy}}$), and (d) linear Airy vs. 2nd-order Stokes wave profiles produce differences exceeding $5\%$ in at least two primary wave-stability metrics ($\delta GM$, $GM_{\min}$, $GZ_{\max}$, or vanishing angle $\phi_V$, normalized by calm-water $GM_0$, $GZ_{\max,0}$, or $\phi_{V,0}$) at steepnesses $H/\lambda \ge 0.04$, and can shift IMO SGISC vulnerability margins when combined with realistic $KG$ loading uncertainty.
- **Outcomes:**
  - **Supported:** Controlled single-factor experiments demonstrate $\ge 5\%$ normalized differences in at least two primary stability metrics on `KCS` and `ONR Tumblehome` at $H/\lambda \ge 0.04$, with clear physical attribution of each mechanism.
  - **Rejected:** All four modelling factors remain within $< 2\%$ of one another across all tested wave steepnesses and vessels.
  - **Inconclusive:** Maximum normalized differences lie between $2\%$ and $5\%$.
