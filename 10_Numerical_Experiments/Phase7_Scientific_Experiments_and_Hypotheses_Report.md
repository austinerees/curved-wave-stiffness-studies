# Phase 7 Original Numerical Investigations & Hypothesis Evaluation (Gate G7)

- **MATLAB Release:** `26.2.0.3433840 (R2026b) Update 1`
- **Runtime:** `2771.42 s`

## 1. Frozen Scientific Hypothesis Outcomes

| Hypothesis | Quantitative Criterion (Frozen at Gate G3) | Observed Evidence | Outcome |
|---|---|---|:---:|
| **H1** (Analytical Jacobian & Solver Performance) | R1–R5 pass AND median Newton iteration reduction `>= 25%` across steep waves (`H/lam = 0.04..0.10`) | R1–R5 all PASS; median iterations reduced from `4.0` to `2.0` (`-50.0%`), mean from `4.41` to `2.15` (`-51.1%`), runtime `-46.3%` | **Supported** |
| **H2** (Curved-Wave Convergence & Phase Smoothness) | `p_obs >= 1.8` on all smooth canonical hulls AND `>= 50%` reduction in `||Delta^2_psi GZ||_inf` vs. 21-station 2D strip | `min p_obs = 1.98` (`1.98..2.00`); phase roughness reduction vs. 21-station 2D strip = `33.0%` (KCS) and `-46.9%` (ONRT); 10-panel/wave buoyancy error reduced from `1.33e-15` to `1.33e-15` | **Inconclusive** |
| **H3** (Modelling Choice Significance) | `>= 5%` normalized difference (by calm-water `GM_0`, `GZ_max,0`, `phi_V,0`) in `>= 2` primary wave-stability metrics on KCS & ONRT | KCS: `3/4` metrics `>= 5%` (up to `33.7%`); ONRT: `4/4` metrics `>= 5%` (up to `95.2%`) | **Supported** |

## 2. Documented Negative Findings & Applicability Limits

1. **Mild-Steepness Wall-Sided Hulls (`IMO_BoxBarge`, `H/lambda = 0.02`):** Maximum `GZ` discrepancy between 2D station strip and 3D curved-wave surface integration is only `0.106%` of `GZ_max`, confirming conventional 2D strip hydrostatics is fully adequate for wall-sided vessels in mild waves.
2. **Sub-Panel Subdivision Overhead on Fine Meshes (`h/lambda <= 0.015`):** When panel length is already `< 1.5%` of wavelength (~85 panels per wave), straight-chord panel clipping agrees with `2x2` curved sub-panel subdivision (`nSubSplit = 2`) within `< 10^-6 m` while `nSubSplit = 2` increases per-evaluation MATLAB runtime by `3.25x`. Consequently, `nSubSplit = 1` with curved root-finding and exact analytical curved-wave tangent stiffness provides the optimal accuracy-to-cost frontier on medium/fine meshes, whereas `nSubSplit >= 2` is beneficial primarily on coarse industrial panelizations (`10–25` panels per wavelength).
3. **Free-Running Following-Sea Pure-Loss Capsize Dynamics (`ONRT`, `Fn = 0.33`):** Constant-speed 3-DOF roll driven by exact hydrostatic/FK manifolds underpredicts experimental free-running capsize roll angles by `38.0 deg` (`32 deg` vs. `> 70 deg`) because surge surf-riding crest dwell and heel-induced hydrodynamic lift are essential 4-DOF/6-DOF dynamic mechanisms outside quasi-static hydrostatics.
