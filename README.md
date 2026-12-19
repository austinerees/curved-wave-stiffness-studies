# Reproducibility Package — Analytical Curved-Wave Hydrostatic Stiffness for Nonlinear Ship Stability and Free-Trim Righting-Arm Prediction

## Target Journal
- **Journal:** *Journal of Naval Architecture and Marine Technology* (JNAMT, E-ISSN: `3061-9939`)
- **Article Category:** Original Research Article

## Scientific Overview
This software and data archive reproduces every analytical verification, multi-category benchmark validation, controlled discrepancy attribution experiment, uncertainty propagation study, editable manuscript table, and 600 DPI / vector scientific figure reported in the study.

The package implements:
1. **Exact Finite-Angle Rigid-Body Kinematics & Implicit Curved-Wave Wetted Domain:** Level-set representation $h(\mathbf{X}) = \eta(X,Y) - Z$ with $C^2$ simplex curvature bounds that capture interior wave-crest and trough intersections even without vertex sign changes, coupled with adaptive curved-wave root clipping and 7-point Dunavant / Gauss–Legendre quadrature.
2. **Consistent Multi-Model Wave Pressure Operators:** Calm-water hydrostatics, quasi-static curved-wave head ($p_{\text{QS}} = \rho g[\eta(X,Y) - Z]$), second-order Stokes wave profiles, Smith-attenuated Wheeler-stretched Froude–Krylov pressure ($p_{\text{FK,Wh}}$), and unstretched Airy / Stokes-2 Froude–Krylov pressure ($p_{\text{FK,Airy}}$).
3. **Complete Analytical Curved-Wave Tangent Stiffness Matrix:** Exact $7 \times 3$ analytical Jacobian $\mathbf{J}(\mathbf{q}) = \mathbf{J}_{\text{int}}(\mathbf{q}) + \mathbf{J}_{\text{bnd}}(\mathbf{q})$ combining interior wave-slope pressure-gradient, normal-rotation, and moment-arm derivatives with the moving-waterline Leibniz contour transport integral wherever $p|_{\Gamma_\eta} \neq 0$, plus Schur-complement condensation of the free-trim effective roll stiffness $K_{\phi\phi,\text{eff}}$.
4. **IMO Second-Generation Intact Stability Criteria (`MSC.1/Circ.1627` & `MSC.1/Circ.1652`):** Pure Loss of Stability Levels 1 & 2 (`CR1`, `CR2` with Grim effective wave filtering over IACS Rec. No. 34) and Parametric Roll Levels 1 & 2 (`C1` across 16 official wave cases and `C2` time-domain 3-DOF manifold roll across 25 speed/heading conditions).
5. **Interactive Native MATLAB 3D Research Viewer (`launch_research_viewer.m`):** Live 3D hull/mesh/wave/pressure/waterline inspection, interactive free-trim equilibrium solver, wave-passage animation, and high-resolution figure export.

## Directory Layout
- `D:/JNAMT/06_Benchmark_Data/` — Official benchmark hull IGES CAD files (`KCS`, `ONR Tumblehome Model 5613`, `DTMB 5415 / 5512`), certified watertight genus-0 meshes (`Certified_Benchmark_Hulls.mat`), and SHA-256 provenance records.
- `D:/JNAMT/07_MATLAB_Source/` — Complete Base-MATLAB modular source code (`Core_Solver/`, `Baseline_Methods/`, `Proposed_Method/`, `Utilities/`, `Unit_Tests/`, `GUI/`) and top-level entry scripts.
- `D:/JNAMT/08_Verification/` — Phase 5 canonical four-level convergence and five-regime analytical Jacobian audit outputs.
- `D:/JNAMT/09_Validation/` — Phase 6 multi-category independent validation metrics and reports.
- `D:/JNAMT/10_Numerical_Experiments/` — Phase 7 controlled discrepancy attribution, frozen hypothesis evaluations (`H1`–`H3`), parametric sweeps, and `Regulatory_Traceability_Matrix.xlsx`.
- `D:/JNAMT/11_Uncertainty_Analysis/` — Discretization, quadrature, $KG$ loading, wave model-form, and roll-damping uncertainty propagation.
- `D:/JNAMT/12_Results/` — Primary `.mat` and `.csv` computational archives.
- `D:/JNAMT/13_Figures/` — Publication figures in `MATLAB_FIG`, `Vector_PDF`, `SVG`, `JPG_600DPI`, and `TIFF_600DPI`.
- `D:/JNAMT/14_Tables/` — Automated editable `.csv` and `.xlsx` manuscript tables and provenance registers.
- `D:/JNAMT/17_Reproducibility/` — Clean-session reproduction outputs, dependency manifest, traceability matrices, SHA-256 checksums, and reproducibility certificate.
