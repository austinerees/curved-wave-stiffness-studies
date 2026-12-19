# Phase 5 Numerical Verification Report (Gate G5)

- **Gate G5 Status:** `PASS`
- **MATLAB Environment:** `26.2.0.3433840 (R2026b) Update 1`
- **Runtime:** `109.95 s`

## 1. Five-Regime Analytical Jacobian Verification (Frozen Criteria)

| Regime | Configuration | Observed Rel. Error | Frozen Tolerance | Outcome |
|---|---|---:|---:|:---:|
| `R1_QS_BoxBarge` | Closed-form sinusoidal wave (p_bnd=0) | `6.981e-15` | `1.0e-12` | `PASS` |
| `R1_FK_BoxBarge` | Closed-form Airy FK wave (p_bnd!=0) | `4.066e-14` | `1.0e-12` | `PASS` |
| `R2_ComplexStep` | Holomorphic wet-panel subproblem (h=1e-30) | `4.452e-16` | `1.0e-13` | `PASS` |
| `R3_MovingBnd_QS` | Curved moving boundary ONRT (QS) | `1.267e-10` | `5.0e-07` | `PASS` |
| `R3_MovingBnd_FK` | Curved moving boundary KCS (AiryFK) | `7.048e-10` | `5.0e-07` | `PASS` |
| `R4_NearTangency` | Near-tangential crest-deck grazing | `9.480e-10` | `5.0e-04` | `PASS` |
| `R5_DeckEdgeKink` | Exact deck-edge immersion nonsmooth kink | `8.285e-06` | `5.0e-03` | `PASS` |

- **Leibniz Moving-Boundary Transport Term Proof (`R1_FK_BoxBarge`):** Including the waterline contour transport integral gives `4.066e-14` error against closed-form analytical derivatives; omitting it degrades the Jacobian error to `4.960e-04`.

## 2. Canonical Four-Level Mesh Refinement (`r = 2`) & Roache GCI

| Geometry | Finest Faces (L4) | Vol Rel. Err (L4) | GM Rel. Err (L4) | `p_obs` (Calm Vol) | `p_obs` (Curved-Wave GZ) | Fine GCI (Vol %) |
|---|---:|---:|---:|---:|---:|---:|
| `BoxBarge` | 17408 | `3.092e-15` | `3.279e-14` | `Inf` | `NaN` | `0.0000%` |
| `Sphere` | 12288 | `1.202e-03` | `1.071e-04` | `2.00` | `2.00` | `0.1506%` |
| `InclinedCylinder` | 36608 | `4.935e-04` | `2.927e-04` | `2.01` | `1.99` | `0.0609%` |
| `TriaxialEllipsoid` | 12288 | `1.254e-03` | `1.407e-04` | `1.99` | `1.98` | `0.1576%` |
| `Wigley` | 40896 | `1.085e-04` | `2.628e-04` | `2.00` | `2.00` | `0.0136%` |

## 3. Physical & Mathematical Invariance Checks

- **Coordinate-Origin Shift Invariance:** `3.809e-16`
- **Wave-Phase `2*pi` Periodicity:** `0.000e+00`
- **Port-Starboard Reflection Antisymmetry (Longitudinal Wave):** `1.570e-14`
- **Oblique-Wave (`chi = 45 deg`) Broken Symmetry Upright Wave Lever:** `-0.0726 m`
- **Quasi-Static Conservative Conjugate Stiffness Symmetry (`||K - K^T||/||K||`):** `3.819e-15`
- **Box-Barge Large-Angle Calm-Water GZ (`0..85 deg`):** `1.874e-13 m` max error
