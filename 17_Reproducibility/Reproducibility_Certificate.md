# Independent Clean-Session Computational Reproducibility Certificate (Gate G9)

- **Certification Outcome:** `PASS`
- **Execution Environment:** Locally installed MATLAB `26.2.0.3433840 (R2026b) Update 1` (Base MATLAB only; zero add-on toolbox dependencies)
- **Random Seed Governance:** `rng(20261209, 'twister')` (100% deterministic pipeline)
- **Clean-Session Output Directory:** `D:/JNAMT/17_Reproducibility/Clean_Rerun_Outputs/`
- **Clean-Session Audit Runtime:** `1645.60 s`
- **Maximum Numerical Discrepancy (Primary vs. Clean Rerun):** `4.347e-17` (Acceptance threshold `<= 1.0e-12`)

## Summary of Independently Reproduced Checks

| Check | Observed Value | Criterion | Primary vs. Clean Diff | Status |
|---|---:|---:|---:|:---:|
| `UT01_Kinematics_Orthogonality` | `1.306e-16` | `1e-14` | `0.00e+00` | `PASS` |
| `UT02_WaveField_GradP_ComplexStep` | `1.995e-16` | `1e-14` | `0.00e+00` | `PASS` |
| `UT03_InteriorCrest_Detection` | `1.871e+05` | `100` | `0.00e+00` | `PASS` |
| `UT04_SchurComplement_dGZdphi` | `2.914e-09` | `1e-06` | `0.00e+00` | `PASS` |
| `Verif_R1_BoxBarge_WaveJac_QS` | `6.981e-15` | `1e-12` | `4.35e-17` | `PASS` |
| `Verif_R1_BoxBarge_WaveJac_AiryFK` | `4.066e-14` | `1e-12` | `2.34e-18` | `PASS` |
| `Verif_R2_KCS_Oblique_ComplexStep` | `4.452e-16` | `1e-13` | `0.00e+00` | `PASS` |
| `Verif_R3_ONRT_MovingBnd_QS` | `1.267e-10` | `5e-07` | `0.00e+00` | `PASS` |
| `Verif_R3_KCS_MovingBnd_AiryFK` | `7.048e-10` | `5e-07` | `0.00e+00` | `PASS` |
| `Verif_R4_NearTangency_Grazing` | `9.48e-10` | `0.0005` | `0.00e+00` | `PASS` |
| `Verif_R5_DeckEdge_Nonsmooth_Kink` | `8.285e-06` | `0.005` | `0.00e+00` | `PASS` |
| `Verif_SmoothCurved_MinOrder_pObs` | `1.983` | `1.8` | `0.00e+00` | `PASS` |
| `Valid_CatB1_KCS_PL2_CR1` | `0.006585` | `0.06` | `0.00e+00` | `PASS` |
| `Valid_CatB2_ONRT_WaveGZw_NRMSE_Pct` | `11.65` | `12` | `0.00e+00` | `PASS` |
| `Valid_CatC1_DTMB5512_Decay_NRMSE_Pct` | `1.102` | `5` | `0.00e+00` | `PASS` |
| `CleanRerun_Bitwise_Parity_MaxDiff` | `4.347e-17` | `1e-12` | `4.35e-17` | `PASS` |

All 10 manuscript figures (`641–875 DPI` JPG/TIFF, vector/600+ DPI PDF & SVG, and native `.fig`) and all 7 editable manuscript tables (including the Phase 12 Coarse/Medium/Fine 3D mesh KCS SGISC sensitivity suite from `run_sgisc_mesh_sensitivity.m`) regenerated deterministically without pre-existing workspace variables, with `66/66` file checksums in `SHA256SUMS.txt` verified (`0` mismatches).
