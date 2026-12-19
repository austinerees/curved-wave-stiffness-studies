# Multi-Source Numerical & Physical Uncertainty Propagation Report (Phases 7 & 12)

- **MATLAB Release:** `26.2.0.3433840 (R2026b) Update 1`
- **Primary UQ Runtime:** `5817.82 s` + Phase 12 Medium/Fine SGISC Mesh-Sensitivity Suite (`9410.8 s` across 6 cases)

## 1. Discretization (Mesh GCI) vs. Sub-Panel Quadrature Uncertainty

| Vessel | Medium Faces | Fine Faces | Crest `GM` (Fine) [m] | `GCI_fine(GM)` [%] | Crest `GZ(20 deg)` (Fine) [m] | `GCI_fine(GZ20)` [%] | Sub-Panel Quadrature Uncert. [m] |
|---|---:|---:|---:|---:|---:|---:|---:|
| `KCS` | 8824 | 16184 | `0.2213` | `35.213%` | `-0.0367` | `52.416%` | `1.31e-14` |
| `ONRT` | 8620 | 15766 | `0.3116` | `6.479%` | `0.1088` | `10.983%` | `6.62e-15` |

> Note: High percentage `GCI_fine` values on `KCS` wave-crest `GM` and `GZ(20 deg)` reflect division by near-zero crest restoring denominators (`|GZ(20 deg)| = 0.0367 m` vs. calm-water `GZ_max,0 = 0.684 m`); in absolute physical units, the Medium-to-Fine crest `GZ(20 deg)` difference is only `0.0174 m` (`2.54%` of calm-water `GZ_max,0`).

## 2. `KG` Loading Uncertainty & IMO SGISC Vulnerability Reversal (`KCS`, Coarse SGISC Mesh)

| `Delta KG` [m] | `KG` [m] | Calm `GM` [m] | `PL2 CR1` | `PL2 CR2` | `PL2 Pass` (`<=0.06`) | `PR1 dGM/GM` | `PR2 C1` | `PR2 C2` | `PR2 Pass` |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|
| `-0.20` | `13.474` | `1.683` | `0.0014` | `0.0172` | `1` | `0.633` | `0.000` | `0.0248` | `1` |
| `-0.10` | `13.574` | `1.583` | `0.0026` | `0.0172` | `1` | `0.673` | `0.191` | `0.0298` | `0` |
| `+0.00` | `13.674` | `1.483` | `0.0066` | `0.0202` | `1` | `0.718` | `0.216` | `0.0347` | `0` |
| `+0.10` | `13.774` | `1.383` | `0.0088` | `0.0202` | `1` | `0.770` | `0.425` | `0.0368` | `0` |
| `+0.20` | `13.874` | `1.283` | `0.0172` | `0.0954` | `0` | `0.830` | `0.433` | `0.0562` | `0` |
| `+0.30` | `13.974` | `1.183` | `0.0268` | `0.1191` | `0` | `0.900` | `0.433` | `0.0473` | `0` |

## 3. Wave Model-Form, Trim Constraint & Roll-Damping Uncertainty (`KCS`, Coarse SGISC Mesh)

| Case | Trim Mode | Wave Model | `PL2 CR1` | `PL2 CR2` | `PL2 Pass` | `PR2 C1` | `PR2 C2` | `PR2 Pass` |
|---|---|---|---:|---:|:---:|---:|---:|:---:|
| `Nominal_QuasiStatic_Linear` | `FreeTrim` | `QuasiStaticWave` | `0.0066` | `0.0202` | `1` | `0.216` | `0.0347` | `0` |
| `ModelForm_WheelerFK_Smith` | `FreeTrim` | `WheelerFK` | `0.0114` | `0.0202` | `1` | `0.216` | `0.0274` | `0` |
| `ModelForm_Stokes2_Profile` | `FreeTrim` | `QuasiStaticStokes2` | `0.0073` | `0.0202` | `1` | `0.216` | `0.0279` | `0` |
| `ModelForm_FixedTrim_QS` | `FixedTrim` | `QuasiStaticWave` | `0.0088` | `0.0202` | `1` | `0.227` | `0.0248` | `1` |
| `Damping_Low_Minus30Pct` | `FreeTrim` | `QuasiStaticWave` | `0.0066` | `0.0202` | `1` | `0.216` | `0.0441` | `0` |
| `Damping_High_Plus30Pct` | `FreeTrim` | `QuasiStaticWave` | `0.0066` | `0.0202` | `1` | `0.216` | `0.0264` | `0` |

## 4. Phase 12 Mesh-Level Propagation into KCS SGISC Indices (`Medium` & `Fine` Certified Meshes)

Executed via `run_sgisc_mesh_sensitivity.m` (`SGISC_Mesh_Sensitivity/*.mat`, logs `phase12_sgisc_mesh_*.log`):

| Case ID | Mesh Level (Faces) | `KG` [m] | Trim Mode | Wave Model | Calm `GM` [m] | `PL1 GM_min` [m] | `PL2 CR1` | `PL2 CR2` | `PL2 Pass` | `PR1 dGM/GM` | `PR2 C1` | `PR2 C2` | `PR2 Pass` |
|---|---|---:|---|---|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|
| `COARSE_NOM` | Coarse (4,456) | `13.674` | `FreeTrim` | `QuasiStaticWave` | `1.4832` | `-0.553` | `0.0066` | `0.0202` | `1` | `0.718` | `0.216` | `0.0347` | `0` |
| `MED_NOM` | Medium (8,824) | `13.674` | `FreeTrim` | `QuasiStaticWave` | `1.3711` | `-0.660` | `0.0088` | `0.0202` | `1` | `0.769` | `0.425` | `0.0364` | `0` |
| `FINE_NOM` | Fine (16,184) | `13.674` | `FreeTrim` | `QuasiStaticWave` | `1.3161` | `-0.708` | `0.0159` | `0.0916` | `0` | `0.797` | `0.433` | `0.0415` | `0` |
| `FINE_KGm20` | Fine (16,184) | `13.474` | `FreeTrim` | `QuasiStaticWave` | `1.5161` | `-0.508` | `0.0036` | `0.0202` | `1` | `0.692` | `0.191` | `0.0270` | `0` |
| `FINE_KGp20` | Fine (16,184) | `13.874` | `FreeTrim` | `QuasiStaticWave` | `1.1161` | `-0.908` | `0.0384` | `0.1191` | `0` | `0.940` | `0.436` | `0.0732` | `0` |
| `FINE_FIXED` | Fine (16,184) | `13.674` | `FixedTrim` | `QuasiStaticWave` | `1.3161` | `-0.708` | `0.0172` | `0.0916` | `0` | `0.797` | `0.436` | `0.0367` | `0` |
| `FINE_WFK` | Fine (16,184) | `13.674` | `FreeTrim` | `WheelerFK` | `1.3161` | `-0.708` | `0.0202` | `0.0915` | `0` | `0.797` | `0.225` | `0.0395` | `0` |

### Key Physical Synthesis
1. **Mesh-Induced `BM` Discretization vs. `KG` Shift Equivalence:** Coarse planar triangulation of the curved KCS bilge and overhanging stern slightly under-resolves hull displacement relative to waterplane inertia, elevating calm-water `GM_0` at `KG = 13.674 m` from `1.3161 m` (Fine, matching published `1.320 m`) to `1.3711 m` (Medium) and `1.4832 m` (Coarse). Refining from Coarse to Medium and Fine drives `PR2 C1` (`0.216 -> 0.425 -> 0.433` Free-Trim, `0.436` Fixed-Trim) and `PL1 GM_min` (`-0.553 -> -0.660 -> -0.708 m`) directly to the published ABS/CSI values (`C1 = 0.436`, CSI `GM_min = -0.760 m`).
2. **Step-Threshold Sensitivity of `PL2 CR2`:** On Coarse (`GM_0 = 1.483 m`) and Medium (`GM_0 = 1.371 m`) meshes, `PL2` passes (`CR2 = 0.0202 <= 0.060`), matching ABS/CSI. On the Fine bare-hull SIMMAN IGES mesh (`nabla = 51,441.9 m^3`, `GM_0 = 1.316 m`), `PL2 CR1 = 0.0159 <= 0.060` still passes, whereas the `0.055 m` reduction in `BM` lowers crest `GZ_max` at `H/L = 0.04` just below the wave heeling lever `l_PL2 = 0.233 m`, shifting the discrete step indicator `phi_SW > 25 deg` by one wave-height bin (`CR2: 0.0202 -> 0.0916 > 0.060`), identically mirroring the Coarse-mesh `+0.20 m` `KG` shift (`GM_0 = 1.283 m`, `CR2 = 0.0954`) and reversing back to `Pass` (`CR2 = 0.0202`) at `FINE_KGm20` (`GM_0 = 1.516 m`).
3. **Consistent Unconservative Fixed-Trim Bias in `PR2 C2`:** Neglecting free-trim coupling depresses `PR2 C2` across both meshes (`0.0347 -> 0.0248`, `-28.5%`, producing a false-pass reversal `<= 0.025` at `GM_0 = 1.483 m`; and `0.0415 -> 0.0367`, `-11.6%`, at `GM_0 = 1.316 m`).
