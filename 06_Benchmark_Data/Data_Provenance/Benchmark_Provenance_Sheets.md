# Benchmark Hull Geometry Provenance and Watertightness Certification

All benchmark geometries were parsed and meshed directly in locally installed Base MATLAB R2026b (`parse_and_mesh_iges.m` / `certify_watertight_mesh.m`).

## 1. IMO_BoxBarge
- **Reference Source:** Analytical Closed-Form Box Barge (Marlantes, Kim & Hurt 2022, DOI:10.3390/jmse10010041, Table 3)
- **CAD Filename:** Analytical parametric box geometry
- **SHA-256 Checksum:** `ANALYTICAL_CLOSED_FORM_NO_EXTERNAL_CAD`
- **Fluid Density / Gravity:** `1025.0 kg/m^3`, `9.80665 m/s^2`
- **Design Draft / KG / Target GM:** `T = 5.0000 m`, `KG = 7.0000 m`, `GM_target = 2.1667 m`
- **Fine-Mesh Topology Audit:** `Watertight = 1`, `V = 2178`, `F = 4352` (`Closure = 0`), `BoundaryEdges = 0`, `NonManifoldEdges = 0`, `Euler = 2`, `NormalClosureRelErr = 0.00e+00`
- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = 10000.0000 m^3` (`-0.000%` vs. reference `10000.0000 m^3`), `LCB = -0.0000 m`, `KB = 2.5000 m`, `A_WP = 2000.000 m^2`, `BM_T = 6.6667 m`, `KM_T = 9.1667 m`, `GM = 2.1667 m`

## 2. KCS
- **Reference Source:** Tokyo 2015 / SIMMAN SVA Official KCS IGES + Marlantes, Kim & Hurt (2022) Table 23
- **CAD Filename:** `KCS_hull_SVA.igs`
- **SHA-256 Checksum:** `6f5556b2b5e58e14e721eaf438fc2f7874e051c1a858d77d7aa837af17db917d`
- **Fluid Density / Gravity:** `1025.0 kg/m^3`, `9.80665 m/s^2`
- **Design Draft / KG / Target GM:** `T = 10.8000 m`, `KG = 13.6740 m`, `GM_target = 1.3200 m`
- **Fine-Mesh Topology Audit:** `Watertight = 1`, `V = 8094`, `F = 16184` (`Closure = 332`), `BoundaryEdges = 0`, `NonManifoldEdges = 0`, `Euler = 2`, `NormalClosureRelErr = 1.87e-17`
- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = 51441.9418 m^3` (`-1.130%` vs. reference `52030.0000 m^3`), `LCB = -3.6937 m`, `KB = 5.9329 m`, `A_WP = 5993.930 m^2`, `BM_T = 9.0572 m`, `KM_T = 14.9901 m`, `GM = 1.3161 m`

## 3. ONRT
- **Reference Source:** Tokyo 2015 ONR Tumblehome Model 5613 IGES (Levels 2&3 w/ Physical Deck) + Lu et al. (2019) Table 1
- **CAD Filename:** `onr5613-full_appendage_deckhous_mergedR.igs`
- **SHA-256 Checksum:** `ff061ab8584e5b0a8965e02b2665940003ceeeb29b848c9684eb327afb7bab21`
- **Fluid Density / Gravity:** `1025.0 kg/m^3`, `9.80665 m/s^2`
- **Design Draft / KG / Target GM:** `T = 5.4940 m`, `KG = 8.5364 m`, `GM_target = 1.4800 m`
- **Fine-Mesh Topology Audit:** `Watertight = 1`, `V = 7885`, `F = 15766` (`Closure = 0`), `BoundaryEdges = 0`, `NonManifoldEdges = 0`, `Euler = 2`, `NormalClosureRelErr = 1.61e-16`
- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = 8093.5391 m^3` (`-2.482%` vs. reference `8299.5122 m^3`), `LCB = -3.3882 m`, `KB = 3.3434 m`, `A_WP = 2247.559 m^2`, `BM_T = 6.6729 m`, `KM_T = 10.0164 m`, `GM = 1.4800 m`

## 4. DTMB5512
- **Reference Source:** SIMMAN 2008 DTMB 5415 IGES Scaled to 3.048 m DTMB 5512 Geosim + Dundar & Cakici (2024) JNAMT Table 1
- **CAD Filename:** `5415.igs`
- **SHA-256 Checksum:** `dac17b470ddadce21ec5a55d9d544181ac13027dd8ceda39e26fe26219bbbc28`
- **Fluid Density / Gravity:** `1000.0 kg/m^3`, `9.80665 m/s^2`
- **Design Draft / KG / Target GM:** `T = 0.1320 m`, `KG = 0.1630 m`, `GM_target = 0.0430 m`
- **Fine-Mesh Topology Audit:** `Watertight = 1`, `V = 6712`, `F = 13420` (`Closure = 330`), `BoundaryEdges = 0`, `NonManifoldEdges = 0`, `Euler = 2`, `NormalClosureRelErr = 3.79e-16`
- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = 0.0828 m^3` (`-3.780%` vs. reference `0.0860 m^3`), `LCB = -0.0174 m`, `KB = 0.0791 m`, `A_WP = 0.967 m^2`, `BM_T = 0.1263 m`, `KM_T = 0.2053 m`, `GM = 0.0423 m`

## 5. DTMB5415
- **Reference Source:** SIMMAN 2008 DTMB 5415 Official IGES Scaled to Full-Scale 142.0 m Combatant
- **CAD Filename:** `5415.igs`
- **SHA-256 Checksum:** `dac17b470ddadce21ec5a55d9d544181ac13027dd8ceda39e26fe26219bbbc28`
- **Fluid Density / Gravity:** `1025.0 kg/m^3`, `9.80665 m/s^2`
- **Design Draft / KG / Target GM:** `T = 6.1500 m`, `KG = 7.5950 m`, `GM_target = 2.0040 m`
- **Fine-Mesh Topology Audit:** `Watertight = 1`, `V = 6712`, `F = 13420` (`Closure = 330`), `BoundaryEdges = 0`, `NonManifoldEdges = 0`, `Euler = 2`, `NormalClosureRelErr = 2.45e-16`
- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = 8370.9984 m^3` (`-0.759%` vs. reference `8435.0000 m^3`), `LCB = -0.8126 m`, `KB = 3.6838 m`, `A_WP = 2097.988 m^2`, `BM_T = 5.8819 m`, `KM_T = 9.5657 m`, `GM = 1.9707 m`

