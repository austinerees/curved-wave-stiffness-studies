# Installation and Environment Requirements

## 1. Software Requirements
- **Numerical Computing Environment:** MATLAB (developed and certified on **MATLAB R2026b Update 1**, Version `26.2`; compatible with MATLAB R2021b or newer supporting `exportgraphics` and `griddedInterpolant`).
- **Required Toolboxes:** **None (100% Base MATLAB).** All IGES NURBS surface evaluation (`bspline_basis_matrix.m`, `eval_nurbs_surface_grid.m`, `read_iges_nurbs.m`), watertight 3D mesh construction (`parse_and_mesh_iges.m`, `certify_watertight_mesh.m`), Dunavant/Gauss–Legendre quadrature, damped-Newton Armijo globalization, complex-step differentiation, 4th-order Runge–Kutta integration, and IMO SGISC evaluations execute entirely in Base MATLAB without requiring the Optimization, Symbolic Math, Curve Fitting, or Partial Differential Equation Toolboxes.
- **Operating System:** Windows 10/11 x64 (PowerShell 5.1+ or Command Prompt for batch execution; `certutil` or `Get-FileHash` for SHA-256 verification).

## 2. Hardware Recommendations
- **CPU:** Any modern x86_64 multi-core processor (4+ cores recommended).
- **RAM:** Minimum 8 GB RAM (16 GB recommended for clean-session full pipeline reproduction and 600 DPI raster export).
- **Disk Space:** Approximately 500 MB free storage inside `D:\JNAMT` for `.mat` results, 600 DPI TIFF/JPG rasters, vector PDF/SVG files, and clean-session reproduction archives.

## 3. Setup Procedure
1. Ensure the project folder resides at `D:\JNAMT` (or pass a custom `outRootDir` path argument to any top-level script).
2. Open MATLAB or Windows PowerShell. No third-party MEX compilation, external CAD mesher, or Python environment is required to run the MATLAB solver, verification, validation, figures, tables, or interactive 3D research viewer.
3. Verify the installation quickly (< 10 seconds) by running the deterministic unit-test suite:
   ```matlab
   cd('D:/JNAMT/07_MATLAB_Source/Unit_Tests');
   ut = run_unit_tests();
   ```
