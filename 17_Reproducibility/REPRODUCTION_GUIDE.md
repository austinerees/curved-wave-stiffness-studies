# Step-by-Step Clean-Session Reproduction Guide

## 1. One-Command Full Clean-Session Reproduction (PowerShell)
To reproduce the entire computational study from a clean MATLAB session without relying on any pre-existing workspace variables and write all regenerated results, figures, and tables into an isolated audit directory (`D:\JNAMT\17_Reproducibility\Clean_Rerun_Outputs`), execute:

```powershell
$matlabExe = "C:\Program Files\MATLAB\R2026b\bin\matlab.exe"
& $matlabExe -batch "cd('D:/JNAMT/07_MATLAB_Source'); run_all('D:/JNAMT/17_Reproducibility/Clean_Rerun_Outputs');"
```

To regenerate all primary workspace files directly inside `D:\JNAMT` (`08_Verification` through `14_Tables`):

```powershell
$matlabExe = "C:\Program Files\MATLAB\R2026b\bin\matlab.exe"
& $matlabExe -batch "cd('D:/JNAMT/07_MATLAB_Source'); run_all('D:/JNAMT');"
```

## 2. Stage-by-Stage Execution Commands (MATLAB Command Window)
Each research phase can also be executed and inspected independently:

```matlab
cd('D:/JNAMT/07_MATLAB_Source');

% 0. Unit tests & geometry certification (rebuild from raw IGES if forceRebuild = true)
addpath('Unit_Tests', 'Utilities');
ut    = run_unit_tests();
bench = certify_benchmark_hulls(false);

% 1. Phase 4 Baseline methods (2D station strip, 3D planar chord, separable 1-DOF roll)
baseRes = run_baselines('D:/JNAMT');

% 2. Phase 5 Canonical 4-level mesh convergence & 5-regime analytical Jacobian audit (Gate G5)
verif   = run_verification('D:/JNAMT');

% 3. Phase 6 Multi-category independent benchmark validation (Gate G6)
valRes  = run_validation('D:/JNAMT');

% 4. Phase 7 Controlled discrepancy attribution & frozen hypotheses H1-H3 (Gate G7)
expRes  = run_experiments('D:/JNAMT');

% 5. Phase 7 Multi-source uncertainty propagation & SGISC reversal analysis
uncRes  = run_uncertainty('D:/JNAMT');

% 6. Phase 8 Automated editable tables & 600 DPI / vector publication figures (Gate G8)
tabOut    = generate_all_tables('D:/JNAMT');
figReport = generate_all_figures('D:/JNAMT');

% 7. Independent completeness & gate audit
audit     = audit_results('D:/JNAMT');
```

## 3. Interactive 3D Native MATLAB Research Viewer
To launch the interactive 3D hull, curved-wave, pressure-field, righting-arm manifold, and benchmark viewer in MATLAB Desktop:

```matlab
cd('D:/JNAMT/07_MATLAB_Source');
app = launch_research_viewer();
```

## 4. Cryptographic Checksum Verification
Verify file integrity against `SHA256SUMS.txt` in Windows PowerShell:

```powershell
Get-FileHash "D:\JNAMT\06_Benchmark_Data\Geometry\Certified_Benchmark_Hulls.mat" -Algorithm SHA256
```
