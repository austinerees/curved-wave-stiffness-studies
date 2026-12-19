function summaryOut = run_all(outRootDir)
%RUN_ALL Master end-to-end deterministic execution pipeline for the JNAMT research package:
%   "Analytical Curved-Wave Hydrostatic Stiffness for Nonlinear Ship Stability
%    and Free-Trim Righting-Arm Prediction"
%
% Executes in sequence (supports independent clean-session reproduction via outRootDir):
%   1. Benchmark hull geometry certification (loads certified cache or builds from IGES)
%   2. Phase 4 Baseline methods suite (run_baselines)
%   3. Phase 5 Numerical verification & 5-regime Jacobian audit (run_verification)
%   4. Phase 6 Independent multi-category benchmark validation (run_validation)
%   5. Phase 7 Controlled discrepancy attribution & hypothesis experiments (run_experiments)
%   6. Phase 7 Multi-source uncertainty propagation & SGISC reversal (run_uncertainty)
%   7. Phase 8 Publication figures (600 DPI JPG/TIFF + Vector PDF/SVG + .fig) & tables
%   8. Independent computational results audit (audit_results)

if nargin < 1 || isempty(outRootDir)
    outRootDir = 'D:/JNAMT';
end

rng(20261209, 'twister'); % deterministic seed for complete reproducibility

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(srcDir, fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'), ...
        fullfile(srcDir, 'Visualization'), fullfile(srcDir, 'GUI'));

tAll = tic;
fprintf('=========================================================================\n');
fprintf('MASTER JNAMT RESEARCH PIPELINE (RUN_ALL) -> Output Root: %s\n', outRootDir);
fprintf('MATLAB Version: %s | Start: %s\n', version, char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
fprintf('=========================================================================\n');

certify_benchmark_hulls(false);
baseRes = run_baselines(outRootDir);
verif   = run_verification(outRootDir);
valRes  = run_validation(outRootDir);
expRes  = run_experiments(outRootDir);
uncRes  = run_uncertainty(outRootDir);

if exist(fullfile(srcDir, 'generate_all_tables.m'), 'file') == 2
    tabInfo = generate_all_tables(outRootDir);
else
    tabInfo = struct();
end

if exist(fullfile(srcDir, 'generate_all_figures.m'), 'file') == 2
    figInfo = generate_all_figures(outRootDir);
else
    figInfo = struct();
end

audit = audit_results(outRootDir);
summaryOut = struct('outRootDir', outRootDir, 'totalRuntimeSec', toc(tAll), ...
    'baseRes', baseRes, 'verif', verif, 'valRes', valRes, ...
    'expRes', expRes, 'uncRes', uncRes, 'tabInfo', tabInfo, 'figInfo', figInfo, 'audit', audit);

fprintf('=========================================================================\n');
fprintf('MASTER PIPELINE COMPLETED SUCCESSFULLY IN %.2f SECONDS.\n', summaryOut.totalRuntimeSec);
fprintf('=========================================================================\n');
end
