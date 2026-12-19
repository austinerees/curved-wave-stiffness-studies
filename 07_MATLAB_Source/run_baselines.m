function baseRes = run_baselines(outRootDir)
%RUN_BASELINES Executes Phase 4 / Task 3 & Task 6 baseline hydrostatic and roll methods
% across the certified benchmark vessels (IMO_BoxBarge, KCS, ONRT, DTMB5512):
%   B1. Conventional 2D longitudinal station/strip integration (21 stations & 81 stations)
%   B2. Conventional 3D planar straight-chord panel clipping + flat-waterplane stiffness
%   B3. Conventional separable 1-DOF parametric roll equation (calm GZ + sinusoidal GM(t))

if nargin < 1 || isempty(outRootDir)
    outRootDir = 'D:/JNAMT';
end

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

matDir = fullfile(outRootDir, '12_Results', 'MAT_Files');
csvDir = fullfile(outRootDir, '12_Results', 'CSV_Data');
for d = {matDir, csvDir}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end

tStart = tic;
fprintf('=========================================================================\n');
fprintf('PHASE 4: BASELINE METHODS EXECUTION (2D STRIP, 3D PLANAR, 1-DOF ROLL)\n');
fprintf('=========================================================================\n');

bench = certify_benchmark_hulls(false);
vessels = {'IMO_BoxBarge', 'KCS', 'ONRT', 'DTMB5512'};
phiGrid = 0 : 5 : 50;
xcGrid  = linspace(0, 0.9, 10);

baseRes = struct();
baseRes.matlabVersion = version;
baseRes.timestamp     = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
summaryRows = {};

for iv = 1:numel(vessels)
    vName = vessels{iv};
    mesh  = bench.(vName).meshes.Medium;
    phys  = bench.(vName).stats.Medium.phys;
    L     = mesh.Lref;
    wave  = struct('model','QuasiStaticWave','H',0.05*L,'lambda',L,'k',2*pi/L,'chi',0,'xc',0);

    % B1a: 2D Station Strip (21 standard design stations)
    m21 = mesh;
    idx21 = round(linspace(1, numel(mesh.stations), 21));
    m21.stations = mesh.stations(idx21);
    t1 = tic;
    man2D_21 = solve_2d_station_hydrostatics(m21, phiGrid, xcGrid, phys, wave, struct('mode','FreeTrim'));
    dt2D_21  = toc(t1);

    % B1b: 2D Station Strip (81 dense stations)
    t2 = tic;
    man2D_81 = solve_2d_station_hydrostatics(mesh, phiGrid, xcGrid, phys, wave, struct('mode','FreeTrim'));
    dt2D_81  = toc(t2);

    % B2a: 3D Planar Straight-Chord + Flat-Waterplane Stiffness (Fixed-Trim)
    t3 = tic;
    man3D_PlanarFix = solve_planar_chord_hydrostatics(mesh, phiGrid, xcGrid, phys, wave, ...
        struct('mode','FixedTrim','jacobianMode','FlatWaterplane','useCurvedClip',false));
    dt3D_PlanarFix = toc(t3);

    % B2b: 3D Planar Straight-Chord + Flat-Waterplane Stiffness (Free-Trim)
    t4 = tic;
    man3D_PlanarFree = solve_planar_chord_hydrostatics(mesh, phiGrid, xcGrid, phys, wave, ...
        struct('mode','FreeTrim','jacobianMode','FlatWaterplane','useCurvedClip',false));
    dt3D_PlanarFree = toc(t4);

    % Proposed reference (3D Curved-Wave + Exact Analytical Jacobian, Free-Trim)
    t5 = tic;
    man3D_Prop = compute_gz_manifold(mesh, phiGrid, xcGrid, phys, wave, ...
        struct('mode','FreeTrim','jacobianMode','AnalyticalCurved','useCurvedClip',true,'nSubSplit',2));
    dt3D_Prop = toc(t5);

    baseRes.(vName) = struct('phiGrid', phiGrid, 'xcGrid', xcGrid, 'wave', wave, ...
        'man2D_21', man2D_21, 'man2D_81', man2D_81, ...
        'man3D_PlanarFix', man3D_PlanarFix, 'man3D_PlanarFree', man3D_PlanarFree, ...
        'man3D_Proposed', man3D_Prop);

    methodsList = {
        'B1_2D_Strip_21Stn',      man2D_21,         dt2D_21;
        'B1_2D_Strip_81Stn',      man2D_81,         dt2D_81;
        'B2_3D_Planar_FixedTrim', man3D_PlanarFix,  dt3D_PlanarFix;
        'B2_3D_Planar_FreeTrim',  man3D_PlanarFree, dt3D_PlanarFree;
        'Proposed_3D_CurvedWave', man3D_Prop,       dt3D_Prop
    };

    for im = 1:size(methodsList, 1)
        mLabel = methodsList{im, 1};
        mOut   = methodsList{im, 2};
        mTime  = methodsList{im, 3};
        convPct = 100 * mean(mOut.converged(:));
        meanIt  = mean(mOut.iterations(:));
        minGM   = min(mOut.GM_phase);
        maxGM   = max(mOut.GM_phase);
        minGZmx = min(mOut.GZmax_phase);
        rmsDiff = sqrt(mean((mOut.GZ_conj(:) - man3D_Prop.GZ_conj(:)).^2, 'omitnan'));

        summaryRows(end+1, :) = {vName, mLabel, minGM, maxGM, minGZmx, rmsDiff, meanIt, convPct, mTime}; %#ok<AGROW>
    end

    fprintf('  %-13s (H/lam=0.05):GM_min [2D21=%.3f, PlanFix=%.3f, PlanFree=%.3f, Prop=%.3f] m | MeanIter [PlanFree=%.2f vs Prop=%.2f]\n', ...
        vName, min(man2D_21.GM_phase), min(man3D_PlanarFix.GM_phase), min(man3D_PlanarFree.GM_phase), min(man3D_Prop.GM_phase), ...
        mean(man3D_PlanarFree.iterations(:)), mean(man3D_Prop.iterations(:)));
end

baseRes.runtimeSec = toc(tStart);
Tbase = cell2table(summaryRows, 'VariableNames', ...
    {'Vessel','Method','GM_min_m','GM_max_m','Min_GZmax_m','RMSE_vs_Proposed_m','Mean_Newton_Iters','Converged_Pct','Runtime_s'});
baseRes.summaryTable = Tbase;

save(fullfile(matDir, 'Phase4_Baselines_Results.mat'), 'baseRes', '-v7.3');
writetable(Tbase, fullfile(csvDir, 'Baseline_Methods_Summary.csv'));
fprintf('Baselines completed in %.2f s.\n', baseRes.runtimeSec);
end
