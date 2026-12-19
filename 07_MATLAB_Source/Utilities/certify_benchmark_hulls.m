function bench = certify_benchmark_hulls(forceRebuild)
%CERTIFY_BENCHMARK_HULLS Generates, certifies, and saves genus-0 watertight 3D triangulated
% surface meshes (Coarse, Medium, Fine) and matched 2D transverse station tables for all
% benchmark vessels, writing provenance and hydrostatic certification tables.
%
% Benchmarks certified:
%   1. IMO_BoxBarge : IMO SGISC Rectangular Box Barge (Marlantes, Kim & Hurt 2022, JMSE)
%   2. KCS          : KRISO Container Ship (Tokyo 2015 SVA IGES; Marlantes et al. 2022)
%   3. ONRT         : ONR Tumblehome Model 5613 (Tokyo 2015 Levels 2&3 IGES; Lu et al. 2019, OE)
%   4. DTMB5512     : DTMB 5512 / 5415 3.048 m Geosim (SIMMAN 5415 IGES; Dundar & Cakici 2024, JNAMT)
%   5. DTMB5415     : DTMB 5415 Full-Scale 142.0 m Naval Combatant (SIMMAN 5415 IGES)

if nargin < 1, forceRebuild = false; end

outMatPath = 'D:/JNAMT/06_Benchmark_Data/Geometry/Certified_Benchmark_Hulls.mat';
provDir    = 'D:/JNAMT/06_Benchmark_Data/Data_Provenance';
if ~exist(provDir, 'dir'), mkdir(provDir); end

if ~forceRebuild && exist(outMatPath, 'file')
    S = load(outMatPath, 'bench');
    bench = S.bench;
    return;
end

fprintf('=== Phase 4 Geometry Certification: Building Watertight Benchmark Meshes ===\n');
gStd = 9.80665;

% -------------------------------------------------------------------------
% 1. IMO SGISC Rectangular Box Barge (L=100 m, B=20 m, D=10 m, T=5 m, KG=7 m)
% -------------------------------------------------------------------------
bargeLevels = {'Coarse', 'Medium', 'Fine'};
bargeRefs   = [1, 2, 3];
for il = 1:3
    [mB, ~, ~] = build_canonical_geometries('BoxBarge', bargeRefs(il), ...
        struct('L', 100.0, 'B', 20.0, 'D', 10.0, 'T', 5.0, 'KG', 7.0, 'rho', 1025.0, 'g', gStd));
    mB.isClosure(:) = false; % Enclosed box barge deck is physical per Marlantes et al. (2022)
    % and attach 2D stations
    xSt = linspace(-49.99, 49.99, 81);
    stB = repmat(struct('x',0,'z',[0;10],'y',[10;10],'zMin',0,'zMax',10), 81, 1);
    for is = 1:81, stB(is).x = xSt(is); end
    mB.stations = stB;
    bargeMeshes.(bargeLevels{il}) = mB;
end
bench.IMO_BoxBarge = summarize_benchmark('IMO_BoxBarge', bargeMeshes, 1025.0, gStd, 5.0, 7.0, 2.166666666666667, ...
    'Analytical Closed-Form Box Barge (Marlantes, Kim & Hurt 2022, DOI:10.3390/jmse10010041, Table 3)', ...
    '', 10000.0, 5.0, 64.0); % note Ak=50 m^2 stored below
bench.IMO_BoxBarge.operational = struct('Vs_kn', 5.0, 'Ak_m2', 50.0, 'Tr_s', 12.0, 'BilgeKeel', true);

% -------------------------------------------------------------------------
% 2. KRISO Container Ship (KCS_hull_SVA.igs, Lpp=230 m, B=32.2 m, D=17.2 m, T=10.8 m)
% -------------------------------------------------------------------------
kcsIges = 'D:/JNAMT/06_Benchmark_Data/Geometry/KCS_t2015_SVA/KCS_hull_SVA/KCS_hull_SVA.igs';
gridSets = [56, 22; 84, 32; 118, 44]; % Coarse, Medium, Fine
lvlNames = {'Coarse', 'Medium', 'Fine'};
kcsMeshes = struct();
for il = 1:3
    cfg = struct('name', ['KCS_' lvlNames{il}], 'levelFilter', [], 'scale', 1.0, ...
                 'xSign', +1, 'xMid_iges', 115.0, 'zOffset_m', 0.0, ...
                 'Tdesign', 10.80, 'Lpp', 230.0, 'Bwl', 32.20, 'Dref', 17.20, ...
                 'flatDeckClip', true, 'Dclip', 17.20, ...
                 'nxGrid', gridSets(il,1), 'nsGrid', gridSets(il,2), 'nStations2D', 81);
    kcsMeshes.(lvlNames{il}) = parse_and_mesh_iges(kcsIges, cfg);
end
bench.KCS = summarize_benchmark('KCS', kcsMeshes, 1025.0, gStd, 10.80, 13.674, 1.320, ...
    'Tokyo 2015 / SIMMAN SVA Official KCS IGES + Marlantes, Kim & Hurt (2022) Table 23', ...
    kcsIges, 52030.0, 24.0, 64.0);
bench.KCS.operational = struct('Vs_kn', 24.0, 'Fn', 0.26, 'Ak_m2', 64.0, 'Tr_s', 25.10, 'd_full_m', 11.0);

% -------------------------------------------------------------------------
% 3. ONR Tumblehome Model 5613 (Full Scale Lwl=154.0 m, B=18.8 m, D=14.5 m, T=5.494 m)
% -------------------------------------------------------------------------
onrtIges = 'D:/JNAMT/06_Benchmark_Data/Geometry/ONRT_t2015_wo_gap/onrt_wo_gap/onr5613-full_appendage_deckhous_mergedR.igs';
onrtMeshes = struct();
for il = 1:3
    cfg = struct('name', ['ONRT_' lvlNames{il}], 'levelFilter', [2, 3], 'scale', 154.0, ...
                 'xSign', -1, 'xMid_iges', 0.5, 'zOffset_m', 5.494, ...
                 'Tdesign', 5.494, 'Lpp', 154.0, 'Bwl', 18.80, 'Dref', 14.50, ...
                 'flatDeckClip', false, 'Dclip', inf, ...
                 'nxGrid', gridSets(il,1), 'nsGrid', gridSets(il,2), 'nStations2D', 81);
    onrtMeshes.(lvlNames{il}) = parse_and_mesh_iges(onrtIges, cfg);
end
% Note: Lu, Gu & Boulougouris (2019) Table 1 specifies GM = 1.48 m, Delta = 8507 t (Vol = 8299.5 m^3).
% Let summarize_benchmark compute KM_T on Fine mesh and record both KG_from_GM (KM_T - 1.48 m) and OG check!
bench.ONRT = summarize_benchmark('ONRT', onrtMeshes, 1025.0, gStd, 5.494, nan, 1.480, ...
    'Tokyo 2015 ONR Tumblehome Model 5613 IGES (Levels 2&3 w/ Physical Deck) + Lu et al. (2019) Table 1', ...
    onrtIges, 8507.0 / 1.025, 15.0, 0.0);
bench.ONRT.operational = struct('Tphi_s', 14.0, 'GM_target_m', 1.480, 'OG_published_m', -2.729);

% -------------------------------------------------------------------------
% 4. DTMB 5512 (3.048 m Model-Scale Geosim of DTMB 5415; Dundar & Cakici 2024/2025 JNAMT)
% -------------------------------------------------------------------------
dtmbIges = 'D:/JNAMT/06_Benchmark_Data/Geometry/DTMB5415_simman_2005/5415.igs';
dtmb5512Meshes = struct();
for il = 1:3
    cfg = struct('name', ['DTMB5512_' lvlNames{il}], 'levelFilter', [], 'scale', 3.048 / 5.720, ...
                 'xSign', -1, 'xMid_iges', 2.860, 'zOffset_m', 0.0, ...
                 'Tdesign', 0.132, 'Lpp', 3.048, 'Bwl', 0.409, 'Dref', 0.217, ...
                 'flatDeckClip', true, 'Dclip', inf, ... % keeps sheer line and tags deck closure
                 'nxGrid', gridSets(il,1), 'nsGrid', gridSets(il,2), 'nStations2D', 81);
    dtmb5512Meshes.(lvlNames{il}) = parse_and_mesh_iges(dtmbIges, cfg);
end
bench.DTMB5512 = summarize_benchmark('DTMB5512', dtmb5512Meshes, 1000.0, gStd, 0.132, 0.163, 0.043, ...
    'SIMMAN 2008 DTMB 5415 IGES Scaled to 3.048 m DTMB 5512 Geosim + Dundar & Cakici (2024) JNAMT Table 1', ...
    dtmbIges, 843.66 / (1000.0 * gStd), 0.0, 0.0);
bench.DTMB5512.operational = struct('I44_plus_A44_kgm2', 2.322, 'omega_phi0_rads', 3.920, ...
    'B_L_Fn0', 0.087, 'B_NL_Fn0', 0.273, 'W_published_N', 843.66, 'zSonarDomeMin_m', -0.0649);

% -------------------------------------------------------------------------
% 5. DTMB 5415 (142.0 m Full-Scale Naval Combatant Predictive Configuration)
% -------------------------------------------------------------------------
dtmb5415Meshes = struct();
for il = 1:3
    cfg = struct('name', ['DTMB5415_' lvlNames{il}], 'levelFilter', [], 'scale', 142.0 / 5.720, ...
                 'xSign', -1, 'xMid_iges', 2.860, 'zOffset_m', 0.0, ...
                 'Tdesign', 6.150, 'Lpp', 142.0, 'Bwl', 19.06, 'Dref', 10.10, ...
                 'flatDeckClip', true, 'Dclip', inf, ...
                 'nxGrid', gridSets(il,1), 'nsGrid', gridSets(il,2), 'nStations2D', 81);
    dtmb5415Meshes.(lvlNames{il}) = parse_and_mesh_iges(dtmbIges, cfg);
end
bench.DTMB5415 = summarize_benchmark('DTMB5415', dtmb5415Meshes, 1025.0, gStd, 6.150, 7.595, 2.004, ...
    'SIMMAN 2008 DTMB 5415 Official IGES Scaled to Full-Scale 142.0 m Combatant', ...
    dtmbIges, 8435.0, 18.0, 0.0);

% Save MAT archive & write provenance CSV + Markdown summary
save(outMatPath, 'bench', '-v7.3');
write_provenance_reports(bench, provDir);
fprintf('=== Benchmark Hull Certification Complete. Saved to %s ===\n', outMatPath);
end

% =========================================================================
function B = summarize_benchmark(name, meshes, rho, g, Tdes, KGpub, GMtarget, sourceDesc, igesFile, volRef, ~, ~)
lvls = {'Coarse', 'Medium', 'Fine'};
waveCalm = struct('model','CalmWater','H',0,'lambda',100,'k',2*pi/100,'chi',0,'xc',0);

% Evaluate Fine mesh first to establish exact KM_T and LCB
mFine = meshes.Fine;
KGinit = KGpub;
if isnan(KGinit), KGinit = Tdes; end
pTmp = struct('rho', rho, 'g', g, 'xG', [0; 0; KGinit], 'XG0', [0; 0; KGinit - Tdes], 'W', 1.0);
hTmp = integrate_curved_wave_hydrostatics(mFine, [0;0;0], pTmp, waveCalm, struct('nSubSplit',2,'computeJacobian',true));
Wfine = rho * g * hTmp.volWet;
pTmp.W = Wfine;
pTmp.xG(1)  = hTmp.COB(1);
pTmp.XG0(1) = hTmp.COB(1);
eqTmp = solve_freetrim_equilibrium(mFine, 0.0, pTmp, waveCalm, struct('mode','FreeTrim'));
KM_T_fine = eqTmp.GM_eff + KGinit;

if isnan(KGpub)
    KGuse = KM_T_fine - GMtarget;
else
    KGuse = KGpub;
end

B.name        = name;
B.sourceDesc  = sourceDesc;
B.igesFile    = igesFile;
B.sha256      = compute_file_sha256(igesFile);
B.rho         = rho;
B.g           = g;
B.Tdesign     = Tdes;
B.KG          = KGuse;
B.KG_matchedGM = KM_T_fine - GMtarget;
B.GM_target   = GMtarget;
B.volPublished_m3 = volRef;
B.meshes      = meshes;

for il = 1:numel(lvls)
    lv = lvls{il};
    m  = meshes.(lv);
    ph = struct('rho', rho, 'g', g, 'xG', [0; 0; KGuse], 'XG0', [0; 0; KGuse - Tdes], 'W', 1.0);
    h0 = integrate_curved_wave_hydrostatics(m, [0;0;0], ph, waveCalm, struct('nSubSplit',2,'computeJacobian',true));
    Wk = rho * g * h0.volWet;
    ph.W = Wk;
    ph.xG(1)  = h0.COB(1);
    ph.XG0(1) = h0.COB(1);
    eq0 = solve_freetrim_equilibrium(m, 0.0, ph, waveCalm, struct('mode','FreeTrim'));
    KMk = eq0.GM_eff + KGuse;
    KBk = h0.COB(3) + Tdes;
    BMk = KMk - KBk;

    % Also store matched-GM phys struct
    phGM = ph;
    KGgm = KMk - GMtarget;
    phGM.xG(3)  = KGgm;
    phGM.XG0(3) = KGgm - Tdes;

    st = struct();
    st.level         = lv;
    st.nVertices     = m.cert.nVertices;
    st.nFaces        = m.cert.nFaces;
    st.nClosureFaces = m.cert.nClosureFaces;
    st.isWatertight  = m.cert.isWatertight;
    st.nBoundaryEdges= m.cert.nBoundaryEdges;
    st.nNonManifold  = m.cert.nNonManifoldEdges;
    st.euler         = m.cert.eulerCharacteristic;
    st.closureRelErr = m.cert.normalClosureRelErr;
    st.vol_m3        = h0.volWet;
    st.disp_t        = h0.volWet * rho / 1000.0;
    st.W_N           = Wk;
    st.LCB_m         = h0.COB(1);
    st.KB_m          = KBk;
    st.AWP_m2        = h0.areaWP;
    st.BMT_m         = BMk;
    st.KMT_m         = KMk;
    st.GM_at_KG_m    = eq0.GM_eff;
    st.volDiffPct    = 100.0 * (h0.volWet - volRef) / volRef;
    st.phys          = ph;
    st.physMatchedGM = phGM;
    B.stats.(lv)     = st;

    fprintf('  %-12s [%-6s]: WT=%d (F=%5d, bnd=%d, nm=%d, cls=%.1e) | Vol=%10.4f m^3 (%+5.2f%%) | LCB=%+7.3f m | KB=%6.3f m | KM_T=%7.4f m | GM=%7.4f m\n', ...
        name, lv, st.isWatertight, st.nFaces, st.nBoundaryEdges, st.nNonManifold, st.closureRelErr, ...
        st.vol_m3, st.volDiffPct, st.LCB_m, st.KB_m, st.KMT_m, st.GM_at_KG_m);
end

B.defaultLevel = 'Medium';
B.mesh         = meshes.Medium;
B.phys         = B.stats.Medium.phys;
B.physMatchedGM = B.stats.Medium.physMatchedGM;
end

function hexHash = compute_file_sha256(fp)
if isempty(fp) || ~exist(fp, 'file')
    hexHash = 'ANALYTICAL_CLOSED_FORM_NO_EXTERNAL_CAD';
    return;
end
fpWin = strrep(fp, '/', '\');
[st, cmdOut] = system(sprintf('certutil -hashfile "%s" SHA256', fpWin));
if st == 0
    lines = splitlines(strtrim(cmdOut));
    for k = 1:numel(lines)
        cand = lower(regexprep(strtrim(lines{k}), '\s+', ''));
        if numel(cand) == 64 && all(ismember(cand, ['0':'9', 'a':'f']))
            hexHash = cand;
            return;
        end
    end
end
hexHash = 'SHA256_UNAVAILABLE';
end

function write_provenance_reports(bench, provDir)
names = fieldnames(bench);
lvls  = {'Coarse', 'Medium', 'Fine'};

csvPath = fullfile(provDir, 'Benchmark_Geometry_Provenance_and_Certification.csv');
fid = fopen(csvPath, 'w');
fprintf(fid, 'Vessel,MeshLevel,Vertices,Faces,ClosureFaces,Watertight,BoundaryEdges,NonManifoldEdges,EulerChar,NormalClosureRelErr,T_design_m,Rho_kgm3,Vol_m3,VolRef_m3,VolDiff_pct,Disp_t,LCB_m,KB_m,AWP_m2,BMT_m,KMT_m,KG_m,GM_m,GM_target_m,SourceSHA256\n');

for i = 1:numel(names)
    B = bench.(names{i});
    for j = 1:numel(lvls)
        s = B.stats.(lvls{j});
        fprintf(fid, '%s,%s,%d,%d,%d,%d,%d,%d,%d,%.3e,%.4f,%.1f,%.6f,%.6f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s\n', ...
            B.name, s.level, s.nVertices, s.nFaces, s.nClosureFaces, s.isWatertight, ...
            s.nBoundaryEdges, s.nNonManifold, s.euler, s.closureRelErr, ...
            B.Tdesign, B.rho, s.vol_m3, B.volPublished_m3, s.volDiffPct, s.disp_t, ...
            s.LCB_m, s.KB_m, s.AWP_m2, s.BMT_m, s.KMT_m, B.KG, s.GM_at_KG_m, B.GM_target, B.sha256);
    end
end
fclose(fid);

% Write human-readable provenance sheet Markdown
mdPath = fullfile(provDir, 'Benchmark_Provenance_Sheets.md');
fmd = fopen(mdPath, 'w');
fprintf(fmd, '# Benchmark Hull Geometry Provenance and Watertightness Certification\n\n');
fprintf(fmd, 'All benchmark geometries were parsed and meshed directly in locally installed Base MATLAB R2026b (`parse_and_mesh_iges.m` / `certify_watertight_mesh.m`).\n\n');
for i = 1:numel(names)
    B = bench.(names{i});
    sF = B.stats.Fine;
    fprintf(fmd, '## %d. %s\n', i, B.name);
    fprintf(fmd, '- **Reference Source:** %s\n', B.sourceDesc);
    if ~isempty(B.igesFile)
        [~, fn, ext] = fileparts(B.igesFile);
        fprintf(fmd, '- **CAD Filename:** `%s%s`\n', fn, ext);
    else
        fprintf(fmd, '- **CAD Filename:** Analytical parametric box geometry\n');
    end
    fprintf(fmd, '- **SHA-256 Checksum:** `%s`\n', B.sha256);
    fprintf(fmd, '- **Fluid Density / Gravity:** `%.1f kg/m^3`, `%.5f m/s^2`\n', B.rho, B.g);
    fprintf(fmd, '- **Design Draft / KG / Target GM:** `T = %.4f m`, `KG = %.4f m`, `GM_target = %.4f m`\n', B.Tdesign, B.KG, B.GM_target);
    fprintf(fmd, '- **Fine-Mesh Topology Audit:** `Watertight = %d`, `V = %d`, `F = %d` (`Closure = %d`), `BoundaryEdges = %d`, `NonManifoldEdges = %d`, `Euler = %d`, `NormalClosureRelErr = %.2e`\n', ...
        sF.isWatertight, sF.nVertices, sF.nFaces, sF.nClosureFaces, sF.nBoundaryEdges, sF.nNonManifold, sF.euler, sF.closureRelErr);
    fprintf(fmd, '- **Fine-Mesh Calm-Water Hydrostatics:** `Vol = %.4f m^3` (`%+0.3f%%` vs. reference `%.4f m^3`), `LCB = %+.4f m`, `KB = %.4f m`, `A_WP = %.3f m^2`, `BM_T = %.4f m`, `KM_T = %.4f m`, `GM = %.4f m`\n\n', ...
        sF.vol_m3, sF.volDiffPct, B.volPublished_m3, sF.LCB_m, sF.KB_m, sF.AWP_m2, sF.BMT_m, sF.KMT_m, sF.GM_at_KG_m);
end
fclose(fmd);
end
