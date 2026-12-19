function res = run_sgisc_mesh_sensitivity(caseId, outRootDir)
%RUN_SGISC_MESH_SENSITIVITY Phase 12 reviewer-response computation.
% Evaluates IMO SGISC Level 1/2 indices for the KCS on the Medium and Fine
% certified meshes to quantify how mesh-level discretization of the hull
% geometry propagates into regulatory indices (the Phase 6/7 SGISC runs used
% the Coarse mesh, whose calm-water GM at the published KG = 13.674 m is
% 1.483 m versus 1.316 m on the Fine mesh and 1.320 m published).
%
% caseId : one of
%   'MED_NOM'   Medium mesh, published KG, FreeTrim, QuasiStaticWave
%   'FINE_NOM'  Fine mesh,   published KG, FreeTrim, QuasiStaticWave
%   'FINE_KGm20' Fine mesh, KG - 0.20 m
%   'FINE_KGp20' Fine mesh, KG + 0.20 m
%   'FINE_FIXED' Fine mesh, published KG, FixedTrim
%   'FINE_WFK'  Fine mesh, published KG, WheelerFK pressure
% Each case is independent so cases can run in separate MATLAB processes.

if nargin < 2 || isempty(outRootDir), outRootDir = 'D:/JNAMT'; end
srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(srcDir, fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

outDir = fullfile(outRootDir, '11_Uncertainty_Analysis', 'SGISC_Mesh_Sensitivity');
if ~exist(outDir, 'dir'), mkdir(outDir); end

rng(20261209, 'twister');
tStart = tic;
bench = certify_benchmark_hulls(false);

cfgKCS = struct('Lpp',230.0, 'B',32.20, 'D',17.20, 'd',10.80, 'd_full',11.00, ...
                'CM',0.94, 'Ak_m2',64.00, 'Vs_kn',24.0, 'Tr_s',25.10, ...
                'isPassenger',false, 'sharpBilge',false);

switch caseId
    case 'MED_NOM',    lv = 'Medium'; dKG = 0.0;  tMode = 'FreeTrim';  wMod = 'QuasiStaticWave';
    case 'FINE_NOM',   lv = 'Fine';   dKG = 0.0;  tMode = 'FreeTrim';  wMod = 'QuasiStaticWave';
    case 'FINE_KGm20', lv = 'Fine';   dKG = -0.2; tMode = 'FreeTrim';  wMod = 'QuasiStaticWave';
    case 'FINE_KGp20', lv = 'Fine';   dKG = +0.2; tMode = 'FreeTrim';  wMod = 'QuasiStaticWave';
    case 'FINE_FIXED', lv = 'Fine';   dKG = 0.0;  tMode = 'FixedTrim'; wMod = 'QuasiStaticWave';
    case 'FINE_WFK',   lv = 'Fine';   dKG = 0.0;  tMode = 'FreeTrim';  wMod = 'WheelerFK';
    otherwise, error('run_sgisc_mesh_sensitivity:badCase', 'Unknown caseId %s', caseId);
end

m = bench.KCS.meshes.(lv);
p = bench.KCS.stats.(lv).phys;            % published KG = 13.674 m
p.xG(3)  = p.xG(3)  + dKG;
p.XG0(3) = p.XG0(3) + dKG;

% Same natural-period scaling convention as run_uncertainty.m (Tr ~ 1/sqrt(GM)),
% anchored at the published Tr = 25.10 s for the published loading.
GM_nom = 1.316;
cfgK = cfgKCS;
cfgK.Tr_s = 25.10 * sqrt(GM_nom / max(0.25, GM_nom - dKG));

sg = evaluate_imo_sgisc(m, p, cfgK, struct('mode', tMode, 'waveModel', wMod, ...
                                           'computePR2_C2', true, 'nSubSplit', 1));

res = struct();
res.caseId   = caseId;
res.meshLevel= lv;
res.nFaces   = m.cert.nFaces;
res.dKG_m    = dKG;
res.KG_m     = p.xG(3);
res.trimMode = tMode;
res.waveModel= wMod;
res.Tr_s     = cfgK.Tr_s;
res.GM_calm_m   = sg.PR1.GM_m;
res.PL1_GMmin_m = sg.PL1.GMmin_m;   res.PL1_pass = double(sg.PL1.pass);
res.PL2_CR1     = sg.PL2.CR1;       res.PL2_CR2  = sg.PL2.CR2;  res.PL2_pass = double(sg.PL2.pass);
res.PR1_dGM_over_GM = sg.PR1.dGM_over_GM; res.PR1_pass = double(sg.PR1.pass);
res.PR2_C1      = sg.PR2.C1;        res.PR2_C2   = sg.PR2.C2;   res.PR2_pass = double(sg.PR2.pass);
res.runtime_s   = toc(tStart);
res.matlabVersion = version;
res.sg = sg;

save(fullfile(outDir, sprintf('SGISC_%s.mat', caseId)), 'res');
fprintf('SGISC_CASE %s | %s (%d faces) | KG=%.3f | %s | %s | GM=%.4f | PL1 GMmin=%.3f | PL2 CR1=%.4f CR2=%.4f pass=%d | PR1 dGM/GM=%.3f | PR2 C1=%.3f C2=%.4f pass=%d | %.1f s\n', ...
    caseId, lv, res.nFaces, res.KG_m, tMode, wMod, res.GM_calm_m, res.PL1_GMmin_m, ...
    res.PL2_CR1, res.PL2_CR2, res.PL2_pass, res.PR1_dGM_over_GM, res.PR2_C1, res.PR2_C2, res.PR2_pass, res.runtime_s);
end
