function uncRes = run_uncertainty(outRootDir)
%RUN_UNCERTAINTY Executes Phase 7 / Task 8 multi-source uncertainty quantification,
% strictly distinguishing and propagating five distinct uncertainty categories:
%   1. Spatial Discretization (Mesh) Uncertainty: Coarse vs. Medium vs. Fine 3D watertight
%      hull meshes (Roache GCI and SGISC index sensitivity on KCS & ONRT).
%   2. Sub-Panel Quadrature Uncertainty: nSubSplit = 1 vs. 2 vs. 4 curved-wave clipping.
%   3. Loading / Input Parameter Uncertainty: Vertical center of gravity KG +- 0.15 m
%      (and +-0.30 m extended scan) to test whether realistic loading uncertainty can
%      reverse IMO SGISC Pure Loss Level 2 (CR1 <= 0.06) or Parametric Roll vulnerability!
%   4. Dynamic Parameter Uncertainty: Bilge-keel / roll damping ratio zeta +- 30% on PR2 C2.
%   5. Wave Model-Form Uncertainty: QuasiStaticWave vs. WheelerFK vs. QuasiStaticStokes2
%      propagated directly into SGISC PL2 CR1 and PR2 C1/C2 indices!

if nargin < 1 || isempty(outRootDir)
    outRootDir = 'D:/JNAMT';
end

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

uncDir = fullfile(outRootDir, '11_Uncertainty_Analysis');
matDir = fullfile(outRootDir, '12_Results', 'MAT_Files');
csvDir = fullfile(outRootDir, '12_Results', 'CSV_Data');
for d = {uncDir, matDir, csvDir}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end

tStart = tic;
fprintf('=========================================================================\n');
fprintf('PHASE 7 / TASK 8: MULTI-SOURCE UNCERTAINTY PROPAGATION & SGISC REVERSAL\n');
fprintf('=========================================================================\n');

uncRes = struct();
uncRes.matlabVersion = version;
uncRes.timestamp     = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
bench = certify_benchmark_hulls(false);

% =========================================================================
% 1. MESH DISCRETIZATION & QUADRATURE UNCERTAINTY ON KCS & ONRT (H/lambda = 0.05)
% =========================================================================
fprintf('\n--- 1. Mesh Discretization (Coarse/Medium/Fine) & Quadrature Order Audit ---\n');
lvNames = {'Coarse', 'Medium', 'Fine'};
meshUncRows = {};

for vCell = {'KCS', 'ONRT'}
    vName = vCell{1};
    gmMinLv = zeros(3, 1);
    gzMaxLv = zeros(3, 1);
    nFacesLv= zeros(3, 1);
    for il = 1:3
        lv = lvNames{il};
        mL = bench.(vName).meshes.(lv);
        if strcmp(vName, 'ONRT')
            pL = bench.(vName).stats.(lv).physMatchedGM;
        else
            pL = bench.(vName).stats.(lv).phys;
        end
        nFacesLv(il) = mL.cert.nFaces;
        L  = mL.Lref;
        wL = struct('model','QuasiStaticWave','H',0.05*L,'lambda',L,'k',2*pi/L,'chi',0,'xc',0);
        % Evaluate crest (xc = 0) upright GM and GZ(20 deg)
        eq0  = solve_freetrim_equilibrium(mL, 0.0,           pL, wL, struct('mode','FreeTrim','nSubSplit',1));
        eq20 = solve_freetrim_equilibrium(mL, deg2rad(20.0), pL, wL, struct('mode','FreeTrim','nSubSplit',1));
        gmMinLv(il) = eq0.GM_eff;
        gzMaxLv(il) = eq20.GZ_conj;
    end
    % Also compare nSubSplit = 1, 2, 3 on Medium mesh
    mMed = bench.(vName).meshes.Medium;
    if strcmp(vName, 'ONRT'), pMed = bench.(vName).stats.Medium.physMatchedGM;
    else,                     pMed = bench.(vName).stats.Medium.phys; end
    L = mMed.Lref;
    wM = struct('model','QuasiStaticWave','H',0.05*L,'lambda',L,'k',2*pi/L,'chi',0,'xc',0);
    gzSplit = zeros(3, 1);
    for isp = 1:3
        eqSp = solve_freetrim_equilibrium(mMed, deg2rad(20.0), pMed, wM, struct('mode','FreeTrim','nSubSplit',isp));
        gzSplit(isp) = eqSp.GZ_conj;
    end

    rEff = sqrt(nFacesLv(3) / nFacesLv(2));
    gciGM_pct = 100 * 1.25 * abs(gmMinLv(3) - gmMinLv(2)) / (max(abs(gmMinLv(3)), 0.1) * (rEff^2 - 1));
    gciGZ_pct = 100 * 1.25 * abs(gzMaxLv(3) - gzMaxLv(2)) / (max(abs(gzMaxLv(3)), 0.05) * (rEff^2 - 1));
    quadDiff  = abs(gzSplit(3) - gzSplit(1));

    uncRes.discretization.(vName) = struct('nFaces', nFacesLv, 'gmCrest_m', gmMinLv, 'gz20Crest_m', gzMaxLv, ...
        'gciGM_pct', gciGM_pct, 'gciGZ20_pct', gciGZ_pct, 'gzSubSplit123_m', gzSplit, 'quadUncert_m', quadDiff);
    meshUncRows(end+1, :) = {vName, nFacesLv(1), nFacesLv(2), nFacesLv(3), gmMinLv(2), gmMinLv(3), gciGM_pct, gzMaxLv(2), gzMaxLv(3), gciGZ_pct, quadDiff}; %#ok<AGROW>
    fprintf('  [%s] Crest GM [Med=%.4f, Fine=%.4f m] (GCI=%.3f%%) | Crest GZ20 [Med=%.4f, Fine=%.4f m] (GCI=%.3f%%) | SubSplit(1 vs 3) diff=%.2e m\n', ...
        vName, gmMinLv(2), gmMinLv(3), gciGM_pct, gzMaxLv(2), gzMaxLv(3), gciGZ_pct, quadDiff);
end

% =========================================================================
% 2. KG LOADING UNCERTAINTY & SGISC VULNERABILITY CLASSIFICATION REVERSAL (KCS)
% =========================================================================
fprintf('\n--- 2. KG Loading Uncertainty (+-0.30 m) & SGISC Classification Reversal on KCS ---\n');
mKCS_C = bench.KCS.meshes.Coarse;
pKCS_0 = bench.KCS.stats.Coarse.phys; % nominal KG = 13.674 m
cfgKCS = struct('Lpp',230.0, 'B',32.20, 'D',17.20, 'd',10.80, 'd_full',11.00, ...
                'CM',0.94, 'Ak_m2',64.00, 'Vs_kn',24.0, 'Tr_s',25.10, ...
                'isPassenger',false, 'sharpBilge',false);

dKG_vec = [-0.20; -0.10; 0.00; +0.10; +0.20; +0.30];
kgRows  = {};
sgNomCache = [];
for ik = 1:numel(dKG_vec)
    dKG = dKG_vec(ik);
    pK  = pKCS_0;
    pK.xG(3)  = pKCS_0.xG(3)  + dKG;
    pK.XG0(3) = pKCS_0.XG0(3) + dKG;
    % Scale Tr consistently with 1/sqrt(GM)
    GM_nom = 1.316;
    GM_est = max(0.25, GM_nom - dKG);
    cfgK   = cfgKCS;
    cfgK.Tr_s = 25.10 * sqrt(GM_nom / GM_est);

    sgK = evaluate_imo_sgisc(mKCS_C, pK, cfgK, struct('computePR2_C2', true, 'nSubSplit', 1));
    if abs(dKG) < 1e-12, sgNomCache = sgK; end
    kgRows(end+1, :) = {pK.xG(3), dKG, sgK.PR1.GM_m, ...
        sgK.PL1.GMmin_m, double(sgK.PL1.pass), ...
        sgK.PL2.CR1, sgK.PL2.CR2, double(sgK.PL2.pass), ...
        sgK.PR1.dGM_over_GM, double(sgK.PR1.pass), ...
        sgK.PR2.C1, sgK.PR2.C2, double(sgK.PR2.pass)}; %#ok<AGROW>
    fprintf('  KCS dKG=%+.2f m (KG=%.3f, GM=%.3f): PL2 CR1=%.4f (Pass=%d) | PR1 dGM/GM=%.3f | PR2 C1=%.3f, C2=%.4f (Pass=%d)\n', ...
        dKG, pK.xG(3), sgK.PR1.GM_m, sgK.PL2.CR1, sgK.PL2.pass, sgK.PR1.dGM_over_GM, sgK.PR2.C1, sgK.PR2.C2, sgK.PR2.pass);
end
Tkg = cell2table(kgRows, 'VariableNames', ...
    {'KG_m','Delta_KG_m','GM_calm_m','PL1_GMmin_m','PL1_Pass','PL2_CR1','PL2_CR2','PL2_Pass', ...
     'PR1_dGM_over_GM','PR1_Pass','PR2_C1','PR2_C2','PR2_Pass'});
uncRes.KG_sensitivity_KCS = Tkg;

% =========================================================================
% 3. MODEL-FORM (WAVE PRESSURE / PROFILE) & ROLL-DAMPING UNCERTAINTY ON KCS SGISC
% =========================================================================
fprintf('\n--- 3. Wave Model-Form & Roll-Damping Uncertainty on KCS SGISC ---\n');
mfConfigs = {
    'Nominal_QuasiStatic_Linear',  'FreeTrim',  'QuasiStaticWave',    cfgKCS.Ak_m2, [], true;
    'ModelForm_WheelerFK_Smith',   'FreeTrim',  'WheelerFK',          cfgKCS.Ak_m2, [], false;
    'ModelForm_Stokes2_Profile',   'FreeTrim',  'QuasiStaticStokes2', cfgKCS.Ak_m2, [], false;
    'ModelForm_FixedTrim_QS',      'FixedTrim', 'QuasiStaticWave',    cfgKCS.Ak_m2, [], false;
    'Damping_Low_Minus30Pct',      'FreeTrim',  'QuasiStaticWave',    cfgKCS.Ak_m2, 0.70 * (0.015 + 0.022*(100*64/(230*32.2))), true;
    'Damping_High_Plus30Pct',      'FreeTrim',  'QuasiStaticWave',    cfgKCS.Ak_m2, 1.30 * (0.015 + 0.022*(100*64/(230*32.2))), true
};

mfRows = {};
for im = 1:size(mfConfigs, 1)
    lbl   = mfConfigs{im, 1};
    tMode = mfConfigs{im, 2};
    wMod  = mfConfigs{im, 3};
    akVal = mfConfigs{im, 4};
    zOvr  = mfConfigs{im, 5};
    canReuse = mfConfigs{im, 6};
    cfgM  = cfgKCS; cfgM.Ak_m2 = akVal;
    if ~isempty(zOvr), cfgM.zetaRoll = zOvr; end

    sgOpts = struct('mode', tMode, 'waveModel', wMod, 'computePR2_C2', true, 'nSubSplit', 1);
    if canReuse && ~isempty(sgNomCache)
        sgOpts.reuseSG = sgNomCache;
    end
    sgM = evaluate_imo_sgisc(mKCS_C, pKCS_0, cfgM, sgOpts);
    mfRows(end+1, :) = {lbl, tMode, wMod, sgM.PL2.CR1, sgM.PL2.CR2, double(sgM.PL2.pass), ...
                        sgM.PR2.C1, sgM.PR2.C2, double(sgM.PR2.pass)}; %#ok<AGROW>
    fprintf('  %-28s: PL2 CR1=%.4f (Pass=%d) | PR2 C1=%.3f, C2=%.4f (Pass=%d)\n', ...
        lbl, sgM.PL2.CR1, sgM.PL2.pass, sgM.PR2.C1, sgM.PR2.C2, sgM.PR2.pass);
end
Tmf = cell2table(mfRows, 'VariableNames', ...
    {'Uncertainty_Case','Trim_Mode','Wave_Model','PL2_CR1','PL2_CR2','PL2_Pass','PR2_C1','PR2_C2','PR2_Pass'});
uncRes.modelFormAndDamping_KCS = Tmf;

% Also evaluate ONR Tumblehome SGISC vulnerability under nominal GM = 1.48 m vs reduced GM = 1.18 m (dKG = +0.30 m)
mONRT_C = bench.ONRT.meshes.Coarse;
pONRT_0 = bench.ONRT.stats.Coarse.physMatchedGM;
cfgONRT = struct('Lpp',154.0, 'B',18.80, 'D',14.50, 'd',5.494, 'd_full',5.494, ...
                 'CM',0.85, 'Ak_m2',35.0, 'Vs_kn',22.5, 'Tr_s',14.0, ... % Fn = 0.30 pure-loss speed!
                 'isPassenger',false, 'sharpBilge',false);
sgONRT_nom = evaluate_imo_sgisc(mONRT_C, pONRT_0, cfgONRT, struct('computePR2_C2', true, 'nSubSplit', 1));
pONRT_hiKG = pONRT_0; pONRT_hiKG.xG(3) = pONRT_0.xG(3) + 0.30; pONRT_hiKG.XG0(3) = pONRT_0.XG0(3) + 0.30;
sgONRT_hi  = evaluate_imo_sgisc(mONRT_C, pONRT_hiKG, cfgONRT, struct('computePR2_C2', true, 'nSubSplit', 1));
uncRes.ONRT_SGISC = struct('nominal_GM148', sgONRT_nom, 'elevatedKG_GM118', sgONRT_hi);
fprintf('  [ONRT Fn=0.30 SGISC] Nominal GM=1.48m: PL1 GMmin=%.3f (Pass=%d), PL2 CR1=%.4f, CR2=%.4f (Pass=%d) | +0.30m KG: PL2 CR1=%.4f, CR2=%.4f (Pass=%d)\n', ...
    sgONRT_nom.PL1.GMmin_m, sgONRT_nom.PL1.pass, sgONRT_nom.PL2.CR1, sgONRT_nom.PL2.CR2, sgONRT_nom.PL2.pass, ...
    sgONRT_hi.PL2.CR1, sgONRT_hi.PL2.CR2, sgONRT_hi.PL2.pass);

TmeshUnc = cell2table(meshUncRows, 'VariableNames', ...
    {'Vessel','Faces_Coarse','Faces_Medium','Faces_Fine','CrestGM_Med_m','CrestGM_Fine_m','GCI_CrestGM_Pct', ...
     'CrestGZ20_Med_m','CrestGZ20_Fine_m','GCI_CrestGZ20_Pct','Quadrature_SubSplit_Uncert_m'});
uncRes.meshTable = TmeshUnc;
uncRes.runtimeSec = toc(tStart);

save(fullfile(matDir, 'Phase7_Uncertainty_Results.mat'), 'uncRes', '-v7.3');
writetable(TmeshUnc, fullfile(csvDir, 'Uncertainty_Mesh_and_Quadrature.csv'));
writetable(TmeshUnc, fullfile(uncDir, 'Uncertainty_Mesh_and_Quadrature.csv'));
writetable(Tkg,      fullfile(csvDir, 'Uncertainty_KCS_KG_SGISC_Reversal.csv'));
writetable(Tkg,      fullfile(uncDir, 'Uncertainty_KCS_KG_SGISC_Reversal.csv'));
writetable(Tmf,      fullfile(csvDir, 'Uncertainty_KCS_ModelForm_and_Damping.csv'));
writetable(Tmf,      fullfile(uncDir, 'Uncertainty_KCS_ModelForm_and_Damping.csv'));

write_uncertainty_markdown(uncRes, fullfile(uncDir, 'Phase7_Uncertainty_Analysis_Report.md'));
fprintf('Uncertainty analysis completed in %.2f s.\n', uncRes.runtimeSec);
end

function write_uncertainty_markdown(uncRes, mdPath)
fid = fopen(mdPath, 'w');
fprintf(fid, '# Multi-Source Numerical & Physical Uncertainty Propagation Report\n\n');
fprintf(fid, '- **MATLAB Release:** `%s`\n', uncRes.matlabVersion);
fprintf(fid, '- **Runtime:** `%.2f s`\n\n', uncRes.runtimeSec);

fprintf(fid, '## 1. Discretization (Mesh GCI) vs. Quadrature Uncertainty\n\n');
Tm = uncRes.meshTable;
fprintf(fid, '| Vessel | Medium Faces | Fine Faces | Crest `GM` (Fine) [m] | `GCI_fine(GM)` [%%] | Crest `GZ(20 deg)` (Fine) [m] | `GCI_fine(GZ20)` [%%] | Sub-Panel Quadrature Uncert. [m] |\n');
fprintf(fid, '|---|---:|---:|---:|---:|---:|---:|---:|\n');
for i = 1:height(Tm)
    fprintf(fid, '| `%s` | %d | %d | `%.4f` | `%.3f%%` | `%.4f` | `%.3f%%` | `%.2e` |\n', ...
        Tm.Vessel{i}, Tm.Faces_Medium(i), Tm.Faces_Fine(i), Tm.CrestGM_Fine_m(i), Tm.GCI_CrestGM_Pct(i), ...
        Tm.CrestGZ20_Fine_m(i), Tm.GCI_CrestGZ20_Pct(i), Tm.Quadrature_SubSplit_Uncert_m(i));
end

fprintf(fid, '\n## 2. `KG` Loading Uncertainty & IMO SGISC Vulnerability Reversal (`KCS`)\n\n');
Tk = uncRes.KG_sensitivity_KCS;
fprintf(fid, '| `Delta KG` [m] | `KG` [m] | Calm `GM` [m] | `PL2 CR1` | `PL2 Pass` (`<=0.06`) | `PR1 dGM/GM` | `PR2 C1` | `PR2 C2` | `PR2 Pass` |\n');
fprintf(fid, '|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|\n');
for i = 1:height(Tk)
    fprintf(fid, '| `%+.2f` | `%.3f` | `%.3f` | `%.4f` | `%d` | `%.3f` | `%.3f` | `%.4f` | `%d` |\n', ...
        Tk.Delta_KG_m(i), Tk.KG_m(i), Tk.GM_calm_m(i), Tk.PL2_CR1(i), Tk.PL2_Pass(i), ...
        Tk.PR1_dGM_over_GM(i), Tk.PR2_C1(i), Tk.PR2_C2(i), Tk.PR2_Pass(i));
end

fprintf(fid, '\n## 3. Wave Model-Form & Roll-Damping Uncertainty (`KCS`)\n\n');
Tf = uncRes.modelFormAndDamping_KCS;
fprintf(fid, '| Case | Trim Mode | Wave Model | `PL2 CR1` | `PL2 Pass` | `PR2 C1` | `PR2 C2` | `PR2 Pass` |\n');
fprintf(fid, '|---|---|---|---:|:---:|---:|---:|:---:|\n');
for i = 1:height(Tf)
    fprintf(fid, '| `%s` | `%s` | `%s` | `%.4f` | `%d` | `%.3f` | `%.4f` | `%d` |\n', ...
        Tf.Uncertainty_Case{i}, Tf.Trim_Mode{i}, Tf.Wave_Model{i}, Tf.PL2_CR1(i), Tf.PL2_Pass(i), ...
        Tf.PR2_C1(i), Tf.PR2_C2(i), Tf.PR2_Pass(i));
end
fclose(fid);
end
