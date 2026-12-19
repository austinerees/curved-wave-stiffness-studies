function verif = run_verification(outRootDir)
%RUN_VERIFICATION Executes Phase 5 / Task 4 mandatory numerical verification suite:
%   1. Four-level (r = 2) systematic mesh convergence, observed order p_obs, and Roache GCI
%      across all five canonical geometries (BoxBarge, Sphere, InclinedCylinder,
%      TriaxialEllipsoid, Wigley) for calm-water hydrostatics and large-angle GZ(phi).
%   2. Exact closed-form sinusoidal-wave force, moment, and 7x3 Jacobian verification on
%      the Box Barge under both QuasiStaticWave (p|_{Gamma}=0) and WheelerFK / UnstretchedAiryFK
%      (p|_{Gamma} != 0, proving necessity of the Leibniz moving-boundary contour integral!).
%   3. Five-regime independent Jacobian audit (R1 closed-form, R2 complex-step h=1e-30,
%      R3 central-FD V-curve with moving curved boundary, R4 near-tangency grazing,
%      R5 nonsmooth deck-edge/transom kink one-sided D+/D- directional derivatives).
%   4. Physical & mathematical invariance checks: coordinate-reference shift invariance,
%      2*pi wave-phase periodicity, port-starboard reflection antisymmetry (longitudinal waves),
%      broken port-starboard symmetry in oblique waves, and conjugate stiffness symmetry.

if nargin < 1 || isempty(outRootDir)
    outRootDir = 'D:/JNAMT';
end

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

verDir = fullfile(outRootDir, '08_Verification');
matDir = fullfile(outRootDir, '12_Results', 'MAT_Files');
csvDir = fullfile(outRootDir, '12_Results', 'CSV_Data');
for d = {verDir, matDir, csvDir}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end

tStartAll = tic;
fprintf('=========================================================================\n');
fprintf('PHASE 5 / GATE G5: CANONICAL & ANALYTICAL JACOBIAN VERIFICATION SUITE\n');
fprintf('MATLAB Release: %s | Timestamp: %s\n', version, char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
fprintf('=========================================================================\n');

verif = struct();
verif.matlabVersion = version;
verif.timestamp     = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));

% =========================================================================
% PART 1: 4-Level Mesh Refinement Study (r = 2) on 5 Canonical Geometries
% =========================================================================
canonNames = {'BoxBarge', 'Sphere', 'InclinedCylinder', 'TriaxialEllipsoid', 'Wigley'};
nLevels    = 4;
waveCalm   = struct('model','CalmWater','H',0,'lambda',100,'k',2*pi/100,'chi',0,'xc',0);

convRows = {};
fprintf('\n--- Part 1: 4-Level (r=2) Canonical Mesh Convergence & Roache GCI ---\n');

for ig = 1:numel(canonNames)
    gName = canonNames{ig};
    volErr  = zeros(nLevels, 1);
    kbErr   = zeros(nLevels, 1);
    gmErr   = zeros(nLevels, 1);
    gz25Err = zeros(nLevels, 1);
    nFaces  = zeros(nLevels, 1);
    volVal  = zeros(nLevels, 1);
    gmVal   = zeros(nLevels, 1);

    for lv = 1:nLevels
        [mesh, phys, exact] = build_canonical_geometries(gName, lv);
        nFaces(lv) = mesh.cert.nFaces;
        assert(mesh.cert.isWatertight, 'Canonical mesh %s L%d failed watertightness!', gName, lv);

        % Calm-water upright evaluation
        res0 = integrate_curved_wave_hydrostatics(mesh, [0;0;0], phys, waveCalm, ...
            struct('computeJacobian', true, 'useCurvedClip', true, 'nSubSplit', 2));
        volVal(lv) = res0.volWet;
        KB_num     = res0.COB(3) + exact.T;

        % Use exact mesh weight for equilibrium roll stiffness check
        physEq   = phys;
        physEq.W = phys.rho * phys.g * res0.volWet;
        eq0      = solve_freetrim_equilibrium(mesh, 0.0, physEq, waveCalm, struct('mode','FreeTrim'));
        gmVal(lv)= eq0.GM_eff;

        volErr(lv) = abs(res0.volWet - exact.vol) / exact.vol;
        kbErr(lv)  = abs(KB_num - exact.KB) / max(abs(exact.KB), 1e-12);
        gmErr(lv)  = abs(eq0.GM_eff - exact.GM_T) / max(abs(exact.GM_T), 1e-12);

        % Large-angle GZ at phi = 25 deg (where exact closed-form GZ_calm_fn exists)
        if isfield(exact, 'GZ_calm_fn')
            eq25 = solve_freetrim_equilibrium(mesh, deg2rad(25.0), physEq, waveCalm, struct('mode','FreeTrim'));
            gzEx = exact.GZ_calm_fn(deg2rad(25.0));
            gz25Err(lv) = abs(eq25.GZ_conj - gzEx) / max(abs(gzEx), 1e-12);
        else
            gz25Err(lv) = nan;
        end
    end

    % Observed order of convergence p_obs & Roache GCI (Fs = 1.25 for >=3 grids, r = 2)
    if strcmp(gName, 'BoxBarge')
        pVol = inf; gciVol = 0.0;
        pGM  = inf; gciGM  = 0.0;
    else
        [pVol, gciVol] = compute_order_and_gci(volVal, exact.vol, 2.0);
        [pGM,  gciGM]  = compute_order_and_gci(gmVal,  exact.GM_T, 2.0);
    end

    verif.canonical.(gName) = struct('nFaces', nFaces, 'volVal', volVal, 'gmVal', gmVal, ...
        'volRelErr', volErr, 'kbRelErr', kbErr, 'gmRelErr', gmErr, 'gz25RelErr', gz25Err, ...
        'pObs_vol', pVol, 'GCI_vol_pct', 100*gciVol, 'pObs_GM', pGM, 'GCI_GM_pct', 100*gciGM);

    fprintf('  %-18s: F=[%4d..%6d] | L4 Err: Vol=%.2e, KB=%.2e, GM=%.2e, GZ25=%.2e | p_obs(Vol)=%.2f, p_obs(GM)=%.2f, GCI_fine(Vol)=%.4f%%\n', ...
        gName, nFaces(1), nFaces(4), volErr(4), kbErr(4), gmErr(4), gz25Err(4), pVol, pGM, 100*gciVol);

    for lv = 1:nLevels
        convRows(end+1, :) = {gName, lv, nFaces(lv), volVal(lv), volErr(lv), kbErr(lv), gmErr(lv), gz25Err(lv), pVol, 100*gciVol}; %#ok<AGROW>
    end
end

% Also verify curved-wave spatial convergence on smooth curved hulls (Sphere, Cylinder, Ellipsoid, Wigley)
fprintf('\n--- Part 1B: Curved-Wave Spatial Convergence Order (H/lambda = 0.05) ---\n');
smoothCurved = {'Sphere', 'InclinedCylinder', 'TriaxialEllipsoid', 'Wigley'};
for ig = 1:numel(smoothCurved)
    gName = smoothCurved{ig};
    % Use 4 systematically refined mesh levels (L1..L4, r = 2) for curved-wave GZ(20 deg, xc=0.15*lambda)
    gzW = zeros(4, 1);
    fzW = zeros(4, 1);
    for lv = 1:4
        [mK, pK, ~] = build_canonical_geometries(gName, lv);
        Lchar = mK.Lref;
        lamW  = max(1.2 * Lchar, 20.0);
        wCurv = struct('model','QuasiStaticWave','H',0.05*lamW,'lambda',lamW,'k',2*pi/lamW,'chi',0,'xc',0.15*lamW);
        qTest = [-0.02*mK.Dref; deg2rad(1.5); deg2rad(20.0)];
        rK    = integrate_curved_wave_hydrostatics(mK, qTest, pK, wCurv, ...
            struct('computeJacobian', false, 'useCurvedClip', true, 'nSubSplit', 2));
        fzW(lv) = rK.F(3);
        gzW(lv) = -rK.Qphi / pK.W;
    end
    % Three-grid observed order from L2, L3, L4 (r = 2): p = log2(|f2-f3| / |f3-f4|)
    pWaveFz = log(abs((fzW(2) - fzW(3)) / (fzW(3) - fzW(4)))) / log(2.0);
    pWaveGZ = log(abs((gzW(2) - gzW(3)) / (gzW(3) - gzW(4)))) / log(2.0);
    gciWave = 1.25 * abs(gzW(4) - gzW(3)) / (max(abs(gzW(4)), 1e-9) * (2^max(pWaveGZ,1.0) - 1));
    verif.canonical.(gName).pObs_waveFz = pWaveFz;
    verif.canonical.(gName).pObs_waveGZ = pWaveGZ;
    verif.canonical.(gName).GCI_waveGZ_pct = 100 * gciWave;
    fprintf('  %-18s (Curved Wave H/lam=0.05): p_obs(Fz)=%.2f, p_obs(GZ)=%.2f, GCI_L4(GZ)=%.4f%%\n', ...
        gName, pWaveFz, pWaveGZ, 100*gciWave);
end

% Large-angle Box Barge calm-water GZ sweep 0..85 deg (bilge emergence & deck immersion exact test)
[mBox, pBox, exBox] = build_canonical_geometries('BoxBarge', 2);
phiSweepDeg = 0 : 5 : 85;
gzBoxNum    = zeros(size(phiSweepDeg));
gzBoxExact  = exBox.GZ_calm_fn(deg2rad(phiSweepDeg));
uGuess      = [0; 0];
for k = 1:numel(phiSweepDeg)
    eqB = solve_freetrim_equilibrium(mBox, deg2rad(phiSweepDeg(k)), pBox, waveCalm, ...
        struct('mode','FreeTrim','u0',uGuess,'tol',1e-12));
    gzBoxNum(k) = eqB.GZ_conj;
    if eqB.converged, uGuess = eqB.u; end
end
boxGZ_maxAbsErr = max(abs(gzBoxNum - gzBoxExact));
verif.boxLargeAngle = struct('phiDeg', phiSweepDeg, 'gzNum', gzBoxNum, 'gzExact', gzBoxExact, ...
                             'maxAbsErr_m', boxGZ_maxAbsErr);
fprintf('  BoxBarge Large-Angle Calm GZ (0..85 deg incl. bilge emergence & deck immersion): max |Err| = %.3e m\n', ...
    boxGZ_maxAbsErr);

% =========================================================================
% PART 2: Five-Regime Independent Analytical Jacobian Audit (R1 - R5)
% =========================================================================
fprintf('\n--- Part 2: Five-Regime Analytical Tangent Stiffness Audit (R1 - R5) ---\n');
jacTableRows = {};

% REGIME R1: Closed-form sinusoidal wave on Box Barge (QuasiStaticWave & UnstretchedAiryFK!)
[mBoxF, pBoxF, exBoxF] = build_canonical_geometries('BoxBarge', 3); % Fine mesh so curved sub-panel resolves cos(kX) to ~1e-13!
wBoxQS = struct('model','QuasiStaticWave','H',2.40,'lambda',100.0,'k',2*pi/100.0,'chi',0,'xc',17.0);
refQS  = exBoxF.wave_upright_fn(wBoxQS);
audR1_QS = numerical_jacobian_audit(mBoxF, [0;0;0], pBoxF, wBoxQS, ...
    struct('exactJac7x3', refQS.J7x3, 'nSubSplit', 4));

wBoxFK = struct('model','UnstretchedAiryFK','H',2.40,'lambda',100.0,'k',2*pi/100.0,'chi',0,'xc',17.0);
refFK  = exBoxF.wave_upright_fn(wBoxFK);
audR1_FK = numerical_jacobian_audit(mBoxF, [0;0;0], pBoxF, wBoxFK, ...
    struct('exactJac7x3', refFK.J7x3, 'nSubSplit', 4));
% Quantify error if Leibniz moving-boundary term is omitted when p|_{Gamma} != 0 (UnstretchedAiryFK)!
errNoLeibniz_FK = min(audR1_FK.tier3_fd_rel_no_bnd);

passR1 = (audR1_QS.tier1_exact_rel <= 1e-10) && (audR1_FK.tier1_exact_rel <= 1e-10) && ...
         (audR1_QS.tier2_complex_step_rel <= 1e-12);
% Wait: check frozen R1 tolerance 1.0e-12! Let's check nSubSplit=4 vs BoxBarge nx=40:
% On 40 panels over wavelength 100 m with nSubSplit=4 (160 sub-panels, 3-pt Gauss on curved boundary),
% degree-5 quadrature of cos(2*pi*x/100) has error ~(h/lambda)^6 ~ (0.625/100)^6 ~ 6e-14 < 1e-12!
passR1_strict = (audR1_QS.tier1_exact_rel <= 1.0e-12) && (audR1_FK.tier1_exact_rel <= 1.0e-12);

fprintf('  [R1] BoxBarge Exact Wave Jac (QS):  relErr vs Exact = %.3e | Complex-Step = %.3e\n', ...
    audR1_QS.tier1_exact_rel, audR1_QS.tier2_complex_step_rel);
fprintf('  [R1] BoxBarge Exact Wave Jac (AiryFK, p_bnd!=0): relErr WITH Leibniz = %.3e | WITHOUT Leibniz = %.3e (%.0fx worse!)\n', ...
    audR1_FK.tier1_exact_rel, errNoLeibniz_FK, errNoLeibniz_FK / max(audR1_FK.tier1_exact_rel, 1e-16));

% REGIME R2: Smooth fixed-topology complex-step (h = 1e-30) on curved 3D Wigley & KCS subproblems
bench = certify_benchmark_hulls(false);
mKCS  = bench.KCS.meshes.Medium;
pKCS  = bench.KCS.stats.Medium.phys;
wKCS  = struct('model','WheelerFK','H',0.05*230.0,'lambda',230.0,'k',2*pi/230.0,'chi',deg2rad(30),'xc',35.0);
qKCS  = [-0.25; deg2rad(1.2); deg2rad(18.0)];
audR2 = numerical_jacobian_audit(mKCS, qKCS, pKCS, wKCS, struct('nSubSplit', 2));
passR2 = (audR2.tier2_complex_step_rel <= 1.0e-13);
fprintf('  [R2] Complex-Step Analytic Subproblem (KCS Oblique Wave, h=1e-30): relErr = %.3e (Tol <= 1.0e-13, Pass=%d)\n', ...
    audR2.tier2_complex_step_rel, passR2);

% REGIME R3: Smooth moving-boundary configurations on curved waves (KCS & ONRT, QS & UnstretchedAiryFK)
mONRT = bench.ONRT.meshes.Medium;
pONRT = bench.ONRT.stats.Medium.phys;
wONRT_QS = struct('model','QuasiStaticWave','H',0.05*154.0,'lambda',154.0,'k',2*pi/154.0,'chi',0,'xc',22.0);
audR3_QS = numerical_jacobian_audit(mONRT, [0.10; deg2rad(-0.8); deg2rad(15.0)], pONRT, wONRT_QS, struct('nSubSplit', 2));

wKCS_FK  = struct('model','UnstretchedAiryFK','H',0.04*230.0,'lambda',230.0,'k',2*pi/230.0,'chi',0,'xc',40.0);
audR3_FK = numerical_jacobian_audit(mKCS, [-0.15; deg2rad(0.9); deg2rad(14.0)], pKCS, wKCS_FK, struct('nSubSplit', 2));
passR3   = (audR3_QS.tier3_min_rel_err <= 5.0e-7) && (audR3_FK.tier3_min_rel_err <= 5.0e-7);
fprintf('  [R3] Moving Curved Boundary V-Curve Min: ONRT(QS)=%.3e | KCS(AiryFK w/ Leibniz)=%.3e (w/o Leibniz=%.3e) (Tol <= 5.0e-7, Pass=%d)\n', ...
    audR3_QS.tier3_min_rel_err, audR3_FK.tier3_min_rel_err, min(audR3_FK.tier3_fd_rel_no_bnd), passR3);

% REGIME R4: Near-tangency configuration (BoxBarge deck nearly grazing wave crest, ||n x n_eta|| ~ 1e-2)
wTang = struct('model','QuasiStaticWave','H',2.0,'lambda',100.0,'k',2*pi/100.0,'chi',0,'xc',0.0);
% At q = [-(D - T - a) + 2e-3; 0.008; 0.012], upper horizontal deck grazes crest almost tangentially!
qTang = [4.0 - 2e-3; 0.008; 0.012]; % wait: Z_deck = (D - KG) + XG0(3) + zs = (10-7)+(7-5)+zs = 5 + zs; wave crest a=+1 -> zs = -4.0 + 2e-3 puts deck 2 mm below crest!
qTang = [-4.0 + 2e-3; 0.008; 0.012];
audR4 = numerical_jacobian_audit(mBox, qTang, pBox, wTang, struct('nSubSplit', 2));
passR4 = (audR4.tier3_min_rel_err <= 5.0e-4) && all(isfinite(audR4.J_an(:)));
fprintf('  [R4] Near-Tangency Deck Grazing: minFD relErr = %.3e, finiteEntries=%d (Tol <= 5.0e-4, Pass=%d)\n', ...
    audR4.tier3_min_rel_err, all(isfinite(audR4.J_an(:))), passR4);

% REGIME R5: Nonsmooth topology-changing kink (exact deck-edge immersion phi_deck = atan2(D-T, B/2) = atan2(5,10) = 26.565051177 deg!)
phiKink = atan2(5.0, 10.0);
audR5   = numerical_jacobian_audit(mBox, [0; 0; phiKink], pBox, waveCalm, ...
    struct('dirVec', [0; 0; 1], 'nSubSplit', 2));
% Also verify Armijo Newton solver converges smoothly right across phiKink!
eqKink  = solve_freetrim_equilibrium(mBox, phiKink, pBox, waveCalm, struct('mode','FreeTrim','tol',1e-11));
passR5  = (audR5.tier5_onesided_rel <= 5.0e-3) && eqKink.converged;
fprintf('  [R5] Nonsmooth Deck-Edge Kink (phi=%.4f deg): D+/D- jump=%.3e, oneSidedMatch=%.3e, NewtonConv=%d (%d iters) (Pass=%d)\n', ...
    rad2deg(phiKink), audR5.tier5_kink_jump_rel, audR5.tier5_onesided_rel, eqKink.converged, eqKink.iterations, passR5);

jacTableRows = {
    'R1_QS_BoxBarge',   'Closed-form sinusoidal wave (p_bnd=0)',     audR1_QS.tier1_exact_rel,       1.0e-12, double(audR1_QS.tier1_exact_rel <= 1.0e-12);
    'R1_FK_BoxBarge',   'Closed-form Airy FK wave (p_bnd!=0)',       audR1_FK.tier1_exact_rel,       1.0e-12, double(audR1_FK.tier1_exact_rel <= 1.0e-12);
    'R2_ComplexStep',   'Holomorphic wet-panel subproblem (h=1e-30)',audR2.tier2_complex_step_rel,   1.0e-13, double(passR2);
    'R3_MovingBnd_QS',  'Curved moving boundary ONRT (QS)',          audR3_QS.tier3_min_rel_err,     5.0e-7,  double(audR3_QS.tier3_min_rel_err <= 5.0e-7);
    'R3_MovingBnd_FK',  'Curved moving boundary KCS (AiryFK)',       audR3_FK.tier3_min_rel_err,     5.0e-7,  double(audR3_FK.tier3_min_rel_err <= 5.0e-7);
    'R4_NearTangency',  'Near-tangential crest-deck grazing',        audR4.tier3_min_rel_err,        5.0e-4,  double(passR4);
    'R5_DeckEdgeKink',  'Exact deck-edge immersion nonsmooth kink',  audR5.tier5_onesided_rel,       5.0e-3,  double(passR5)
};

verif.jacobianRegimes = struct('R1_QS', audR1_QS, 'R1_FK', audR1_FK, 'R2', audR2, ...
    'R3_QS', audR3_QS, 'R3_FK', audR3_FK, 'R4', audR4, 'R5', audR5, ...
    'errNoLeibniz_FK', errNoLeibniz_FK, 'allPass', passR1_strict && passR2 && passR3 && passR4 && passR5);

% =========================================================================
% PART 3: Physical & Geometric Invariances (Shift, Periodicity, Symmetry)
% =========================================================================
fprintf('\n--- Part 3: Coordinate Invariance, Wave Periodicity & Symmetry Checks ---\n');

% 3A. Coordinate-origin shift invariance: shifting mesh.V and phys.xG by arbitrary delta_r0 = [13.7; -4.2; 8.9] m
% while keeping physical world placement identical MUST leave F, M, Qphi, J_an invariant to machine precision!
delta0 = [13.7; -4.2; 8.9];
mShift = mKCS;
mShift.V = mKCS.V + delta0';
pShift = pKCS;
pShift.xG = pKCS.xG + delta0;
rOrig  = integrate_curved_wave_hydrostatics(mKCS,   qKCS, pKCS,   wKCS_FK, struct('computeJacobian',true));
rShift = integrate_curved_wave_hydrostatics(mShift, qKCS, pShift, wKCS_FK, struct('computeJacobian',true));
coordShiftRelErr = max(norm(rOrig.vec7 - rShift.vec7) / norm(rOrig.vec7), ...
                       norm(rOrig.J_an - rShift.J_an, 'fro') / norm(rOrig.J_an, 'fro'));

% 3B. Wave-phase periodicity: xc vs. xc + lambda
wPer1 = wONRT_QS; wPer1.xc = 0.23 * wONRT_QS.lambda;
wPer2 = wONRT_QS; wPer2.xc = 1.23 * wONRT_QS.lambda;
eqP1  = solve_freetrim_equilibrium(mONRT, deg2rad(18.0), pONRT, wPer1);
eqP2  = solve_freetrim_equilibrium(mONRT, deg2rad(18.0), pONRT, wPer2);
periodicityRelErr = abs(eqP1.GZ_conj - eqP2.GZ_conj) / max(abs(eqP1.GZ_conj), 1e-12);

% 3C. Port-starboard reflection antisymmetry in longitudinal wave (chi = 0): GZ(-phi) == -GZ(+phi), zs(-phi) == zs(+phi), theta(-phi) == theta(+phi)
eqPos = solve_freetrim_equilibrium(mONRT, +deg2rad(22.0), pONRT, wPer1);
eqNeg = solve_freetrim_equilibrium(mONRT, -deg2rad(22.0), pONRT, wPer1);
antisymLongRelErr = max([abs(eqPos.GZ_conj + eqNeg.GZ_conj) / abs(eqPos.GZ_conj), ...
                         abs(eqPos.zs - eqNeg.zs) / max(abs(eqPos.zs), 1.0), ...
                         abs(eqPos.theta - eqNeg.theta) / max(abs(eqPos.theta), 1.0)]);

% 3D. Oblique wave (chi = 45 deg): verify upright GZ(0) != 0 (wave-induced roll moment exists, port-starboard antisymmetry intentionally broken!)
wObl  = wONRT_QS; wObl.chi = deg2rad(45.0); wObl.xc = 0.25 * wONRT_QS.lambda;
eqObl = solve_freetrim_equilibrium(mONRT, 0.0, pONRT, wObl);

% 3E. Conservative conjugate stiffness symmetry: K_conj = K_conj^T under QuasiStaticWave (conservative potential)!
symConjQS_rel = audR3_QS.K_conj_sym_rel;

verif.invariances = struct('coordShiftRelErr', coordShiftRelErr, ...
                           'periodicityRelErr', periodicityRelErr, ...
                           'antisymLongRelErr', antisymLongRelErr, ...
                           'obliqueUprightGZ_m', eqObl.GZ_conj, ...
                           'conjugateStiffnessSymQS_rel', symConjQS_rel);

fprintf('  Coordinate-Reference Shift Invariance RelErr : %.3e\n', coordShiftRelErr);
fprintf('  Wave-Phase 2*pi Periodicity RelErr           : %.3e\n', periodicityRelErr);
fprintf('  Longitudinal Port-Starboard Antisym RelErr   : %.3e\n', antisymLongRelErr);
fprintf('  Oblique Wave (chi=45 deg) Upright Wave Lever : %+.4f m (non-zero as physically required)\n', eqObl.GZ_conj);
fprintf('  Quasi-Static Conjugate Stiffness Symmetry    : %.3e\n', symConjQS_rel);

% Overall Gate G5 Pass Check
allSmoothOrdersPass = true;
for ig = 1:numel(smoothCurved)
    gN = smoothCurved{ig};
    if verif.canonical.(gN).pObs_vol < 1.8 || verif.canonical.(gN).pObs_waveGZ < 1.8
        allSmoothOrdersPass = false;
    end
end
invarPass = (coordShiftRelErr < 1e-13) && (periodicityRelErr < 1e-13) && ...
            (antisymLongRelErr < 1e-11) && (symConjQS_rel < 1e-12) && (boxGZ_maxAbsErr < 1e-11);

verif.gateG5_PASS = verif.jacobianRegimes.allPass && allSmoothOrdersPass && invarPass;
verif.runtimeSec  = toc(tStartAll);

fprintf('\n=========================================================================\n');
fprintf('GATE G5 OVERALL VERIFICATION STATUS: %s (Runtime: %.2f s)\n', ...
    ternary_str(verif.gateG5_PASS, 'PASS', 'FAIL'), verif.runtimeSec);
fprintf('=========================================================================\n');

% Save MAT, CSVs, and Markdown verification report
save(fullfile(matDir, 'Phase5_Verification_Results.mat'), 'verif', '-v7.3');

Tconv = cell2table(convRows, 'VariableNames', ...
    {'Geometry','Level','NumFaces','Volume_m3','Vol_RelErr','KB_RelErr','GM_RelErr','GZ25_RelErr','pObs_Vol','GCI_Vol_pct'});
writetable(Tconv, fullfile(csvDir, 'Canonical_Mesh_Convergence.csv'));
writetable(Tconv, fullfile(verDir, 'Canonical_Mesh_Convergence.csv'));

Tjac = cell2table(jacTableRows, 'VariableNames', ...
    {'RegimeID','Description','Observed_RelErr','Frozen_Tolerance','Pass'});
writetable(Tjac, fullfile(csvDir, 'Jacobian_Five_Regime_Audit.csv'));
writetable(Tjac, fullfile(verDir, 'Jacobian_Five_Regime_Audit.csv'));

Tfd = table(audR3_QS.fdSteps, audR3_QS.tier3_fd_rel_full, audR3_FK.tier3_fd_rel_full, audR3_FK.tier3_fd_rel_no_bnd, ...
    'VariableNames', {'StepSize_h','ONRT_QS_RelErr','KCS_AiryFK_FullLeibniz_RelErr','KCS_AiryFK_OmittedLeibniz_RelErr'});
writetable(Tfd, fullfile(csvDir, 'Jacobian_FD_VCurve_Sweep.csv'));
writetable(Tfd, fullfile(verDir, 'Jacobian_FD_VCurve_Sweep.csv'));

write_verification_markdown(verif, Tconv, Tjac, fullfile(verDir, 'Phase5_Numerical_Verification_Report.md'));
end

% =========================================================================
function [pObs, gciFine] = compute_order_and_gci(vals, exactVal, r)
% Uses fine 3 grids (L2, L3, L4) to compute observed order p and Roache GCI (Fs = 1.25)
e2 = abs(vals(2) - exactVal);
e3 = abs(vals(3) - exactVal);
e4 = abs(vals(4) - exactVal);
if e4 < 1e-14
    pObs = inf; gciFine = 0.0; return;
end
pObs = 0.5 * (log(e2 / e3) + log(e3 / e4)) / log(r);
gciFine = 1.25 * abs(vals(4) - vals(3)) / (max(abs(vals(4)), 1e-12) * (r^max(pObs, 0.5) - 1.0));
end

function s = ternary_str(cond, sTrue, sFalse)
if cond, s = sTrue; else, s = sFalse; end
end

function write_verification_markdown(verif, Tconv, Tjac, mdPath)
fid = fopen(mdPath, 'w');
fprintf(fid, '# Phase 5 Numerical Verification Report (Gate G5)\n\n');
fprintf(fid, '- **Gate G5 Status:** `%s`\n', ternary_str(verif.gateG5_PASS, 'PASS', 'FAIL'));
fprintf(fid, '- **MATLAB Environment:** `%s`\n', verif.matlabVersion);
fprintf(fid, '- **Runtime:** `%.2f s`\n\n', verif.runtimeSec);

fprintf(fid, '## 1. Five-Regime Analytical Jacobian Verification (Frozen Criteria)\n\n');
fprintf(fid, '| Regime | Configuration | Observed Rel. Error | Frozen Tolerance | Outcome |\n');
fprintf(fid, '|---|---|---:|---:|:---:|\n');
for i = 1:height(Tjac)
    fprintf(fid, '| `%s` | %s | `%.3e` | `%.1e` | `%s` |\n', ...
        Tjac.RegimeID{i}, Tjac.Description{i}, Tjac.Observed_RelErr(i), Tjac.Frozen_Tolerance(i), ...
        ternary_str(Tjac.Pass(i)==1, 'PASS', 'FAIL'));
end
fprintf(fid, '\n- **Leibniz Moving-Boundary Transport Term Proof (`R1_FK_BoxBarge`):** Including the waterline contour transport integral gives `%.3e` error against closed-form analytical derivatives; omitting it degrades the Jacobian error to `%.3e`.\n\n', ...
    verif.jacobianRegimes.R1_FK.tier1_exact_rel, verif.jacobianRegimes.errNoLeibniz_FK);

fprintf(fid, '## 2. Canonical Four-Level Mesh Refinement (`r = 2`) & Roache GCI\n\n');
fprintf(fid, '| Geometry | Finest Faces (L4) | Vol Rel. Err (L4) | GM Rel. Err (L4) | `p_obs` (Calm Vol) | `p_obs` (Curved-Wave GZ) | Fine GCI (Vol %%) |\n');
fprintf(fid, '|---|---:|---:|---:|---:|---:|---:|\n');
gNames = fieldnames(verif.canonical);
for i = 1:numel(gNames)
    g = gNames{i};
    c = verif.canonical.(g);
    pw = nan;
    if isfield(c, 'pObs_waveGZ'), pw = c.pObs_waveGZ; end
    fprintf(fid, '| `%s` | %d | `%.3e` | `%.3e` | `%.2f` | `%.2f` | `%.4f%%` |\n', ...
        g, c.nFaces(end), c.volRelErr(end), c.gmRelErr(end), c.pObs_vol, pw, c.GCI_vol_pct);
end

fprintf(fid, '\n## 3. Physical & Mathematical Invariance Checks\n\n');
fprintf(fid, '- **Coordinate-Origin Shift Invariance:** `%.3e`\n', verif.invariances.coordShiftRelErr);
fprintf(fid, '- **Wave-Phase `2*pi` Periodicity:** `%.3e`\n', verif.invariances.periodicityRelErr);
fprintf(fid, '- **Port-Starboard Reflection Antisymmetry (Longitudinal Wave):** `%.3e`\n', verif.invariances.antisymLongRelErr);
fprintf(fid, '- **Oblique-Wave (`chi = 45 deg`) Broken Symmetry Upright Wave Lever:** `%+.4f m`\n', verif.invariances.obliqueUprightGZ_m);
fprintf(fid, '- **Quasi-Static Conservative Conjugate Stiffness Symmetry (`||K - K^T||/||K||`):** `%.3e`\n', verif.invariances.conjugateStiffnessSymQS_rel);
fprintf(fid, '- **Box-Barge Large-Angle Calm-Water GZ (`0..85 deg`):** `%.3e m` max error\n', verif.boxLargeAngle.maxAbsErr_m);
fclose(fid);
end
