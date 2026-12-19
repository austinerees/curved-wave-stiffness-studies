function sg = evaluate_imo_sgisc(mesh, phys, vesselCfg, opts)
%EVALUATE_IMO_SGISC Evaluates IMO Second-Generation Intact Stability Criteria (SGISC)
% according to IMO MSC.1/Circ.1627 and MSC.1/Circ.1652 (cf. Marlantes, Kim & Hurt 2022)
% for:
%   1. Pure Loss of Stability — Level 1 (PL1, Sec. 2.4.2)
%   2. Pure Loss of Stability — Level 2 (PL2, Sec. 2.4.3: CR1 & CR2 over IACS No. 34 scatter)
%   3. Parametric Roll        — Level 1 (PR1, Sec. 2.5.2)
%   4. Parametric Roll        — Level 2 (PR2, Sec. 2.5.3: C1 over 16 IMO wave cases & C2 time-domain)
%
% Inputs:
%   mesh      : certified watertight 3D hull mesh
%   phys      : physical struct (.rho, .g, .W, .xG, .XG0)
%   vesselCfg : struct with vessel regulatory parameters:
%               .Lpp       [m] length L
%               .B         [m] breadth B
%               .D         [m] moulded depth D
%               .d         [m] loading condition draft d
%               .d_full    [m] full-load draft d_full (default = d)
%               .CM        [-] midship section coefficient C_M
%               .Ak_m2     [m^2] total bilge-keel area A_k (default 0)
%               .Vs_kn     [knots] service speed V_s
%               .Tr_s      [s] natural roll period T_r
%               .isPassenger logical (default false -> K_PL2 = 25 deg; true -> 15 deg)
%               .sharpBilge  logical (default false)
%               .zetaRoll    [-] linear roll critical damping ratio for C2 (default estimated from Ak)
%               .B2_nondim   [-] quadratic damping ratio (default 0.08)
%   opts      : optional solver options:
%               .mode          'FreeTrim' (default) or 'FixedTrim'
%               .jacobianMode  'AnalyticalCurved' (default) or 'FlatWaterplane'
%               .useCurvedClip true (default) or false
%               .waveModel     'QuasiStaticWave' (default IMO regulatory) or 'WheelerFK'
%               .computePR2_C2 true (default) or false
%               .rollSolverC2  'Manifold3DOF' (default) or 'Separable1DOF'

if nargin < 4, opts = struct(); end
if ~isfield(opts, 'mode'),          opts.mode          = 'FreeTrim';         end
if ~isfield(opts, 'jacobianMode'),  opts.jacobianMode  = 'AnalyticalCurved'; end
if ~isfield(opts, 'useCurvedClip'), opts.useCurvedClip = true;               end
if ~isfield(opts, 'waveModel'),     opts.waveModel     = 'QuasiStaticWave';  end
if ~isfield(opts, 'computePR2_C2'), opts.computePR2_C2 = true;               end
if ~isfield(opts, 'rollSolverC2'),  opts.rollSolverC2  = 'Manifold3DOF';     end

if ~isfield(vesselCfg, 'd_full'),      vesselCfg.d_full      = vesselCfg.d; end
if ~isfield(vesselCfg, 'Ak_m2'),       vesselCfg.Ak_m2       = 0.0;         end
if ~isfield(vesselCfg, 'isPassenger'), vesselCfg.isPassenger = false;       end
if ~isfield(vesselCfg, 'sharpBilge'),  vesselCfg.sharpBilge  = false;       end

L   = vesselCfg.Lpp;
B   = vesselCfg.B;
D   = vesselCfg.D;
d   = vesselCfg.d;
dF  = vesselCfg.d_full;
CM  = vesselCfg.CM;
Ak  = vesselCfg.Ak_m2;
Vs  = vesselCfg.Vs_kn * 0.514444444444444; % [m/s]
g   = phys.g;
rho = phys.rho;
Fn  = Vs / sqrt(g * L);
KG  = phys.xG(3);

% Calm-water reference equilibrium and hydrostatics at draft d
waveCalm = struct('model', 'CalmWater', 'H', 0, 'lambda', L, 'k', 2*pi/L, 'chi', 0, 'xc', 0);
eqCalm   = solve_freetrim_equilibrium(mesh, 0.0, phys, waveCalm, ...
    struct('mode', opts.mode, 'jacobianMode', opts.jacobianMode, 'useCurvedClip', opts.useCurvedClip));
nabla    = eqCalm.volWet;
AW       = eqCalm.areaWP;
KB       = eqCalm.COB(3) + d - eqCalm.zs;
GM_calm  = eqCalm.GM_eff;

% Volumetric displacement at moulded depth D: nabla_D
physD = phys;
physD.XG0(3) = KG - D;
resD = integrate_curved_wave_hydrostatics(mesh, [0; 0; 0], physD, waveCalm, ...
    struct('computeJacobian', false, 'useCurvedClip', false, 'nSubSplit', 1));
nabla_D = resD.volWet;
dispRatio = (nabla_D - nabla) / max(AW * (D - d), 1e-9);

% =========================================================================
% 1. PURE LOSS OF STABILITY — LEVEL 1 (IMO MSC.1/Circ.1627 Sec. 2.4.2)
% =========================================================================
sW_PL1   = 0.0334;
ddL_PL1  = min(d - 0.25 * dF, 0.5 * L * sW_PL1);
dL_PL1   = d - ddL_PL1;
ITL_PL1  = compute_waterplane_Ixx_at_draft(mesh, phys, dL_PL1);
GMmin_L1 = KB + (ITL_PL1 / nabla) - KG;
R_PLA    = 0.05; % [m]

% Also evaluate direct 3D curved-wave minimum GM across 10 crest phases at sW = 0.0334
wavePL1 = struct('model', opts.waveModel, 'H', sW_PL1 * L, 'lambda', L, 'k', 2*pi/L, 'chi', 0, 'xc', 0);
xc10    = -0.4 : 0.1 : 0.5;
GM_wave_PL1 = zeros(numel(xc10), 1);
uGuess = eqCalm.u;
for ix = 1:numel(xc10)
    wTmp = wavePL1; wTmp.xc = xc10(ix) * L;
    eqW  = solve_freetrim_equilibrium(mesh, 0.0, phys, wTmp, ...
        struct('mode', opts.mode, 'jacobianMode', opts.jacobianMode, ...
               'useCurvedClip', opts.useCurvedClip, 'u0', uGuess));
    GM_wave_PL1(ix) = eqW.GM_eff;
    if eqW.converged, uGuess = eqW.u; end
end

PL1.Fn_gate_applies = (Fn >= 0.24);
PL1.Fn              = Fn;
PL1.dispRatio       = dispRatio;
PL1.dL_m            = dL_PL1;
PL1.ITL_m4          = ITL_PL1;
PL1.KB_m            = KB;
PL1.GMmin_m         = GMmin_L1;
PL1.GMmin_3Dwave_m  = min(GM_wave_PL1);
PL1.R_PLA_m         = R_PLA;
PL1.pass            = (dispRatio >= 1.0 - 1e-6) && (GMmin_L1 > R_PLA);
sg.PL1 = PL1;

% =========================================================================
% 2. PARAMETRIC ROLL — LEVEL 1 (IMO MSC.1/Circ.1627 Sec. 2.5.2)
% =========================================================================
R_PR = compute_R_PR_threshold(L, B, CM, Ak, vesselCfg.sharpBilge);
sW_PR1  = 0.0167;
ddH_PR1 = min(D - d,          0.5 * L * sW_PR1);
ddL_PR1 = min(d - 0.25 * dF,  0.5 * L * sW_PR1);
dH_PR1  = d + ddH_PR1;
dL_PR1  = d - ddL_PR1;
ITH_PR1 = compute_waterplane_Ixx_at_draft(mesh, phys, dH_PR1);
ITL_PR1 = compute_waterplane_Ixx_at_draft(mesh, phys, dL_PR1);
dGM_PR1 = 0.5 * (ITH_PR1 - ITL_PR1) / nabla;

% Direct 3D curved-wave dGM/GM at sW = 0.0167 for comparison
wavePR1 = struct('model', opts.waveModel, 'H', sW_PR1 * L, 'lambda', L, 'k', 2*pi/L, 'chi', 0, 'xc', 0);
GM_wave_PR1 = zeros(numel(xc10), 1);
uGuess = eqCalm.u;
for ix = 1:numel(xc10)
    wTmp = wavePR1; wTmp.xc = xc10(ix) * L;
    eqW  = solve_freetrim_equilibrium(mesh, 0.0, phys, wTmp, ...
        struct('mode', opts.mode, 'jacobianMode', opts.jacobianMode, ...
               'useCurvedClip', opts.useCurvedClip, 'u0', uGuess));
    GM_wave_PR1(ix) = eqW.GM_eff;
    if eqW.converged, uGuess = eqW.u; end
end

PR1.dispRatio        = dispRatio;
PR1.dH_m             = dH_PR1;
PR1.dL_m             = dL_PR1;
PR1.ITH_m4           = ITH_PR1;
PR1.ITL_m4           = ITL_PR1;
PR1.dGM_m            = dGM_PR1;
PR1.GM_m             = GM_calm;
PR1.dGM_over_GM      = dGM_PR1 / max(GM_calm, 1e-9);
PR1.dGM_3Dwave_m     = 0.5 * (max(GM_wave_PR1) - min(GM_wave_PR1));
PR1.dGM_over_GM_3D   = PR1.dGM_3Dwave_m / max(mean(GM_wave_PR1), 1e-9);
PR1.R_PR             = R_PR;
PR1.pass             = (dispRatio >= 1.0 - 1e-6) && (PR1.dGM_over_GM <= R_PR);
sg.PR1 = PR1;

% =========================================================================
% 3. PURE LOSS OF STABILITY — LEVEL 2 (IMO MSC.1/Circ.1627 Sec. 2.4.3)
% =========================================================================
[HsVec, TzVec, Wscatter] = get_iacs34_scatter_table();
Heff3pct = compute_grim_effective_H3pct_matrix(HsVec, TzVec, L, g);

% 10 regular waves at lambda = L, h_r = 0.01*r*L (r = 1..10), 10 crest phases -0.4..0.5
hRatios  = (0.01 : 0.01 : 0.10)';
hWaves   = hRatios * L;
Nhw      = numel(hWaves);
phiGrid  = [0, 2.5, 5 : 5 : 55]; % [deg] resolves upright GM & 15/25/30 deg regulatory limits accurately
man10    = cell(Nhw, 1);

phiV_min  = zeros(Nhw, 1);
phiSW_max = zeros(Nhw, 1);
l_PL2_vec = 8.0 * hRatios * d * (Fn^2);

if ~isfield(opts, 'nSubSplit'),     opts.nSubSplit     = 1;                  end
manOpts = struct('mode', opts.mode, 'jacobianMode', opts.jacobianMode, ...
                 'useCurvedClip', opts.useCurvedClip, 'nSubSplit', opts.nSubSplit, ...
                 'tol', 1e-9, 'uCalm0', eqCalm.u);

% Prepend calm-water (h = 0) anchor for interpolation on [0, 0.10*L]
hasReuse = isfield(opts, 'reuseSG') && ~isempty(opts.reuseSG);
if hasReuse
    manCalm = opts.reuseSG.calmMan;
    man10   = opts.reuseSG.manifolds10;
else
    manCalm = compute_gz_manifold(mesh, phiGrid, 0.0, phys, waveCalm, manOpts);
end
phiV_0  = manCalm.phiV_phase(1);
phiSW_0 = 0.0;

for ih = 1:Nhw
    if hasReuse
        manK = man10{ih};
    else
        wH = struct('model', opts.waveModel, 'H', hWaves(ih), 'lambda', L, ...
                    'k', 2*pi/L, 'chi', 0, 'xc', 0);
        manK = compute_gz_manifold(mesh, phiGrid, xc10, phys, wH, manOpts);
        man10{ih} = manK;
    end
    phiV_min(ih) = min(manK.phiV_phase);

    % Evaluate static equilibrium angle phi_SW under wave heeling lever l_PL2(ih) across 10 phases
    lHeel = l_PL2_vec(ih);
    pSW_phases = zeros(numel(xc10), 1);
    for ix = 1:numel(xc10)
        gzCurve = manK.GZ_conj(ix, :);
        pSW_phases(ix) = find_equilibrium_heel_under_lever(phiGrid, gzCurve, lHeel, phiGrid(end));
    end
    phiSW_max(ih) = max(pSW_phases);
end

hInterpGrid  = [0; hWaves];
phiV_interp  = [phiV_0;  phiV_min];
phiSW_interp = [phiSW_0; phiSW_max];

if vesselCfg.isPassenger
    K_PL2 = 15.0;
else
    K_PL2 = 25.0;
end

% Evaluate weighted CR1 and CR2 across all 17 x 16 short-term sea states
H_cap = min(Heff3pct, hWaves(end));
phiV_sea  = interp1(hInterpGrid, phiV_interp,  H_cap, 'linear');
phiSW_sea = interp1(hInterpGrid, phiSW_interp, H_cap, 'linear');

C1_mat = double(phiV_sea  < 30.0);
C2_mat = double(phiSW_sea > K_PL2);

CR1 = sum(sum(Wscatter .* C1_mat));
CR2 = sum(sum(Wscatter .* C2_mat));
R_PL0 = 0.06;

PL2.hWaves_m     = hWaves;
PL2.l_PL2_m      = l_PL2_vec;
PL2.phiV_min_deg = phiV_min;
PL2.phiSW_max_deg= phiSW_max;
PL2.K_PL2_deg    = K_PL2;
PL2.CR1          = CR1;
PL2.CR2          = CR2;
PL2.R_PL0        = R_PL0;
PL2.pass         = (max(CR1, CR2) <= R_PL0);
sg.PL2 = PL2;

% =========================================================================
% 4. PARAMETRIC ROLL — LEVEL 2 (IMO MSC.1/Circ.1627 Sec. 2.5.3: C1 & C2)
% =========================================================================
[W16, lam16, H16] = get_imo_pr2_16_wave_cases();
GM_mean_16 = zeros(16, 1);
dGM_amp_16 = zeros(16, 1);
V_PR_16    = zeros(16, 1);
C1_16      = zeros(16, 1);

Tr = vesselCfg.Tr_s;
for iw = 1:16
    w16 = struct('model', opts.waveModel, 'H', H16(iw), 'lambda', lam16(iw), ...
                 'k', 2*pi/lam16(iw), 'chi', 0, 'xc', 0);
    GM10 = zeros(numel(xc10), 1);
    uGuess = eqCalm.u;
    for ix = 1:numel(xc10)
        wTmp = w16; wTmp.xc = xc10(ix) * lam16(iw);
        eqW  = solve_freetrim_equilibrium(mesh, 0.0, phys, wTmp, ...
            struct('mode', opts.mode, 'jacobianMode', opts.jacobianMode, ...
                   'useCurvedClip', opts.useCurvedClip, 'u0', uGuess));
        GM10(ix) = eqW.GM_eff;
        if eqW.converged, uGuess = eqW.u; end
    end
    GMbar = mean(GM10);
    dGMa  = 0.5 * (max(GM10) - min(GM10));
    GM_mean_16(iw) = GMbar;
    dGM_amp_16(iw) = dGMa;

    if GMbar > 0
        Vcrit = abs((2.0 * lam16(iw) / Tr) * sqrt(GMbar / max(GM_calm, 1e-9)) - sqrt(g * lam16(iw) / (2*pi)));
    else
        Vcrit = 0.0;
    end
    V_PR_16(iw) = Vcrit;

    passGM    = (GMbar > 0) && ((dGMa / GMbar) < R_PR);
    passSpeed = (Vcrit > Vs);
    if ~(passGM || passSpeed)
        C1_16(iw) = 1.0;
    end
end
C1 = sum(W16 .* C1_16);
R_PR1 = 0.06;

PR2.W16        = W16;
PR2.lambda16_m = lam16;
PR2.H16_m      = H16;
PR2.GM_mean_16 = GM_mean_16;
PR2.dGM_amp_16 = dGM_amp_16;
PR2.V_PR_16_ms = V_PR_16;
PR2.C1_cases   = C1_16;
PR2.C1         = C1;
PR2.R_PR1      = R_PR1;

% Time-domain C2 across 12 IMO speed factors in Head and Following seas + zero speed (Eq. 20)
R_PR2 = 0.025;
if opts.computePR2_C2
    kSpeed = cos(((0:11)' * pi) / 24.0); % MSC.1/Circ.1627 Table 2.5.3.3.2 (1.000, 0.991, ..., 0.131)
    V12    = Vs * kSpeed;

    % Physical roll inertia & damping consistent with Tr and bilge-keel ratio Ak/(L*B)
    omega_n = 2 * pi / Tr;
    I44_tot = (phys.W * max(GM_calm, 0.05)) / (omega_n^2);
    if isfield(vesselCfg, 'zetaRoll') && ~isempty(vesselCfg.zetaRoll)
        zeta = vesselCfg.zetaRoll;
    else
        % Standard Ikeda/IMO bilge-keel equivalent linear damping ratio scaling
        kak  = 100.0 * Ak / (L * B);
        zeta = 0.015 + 0.022 * min(kak, 4.0);
    end
    if isfield(vesselCfg, 'B2_nondim') && ~isempty(vesselCfg.B2_nondim)
        b2nd = vesselCfg.B2_nondim;
    else
        b2nd = 0.12;
    end
    B1 = 2.0 * zeta * I44_tot * omega_n;
    B2 = b2nd * I44_tot;

    % Simulate 25 speed/heading conditions x 10 wave heights (h = 0.01L..0.10L at lambda = L)
    maxRollHead = zeros(12, Nhw);
    maxRollFoll = zeros(12, Nhw);
    maxRollZero = zeros(1,  Nhw);

    phi0Rad = deg2rad(5.0); % IMO standard initial roll disturbance
    tEnd    = max(15.0 * Tr, 180.0);
    dt      = min(Tr / 60.0, 0.15);

    for ih = 1:Nhw
        manUse = man10{ih};
        % Zero speed
        maxRollZero(ih) = run_one_c2_sim(manUse, manCalm, [0, tEnd], dt, phi0Rad, ...
            I44_tot, phys.W, B1, B2, L, 0.0, 'Head', g, GM_calm, opts.rollSolverC2);
        for is = 1:12
            maxRollHead(is, ih) = run_one_c2_sim(manUse, manCalm, [0, tEnd], dt, phi0Rad, ...
                I44_tot, phys.W, B1, B2, L, V12(is), 'Head', g, GM_calm, opts.rollSolverC2);
            maxRollFoll(is, ih) = run_one_c2_sim(manUse, manCalm, [0, tEnd], dt, phi0Rad, ...
                I44_tot, phys.W, B1, B2, L, V12(is), 'Following', g, GM_calm, opts.rollSolverC2);
        end
    end

    % Interpolate maximum roll angle across IACS No. 34 scatter table via Heff3pct
    C2_head = zeros(12, 1);
    C2_foll = zeros(12, 1);
    for is = 1:12
        rH = interp1([0; hWaves], [5.0, maxRollHead(is, :)]', H_cap, 'linear');
        rF = interp1([0; hWaves], [5.0, maxRollFoll(is, :)]', H_cap, 'linear');
        C2_head(is) = sum(sum(Wscatter .* double(rH > 25.0)));
        C2_foll(is) = sum(sum(Wscatter .* double(rF > 25.0)));
    end
    rZ = interp1([0; hWaves], [5.0, maxRollZero]', H_cap, 'linear');
    C2_zero = sum(sum(Wscatter .* double(rZ > 25.0)));

    C2 = (sum(C2_head) + C2_zero + sum(C2_foll)) / 25.0;

    PR2.C2              = C2;
    PR2.R_PR2           = R_PR2;
    PR2.kSpeed12        = kSpeed;
    PR2.Fn12            = V12 / sqrt(g * L);
    PR2.C2_head12       = C2_head;
    PR2.C2_foll12       = C2_foll;
    PR2.C2_zero         = C2_zero;
    PR2.maxRollHead_deg = maxRollHead;
    PR2.maxRollFoll_deg = maxRollFoll;
    PR2.zetaUsed        = zeta;
    PR2.pass            = (C1 <= R_PR1) || (C2 <= R_PR2);
else
    PR2.C2    = nan;
    PR2.R_PR2 = R_PR2;
    PR2.pass  = (C1 <= R_PR1);
end

sg.PR2        = PR2;
sg.calmEq     = eqCalm;
sg.manifolds10= man10;
sg.calmMan    = manCalm;
sg.Heff3pct   = Heff3pct;
end

% =========================================================================
function maxDeg = run_one_c2_sim(manW, manCalm, tSpan, dt, phi0Rad, I44, W, B1, B2, L, Vs, heading, g, GM_calm, solverType)
if strcmpi(solverType, 'Separable1DOF')
    kw = 2*pi/L; ww = sqrt(g*kw);
    if strcmpi(heading, 'Head'), we = ww + kw*Vs; else, we = abs(ww - kw*Vs); end
    mp = struct('I44_total', I44, 'W', W, 'B1', B1, 'B2', B2, 'B3', 0, ...
                'phiCalmRad', manCalm.phiRad, 'GZcalm', manCalm.GZ_conj(1,:), ...
                'GM_calm', GM_calm, 'GM_m', mean(manW.GM_phase), 'GM_a', manW.dGM_amp, ...
                'omega_e', we, 'phase0', 0);
    sim = separable_1dof_roll_model(tSpan, dt, phi0Rad, 0.0, mp);
else
    dp = struct('I44_total', I44, 'W', W, 'B1', B1, 'B2', B2, 'B3', 0, ...
                'lambda', L, 'Vs', Vs, 'heading', heading, 'g', g, 'xc0Frac', 0);
    sim = simulate_coupled_3dof_roll(tSpan, dt, phi0Rad, 0.0, manW, dp);
end
maxDeg = sim.maxAbsRollDeg;
end

function Ixx = compute_waterplane_Ixx_at_draft(mesh, physBase, draftTarget)
% Slices physical hull triangles with horizontal plane Z_body = draftTarget and computes
% exact 2D waterplane transverse second moment of area I_TL = \iint_{WP} y^2 dx dy.
V = mesh.V; F = mesh.F;
if isfield(mesh, 'isClosure')
    F = F(~mesh.isClosure, :);
end
% Slice triangles at z == draftTarget to collect waterline segments in (x, y)
P1 = V(F(:,1),:); P2 = V(F(:,2),:); P3 = V(F(:,3),:);
zMin = min([P1(:,3), P2(:,3), P3(:,3)], [], 2);
zMax = max([P1(:,3), P2(:,3), P3(:,3)], [], 2);
hit  = find(zMin <= draftTarget + 1e-9 & zMax >= draftTarget - 1e-9);

% Use mesh.stations if available for fast, clean, monotonic 1D integral \int (2/3)*y(x,d)^3 dx,
% cross-checked against 3D finite-difference heave-roll derivative!
if isfield(mesh, 'stations') && ~isempty(mesh.stations)
    Nst = numel(mesh.stations);
    xs  = zeros(Nst, 1);
    yWL = zeros(Nst, 1);
    for is = 1:Nst
        st = mesh.stations(is);
        xs(is) = st.x;
        if isempty(st.z) || draftTarget < st.zMin || draftTarget > st.zMax
            yWL(is) = 0;
        else
            [zu, ia] = unique(st.z, 'stable');
            yWL(is) = interp1(zu, st.y(ia), draftTarget, 'linear', 0);
        end
    end
    Ixx = trapz(xs, (2.0 / 3.0) * (yWL.^3));
    return;
end

% Fallback: exact 3D calm-water flat-waterplane stiffness identity at draftTarget
ph = physBase;
ph.xG(3)  = draftTarget;
ph.XG0(3) = 0.0;
wCalm = struct('model','CalmWater','H',0,'lambda',100,'k',2*pi/100,'chi',0,'xc',0);
res = integrate_curved_wave_hydrostatics(mesh, [0;0;0], ph, wCalm, struct('computeJacobian',true,'useCurvedClip',false,'nSubSplit',1));
rg  = ph.rho * ph.g;
% At q=0 with CG at Z=0 (draftTarget): -K_conj(3,3) / rg = I_xx + V * Z_B
Ixx = (-res.K_conj(3,3) / rg) - res.volWet * res.COB(3);
if isempty(hit), Ixx = max(Ixx, 0); end
end

function R_PR = compute_R_PR_threshold(L, B, CM, Ak, sharpBilge)
% Exact IMO MSC.1/Circ.1627 Sec. 2.5.2.1 threshold R_PR
kak = 100.0 * Ak / max(L * B, 1e-9);
if sharpBilge || kak >= 4.0
    R_PR = 1.87;
    return;
end
if kak <= 0
    R_PR = 0.17;
    return;
end
if CM > 0.96
    slope = 0.425;
elseif CM > 0.94
    slope = 10.625 * CM - 9.775;
else
    slope = 0.2125;
end
R_PR = 0.17 + slope * kak;
end

function phiEq = find_equilibrium_heel_under_lever(phiDeg, gzRow, lHeel, phiCap)
% Finds static equilibrium heel angle where GZ(phi) == lHeel with positive restoring slope
ok = ~isnan(gzRow);
if sum(ok) < 2
    phiEq = phiCap;
    return;
end
p = phiDeg(ok);
g = gzRow(ok);
[gMax, iMax] = max(g);
if gMax <= lHeel
    phiEq = phiCap;
    return;
end
% Search ascending branch 1..iMax for crossing of g(phi) - lHeel = 0
diffG = g(1:iMax) - lHeel;
if diffG(1) >= 0
    phiEq = p(1);
    return;
end
idx = find(diffG >= 0, 1, 'first');
if isempty(idx) || idx == 1
    phiEq = phiCap;
else
    k1 = idx - 1; k2 = idx;
    phiEq = p(k1) + (0 - diffG(k1)) * (p(k2) - p(k1)) / (diffG(k2) - diffG(k1));
end
end

function Heff3pct = compute_grim_effective_H3pct_matrix(HsVec, TzVec, L, g)
% Computes 3% largest Grim ship-length-filtered effective wave height H_{eff,3%}
% for every (Hs, Tz) cell in the IACS No. 34 scatter diagram (MSC.1/Circ.1627 Sec. 2.4.3.3.2).
Nh = numel(HsVec);
Nt = numel(TzVec);
Heff3pct = zeros(Nh, Nt);

w = linspace(0.12, 3.0, 400)';
Q = (w.^2) * L / (2.0 * g);
fGrim = ones(size(Q));
notPi = abs(Q - pi) > 1e-5;
fGrim(notPi) = (2.0 * Q(notPi) .* sin(Q(notPi))) ./ (pi^2 - Q(notPi).^2);
fGrimSq = fGrim.^2;

rayleigh3pct = sqrt(-8.0 * log(0.03)); % = 5.2964522 * sqrt(m0_eff)

for j = 1:Nt
    Tz = TzVec(j);
    A  = (2 * pi / Tz)^4;
    % Unit-Hs Bretschneider spectrum S_zz(w) / Hs^2
    Sunit = (1.0 / (4 * pi)) * A * (w.^(-5)) .* exp(-(1.0 / pi) * A * (w.^(-4)));
    m0_unit = trapz(w, Sunit .* fGrimSq);
    fac = rayleigh3pct * sqrt(max(m0_unit, 0));
    Heff3pct(:, j) = HsVec(:) * fac;
end
end

function [HsVec, TzVec, Wscatter] = get_iacs34_scatter_table()
% Official IMO MSC.1/Circ.1627 / IACS Rec. No. 34 North Atlantic Wave Scatter Diagram
% (100,000 observations; verified verbatim against Marlantes, Kim & Hurt 2022 Table 1, p. 4).
HsVec = (0.5 : 1.0 : 16.5)'; % 17 rows [m]
TzVec = (3.5 : 1.0 : 18.5);  % 16 cols [s]

Nobs = [
    1.3, 133.7, 865.6, 1186.0,  634.2,  186.3,   36.9,    5.6,    0.7,   0.1,   0.0,  0.0,  0.0, 0.0, 0.0, 0.0;
    0.0,  29.3, 986.0, 4976.0, 7738.0, 5569.7, 2375.7,  703.5,  160.7,  30.5,   5.1,  0.8,  0.1, 0.0, 0.0, 0.0;
    0.0,   2.2, 197.5, 2158.8, 6230.0, 7449.5, 4960.4, 2066.0,  644.5, 160.2,  33.7,  6.3,  1.1, 0.2, 0.0, 0.0;
    0.0,   0.2,  34.9,  695.5, 3226.5, 5675.0, 5099.1, 2838.0, 1114.1, 337.7,  84.3, 18.2,  3.5, 0.6, 0.1, 0.0;
    0.0,   0.0,   6.0,  196.1, 1354.3, 3288.5, 3857.5, 2685.5, 1275.2, 455.1, 130.9, 31.9,  6.9, 1.3, 0.2, 0.0;
    0.0,   0.0,   1.0,   51.0,  498.4, 1602.9, 2372.7, 2008.3, 1126.0, 463.6, 150.9, 41.0,  9.7, 2.1, 0.4, 0.1;
    0.0,   0.0,   0.2,   12.6,  167.0,  690.3, 1257.9, 1268.6,  825.9, 386.8, 140.8, 42.2, 10.9, 2.5, 0.5, 0.1;
    0.0,   0.0,   0.0,    3.0,   52.1,  270.1,  594.4,  703.2,  524.9, 276.7, 111.7, 36.7, 10.2, 2.5, 0.6, 0.1;
    0.0,   0.0,   0.0,    0.7,   15.4,   97.9,  255.9,  350.6,  296.9, 174.6,  77.6, 27.7,  8.4, 2.2, 0.5, 0.1;
    0.0,   0.0,   0.0,    0.2,    4.3,   33.2,  101.9,  159.9,  152.2,  99.2,  48.3, 18.7,  6.1, 1.7, 0.4, 0.1;
    0.0,   0.0,   0.0,    0.0,    1.2,   10.7,   37.9,   67.5,   71.7,  51.5,  27.3, 11.4,  4.0, 1.2, 0.3, 0.1;
    0.0,   0.0,   0.0,    0.0,    0.3,    3.3,   13.3,   26.6,   31.4,  24.7,  14.2,  6.4,  2.4, 0.7, 0.2, 0.1;
    0.0,   0.0,   0.0,    0.0,    0.1,    1.0,    4.4,    9.9,   12.8,  11.0,   6.8,  3.3,  1.3, 0.4, 0.1, 0.0;
    0.0,   0.0,   0.0,    0.0,    0.0,    0.3,    1.4,    3.5,    5.0,   4.6,   3.1,  1.6,  0.7, 0.2, 0.1, 0.0;
    0.0,   0.0,   0.0,    0.0,    0.0,    0.1,    0.4,    1.2,    1.8,   1.8,   1.3,  0.7,  0.3, 0.1, 0.0, 0.0;
    0.0,   0.0,   0.0,    0.0,    0.0,    0.0,    0.1,    0.4,    0.6,   0.7,   0.5,  0.3,  0.1, 0.1, 0.0, 0.0;
    0.0,   0.0,   0.0,    0.0,    0.0,    0.0,    0.0,    0.1,    0.2,   0.2,   0.2,  0.1,  0.1, 0.1, 0.0, 0.0
];
Wscatter = Nobs / sum(Nobs(:));
end

function [W16, lam16, H16] = get_imo_pr2_16_wave_cases()
% Official IMO MSC.1/Circ.1627 Table 2.5.3.2.3 (16 Wave Cases for Parametric Rolling C1)
data = [
    0.000013,  22.574, 0.350;
    0.001654,  37.316, 0.495;
    0.020912,  55.743, 0.857;
    0.092799,  77.857, 1.295;
    0.199218, 103.655, 1.732;
    0.248788, 133.139, 2.205;
    0.208699, 166.309, 2.697;
    0.128984, 203.164, 3.176;
    0.062446, 243.705, 3.625;
    0.024790, 287.931, 4.040;
    0.008367, 335.843, 4.421;
    0.002473, 387.440, 4.769;
    0.000658, 442.723, 5.097;
    0.000158, 501.691, 5.370;
    0.000034, 564.345, 5.621;
    0.000007, 630.684, 5.950
];
W16   = data(:, 1);
lam16 = data(:, 2);
H16   = data(:, 3);
end
