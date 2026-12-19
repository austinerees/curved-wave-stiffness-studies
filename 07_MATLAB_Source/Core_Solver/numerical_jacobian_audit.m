function audit = numerical_jacobian_audit(mesh, q, phys, wave, opts)
%NUMERICAL_JACOBIAN_AUDIT Five-tier independent derivative verification suite (Task 4):
%   Tier 1: Closed-form analytical reference (when opts.exactJac7x3 supplied)
%   Tier 2: Complex-step differentiation (h_cs = 1e-30) on analytic fixed-wet-panel branch
%   Tier 3: Central finite-difference step-refinement sweep (h in 10.^[-1 : -0.5 : -10])
%   Tier 4: Fully recomputed moving-boundary directional derivative d/ds F(q + s*v)
%   Tier 5: One-sided right/left directional derivatives D+, D- for nonsmooth kink diagnostics

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'useCurvedClip'), opts.useCurvedClip = true; end
if ~isfield(opts, 'nSubSplit'),     opts.nSubSplit     = 2;    end
if ~isfield(opts, 'fdSteps'),       opts.fdSteps       = 10.^(-1 : -0.5 : -9.5); end
if ~isfield(opts, 'dirVec'),        opts.dirVec        = [0.48; -0.64; 0.60]; end % unit vector

intAn = struct('computeJacobian', true,  'useCurvedClip', opts.useCurvedClip, 'nSubSplit', opts.nSubSplit);
intFD = struct('computeJacobian', false, 'useCurvedClip', opts.useCurvedClip, 'nSubSplit', opts.nSubSplit);

res0 = integrate_curved_wave_hydrostatics(mesh, q, phys, wave, intAn);
Jan  = res0.J_an;     % 7x3: [F(3); M(3); Qphi(1)] wrt [zs, theta, phi]
Jnob = res0.J_no_bnd; % 7x3 without moving-boundary contour term

% Dimensionless matrix scaling: forces by W (or rho*g*L^3), moments by W*L, zs column by L
if isfield(mesh, 'Lref') && mesh.Lref > 0
    Lref = mesh.Lref;
else
    Lref = max(mesh.V(:,1)) - min(mesh.V(:,1));
end
if isfield(phys, 'W') && phys.W > 0
    Fref = phys.W;
else
    Fref = phys.rho * phys.g * max(res0.volWet, 1.0);
end
Mref = Fref * Lref;
rowScale = diag([1/Fref, 1/Fref, 1/Fref, 1/Mref, 1/Mref, 1/Mref, 1/Mref]);
colScale = diag([Lref, 1.0, 1.0]);

Jan_nd  = rowScale * Jan  * colScale;
Jnob_nd = rowScale * Jnob * colScale;
normRef = max(norm(Jan_nd, 'fro'), 1e-12);

audit.q       = q;
audit.Lref    = Lref;
audit.Fref    = Fref;
audit.J_an    = Jan;
audit.J_no_bnd = Jnob;
audit.K_conj  = res0.K_conj;

% Conjugate stiffness symmetry error (scaled)
K_nd = diag([1/Fref, 1/Mref, 1/Mref]) * res0.K_conj * colScale;
audit.K_conj_sym_rel = norm(K_nd - K_nd', 'fro') / max(norm(K_nd, 'fro'), 1e-12);

% -------------------------------------------------------------------------
% TIER 1: Closed-form analytical reference (if supplied)
% -------------------------------------------------------------------------
if isfield(opts, 'exactJac7x3') && ~isempty(opts.exactJac7x3)
    Jex_nd = rowScale * opts.exactJac7x3 * colScale;
    audit.tier1_exact_rel = norm(Jan_nd - Jex_nd, 'fro') / max(norm(Jex_nd, 'fro'), 1e-12);
else
    audit.tier1_exact_rel = nan;
end

% -------------------------------------------------------------------------
% TIER 2: Complex-step differentiation (h_cs = 1e-30) on analytic fully-submerged branch
% -------------------------------------------------------------------------
% Isolate strictly wet panels at q and evaluate exact analytic quadrature without non-analytic
% abs()/norm()/real-only clipping, comparing complex-step derivative against analytical interior J
[J_sub_an, J_sub_cs] = eval_complex_step_subproblem(mesh, q, phys, wave);
Jsub_an_nd = rowScale * J_sub_an * colScale;
Jsub_cs_nd = rowScale * J_sub_cs * colScale;
audit.J_sub_an = J_sub_an;
audit.J_sub_cs = J_sub_cs;
audit.tier2_complex_step_rel = norm(Jsub_an_nd - Jsub_cs_nd, 'fro') / max(norm(Jsub_cs_nd, 'fro'), 1e-15);

% -------------------------------------------------------------------------
% TIER 3: Central finite-difference step-size convergence sweep (V-curve)
% -------------------------------------------------------------------------
steps = opts.fdSteps(:);
Ns = numel(steps);
relErrFull  = zeros(Ns, 1);
relErrNoBnd = zeros(Ns, 1);
J_fd_best   = zeros(7, 3);
bestErr     = inf;
bestStep    = nan;

for is = 1:Ns
    h = steps(is);
    Jfd = zeros(7, 3);
    for j = 1:3
        hj = h * (j == 1) * max(1.0, 0.1*Lref) + h * (j > 1);
        qp = q; qp(j) = qp(j) + hj;
        qm = q; qm(j) = qm(j) - hj;
        rp = integrate_curved_wave_hydrostatics(mesh, qp, phys, wave, intFD);
        rm = integrate_curved_wave_hydrostatics(mesh, qm, phys, wave, intFD);
        Jfd(:, j) = (rp.vec7 - rm.vec7) / (2 * hj);
    end
    Jfd_nd = rowScale * Jfd * colScale;
    relErrFull(is)  = norm(Jan_nd  - Jfd_nd, 'fro') / normRef;
    relErrNoBnd(is) = norm(Jnob_nd - Jfd_nd, 'fro') / normRef;
    if relErrFull(is) < bestErr
        bestErr   = relErrFull(is);
        bestStep  = h;
        J_fd_best = Jfd;
    end
end

audit.fdSteps                = steps;
audit.tier3_fd_rel_full      = relErrFull;
audit.tier3_fd_rel_no_bnd    = relErrNoBnd;
audit.tier3_min_rel_err      = bestErr;
audit.tier3_optimal_step     = bestStep;
audit.J_fd_best              = J_fd_best;
audit.entrywise_max_rel_err  = max(max(abs(rowScale * (Jan - J_fd_best) * colScale))) / normRef;

% -------------------------------------------------------------------------
% TIER 4: Fully recomputed moving-boundary directional derivative along v
% -------------------------------------------------------------------------
vDir = [opts.dirVec(1) * max(1.0, 0.1*Lref); opts.dirVec(2); opts.dirVec(3)];
vDir = vDir / norm(colScale \ vDir);
sDir = 1e-6;
rpD  = integrate_curved_wave_hydrostatics(mesh, q + sDir * vDir, phys, wave, intFD);
rmD  = integrate_curved_wave_hydrostatics(mesh, q - sDir * vDir, phys, wave, intFD);
dF_fd_dir = (rpD.vec7 - rmD.vec7) / (2 * sDir);
dF_an_dir = Jan * vDir;
audit.tier4_directional_rel = norm(rowScale * (dF_an_dir - dF_fd_dir)) / ...
                              max(norm(rowScale * dF_fd_dir), 1e-12);

% -------------------------------------------------------------------------
% TIER 5: One-sided right/left directional derivatives D+, D- (nonsmooth kink check)
% -------------------------------------------------------------------------
sOne = 1e-6;
r0   = res0.vec7;
rp1  = integrate_curved_wave_hydrostatics(mesh, q + sOne * vDir, phys, wave, intFD);
rm1  = integrate_curved_wave_hydrostatics(mesh, q - sOne * vDir, phys, wave, intFD);
Dplus  = (rp1.vec7 - r0) / sOne;
Dminus = (r0 - rm1.vec7) / sOne;
audit.tier5_kink_jump_rel = norm(rowScale * (Dplus - Dminus)) / max(norm(rowScale * dF_an_dir), 1e-12);
audit.tier5_onesided_rel  = 0.5 * (norm(rowScale*(Dplus - dF_an_dir)) + norm(rowScale*(Dminus - dF_an_dir))) / ...
                            max(norm(rowScale * dF_an_dir), 1e-12);
end

function [J_an_sub, J_cs_sub] = eval_complex_step_subproblem(mesh, q, phys, wave)
% Analytic subproblem over the fixed subset of panels strictly submerged at q.
% Uses purely complex-analytic operations (transpose .', no conj, no abs/max/min).
kin0 = rigid_body_transform(mesh.V, mesh.n0, q, phys);
[eta0, ~] = eval_wave_field(kin0.VW(:,1), kin0.VW(:,2), kin0.VW(:,3), phys, wave);
h0 = eta0 - kin0.VW(:,3);
F = mesh.F;
wetIdx = find(min([h0(F(:,1)), h0(F(:,2)), h0(F(:,3))], [], 2) > 1e-3);
if isempty(wetIdx)
    % Fallback: shift subproblem downward by 1 m to ensure non-empty analytic wet set
    qShift = q; qShift(1) = qShift(1) - 1.0;
    [J_an_sub, J_cs_sub] = eval_complex_step_subproblem(mesh, qShift, phys, wave);
    return;
end

subMesh.V     = mesh.V;
subMesh.F     = F(wetIdx, :);
subMesh.n0    = mesh.n0(wetIdx, :);
subMesh.area0 = mesh.area0(wetIdx);

% Analytical interior derivative on this fixed wet submesh
J_an_sub = eval_analytic_wet_jac(subMesh, q, phys, wave);

% Complex-step derivative with h_cs = 1e-30
hCS = 1e-30;
J_cs_sub = zeros(7, 3);
for j = 1:3
    qc = complex(q, 0);
    qc(j) = qc(j) + 1i * hCS;
    vc = eval_analytic_wet_vec7_complex(subMesh, qc, phys, wave);
    J_cs_sub(:, j) = imag(vc) / hCS;
end
end

function vec7 = eval_analytic_wet_vec7_complex(subMesh, q, phys, wave)
% Purely holomorphic evaluation (using .' everywhere, never ') for complex-step differentiation
zs = q(1); th = q(2); ph = q(3);
ct = cos(th); st = sin(th);
cp = cos(ph); sp = sin(ph);
RY = [ct, 0, st; 0, 1, 0; -st, 0, ct];
RX = [1, 0, 0; 0, cp, -sp; 0, sp, cp];
R  = RY * RX;
XG = phys.XG0(:) + [0; 0; zs];
eR = [ct; 0; -st];

dV0 = subMesh.V - phys.xG(:).';
VW  = (R * dV0.').' + XG.';
nW  = (R * subMesh.n0.').';
Fw  = subMesh.F;
aw  = subMesh.area0;

[baryQ, wQ] = local_tri_7pt();
Fvec = zeros(3, 1);
Mvec = zeros(3, 1);
W1 = VW(Fw(:,1), :); W2 = VW(Fw(:,2), :); W3 = VW(Fw(:,3), :);

for qq = 1:numel(wQ)
    Xq = baryQ(qq,1)*W1 + baryQ(qq,2)*W2 + baryQ(qq,3)*W3;
    dS = wQ(qq) * aw;
    pQ = eval_pressure_complex(Xq(:,1), Xq(:,2), Xq(:,3), phys, wave);
    rQ = Xq - XG.';
    mQ = [rQ(:,2).*nW(:,3) - rQ(:,3).*nW(:,2), ...
          rQ(:,3).*nW(:,1) - rQ(:,1).*nW(:,3), ...
          rQ(:,1).*nW(:,2) - rQ(:,2).*nW(:,1)];
    pdS = pQ .* dS;
    Fvec = Fvec - sum(nW .* pdS, 1).';
    Mvec = Mvec - sum(mQ .* pdS, 1).';
end
Qphi = sum(eR .* Mvec);
vec7 = [Fvec; Mvec; Qphi];
end

function Jan = eval_analytic_wet_jac(subMesh, q, phys, wave)
kin = rigid_body_transform(subMesh.V, subMesh.n0, q, phys);
VW = kin.VW; nW = kin.nW; XG = kin.XG; eR = kin.eRoll; deR = kin.deRoll_dth;
Fw = subMesh.F; aw = subMesh.area0; Nw = size(Fw, 1);
[baryQ, wQ] = local_tri_7pt();
Mvec = zeros(3,1); JF = zeros(3,3); JM = zeros(3,3);
W1 = VW(Fw(:,1), :); W2 = VW(Fw(:,2), :); W3 = VW(Fw(:,3), :);
for qq = 1:numel(wQ)
    Xq = baryQ(qq,1)*W1 + baryQ(qq,2)*W2 + baryQ(qq,3)*W3;
    dS = wQ(qq) * aw;
    [~, ~, pQ, gradPQ] = eval_wave_field(Xq(:,1), Xq(:,2), Xq(:,3), phys, wave);
    rQ = Xq - XG';
    mQ = cross(rQ, nW, 2);
    Mvec = Mvec - sum(mQ .* (pQ .* dS), 1)';
    dX2 = [rQ(:,3), zeros(Nw,1), -rQ(:,1)];
    dX3 = [eR(2)*rQ(:,3)-eR(3)*rQ(:,2), eR(3)*rQ(:,1)-eR(1)*rQ(:,3), eR(1)*rQ(:,2)-eR(2)*rQ(:,1)];
    dp1 = gradPQ(:,3); dp2 = sum(gradPQ.*dX2, 2); dp3 = sum(gradPQ.*dX3, 2);
    dn2 = [nW(:,3), zeros(Nw,1), -nW(:,1)];
    dn3 = [eR(2)*nW(:,3)-eR(3)*nW(:,2), eR(3)*nW(:,1)-eR(1)*nW(:,3), eR(1)*nW(:,2)-eR(2)*nW(:,1)];
    dm2 = [mQ(:,3), zeros(Nw,1), -mQ(:,1)];
    dm3 = [eR(2)*mQ(:,3)-eR(3)*mQ(:,2), eR(3)*mQ(:,1)-eR(1)*mQ(:,3), eR(1)*mQ(:,2)-eR(2)*mQ(:,1)];
    JF(:,1) = JF(:,1) - sum(nW.*(dp1.*dS), 1)';
    JF(:,2) = JF(:,2) - sum((nW.*dp2 + pQ.*dn2).*dS, 1)';
    JF(:,3) = JF(:,3) - sum((nW.*dp3 + pQ.*dn3).*dS, 1)';
    JM(:,1) = JM(:,1) - sum(mQ.*(dp1.*dS), 1)';
    JM(:,2) = JM(:,2) - sum((mQ.*dp2 + pQ.*dm2).*dS, 1)';
    JM(:,3) = JM(:,3) - sum((mQ.*dp3 + pQ.*dm3).*dS, 1)';
end
JQ = eR' * JM;
JQ(2) = JQ(2) + deR' * Mvec;
Jan = [JF; JM; JQ];
end

function p = eval_pressure_complex(X, Y, Z, phys, wave)
rg = phys.rho * phys.g;
if strcmp(wave.model, 'CalmWater') || wave.H == 0
    p = -rg * Z;
    return;
end
cx = cos(wave.chi); sy = sin(wave.chi);
k = wave.k; a = 0.5 * wave.H;
psi = k * (X * cx + Y * sy - wave.xc);
if ismember(wave.model, {'Stokes2FK', 'QuasiStaticStokes2'})
    eta = a * cos(psi) + 0.5 * k * a^2 * cos(2 * psi);
else
    eta = a * cos(psi);
end
switch wave.model
    case {'QuasiStaticWave', 'QuasiStaticStokes2'}
        p = rg * (eta - Z);
    case 'WheelerFK'
        p = -rg * Z + rg * eta .* exp(k * (Z - eta));
    case 'UnstretchedAiryFK'
        p = -rg * Z + rg * eta .* exp(k * Z);
    case 'Stokes2FK'
        p = -rg * Z + rg * a * (exp(k * Z) .* cos(psi)) - 0.5 * rg * k * a^2 * exp(2 * k * Z);
    otherwise
        error('Unsupported wave model in complex-step subproblem: %s', wave.model);
end
end

function [bary, w] = local_tri_7pt()
a1 = 1/3; w1 = 0.225000000000000;
a2 = 0.059715871789770; b2 = 0.470142064105115; w2 = 0.132394152788506;
a3 = 0.797426985353087; b3 = 0.101286507323456; w3 = 0.125939180544827;
bary = [a1 a1 a1; a2 b2 b2; b2 a2 b2; b2 b2 a2; a3 b3 b3; b3 a3 b3; b3 b3 a3];
w = [w1; w2; w2; w2; w3; w3; w3];
end
