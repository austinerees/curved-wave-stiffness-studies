function report = verify_g3_math_identities()
%VERIFY_G3_MATH_IDENTITIES Independent pre-G3 check of curved-wave force/moment,
% exact transfinite curved-waterline sub-panel quadrature, analytical tangent stiffness
% (including non-zero boundary-pressure contour transport), conjugate Hessian symmetry,
% coordinate-reference invariance, and Schur-complement free-trim sensitivity.

fprintf('=== GATE G3 MATHEMATICAL CONSISTENCY & DERIVATIVE PROTOTYPE CHECK ===\n');

[V0, F] = build_asymmetric_flared_test_hull(18, 12);
fprintf('Test closed manifold: %d vertices, %d triangles.\n', size(V0,1), size(F,1));

[n0, area0, ~] = tri_geom(V0, F);
closureErr = norm(sum(n0 .* area0, 1));
fprintf('1. Closed manifold divergence check ||oint n dS|| = %.3e\n', closureErr);
assert(closureErr < 1e-12, 'Test hull is not closed!');

phys.rho = 1025.0;
phys.g   = 9.80665;
phys.xG  = [0.4, 0.0, 2.2]';
phys.T0  = 2.5;
phys.XG0 = [phys.xG(1); phys.xG(2); phys.xG(3) - phys.T0];

% Steep oblique wave (chi = 25 deg, H/lambda = 0.07)
wave.lambda = 24.0;
wave.H      = 0.07 * wave.lambda;
wave.a      = 0.5 * wave.H;
wave.k      = 2*pi / wave.lambda;
wave.chi    = deg2rad(25.0);
wave.xc     = 3.1;

qTest = [0.18; deg2rad(6.5); deg2rad(21.0)];

models = {'CalmWater', 'QuasiStaticWave', 'WheelerFK', 'UnstretchedAiryFK', 'Stokes2FK'};
report = struct();

for m = 1:numel(models)
    mdl = models{m};
    waveM = wave;
    waveM.model = mdl;

    [~, J_an, J_no_bnd] = eval_loads_and_jacobian_proto(V0, F, qTest, phys, waveM);

    % Central finite difference with h_fd = 1e-7 (fully recomputing curved clipping!)
    h_fd = 1e-7;
    J_fd = zeros(7, 3);
    for j = 1:3
        dq = zeros(3,1); dq(j) = h_fd;
        outP = eval_loads_and_jacobian_proto(V0, F, qTest + dq, phys, waveM);
        outM = eval_loads_and_jacobian_proto(V0, F, qTest - dq, phys, waveM);
        J_fd(:, j) = (outP.vec7 - outM.vec7) / (2*h_fd);
    end

    relErrFull  = norm(J_an - J_fd, 'fro') / norm(J_fd, 'fro');
    relErrNoBnd = norm(J_no_bnd - J_fd, 'fro') / norm(J_fd, 'fro');

    K_conj = -J_an([3, 5, 7], :);
    symErr = norm(K_conj - K_conj', 'fro') / norm(K_conj, 'fro');

    fprintf('Model %-18s | RelErr(Full J)=%.3e | RelErr(No-Bnd J)=%.3e | K_conj SymDiff=%.3e\n', ...
        mdl, relErrFull, relErrNoBnd, symErr);

    report.(mdl).relErrFull  = relErrFull;
    report.(mdl).relErrNoBnd = relErrNoBnd;
    report.(mdl).symErr      = symErr;

    assert(relErrFull < 1e-7, 'Analytical Jacobian mismatch for %s (got %.3e)', mdl, relErrFull);
    if ismember(mdl, {'CalmWater', 'QuasiStaticWave', 'WheelerFK'})
        assert(symErr < 1e-10, 'Expected symmetric conjugate stiffness for %s (got %.3e)', mdl, symErr);
    end
end

% Check coordinate-origin shift invariance
shift = [13.7; -4.2; 5.9];
physShift = phys;
physShift.xG = phys.xG + shift;
waveSt = wave; waveSt.model = 'Stokes2FK';
outOrig  = eval_loads_and_jacobian_proto(V0, F, qTest, phys, waveSt);
outShift = eval_loads_and_jacobian_proto(V0 + shift', F, qTest, physShift, waveSt);
invErr = norm(outOrig.vec7 - outShift.vec7) / norm(outOrig.vec7);
fprintf('2. Coordinate-reference shift invariance relative error = %.3e\n', invErr);
assert(invErr < 1e-13, 'Coordinate shift invariance failed!');

% Check Free-Trim Equilibrium & Schur-Complement Effective Roll Stiffness
waveEQ = wave; waveEQ.model = 'QuasiStaticWave';
% Align xG longitudinally near upright LCB so upright trim is realistic (< 5 deg)
waveCalm = wave; waveCalm.model = 'CalmWater';
outCalm = eval_loads_and_jacobian_proto(V0, F, [0;0;0], phys, waveCalm);
phys.W = outCalm.vec7(3);
% Adjust xG(1) so calm-water My(0,0,0) = 0 (realistic design trim = 0 in calm water)
dX_LCB = -outCalm.vec7(5) / outCalm.vec7(3);
phys.xG(1)  = phys.xG(1) + dX_LCB;
phys.XG0(1) = phys.XG0(1) + dX_LCB;

phi0 = deg2rad(18.0);
u_eq = solve_freetrim_proto(V0, F, [0; 0], phi0, phys, waveEQ);
[~, J_eq] = eval_loads_and_jacobian_proto(V0, F, [u_eq; phi0], phys, waveEQ);

dr_du   = J_eq([3, 5], 1:2);
dr_dphi = J_eq([3, 5], 3);
du_dphi_an = - (dr_du \ dr_dphi);

K_conj_eq = -J_eq([3, 5, 7], :);
K_uu     = K_conj_eq(1:2, 1:2);
K_uphi   = K_conj_eq(1:2, 3);
K_phiu   = K_conj_eq(3, 1:2);
K_phiphi = K_conj_eq(3, 3);
K_eff_an = K_phiphi - K_phiu * (K_uu \ K_uphi);

dphi = 1e-6;
uP = solve_freetrim_proto(V0, F, u_eq, phi0 + dphi, phys, waveEQ);
uM = solve_freetrim_proto(V0, F, u_eq, phi0 - dphi, phys, waveEQ);
outEqP = eval_loads_and_jacobian_proto(V0, F, [uP; phi0 + dphi], phys, waveEQ);
outEqM = eval_loads_and_jacobian_proto(V0, F, [uM; phi0 - dphi], phys, waveEQ);

du_dphi_fd = (uP - uM) / (2*dphi);
K_eff_fd   = -(outEqP.vec7(7) - outEqM.vec7(7)) / (2*dphi);

err_dudphi = norm(du_dphi_an - du_dphi_fd) / norm(du_dphi_fd);
err_Keff   = abs(K_eff_an - K_eff_fd) / abs(K_eff_fd);
fprintf('3. Free-trim sensitivity ||du/dphi_an - fd||/||fd|| = %.3e\n', err_dudphi);
fprintf('4. Schur-complement K_eff_an=%.6e vs K_eff_fd=%.6e (RelErr=%.3e, Fixed K_phiphi=%.6e)\n', ...
    K_eff_an, K_eff_fd, err_Keff, K_phiphi);
assert(err_dudphi < 1e-7 && err_Keff < 1e-7, 'Schur-complement free-trim sensitivity check failed!');
assert(K_eff_an <= K_phiphi + 1e-9, 'Rayleigh-Schur softening theorem violated!');

save('D:\JNAMT\05_Mathematical_Formulation\g3_derivative_audit_results.mat', ...
    'report', 'invErr', 'err_dudphi', 'err_Keff', 'K_eff_an', 'K_phiphi');
fprintf('=== ALL GATE G3 MATHEMATICAL IDENTITIES INDEPENDENTLY VERIFIED ===\n');
end

function u = solve_freetrim_proto(V0, F, uInit, phi, phys, wave)
u = uInit;
for it = 1:25
    [out, J] = eval_loads_and_jacobian_proto(V0, F, [u; phi], phys, wave);
    r = [out.vec7(3) - phys.W; out.vec7(5)];
    if norm([r(1)/phys.W; r(2)/(phys.W*20)]) < 1e-13
        return;
    end
    du = - J([3,5], 1:2) \ r;
    % Damped backtracking if step is huge on initial iteration
    maxStep = max(abs(du(1))/1.0, abs(du(2))/deg2rad(15));
    if maxStep > 1
        du = du / maxStep;
    end
    u = u + du;
end
error('Prototype free-trim Newton failed to converge');
end

function [out, J_an, J_no_bnd] = eval_loads_and_jacobian_proto(V0, F, q, phys, wave)
zs = q(1); th = q(2); ph = q(3);
RY = [cos(th), 0, sin(th); 0, 1, 0; -sin(th), 0, cos(th)];
RX = [1, 0, 0; 0, cos(ph), -sin(ph); 0, sin(ph), cos(ph)];
R  = RY * RX;
XG = phys.XG0 + [0; 0; zs];

dV0 = V0 - phys.xG';
VW  = (R * dV0')' + XG';

[n0, area0, ~] = tri_geom(V0, F);
nW = (R * n0')';

eY    = [0; 1; 0];
eZ    = [0; 0; 1];
eRoll = [cos(th); 0; -sin(th)];
deRoll_dth = [-sin(th); 0; -cos(th)];

Fvec   = zeros(3,1);
Mvec   = zeros(3,1);
JF_int = zeros(3,3);
JM_int = zeros(3,3);
JF_bnd = zeros(3,3);
JM_bnd = zeros(3,3);

[baryQ, wQ] = tri_quad_7pt();
[sG, wG]    = line_quad_5pt(); % 5-pt Gauss-Legendre on [0,1]

% Maximum wave curvature bound to detect potential interior intersections without vertex sign change
maxSlope = wave.k * (wave.a + wave.k * wave.a^2);

for fIdx = 1:size(F, 1)
    tri = VW(F(fIdx,:), :);
    nf  = nW(fIdx, :)';
    af  = area0(fIdx);
    dn_dq = [zeros(3,1), cross(eY, nf), cross(eRoll, nf)];

    % Bounding check for interior wave intersection even when vertices share wet/dry sign
    maxEdge = max([norm(tri(2,:)-tri(1,:)), norm(tri(3,:)-tri(2,:)), norm(tri(1,:)-tri(3,:))]);
    [etaV, ~] = eval_wave_eta(tri(:,1), tri(:,2), wave);
    hV = etaV - tri(:,3);
    safetyBand = 0.55 * maxSlope * maxEdge + 1e-11;

    if all(hV < -safetyBand)
        continue; % certified strictly dry (no interior crest possible)
    elseif all(hV > safetyBand)
        % certified strictly wet: 7-pt triangle quadrature
        accumulate_flat_tri(tri, af);
    else
        % Sub-split panel into 4 congruent sub-triangles to ensure monotone single-arc intersection per sub-panel,
        % then apply EXACT Transfinite Curved-Waterline Mapping X(xi, s) + exact curved boundary integral!
        subTris = subdivide_tri(tri, 2);
        subArea = af / 4;
        for sIdx = 1:4
            st = subTris(:,:,sIdx);
            [etaS, ~] = eval_wave_eta(st(:,1), st(:,2), wave);
            hS = etaS - st(:,3);
            % Also check edge midpoints & centroid in case of shallow interior grazing
            ptsMid = [0.5*(st(1,:)+st(2,:)); 0.5*(st(2,:)+st(3,:)); 0.5*(st(3,:)+st(1,:)); mean(st,1)];
            [etaM, ~] = eval_wave_eta(ptsMid(:,1), ptsMid(:,2), wave);
            hM = etaM - ptsMid(:,3);
            if all(hS <= 0) && all(hM <= 0)
                continue;
            elseif all(hS >= 0) && all(hM >= 0)
                accumulate_flat_tri(st, subArea);
            elseif all(hS <= 0) || all(hS >= 0)
                % Interior wave crest/trough grazing without vertex sign change: refine once more (n=4)
                sub2 = subdivide_tri(st, 4);
                for k2 = 1:size(sub2,3)
                    st2 = sub2(:,:,k2);
                    [e2, ~] = eval_wave_eta(st2(:,1), st2(:,2), wave);
                    h2 = e2 - st2(:,3);
                    if all(h2 <= 0)
                        continue;
                    elseif all(h2 >= 0)
                        accumulate_flat_tri(st2, subArea/16);
                    else
                        integrate_curved_clipped_subtri(st2, h2);
                    end
                end
            else
                integrate_curved_clipped_subtri(st, hS);
            end
        end
    end
end

Qphi = eRoll' * Mvec;
out.F = Fvec;
out.M = Mvec;
out.Qphi = Qphi;
out.vec7 = [Fvec; Mvec; Qphi];

JF_tot = JF_int + JF_bnd;
JM_tot = JM_int + JM_bnd;
JQ_tot = eRoll' * JM_tot;
JQ_tot(2) = JQ_tot(2) + deRoll_dth' * Mvec;

JQ_nob = eRoll' * JM_int;
JQ_nob(2) = JQ_nob(2) + deRoll_dth' * Mvec;

J_an     = [JF_tot; JM_tot; JQ_tot];
J_no_bnd = [JF_int; JM_int; JQ_nob];

    function accumulate_flat_tri(triPts, triArea)
        for qq = 1:numel(wQ)
            Xp = (baryQ(qq,:) * triPts)';
            accumulate_point(Xp, wQ(qq) * triArea);
        end
    end

    function accumulate_point(Xp, dS)
        rP = Xp - XG;
        mP = cross(rP, nf);
        [pV, gradP, ~] = eval_wave_pressure(Xp, phys, wave);
        Fvec = Fvec - pV * nf * dS;
        Mvec = Mvec - pV * mP * dS;

        dX = [eZ, cross(eY, rP), cross(eRoll, rP)];
        dm = [zeros(3,1), cross(eY, mP), cross(eRoll, mP)];
        dp_dq = gradP' * dX;

        JF_int = JF_int - dS * (nf * dp_dq + pV * dn_dq);
        JM_int = JM_int - dS * (mP * dp_dq + pV * dm);
    end

    function integrate_curved_clipped_subtri(st, hS)
        wetMask = hS >= 0;
        nWet = sum(wetMask);
        idx = [1 2 3];
        if nWet == 1
            iW = idx(wetMask);
            iD = idx(~wetMask);
            Vw = st(iW, :)';
            A  = find_edge_root(st(iW,:), st(iD(1),:), hS(iW), hS(iD(1)), wave)';
            B  = find_edge_root(st(iW,:), st(iD(2),:), hS(iW), hS(iD(2)), wave)';
            chord = B - A;
            cLen  = norm(chord);
            if cLen < 1e-15, return; end
            ePerp = cross(nf, chord / cLen); % unit in-plane perpendicular to chord AB

            % 5x5 tensor-product Gauss-Legendre over exact curved-boundary domain X(xi,s) = (1-xi)*Vw + xi*gamma(s)
            for is = 1:numel(wG)
                s = sG(is);
                [gam, dgam_ds] = eval_curved_waterline_pt(A, chord, ePerp, s, wave);
                % Surface integral across xi in [0,1]
                Jbase = abs(nf' * cross(gam - Vw, dgam_ds));
                if Jbase > 1e-16
                    for ixi = 1:numel(wG)
                        xi = sG(ixi);
                        Xp = (1 - xi) * Vw + xi * gam;
                        dS = wG(is) * wG(ixi) * xi * Jbase;
                        accumulate_point(Xp, dS);
                    end
                end
                % Exact curved waterline boundary integral at xi = 1 (X = gam, where h(gam) == 0 to 1e-15!)
                accumulate_boundary_pt(gam, dgam_ds, wG(is));
            end

        elseif nWet == 2
            iD = idx(~wetMask);
            iW = idx(wetMask);
            Vw1 = st(iW(1), :)';
            Vw2 = st(iW(2), :)';
            A   = find_edge_root(st(iW(1),:), st(iD,:), hS(iW(1)), hS(iD), wave)';
            B   = find_edge_root(st(iW(2),:), st(iD,:), hS(iW(2)), hS(iD), wave)';
            chord = B - A;
            cLen  = norm(chord);
            ePerp = zeros(3,1);
            if cLen >= 1e-15
                ePerp = cross(nf, chord / cLen);
            end
            baseVec = Vw2 - Vw1;

            for is = 1:numel(wG)
                s = sG(is);
                bPt = (1 - s) * Vw1 + s * Vw2;
                if cLen >= 1e-15
                    [gam, dgam_ds] = eval_curved_waterline_pt(A, chord, ePerp, s, wave);
                else
                    gam = A; dgam_ds = zeros(3,1);
                end
                dX_dxi = gam - bPt;
                for ixi = 1:numel(wG)
                    xi = sG(ixi);
                    Xp = (1 - xi) * bPt + xi * gam;
                    dX_ds = (1 - xi) * baseVec + xi * dgam_ds;
                    Jjac = abs(nf' * cross(dX_dxi, dX_ds));
                    if Jjac > 1e-16
                        accumulate_point(Xp, wG(is) * wG(ixi) * Jjac);
                    end
                end
                if cLen >= 1e-15
                    accumulate_boundary_pt(gam, dgam_ds, wG(is));
                end
            end
        end
    end

    function accumulate_boundary_pt(gam, dgam_ds, ws)
        [pVal, ~, gradH] = eval_wave_pressure(gam, phys, wave);
        if abs(pVal) > 1e-15
            denom = norm(cross(nf, gradH));
            dl = ws * norm(dgam_ds);
            if denom > 1e-12 && dl > 1e-16
                rPt = gam - XG;
                mPt = cross(rPt, nf);
                dX_dq = [eZ, cross(eY, rPt), cross(eRoll, rPt)];
                vGamma = (gradH' * dX_dq) / denom;
                JF_bnd = JF_bnd - (pVal * dl) * (nf * vGamma);
                JM_bnd = JM_bnd - (pVal * dl) * (mPt * vGamma);
            end
        end
    end
end

function [gam, dgam_ds] = eval_curved_waterline_pt(A, chord, ePerp, s, wave)
cPt = A + s * chord;
alpha = 0.0;
for it = 1:6
    X = cPt + alpha * ePerp;
    [eta, gEta] = eval_wave_eta(X(1), X(2), wave);
    h = eta - X(3);
    gradH = [gEta(1); gEta(2); -1];
    dh_dalpha = gradH' * ePerp;
    if abs(dh_dalpha) < 1e-14, break; end
    dalpha = -h / dh_dalpha;
    alpha = alpha + dalpha;
    if abs(dalpha) < 1e-15, break; end
end
gam = cPt + alpha * ePerp;
[~, gEta] = eval_wave_eta(gam(1), gam(2), wave);
gradH = [gEta(1); gEta(2); -1];
dh_dalpha = gradH' * ePerp;
if abs(dh_dalpha) > 1e-14
    dalpha_ds = -(gradH' * chord) / dh_dalpha;
else
    dalpha_ds = 0.0;
end
dgam_ds = chord + dalpha_ds * ePerp;
end

function [eta, gradEta] = eval_wave_eta(X, Y, wave)
if strcmp(wave.model, 'CalmWater')
    eta = zeros(size(X));
    gradEta = zeros(numel(X), 2);
    return;
end
cx = cos(wave.chi); sy = sin(wave.chi);
psi = wave.k * (X * cx + Y * sy - wave.xc);
if strcmp(wave.model, 'Stokes2FK')
    eta = wave.a * cos(psi) + 0.5 * wave.k * wave.a^2 * cos(2*psi);
    deta_dpsi = -wave.a * sin(psi) - wave.k * wave.a^2 * sin(2*psi);
else
    eta = wave.a * cos(psi);
    deta_dpsi = -wave.a * sin(psi);
end
gradEta = [deta_dpsi * (wave.k * cx), deta_dpsi * (wave.k * sy)];
end

function [p, gradP, gradH] = eval_wave_pressure(Xpt, phys, wave)
X = Xpt(1); Y = Xpt(2); Z = Xpt(3);
rg = phys.rho * phys.g;
[eta, gEta] = eval_wave_eta(X, Y, wave);
gradH = [gEta(1); gEta(2); -1];

switch wave.model
    case 'CalmWater'
        p = -rg * Z;
        gradP = [0; 0; -rg];
    case 'QuasiStaticWave'
        p = rg * (eta - Z);
        gradP = [rg * gEta(1); rg * gEta(2); -rg];
    case 'WheelerFK'
        ex = exp(wave.k * (Z - eta));
        p = -rg * Z + rg * eta * ex;
        fac = rg * ex * (1 - wave.k * eta);
        gradP = [fac * gEta(1); fac * gEta(2); -rg + rg * wave.k * eta * ex];
    case 'UnstretchedAiryFK'
        ex = exp(wave.k * Z);
        p = -rg * Z + rg * eta * ex;
        gradP = [rg * ex * gEta(1); rg * ex * gEta(2); -rg + rg * wave.k * eta * ex];
    case 'Stokes2FK'
        cx = cos(wave.chi); sy = sin(wave.chi);
        psi = wave.k * (X * cx + Y * sy - wave.xc);
        ex  = exp(wave.k * Z);
        ex2 = exp(2 * wave.k * Z);
        p = -rg * Z + rg * wave.a * ex * cos(psi) - 0.5 * rg * wave.k * wave.a^2 * ex2;
        dp_dpsi = -rg * wave.a * ex * sin(psi);
        gradP = [dp_dpsi * wave.k * cx; ...
                 dp_dpsi * wave.k * sy; ...
                 -rg + rg * wave.k * wave.a * ex * cos(psi) - rg * wave.k^2 * wave.a^2 * ex2];
end
end

function P = find_edge_root(P1, P2, h1, h2, wave)
t = h1 / (h1 - h2);
t = min(max(t, 0), 1);
dP = P2 - P1;
for k = 1:7
    P = P1 + t * dP;
    [eta, gEta] = eval_wave_eta(P(1), P(2), wave);
    h = eta - P(3);
    dh_dt = gEta(1)*dP(1) + gEta(2)*dP(2) - dP(3);
    if abs(dh_dt) < 1e-14, break; end
    dt = -h / dh_dt;
    t = min(max(t + dt, 0), 1);
    if abs(dt) < 1e-15, break; end
end
P = P1 + t * dP;
end

function subTris = subdivide_tri(tri, n)
subTris = zeros(3, 3, n^2);
cnt = 0;
P1 = tri(1,:); e1 = (tri(2,:) - tri(1,:))/n; e2 = (tri(3,:) - tri(1,:))/n;
for i = 0:n-1
    for j = 0:(n-1-i)
        A = P1 + i*e1 + j*e2;
        B = P1 + (i+1)*e1 + j*e2;
        C = P1 + i*e1 + (j+1)*e2;
        cnt = cnt + 1;
        subTris(:,:,cnt) = [A; B; C];
        if i + j < n - 1
            D = P1 + (i+1)*e1 + (j+1)*e2;
            cnt = cnt + 1;
            subTris(:,:,cnt) = [B; D; C];
        end
    end
end
end

function [n, area, cent] = tri_geom(V, F)
P1 = V(F(:,1), :); P2 = V(F(:,2), :); P3 = V(F(:,3), :);
cr = cross(P2 - P1, P3 - P1, 2);
area = 0.5 * sqrt(sum(cr.^2, 2));
n = cr ./ max(2*area, 1e-30);
cent = (P1 + P2 + P3) / 3;
end

function [bary, w] = tri_quad_7pt()
a1 = 1/3; w1 = 0.225000000000000;
a2 = 0.059715871789770; b2 = 0.470142064105115; w2 = 0.132394152788506;
a3 = 0.797426985353087; b3 = 0.101286507323456; w3 = 0.125939180544827;
bary = [a1 a1 a1;
        a2 b2 b2; b2 a2 b2; b2 b2 a2;
        a3 b3 b3; b3 a3 b3; b3 b3 a3];
w = [w1; w2; w2; w2; w3; w3; w3];
end

function [s, w] = line_quad_5pt()
% 7-point Gauss-Legendre rule on [0,1] (exact to polynomial degree 13 -> ~1e-15 on trigonometric wave arcs)
xi = [-0.9491079123427585; -0.7415311855993945; -0.4058451513773972; 0.0; ...
       0.4058451513773972;  0.7415311855993945;  0.9491079123427585];
wi = [ 0.1294849661688697;  0.2797053914892766;  0.3818300505051189; 0.4179591836734694; ...
       0.3818300505051189;  0.2797053914892766;  0.1294849661688697];
s = 0.5 * (xi + 1);
w = 0.5 * wi;
end

function [V, F] = build_asymmetric_flared_test_hull(Nx, Ns)
xVec = linspace(-10, 11, Nx);
sVec = linspace(-1, 1, 2*Ns + 1);
D = 5.0;
V = zeros(Nx * numel(sVec) + 2, 3);
for ix = 1:Nx
    xi = xVec(ix) / 10.5;
    halfB_keel = max(0.15, 2.2 * (1 - 0.75*xi^2) * (1 - 0.18*xi));
    flareGain  = 1.1 + 0.65 * max(xi, 0)^1.5;
    zKeelRise  = 0.35 * max(xi - 0.3, 0)^2;
    for is = 1:numel(sVec)
        s = sVec(is);
        as = abs(s);
        z = zKeelRise + (D - zKeelRise) * (as^1.35);
        y = sign(s) * halfB_keel * sin(0.5*pi*as) * (1 + (flareGain - 1)*(z/D)^2);
        V((ix-1)*numel(sVec) + is, :) = [xVec(ix), y, z];
    end
end
nPerSec = numel(sVec);
idxAftCent  = Nx * nPerSec + 1;
idxForeCent = Nx * nPerSec + 2;
V(idxAftCent, :)  = [xVec(1), 0, 0.5*D];
V(idxForeCent, :) = [xVec(end), 0, 0.5*D];

F = [];
for ix = 1:Nx-1
    for is = 1:nPerSec-1
        i1 = (ix-1)*nPerSec + is;
        i2 = ix*nPerSec + is;
        i3 = ix*nPerSec + (is+1);
        i4 = (ix-1)*nPerSec + (is+1);
        F = [F; i1, i2, i3; i1, i3, i4]; %#ok<AGROW>
    end
end
for ix = 1:Nx-1
    s1 = (ix-1)*nPerSec + 1;
    s2 = ix*nPerSec + 1;
    p2 = ix*nPerSec + nPerSec;
    p1 = (ix-1)*nPerSec + nPerSec;
    F = [F; s1, p1, p2; s1, p2, s2]; %#ok<AGROW>
end
for is = 1:nPerSec-1
    i1 = is; i2 = is + 1;
    F = [F; idxAftCent, i1, i2]; %#ok<AGROW>
end
F = [F; idxAftCent, nPerSec, 1];
off = (Nx-1)*nPerSec;
for is = 1:nPerSec-1
    i1 = off + is; i2 = off + is + 1;
    F = [F; idxForeCent, i2, i1]; %#ok<AGROW>
end
F = [F; idxForeCent, off + 1, off + nPerSec];
% Orient faces outward (pointing from hull interior into water so bottom has n_Z < 0 and F_Z > 0)
[~, ~, cent] = tri_geom(V, F);
[nTmp, ~, ~] = tri_geom(V, F);
hullCenter = [0, 0, 0.65*D];
if sum(sum((cent - hullCenter) .* nTmp, 2)) < 0
    F = F(:, [1 3 2]);
end
end
