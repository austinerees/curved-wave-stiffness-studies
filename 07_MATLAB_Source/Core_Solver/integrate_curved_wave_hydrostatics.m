function res = integrate_curved_wave_hydrostatics(mesh, q, phys, wave, opts)
%INTEGRATE_CURVED_WAVE_HYDROSTATICS Vectorized 3D curved-wave hydrostatic & Froude-Krylov
% surface integrator with exact transfinite curved-waterline sub-panel quadrature and
% analytical moving-boundary Leibniz tangent stiffness Jacobian.
%
% Inputs:
%   mesh : struct with fields .V (Nv x 3), .F (Nf x 3), .n0 (Nf x 3), .area0 (Nf x 1),
%          optional .isClosure (Nf x 1 logical flagging mathematical deck/closure triangles)
%   q    : [z_s; theta; phi] ([m; rad; rad])
%   phys : struct with .rho, .g, .xG (3x1), .XG0 (3x1), optional .W
%   wave : struct defining wave model and parameters
%   opts : optional struct:
%          .computeJacobian (default true)
%          .useCurvedClip   (default true; if false, uses planar straight-chord clipping)
%          .nSubSplit       (default 2; sub-triangle pre-split on intersected panels)

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'computeJacobian'), opts.computeJacobian = true; end
if ~isfield(opts, 'useCurvedClip'),   opts.useCurvedClip   = true; end
if ~isfield(opts, 'nSubSplit'),       opts.nSubSplit       = 2;    end

kin = rigid_body_transform(mesh.V, mesh.n0, q, phys);
VW  = kin.VW;
nW  = kin.nW;
XG  = kin.XG;
eY  = kin.eY;
eZ  = kin.eZ;
eR  = kin.eRoll;
deR = kin.deRoll_dth;

F   = mesh.F;
Nf  = size(F, 1);
af0 = mesh.area0;
hasClosureTag = isfield(mesh, 'isClosure') && numel(mesh.isClosure) == Nf;

% Evaluate vertex wave elevations across all vertices once
[etaVert, ~] = eval_wave_field(VW(:,1), VW(:,2), VW(:,3), phys, wave);
hVert = etaVert - VW(:,3);
hTri  = [hVert(F(:,1)), hVert(F(:,2)), hVert(F(:,3))]; % Nf x 3

% Exact simplex C^2 interpolation bound (1/6 * ||Hess(eta)||_2 * L_edge^2, with 1.5x margin -> 0.25)
% guarantees detection of any interior wave crest/trough without vertex sign change!
if strcmp(wave.model, 'CalmWater') || wave.H == 0
    maxCurv = 0;
else
    aW = 0.5 * wave.H;
    maxCurv = (wave.k^2) * (aW + 2.0 * wave.k * aW^2);
end

P1 = VW(F(:,1), :);
P2 = VW(F(:,2), :);
P3 = VW(F(:,3), :);
maxEdge = max([vecnorm(P2 - P1, 2, 2), vecnorm(P3 - P2, 2, 2), vecnorm(P1 - P3, 2, 2)], [], 2);
safetyBand = 0.25 * maxCurv * (maxEdge.^2) + 1e-10;

minH = min(hTri, [], 2);
maxH = max(hTri, [], 2);

isDry = maxH < -safetyBand;
isWet = minH >  safetyBand;
isCut = ~(isDry | isWet);

% Track whether any mathematical closure lid is wetted
closureWettedArea = 0;

[baryQ, wQ] = tri_quad_7pt();
[sG, wG]    = line_quad_7pt();

Fvec   = zeros(3, 1);
Mvec   = zeros(3, 1);
JF_int = zeros(3, 3);
JM_int = zeros(3, 3);
JF_bnd = zeros(3, 3);
JM_bnd = zeros(3, 3);

% Auxiliary geometric hydrostatics (exact submerged volume below Z=eta, COB, waterplane)
volWet   = 0;
momVol   = zeros(3, 1); % int_{Omega_W} X dV
areaWP   = 0;
mom1WP   = zeros(2, 1); % [int X dA; int Y dA]
mom2WP   = zeros(3, 1); % [int X^2 dA; int Y^2 dA; int X*Y dA]
wetAreaS = 0;

% -------------------------------------------------------------------------
% 1. VECTORIZED BATCH INTEGRATION OVER ALL STRICTLY WET PANELS
% -------------------------------------------------------------------------
wetIdx = find(isWet);
if ~isempty(wetIdx)
    Nw = numel(wetIdx);
    Fw = F(wetIdx, :);
    aw = af0(wetIdx);
    nw = nW(wetIdx, :);
    wetAreaS = wetAreaS + sum(aw);
    if hasClosureTag
        closureWettedArea = closureWettedArea + sum(aw(mesh.isClosure(wetIdx)));
    end

    W1 = VW(Fw(:,1), :); W2 = VW(Fw(:,2), :); W3 = VW(Fw(:,3), :);
    for qq = 1:numel(wQ)
        Xq = baryQ(qq,1)*W1 + baryQ(qq,2)*W2 + baryQ(qq,3)*W3; % Nw x 3
        dS = wQ(qq) * aw; % Nw x 1
        [etaQ, ~, pQ, gradPQ, ~] = eval_wave_field(Xq(:,1), Xq(:,2), Xq(:,3), phys, wave);

        rQ = Xq - XG'; % Nw x 3
        mQ = cross(rQ, nw, 2); % Nw x 3
        pdS = pQ .* dS;

        Fvec = Fvec - sum(nw .* pdS, 1)';
        Mvec = Mvec - sum(mQ .* pdS, 1)';

        % Exact vertical-column volume below curved surface Z = eta(X,Y):
        % Since div([0,0,Z - eta(X,Y)]) = 1, and Z - eta = 0 on S_eta:
        % V_W = iiint 1 dV = iint_{S_W} (Z - eta) n_Z dS = -iint_{S_W} (eta - Z) n_Z dS
        hCol = etaQ - Xq(:,3); % >= 0
        dVol = -(hCol .* nw(:,3)) .* dS;
        volWet = volWet + sum(dVol);
        % Centroid of vertical column from Z to eta has midpoint Z_mid = 0.5*(Xq(:,3) + etaQ)
        momVol(1) = momVol(1) + sum(Xq(:,1) .* dVol);
        momVol(2) = momVol(2) + sum(Xq(:,2) .* dVol);
        momVol(3) = momVol(3) + sum(0.5 * (Xq(:,3) + etaQ) .* dVol);

        % Projected waterplane moments via -n_Z dS
        dAWP = -nw(:,3) .* dS;
        areaWP = areaWP + sum(dAWP);
        mom1WP(1) = mom1WP(1) + sum(Xq(:,1) .* dAWP);
        mom1WP(2) = mom1WP(2) + sum(Xq(:,2) .* dAWP);
        mom2WP(1) = mom2WP(1) + sum((Xq(:,1).^2) .* dAWP);
        mom2WP(2) = mom2WP(2) + sum((Xq(:,2).^2) .* dAWP);
        mom2WP(3) = mom2WP(3) + sum((Xq(:,1).*Xq(:,2)) .* dAWP);

        if opts.computeJacobian
            % dX/dq1 = eZ, dX/dq2 = eY x rQ, dX/dq3 = eR x rQ
            dX2 = [rQ(:,3), zeros(Nw,1), -rQ(:,1)];
            dX3 = [eR(2)*rQ(:,3) - eR(3)*rQ(:,2), ...
                   eR(3)*rQ(:,1) - eR(1)*rQ(:,3), ...
                   eR(1)*rQ(:,2) - eR(2)*rQ(:,1)];
            dp1 = gradPQ(:,3);
            dp2 = sum(gradPQ .* dX2, 2);
            dp3 = sum(gradPQ .* dX3, 2);

            dn2 = [nw(:,3), zeros(Nw,1), -nw(:,1)];
            dn3 = [eR(2)*nw(:,3) - eR(3)*nw(:,2), ...
                   eR(3)*nw(:,1) - eR(1)*nw(:,3), ...
                   eR(1)*nw(:,2) - eR(2)*nw(:,1)];
            dm2 = [mQ(:,3), zeros(Nw,1), -mQ(:,1)];
            dm3 = [eR(2)*mQ(:,3) - eR(3)*mQ(:,2), ...
                   eR(3)*mQ(:,1) - eR(1)*mQ(:,3), ...
                   eR(1)*mQ(:,2) - eR(2)*mQ(:,1)];

            JF_int(:,1) = JF_int(:,1) - sum(nw .* (dp1 .* dS), 1)';
            JF_int(:,2) = JF_int(:,2) - sum((nw .* dp2 + pQ .* dn2) .* dS, 1)';
            JF_int(:,3) = JF_int(:,3) - sum((nw .* dp3 + pQ .* dn3) .* dS, 1)';

            JM_int(:,1) = JM_int(:,1) - sum(mQ .* (dp1 .* dS), 1)';
            JM_int(:,2) = JM_int(:,2) - sum((mQ .* dp2 + pQ .* dm2) .* dS, 1)';
            JM_int(:,3) = JM_int(:,3) - sum((mQ .* dp3 + pQ .* dm3) .* dS, 1)';
        end
    end
end

% -------------------------------------------------------------------------
% 2. INTERSECTED / NEAR-WATERLINE PANELS (ADAPTIVE CURVED-WAVE QUADRATURE)
% -------------------------------------------------------------------------
cutIdx = find(isCut);
waterlineSegs = zeros(0, 6); % [Ax Ay Az Bx By Bz] for visualization & diagnostics
minTangencyNorm = inf;

for c = 1:numel(cutIdx)
    fIdx = cutIdx(c);
    tri  = [P1(fIdx,:); P2(fIdx,:); P3(fIdx,:)];
    nf   = nW(fIdx, :)';
    af   = af0(fIdx);
    isClos = hasClosureTag && mesh.isClosure(fIdx);
    dn_dq = [zeros(3,1), cross(eY, nf), cross(eR, nf)];

    nSplit = max(1, opts.nSubSplit);
    subTris = subdivide_tri_local(tri, nSplit);
    subArea = af / (nSplit^2);

    for sIdx = 1:size(subTris, 3)
        st = subTris(:,:,sIdx);
        [etaS, ~] = eval_wave_field(st(:,1), st(:,2), st(:,3), phys, wave);
        hS = etaS - st(:,3);
        ptsMid = [0.5*(st(1,:)+st(2,:)); 0.5*(st(2,:)+st(3,:)); 0.5*(st(3,:)+st(1,:)); mean(st,1)];
        [etaM, ~] = eval_wave_field(ptsMid(:,1), ptsMid(:,2), ptsMid(:,3), phys, wave);
        hM = etaM - ptsMid(:,3);

        if all(hS <= 0) && all(hM <= 0)
            continue;
        elseif all(hS >= 0) && all(hM >= 0)
            accum_flat_subtri(st, subArea, nf, dn_dq, isClos);
        elseif all(hS <= 0) || all(hS >= 0)
            % Interior wave crest/trough without vertex sign change -> 4x4 sub-refinement
            sub2 = subdivide_tri_local(st, 4);
            for k2 = 1:size(sub2, 3)
                st2 = sub2(:,:,k2);
                [e2, ~] = eval_wave_field(st2(:,1), st2(:,2), st2(:,3), phys, wave);
                h2 = e2 - st2(:,3);
                if all(h2 <= 0)
                    continue;
                elseif all(h2 >= 0)
                    accum_flat_subtri(st2, subArea/16, nf, dn_dq, isClos);
                else
                    accum_clipped_subtri(st2, h2, nf, dn_dq, isClos);
                end
            end
        else
            accum_clipped_subtri(st, hS, nf, dn_dq, isClos);
        end
    end
end

Qphi = eR' * Mvec;
res.F    = Fvec;
res.M    = Mvec;
res.Qphi = Qphi;
res.vec7 = [Fvec; Mvec; Qphi];

res.volWet = volWet;
if abs(volWet) > 1e-14
    res.COB = momVol / volWet;
else
    res.COB = XG;
end
res.areaWP = areaWP;
if abs(areaWP) > 1e-14
    res.COF = mom1WP / areaWP;
    % Transverse and longitudinal second moments of projected waterplane about COF
    res.Ixx_WP = mom2WP(2) - areaWP * (res.COF(2)^2);
    res.Iyy_WP = mom2WP(1) - areaWP * (res.COF(1)^2);
    res.Ixy_WP = mom2WP(3) - areaWP * res.COF(1) * res.COF(2);
else
    res.COF = [0; 0];
    res.Ixx_WP = 0; res.Iyy_WP = 0; res.Ixy_WP = 0;
end
res.wetSurfaceArea    = wetAreaS;
res.closureWettedArea = closureWettedArea;
res.minTangencyNorm   = minTangencyNorm;
res.waterlineSegs     = waterlineSegs;

if opts.computeJacobian
    JF_tot = JF_int + JF_bnd;
    JM_tot = JM_int + JM_bnd;
    JQ_tot = eR' * JM_tot;
    JQ_tot(2) = JQ_tot(2) + deR' * Mvec;

    JQ_nob = eR' * JM_int;
    JQ_nob(2) = JQ_nob(2) + deR' * Mvec;

    res.J_an     = [JF_tot; JM_tot; JQ_tot];
    res.J_no_bnd = [JF_int; JM_int; JQ_nob];
    res.K_conj   = -res.J_an([3, 5, 7], :);

    % Conventional flat-waterplane approximate 2x2 heave-trim Jacobian for d[Fz; My]/d[zs, theta]:
    % dFz/dzs ≈ -rho*g*A_WP, dFz/dtheta ≈ +rho*g*A_WP*(X_F - X_G),
    % dMy/dzs ≈ +rho*g*A_WP*(X_F - X_G), dMy/dtheta ≈ -rho*g*(Iyy_G)
    rg = phys.rho * phys.g;
    S_xG  = mom1WP(1) - areaWP * XG(1);
    Iyy_G = mom2WP(1) - 2*XG(1)*mom1WP(1) + (XG(1)^2)*areaWP;
    zBG   = res.COB(3) - XG(3);
    res.J_flat_2x2 = [-rg * areaWP,  rg * S_xG; ...
                       rg * S_xG,   -rg * (Iyy_G + volWet * zBG)];
end

% =========================================================================
    function accum_flat_subtri(triPts, triArea, nf, dn_dq, isClos)
        wetAreaS = wetAreaS + triArea;
        if isClos, closureWettedArea = closureWettedArea + triArea; end
        for qq2 = 1:numel(wQ)
            Xp = (baryQ(qq2,:) * triPts)';
            accum_single_pt(Xp, wQ(qq2) * triArea, nf, dn_dq);
        end
    end

    function accum_single_pt(Xp, dS, nf, dn_dq)
        [etaP, ~, pV, gradPV, ~] = eval_wave_field(Xp(1), Xp(2), Xp(3), phys, wave);
        rP = Xp - XG;
        mP = cross(rP, nf);
        Fvec = Fvec - pV * nf * dS;
        Mvec = Mvec - pV * mP * dS;

        hC2  = etaP - Xp(3);
        dV2  = -(hC2 * nf(3)) * dS;
        volWet = volWet + dV2;
        momVol = momVol + [Xp(1); Xp(2); 0.5*(Xp(3)+etaP)] * dV2;

        dA2 = -nf(3) * dS;
        areaWP    = areaWP + dA2;
        mom1WP    = mom1WP + [Xp(1); Xp(2)] * dA2;
        mom2WP    = mom2WP + [Xp(1)^2; Xp(2)^2; Xp(1)*Xp(2)] * dA2;

        if opts.computeJacobian
            dX = [eZ, cross(eY, rP), cross(eR, rP)];
            dm = [zeros(3,1), cross(eY, mP), cross(eR, mP)];
            dp_dq = gradPV * dX; % 1x3
            JF_int = JF_int - dS * (nf * dp_dq + pV * dn_dq);
            JM_int = JM_int - dS * (mP * dp_dq + pV * dm);
        end
    end

    function accum_clipped_subtri(st, hS, nf, dn_dq, isClos)
        wetMask = hS >= 0;
        nWet = sum(wetMask);
        idx3 = [1 2 3];
        if nWet == 1
            iW = idx3(wetMask); iD = idx3(~wetMask);
            Vw = st(iW, :)';
            A  = find_edge_root_local(st(iW,:), st(iD(1),:), hS(iW), hS(iD(1)), phys, wave)';
            B  = find_edge_root_local(st(iW,:), st(iD(2),:), hS(iW), hS(iD(2)), phys, wave)';
            waterlineSegs(end+1, :) = [A', B']; %#ok<AGROW>
            chord = B - A; cLen = norm(chord);
            if cLen < 1e-15, return; end

            if ~opts.useCurvedClip
                % Baseline planar straight-chord triangle [Vw, A, B]
                triChord = [Vw'; A'; B'];
                aChord = 0.5 * norm(cross(A - Vw, B - Vw));
                if aChord > 1e-16
                    accum_flat_subtri(triChord, aChord, nf, dn_dq, isClos);
                end
                if opts.computeJacobian
                    for is = 1:numel(wG)
                        gam = A + sG(is) * chord;
                        accum_bnd_pt(gam, chord, wG(is), nf);
                    end
                end
                return;
            end

            ePerp = cross(nf, chord / cLen);
            for is = 1:numel(wG)
                [gam, dgam_ds] = eval_curved_wl_local(A, chord, ePerp, sG(is), phys, wave);
                Jbase = abs(nf' * cross(gam - Vw, dgam_ds));
                if Jbase > 1e-16
                    for ixi = 1:numel(wG)
                        xi = sG(ixi);
                        Xp = (1 - xi) * Vw + xi * gam;
                        dS = wG(is) * wG(ixi) * xi * Jbase;
                        wetAreaS = wetAreaS + dS;
                        if isClos, closureWettedArea = closureWettedArea + dS; end
                        accum_single_pt(Xp, dS, nf, dn_dq);
                    end
                end
                if opts.computeJacobian
                    accum_bnd_pt(gam, dgam_ds, wG(is), nf);
                end
            end

        elseif nWet == 2
            iD = idx3(~wetMask); iW = idx3(wetMask);
            Vw1 = st(iW(1), :)'; Vw2 = st(iW(2), :)';
            A   = find_edge_root_local(st(iW(1),:), st(iD,:), hS(iW(1)), hS(iD), phys, wave)';
            B   = find_edge_root_local(st(iW(2),:), st(iD,:), hS(iW(2)), hS(iD), phys, wave)';
            waterlineSegs(end+1, :) = [A', B']; %#ok<AGROW>
            chord = B - A; cLen = norm(chord);

            if ~opts.useCurvedClip
                a1 = 0.5 * norm(cross(Vw2 - Vw1, A - Vw1));
                a2 = 0.5 * norm(cross(B - Vw2, A - Vw2));
                if a1 > 1e-16, accum_flat_subtri([Vw1'; Vw2'; A'], a1, nf, dn_dq, isClos); end
                if a2 > 1e-16, accum_flat_subtri([Vw2'; B'; A'],   a2, nf, dn_dq, isClos); end
                if opts.computeJacobian && cLen >= 1e-15
                    for is = 1:numel(wG)
                        gam = A + sG(is) * chord;
                        accum_bnd_pt(gam, chord, wG(is), nf);
                    end
                end
                return;
            end

            ePerp = zeros(3,1);
            if cLen >= 1e-15, ePerp = cross(nf, chord / cLen); end
            baseVec = Vw2 - Vw1;
            for is = 1:numel(wG)
                s = sG(is);
                bPt = (1 - s) * Vw1 + s * Vw2;
                if cLen >= 1e-15
                    [gam, dgam_ds] = eval_curved_wl_local(A, chord, ePerp, s, phys, wave);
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
                        dS = wG(is) * wG(ixi) * Jjac;
                        wetAreaS = wetAreaS + dS;
                        if isClos, closureWettedArea = closureWettedArea + dS; end
                        accum_single_pt(Xp, dS, nf, dn_dq);
                    end
                end
                if opts.computeJacobian && cLen >= 1e-15
                    accum_bnd_pt(gam, dgam_ds, wG(is), nf);
                end
            end
        end
    end

    function accum_bnd_pt(gam, dgam_ds, ws, nf)
        [~, ~, pVal, ~, gradHV] = eval_wave_field(gam(1), gam(2), gam(3), phys, wave);
        gradH = gradHV';
        denom = norm(cross(nf, gradH));
        minTangencyNorm = min(minTangencyNorm, denom);
        if abs(pVal) > 1e-15 && denom > 1e-12
            dl = ws * norm(dgam_ds);
            if dl > 1e-16
                rPt = gam - XG;
                mPt = cross(rPt, nf);
                dX_dq = [eZ, cross(eY, rPt), cross(eR, rPt)];
                vGamma = (gradH' * dX_dq) / denom;
                JF_bnd = JF_bnd - (pVal * dl) * (nf * vGamma);
                JM_bnd = JM_bnd - (pVal * dl) * (mPt * vGamma);
            end
        end
    end
end

function P = find_edge_root_local(P1, P2, h1, h2, phys, wave)
t = min(max(h1 / (h1 - h2), 0), 1);
dP = P2 - P1;
for k = 1:7
    P = P1 + t * dP;
    [eta, gEta] = eval_wave_field(P(1), P(2), P(3), phys, wave);
    h = eta - P(3);
    dh_dt = gEta(1)*dP(1) + gEta(2)*dP(2) - dP(3);
    if abs(dh_dt) < 1e-14, break; end
    dt = -h / dh_dt;
    t = min(max(t + dt, 0), 1);
    if abs(dt) < 1e-15, break; end
end
P = P1 + t * dP;
end

function [gam, dgam_ds] = eval_curved_wl_local(A, chord, ePerp, s, phys, wave)
cPt = A + s * chord;
cLen = norm(chord);
maxAlpha = 0.5 * cLen;
alpha = 0.0;
for it = 1:6
    X = cPt + alpha * ePerp;
    [eta, gEta] = eval_wave_field(X(1), X(2), X(3), phys, wave);
    h = eta - X(3);
    gradH = [gEta(1); gEta(2); -1];
    dh_da = gradH' * ePerp;
    if abs(dh_da) < 1e-12, break; end
    da = -h / dh_da;
    alpha = min(max(alpha + da, -maxAlpha), maxAlpha);
    if abs(da) < 1e-15, break; end
end
gam = cPt + alpha * ePerp;
[~, gEta] = eval_wave_field(gam(1), gam(2), gam(3), phys, wave);
gradH = [gEta(1); gEta(2); -1];
dh_da = gradH' * ePerp;
if abs(dh_da) > 1e-12 && abs(alpha) < maxAlpha
    da_ds = -(gradH' * chord) / dh_da;
else
    da_ds = 0.0;
end
dgam_ds = chord + da_ds * ePerp;
end

function subTris = subdivide_tri_local(tri, n)
if n == 1
    subTris = reshape(tri, 3, 3, 1);
    return;
end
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

function [bary, w] = tri_quad_7pt()
a1 = 1/3; w1 = 0.225000000000000;
a2 = 0.059715871789770; b2 = 0.470142064105115; w2 = 0.132394152788506;
a3 = 0.797426985353087; b3 = 0.101286507323456; w3 = 0.125939180544827;
bary = [a1 a1 a1; a2 b2 b2; b2 a2 b2; b2 b2 a2; a3 b3 b3; b3 a3 b3; b3 b3 a3];
w = [w1; w2; w2; w2; w3; w3; w3];
end

function [s, w] = line_quad_7pt()
xi = [-0.9491079123427585; -0.7415311855993945; -0.4058451513773972; 0.0; ...
       0.4058451513773972;  0.7415311855993945;  0.9491079123427585];
wi = [ 0.1294849661688697;  0.2797053914892766;  0.3818300505051189; 0.4179591836734694; ...
       0.3818300505051189;  0.2797053914892766;  0.1294849661688697];
s = 0.5 * (xi + 1);
w = 0.5 * wi;
end
