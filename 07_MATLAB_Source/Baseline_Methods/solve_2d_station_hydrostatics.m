function out = solve_2d_station_hydrostatics(mesh, phiGridDeg, xcOverLambdaGrid, phys, waveBase, opts)
%SOLVE_2D_STATION_HYDROSTATICS Conventional 2D longitudinal station/strip hydrostatics
% in calm water and regular longitudinal waves (supporting QuasiStaticWave and Smith-effect
% undisturbed Froude-Krylov strip pressure cf. Lu, Gu & Boulougouris 2019 Eqs. 19-20).
%
% Used as a principal baseline method in Task 6 controlled discrepancy attribution
% (2D transverse station integration vs. 3D exact curved-wave surface integration).

if nargin < 6, opts = struct(); end
if ~isfield(opts, 'mode'),        opts.mode        = 'FreeTrim'; end
if ~isfield(opts, 'tol'),         opts.tol         = 1e-8;       end
if ~isfield(opts, 'maxIter'),     opts.maxIter     = 30;         end
if ~isfield(opts, 'uCalm0'),      opts.uCalm0      = [0; 0];     end
if ~isfield(opts, 'nSubSection'), opts.nSubSection = 81;         end

if ~isfield(mesh, 'stations') || isempty(mesh.stations)
    mesh.stations = extract_stations_from_mesh(mesh, 61);
end

phiDeg = phiGridDeg(:)';
phiRad = deg2rad(phiDeg);
xcFrac = xcOverLambdaGrid(:)';
if isempty(xcFrac), xcFrac = 0; end

if isscalar(phiDeg) && isscalar(xcFrac) && (~isfield(opts, 'forceManifold') || ~opts.forceManifold)
    wave = waveBase;
    if ~strcmp(wave.model, 'CalmWater') && isfield(wave, 'lambda') && wave.lambda > 0
        wave.xc = xcFrac(1) * wave.lambda;
    end
    u0 = opts.uCalm0;
    if isfield(opts, 'u0'), u0 = opts.u0; end
    out = solve_single_2d_eq(mesh, phiRad(1), phys, wave, opts, u0);
    return;
end

Nphi = numel(phiDeg);
Nxc  = numel(xcFrac);
GZ_conj  = nan(Nxc, Nphi);
zsMat    = nan(Nxc, Nphi);
thetaMat = nan(Nxc, Nphi);
GM_eff   = nan(Nxc, Nphi);
iterMat  = zeros(Nxc, Nphi);
convMat  = false(Nxc, Nphi);

[~, idx0] = min(abs(phiRad));
uPrev0 = opts.uCalm0(:);
tStart = tic;

for ix = 1:Nxc
    wave = waveBase;
    if ~strcmp(wave.model, 'CalmWater') && isfield(wave, 'lambda') && wave.lambda > 0
        wave.xc = xcFrac(ix) * wave.lambda;
    else
        wave.xc = 0;
    end

    eq0 = solve_single_2d_eq(mesh, phiRad(idx0), phys, wave, opts, uPrev0);
    rec(ix, idx0, eq0);
    if eq0.converged, uPrev0 = eq0.u; end

    uPrev = eq0.u;
    for ip = idx0+1:Nphi
        eqk = solve_single_2d_eq(mesh, phiRad(ip), phys, wave, opts, uPrev);
        rec(ix, ip, eqk);
        if eqk.converged, uPrev = eqk.u; end
    end

    uPrev = eq0.u;
    for ip = idx0-1:-1:1
        eqk = solve_single_2d_eq(mesh, phiRad(ip), phys, wave, opts, uPrev);
        rec(ix, ip, eqk);
        if eqk.converged, uPrev = eqk.u; end
    end
end

% Compute upright GM_phase via central difference in phi around idx0 (or small dphi)
GM_phase    = GM_eff(:, idx0);
GZmax_phase = nan(Nxc, 1);
phiV_phase  = nan(Nxc, 1);
posMask     = phiDeg >= -1e-9;
phiPosD     = phiDeg(posMask);

for ix = 1:Nxc
    gzRow = GZ_conj(ix, posMask);
    if all(isnan(gzRow)), continue; end
    [gMax, iMax] = max(gzRow);
    GZmax_phase(ix) = gMax;
    if gMax > 0
        postIdx = iMax:numel(phiPosD);
        negAfter = find(gzRow(postIdx) <= 0, 1, 'first');
        if ~isempty(negAfter) && negAfter > 1
            k2 = postIdx(negAfter); k1 = k2 - 1;
            phiV_phase(ix) = phiPosD(k1) + (0 - gzRow(k1))*(phiPosD(k2)-phiPosD(k1))/(gzRow(k2)-gzRow(k1));
        elseif isempty(negAfter)
            phiV_phase(ix) = phiPosD(end);
        else
            phiV_phase(ix) = 0;
        end
    else
        phiV_phase(ix) = 0;
    end
end

out.phiDeg          = phiDeg;
out.phiRad          = phiRad;
out.xcOverLambda    = xcFrac;
out.mode            = opts.mode;
out.GZ_conj         = GZ_conj;
out.zs              = zsMat;
out.theta           = thetaMat;
out.thetaDeg        = rad2deg(thetaMat);
out.GM_eff          = GM_eff;
out.GM_phase        = GM_phase;
out.GM_min          = min(GM_phase);
out.GM_max          = max(GM_phase);
out.dGM_amp         = 0.5 * (max(GM_phase) - min(GM_phase));
out.GZmax_phase     = GZmax_phase;
out.phiV_phase      = phiV_phase;
out.iterations      = iterMat;
out.converged       = convMat;
out.totalRuntimeSec = toc(tStart);

    function rec(r, c, eqPt)
        convMat(r, c) = eqPt.converged;
        iterMat(r, c) = eqPt.iterations;
        if eqPt.converged
            GZ_conj(r, c)  = eqPt.GZ_conj;
            zsMat(r, c)    = eqPt.zs;
            thetaMat(r, c) = eqPt.theta;
            GM_eff(r, c)   = eqPt.GM_eff;
        end
    end
end

% =========================================================================
function eq = solve_single_2d_eq(mesh, phi, phys, wave, opts, u0)
isFree = strcmp(opts.mode, 'FreeTrim');
u = u0(:);
thFixed = u(2);
W = phys.W;
Lref = mesh.Lref;
Dref = mesh.Dref;

hZ = max(1e-5 * Dref, 1e-6);
hT = 1e-5;
conv = false;
iter = 0;

[Fz, My, Qphi] = eval_2d_loads(mesh.stations, [u(1); u(2); phi], phys, wave);
rVec = get_r(Fz, My, W, isFree);
rNorm = get_rn(rVec, W, Lref, isFree);
if rNorm <= opts.tol, conv = true; end

while ~conv && iter < opts.maxIter
    iter = iter + 1;
    [FzP, MyP, ~] = eval_2d_loads(mesh.stations, [u(1)+hZ; u(2); phi], phys, wave);
    [FzM, MyM, ~] = eval_2d_loads(mesh.stations, [u(1)-hZ; u(2); phi], phys, wave);
    if isFree
        [FzTP, MyTP, ~] = eval_2d_loads(mesh.stations, [u(1); u(2)+hT; phi], phys, wave);
        [FzTM, MyTM, ~] = eval_2d_loads(mesh.stations, [u(1); u(2)-hT; phi], phys, wave);
        Jr = [(FzP - FzM)/(2*hZ), (FzTP - FzTM)/(2*hT); ...
              (MyP - MyM)/(2*hZ), (MyTP - MyTM)/(2*hT)];
        if rcond(Jr) < 1e-12, break; end
        du = -(Jr \ rVec);
    else
        dFdz = (FzP - FzM) / (2*hZ);
        if abs(dFdz) < 1e-12, break; end
        du = [-rVec(1)/dFdz; 0];
    end
    stepScale = min([1.0, 0.35*Dref/max(abs(du(1)),1e-15), deg2rad(10)/max(abs(du(2)),1e-15)]);
    du = stepScale * du;

    alpha = 1.0;
    for ls = 1:8
        uTry = u + alpha * du;
        if ~isFree, uTry(2) = thFixed; end
        [FzT, MyT, QphiT] = eval_2d_loads(mesh.stations, [uTry(1); uTry(2); phi], phys, wave);
        rTry = get_r(FzT, MyT, W, isFree);
        rnTry = get_rn(rTry, W, Lref, isFree);
        if rnTry < rNorm || ls == 8
            u = uTry; Fz = FzT; My = MyT; Qphi = QphiT; rVec = rTry; rNorm = rnTry;
            break;
        end
        alpha = 0.5 * alpha;
    end
    if rNorm <= opts.tol
        conv = true;
    end
end

% Finite-difference local effective tangent GM = d(GZ)/dphi at equilibrium
dphiFD = 1e-4;
[~, ~, Qp] = eval_2d_loads(mesh.stations, [u(1); u(2); phi + dphiFD], phys, wave);
[~, ~, Qm] = eval_2d_loads(mesh.stations, [u(1); u(2); phi - dphiFD], phys, wave);

eq.converged    = conv;
eq.u            = u;
eq.zs           = u(1);
eq.theta        = u(2);
eq.phi          = phi;
eq.iterations   = iter;
eq.residualNorm = rNorm;
eq.Qphi         = Qphi;
eq.GZ_conj      = -Qphi / W;
eq.GM_eff       = -(Qp - Qm) / (2 * dphiFD * W); % fixed-u approximation typical of 2D strip codes
end

function [Fz, My, Qphi] = eval_2d_loads(stations, q, phys, wave)
% 2D strip integration of buoyancy & transverse/longitudinal hydrostatic moments across stations.
% At each station x_k, builds the closed symmetric 2D polygon [(+y,z), (-y,z)], transforms
% into Earth frame via rigid_body_transform, clips against local wave line Z <= eta(X,Y),
% and integrates vertical buoyancy (including Smith attenuation factor exp(k*(Z_c - eta)) for FK).
Nst = numel(stations);
xArr  = zeros(Nst, 1);
dFz   = zeros(Nst, 1);
dMy   = zeros(Nst, 1);
dMx   = zeros(Nst, 1);

kin = rigid_body_transform([], [], q, phys);
R   = kin.R;
XG  = kin.XG;
xG  = phys.xG;
rg  = phys.rho * phys.g;

isCalm = strcmp(wave.model, 'CalmWater') || wave.H == 0;
isFK   = ismember(wave.model, {'WheelerFK', 'UnstretchedAiryFK', 'Stokes2FK', 'SmithStripFK'});

for is = 1:Nst
    st = stations(is);
    xArr(is) = st.x;
    if isempty(st.z) || numel(st.z) < 2, continue; end
    % Closed 2D section polygon in body frame (CCW when viewed from +x looking aft: port bottom->top, stbd top->bottom)
    zSec = [st.z(:); flipud(st.z(:))];
    ySec = [st.y(:); -flipud(st.y(:))];
    xSec = repmat(st.x, numel(zSec), 1);

    Vsec = (R * ([xSec, ySec, zSec]' - xG))' + XG';
    % Local wave elevation at each polygon vertex
    if isCalm
        etaV = zeros(size(Vsec,1), 1);
    else
        [etaV, ~] = eval_wave_field(Vsec(:,1), Vsec(:,2), Vsec(:,3), phys, wave);
    end
    hV = etaV - Vsec(:,3);

    % Clip 2D section polygon against hV >= 0 in (Y_earth, Z_earth) plane
    if all(hV <= 0), continue; end
    if all(hV >= 0)
        poly = Vsec;
    else
        nV = size(Vsec, 1);
        poly = zeros(0, 3);
        for e = 1:nV
            en = mod(e, nV) + 1;
            A = Vsec(e, :); B = Vsec(en, :);
            hA = hV(e);     hB = hV(en);
            if hA >= 0 && hB >= 0
                poly(end+1, :) = B; %#ok<AGROW>
            elseif hA >= 0 && hB < 0
                t = hA / (hA - hB);
                poly(end+1, :) = A + t*(B - A); %#ok<AGROW>
            elseif hA < 0 && hB >= 0
                t = hA / (hA - hB);
                poly(end+1, :) = A + t*(B - A); %#ok<AGROW>
                poly(end+1, :) = B; %#ok<AGROW>
            end
        end
    end
    if size(poly, 1) < 3, continue; end

    % Shoelace area & centroid in projected transverse (Y_earth, Z_earth) plane
    Yp = poly(:, 2); Zp = poly(:, 3); Xp = poly(:, 1);
    Ysh = [Yp(2:end); Yp(1)]; Zsh = [Zp(2:end); Zp(1)]; Xsh = [Xp(2:end); Xp(1)];
    cr2 = Yp .* Zsh - Ysh .* Zp;
    A2  = 0.5 * sum(cr2);
    if abs(A2) < 1e-12, continue; end
    sgn = sign(A2);
    A2  = abs(A2);
    Yc  = sum((Yp + Ysh) .* cr2) / (6 * sgn * A2);
    Zc  = sum((Zp + Zsh) .* cr2) / (6 * sgn * A2);
    Xc  = sum((Xp + Xsh) .* cr2) / (6 * sgn * A2);

    % Strip vertical buoyancy per unit length (with optional Smith attenuation factor cf. Lu et al. Eq. 19)
    smithFac = 1.0;
    if ~isCalm && isFK
        [etaC, ~] = eval_wave_field(Xc, Yc, Zc, phys, wave);
        if strcmp(wave.model, 'UnstretchedAiryFK') || strcmp(wave.model, 'Stokes2FK')
            % Effective pressure gradient dp/dZ = -rho*g*(1 - k*eta*exp(k*Z))
            smithFac = 1.0 - wave.k * etaC * exp(min(wave.k * Zc, 0.5));
            % Note: wait - in Airy wave crest (etaC > 0), dynamic pressure decays downward so dp/dZ = -rho*g + rho*g*k*eta*exp(k*Z) -> vertical buoyancy reduced under crest (Smith effect)!
        else
            smithFac = 1.0 - wave.k * etaC * exp(wave.k * (Zc - etaC));
        end
    end

    % Multiply by cosine of pitch angle dx_earth/dx_body ~ cos(theta) for inclined strip thickness
    fVert = rg * A2 * smithFac * cos(q(2));
    dFz(is) = fVert;
    % Moment about CG in Earth frame: r x [0; 0; fVert] = [(Yc - XG(2))*fVert; -(Xc - XG(1))*fVert; 0]
    dMx(is) =  (Yc - XG(2)) * fVert;
    dMy(is) = -(Xc - XG(1)) * fVert;
end

Fz = trapz(xArr, dFz);
Mx = trapz(xArr, dMx);
My = trapz(xArr, dMy);
% Project roll moment onto ship roll axis e_roll = [cos(theta); 0; -sin(theta)] (Mz = 0 in vertical-strip model)
Qphi = Mx * cos(q(2));
end

function r = get_r(Fz, My, W, isFree)
if isFree, r = [Fz - W; My]; else, r = Fz - W; end
end

function rn = get_rn(r, W, Lref, isFree)
if isFree, rn = max(abs(r(1))/W, abs(r(2))/(W*Lref)); else, rn = abs(r(1))/W; end
end

function stations = extract_stations_from_mesh(mesh, Nst)
V = mesh.V; F = mesh.F;
if isfield(mesh, 'isClosure')
    F = F(~mesh.isClosure, :);
end
xmin = min(V(:,1)); xmax = max(V(:,1)); L = xmax - xmin;
xs = linspace(xmin + 1e-4*L, xmax - 1e-4*L, Nst);
P1 = V(F(:,1),:); P2 = V(F(:,2),:); P3 = V(F(:,3),:);
P1(:,2) = abs(P1(:,2)); P2(:,2) = abs(P2(:,2)); P3(:,2) = abs(P3(:,2));
txMin = min([P1(:,1),P2(:,1),P3(:,1)],[],2); txMax = max([P1(:,1),P2(:,1),P3(:,1)],[],2);
stations = repmat(struct('x',0,'z',[],'y',[],'zMin',0,'zMax',0), Nst, 1);
for is = 1:Nst
    xk = xs(is); stations(is).x = xk;
    hit = find(txMin <= xk & txMax >= xk);
    segs = zeros(0,4);
    for h = 1:numel(hit)
        id = hit(h);
        tri = [P1(id,:); P2(id,:); P3(id,:)];
        pts = zeros(0,3); ed = [1 2; 2 3; 3 1];
        for e = 1:3
            A = tri(ed(e,1),:); B = tri(ed(e,2),:);
            if (A(1)-xk)*(B(1)-xk) <= 0 && abs(B(1)-A(1)) > 1e-12
                t = min(max((xk-A(1))/(B(1)-A(1)),0),1);
                P = A + t*(B-A);
                if isempty(pts) || min(vecnorm(pts-P,2,2)) > 1e-8, pts(end+1,:) = P; end %#ok<AGROW>
            end
        end
        if size(pts,1) == 2
            segs(end+1,:) = [pts(1,2), pts(1,3), pts(2,2), pts(2,3)]; %#ok<AGROW>
        end
    end
    if isempty(segs), continue; end
    zlo = min([segs(:,2); segs(:,4)]); zhi = max([segs(:,2); segs(:,4)]);
    zq = linspace(zlo, zhi, 101)';
    yq = zeros(size(zq));
    z1 = segs(:,2); z2 = segs(:,4); y1 = segs(:,1); y2 = segs(:,3);
    zMin = min(z1,z2); zMax = max(z1,z2); dz = z2 - z1;
    for k = 1:numel(zq)
        z = zq(k); h2 = find(zMin <= z+1e-6 & zMax >= z-1e-6);
        ym = 0;
        for ii = 1:numel(h2)
            id = h2(ii);
            if abs(dz(id)) < 1e-10, ym = max([ym, y1(id), y2(id)]);
            else, t = min(max((z-z1(id))/dz(id),0),1); ym = max(ym, y1(id)+t*(y2(id)-y1(id))); end
        end
        yq(k) = ym;
    end
    stations(is).z = zq; stations(is).y = yq; stations(is).zMin = zlo; stations(is).zMax = zhi;
end
end
