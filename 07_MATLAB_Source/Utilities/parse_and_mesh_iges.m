function mesh = parse_and_mesh_iges(igesPath, cfg)
%PARSE_AND_MESH_IGES Evaluates IGES NURBS/B-spline hull surfaces in pure Base MATLAB
% and constructs a certified genus-0 watertight 3D triangulated surface mesh plus
% matched 2D transverse station offset tables.
%
% Inputs:
%   igesPath : absolute path to .igs / .iges CAD file
%   cfg      : configuration struct:
%              .name          vessel identifier string
%              .levelFilter   IGES directory-entry level filter ([] = all levels)
%              .scale         scale factor from IGES units to target [m]
%              .xSign         +1 if +X_IGES is forward, -1 if +X_IGES is aft
%              .xMid_iges     X_IGES coordinate corresponding to midships (x = 0)
%              .zOffset_m     vertical shift [m] so body z = 0 is hull baseline
%              .Tdesign       design calm-water draft [m] above hull baseline
%              .Lpp, .Bwl, .Dref principal dimensions [m]
%              .flatDeckClip  logical: true to clip bare hull at z = Dclip and add tagged deck lid
%              .Dclip         deck clipping elevation [m] (used if flatDeckClip == true; Inf keeps sheer)
%              .nxGrid        longitudinal mesh stations (e.g. 48 Coarse, 76 Medium, 112 Fine, 160 Ref)
%              .nsGrid        cross-sectional arc-length nodes per half-section (e.g. 18, 28, 42, 60)
%              .nStations2D   number of 2D baseline transverse stations (default 81)

if ~isfield(cfg, 'levelFilter'),  cfg.levelFilter  = [];    end
if ~isfield(cfg, 'flatDeckClip'), cfg.flatDeckClip = false; end
if ~isfield(cfg, 'Dclip'),        cfg.Dclip        = inf;   end
if ~isfield(cfg, 'nxGrid'),       cfg.nxGrid       = 84;    end
if ~isfield(cfg, 'nsGrid'),       cfg.nsGrid       = 32;    end
if ~isfield(cfg, 'nStations2D'),  cfg.nStations2D  = 81;    end

% 1. Parse and evaluate exact NURBS surfaces from IGES (or reuse pre-evaluated CAD cache)
if isfield(cfg, 'cadCache') && ~isempty(cfg.cadCache)
    Vcad = cfg.cadCache.Vcad;
    Fcad = cfg.cadCache.Fcad;
else
    ig = read_iges_nurbs(igesPath, cfg.levelFilter);
    [Vcad, Fcad] = eval_cad_nurbs_patches(ig, cfg.scale, cfg.xSign, cfg.xMid_iges, cfg.zOffset_m);
    if isfinite(cfg.Dclip)
        [Vcad, Fcad] = clip_cad_tris_below_z(Vcad, Fcad, cfg.Dclip);
    end
end

% 2. High-resolution transverse slicing of exact NURBS surface triangulation
P1 = Vcad(Fcad(:,1), :); P2 = Vcad(Fcad(:,2), :); P3 = Vcad(Fcad(:,3), :);
P1(:,2) = abs(P1(:,2));  P2(:,2) = abs(P2(:,2));  P3(:,2) = abs(P3(:,2));

xmin = min(Vcad(:,1)); xmax = max(Vcad(:,1));
Lspan = xmax - xmin;
txMin = min([P1(:,1), P2(:,1), P3(:,1)], [], 2);
txMax = max([P1(:,1), P2(:,1), P3(:,1)], [], 2);

nxFine = max(321, 3 * cfg.nxGrid);
xsFine = linspace(xmin + 1e-5*Lspan, xmax - 1e-5*Lspan, nxFine);
sliceSegs = cell(nxFine, 1);
intervals = cell(nxFine, 1);
zBot = nan(nxFine, 1);
zTop = nan(nxFine, 1);

for ix = 1:nxFine
    xk = xsFine(ix);
    hit = find(txMin <= xk & txMax >= xk);
    segs = zeros(0, 4);
    for h = 1:numel(hit)
        id = hit(h);
        pts = slice_tri_at_x([P1(id,:); P2(id,:); P3(id,:)], xk);
        if size(pts, 1) == 2
            segs(end+1, :) = [pts(1,2), pts(1,3), pts(2,2), pts(2,3)]; %#ok<AGROW>
        end
    end
    sliceSegs{ix} = segs;
    if isempty(segs)
        intervals{ix} = zeros(0, 2);
        continue;
    end
    zLo = min([segs(:,2); segs(:,4)]);
    zHi = max([segs(:,2); segs(:,4)]);
    zBot(ix) = zLo;
    zTop(ix) = zHi;

    zq = linspace(zLo, zHi, 201);
    sLo = min(segs(:,2), segs(:,4));
    sHi = max(segs(:,2), segs(:,4));
    cov = false(size(zq));
    for k = 1:numel(zq)
        cov(k) = any(sLo <= zq(k) + 1e-5*Lspan & sHi >= zq(k) - 1e-5*Lspan);
    end
    d = diff([false, cov, false]);
    iS = find(d == 1); iE = find(d == -1) - 1;
    iv = zeros(numel(iS), 2);
    for r = 1:numel(iS)
        iv(r, :) = [zq(iS(r)), zq(iE(r))];
    end
    intervals{ix} = iv;
end

% 3. Build exact 2D (X, Z) hull silhouette polygon (handles bow overhang notches cleanly)
warning('off', 'MATLAB:polyshape:repairedBySimplify');
warning('off', 'MATLAB:triangulation:PtsNotInTriWarnId');
trapX = {}; trapZ = {};
for ix = 1:nxFine-1
    iv1 = intervals{ix}; iv2 = intervals{ix+1};
    for a = 1:size(iv1, 1)
        for b = 1:size(iv2, 1)
            if min(iv1(a,2), iv2(b,2)) > max(iv1(a,1), iv2(b,1)) - 1e-4*Lspan
                trapX{end+1} = [xsFine(ix), xsFine(ix+1), xsFine(ix+1), xsFine(ix)]; %#ok<AGROW>
                trapZ{end+1} = [iv1(a,1),   iv2(b,1),     iv2(b,2),     iv1(a,2)];   %#ok<AGROW>
            end
        end
    end
end
ps = polyshape(trapX, trapZ, 'Simplify', true);
regs = regions(ps);
if numel(regs) > 1
    [~, imax] = max(arrayfun(@area, regs));
    ps = regs(imax);
end

[bx, bz] = boundary(ps, 1);
if isnan(bx(end)), bx(end) = []; bz(end) = []; end
if hypot(bx(end)-bx(1), bz(end)-bz(1)) < 1e-10*Lspan
    bx(end) = []; bz(end) = [];
end
bndPts = resample_closed_polyline(bx, bz, round(3.0 * cfg.nxGrid));
bx = bndPts(:,1); bz = bndPts(:,2);

% 4. Place interior points distributed by TRUE (Y, Z) cross-section arc length!
% This concentrates nodes around the high-curvature bilge/deadrise turn and sonar dome.
xsC = xmin + 0.5*(xmax - xmin)*(1 - cos(pi * linspace(0, 1, cfg.nxGrid)'));
maxZspan = max(zTop - zBot);
ptsIn = zeros(0, 2);

for ix = 2:cfg.nxGrid-1
    xk = xsC(ix);
    [~, idxF] = min(abs(xsFine - xk));
    iv = intervals{idxF};
    segs = sliceSegs{idxF};
    for r = 1:size(iv, 1)
        zlo = iv(r, 1); zhi = iv(r, 2);
        if zhi - zlo < 1e-3*Lspan, continue; end
        nSec = max(5, round(cfg.nsGrid * sqrt((zhi - zlo) / maxZspan)));

        % Evaluate dense (y(z), z) curve on [zlo, zhi] with cosine refinement near zlo & zhi
        zDense = zlo + 0.5*(zhi - zlo)*(1 - cos(pi * linspace(0, 1, 241)'));
        yDense = eval_y_from_segs(segs, zDense);
        % Include initial jump from centerline (0, zlo) to (yDense(1), zlo) via tiny vertical ramp
        ds = hypot(diff(yDense), diff(zDense)) + 0.15 * diff(zDense);
        sCum = [0; cumsum(ds)];
        if sCum(end) <= 1e-12, continue; end
        sTarget = linspace(0, sCum(end), nSec + 2)';
        sTarget = sTarget(2:end-1); % strictly interior to [zlo, zhi]
        [sUniq, ia] = unique(sCum, 'stable');
        zk = interp1(sUniq, zDense(ia), sTarget, 'linear');
        % Add two near-keel bilge collar nodes so convex round-bilge/deadrise curvature is resolved cleanly
        zC1 = zlo + 0.0025 * (zhi - zlo);
        zC2 = zlo + 0.0100 * (zhi - zlo);
        zk  = unique(sort([zC1; zC2; zk]));
        minClear = 1.0e-3 * (zhi - zlo);
        zk = zk(zk > zlo + minClear & zk < zhi - minClear);
        if ~isempty(zk)
            ptsIn = [ptsIn; repmat(xk, numel(zk), 1), zk]; %#ok<AGROW>
        end
    end
end

% Remove any interior points too close to boundary vertices (vectorized)
minBndDist = 1.2e-3 * Lspan;
if ~isempty(ptsIn)
    inPoly = isinterior(ps, ptsIn(:,1), ptsIn(:,2));
    dxB = ptsIn(:,1) - bx';
    dzB = ptsIn(:,2) - bz';
    minD2 = min(dxB.^2 + dzB.^2, [], 2);
    ptsIn = ptsIn(inPoly & (minD2 >= minBndDist^2), :);
end

% 5. Constrained Delaunay triangulation of 2D silhouette
nBnd = numel(bx);
P2d  = [[bx, bz]; ptsIn];
Cedges = [(1:nBnd)', [2:nBnd, 1]'];
dt = delaunayTriangulation(P2d, Cedges);
T2d = dt.ConnectivityList(isInterior(dt), :);
P2d = dt.Points;
nP  = size(P2d, 1);

% Evaluate exact outer half-breadth Y(x,z) at all 2D vertices (clamping boundary vertices to local [zLo, zHi])
trObj = triangulation(T2d, P2d);
bndEdges = freeBoundary(trObj);
bndVerts = unique(bndEdges(:));
isBndVert = false(nP, 1);
isBndVert(bndVerts) = true;

Yval = eval_y_at_xz(P2d, xsFine, sliceSegs, isBndVert);

BhalfMax = max(Yval);
for k = 1:numel(bndVerts)
    vid = bndVerts(k);
    if Yval(vid) < 1.2e-3 * BhalfMax
        Yval(vid) = 0.0;
    end
end

% Topological safeguard: prevent any INTERIOR 2D edge (not on freeBoundary) from connecting
% two Y == 0 vertices across a thin tip (which would create a 4-face non-manifold centerplane chord)
allE   = sort([T2d(:,[1 2]); T2d(:,[2 3]); T2d(:,[3 1])], 2);
uniqE  = unique(allE, 'rows');
bndES  = unique(sort(bndEdges, 2), 'rows');
intE   = setdiff(uniqE, bndES, 'rows');
badInt = find(Yval(intE(:,1)) == 0 & Yval(intE(:,2)) == 0);
for k = 1:numel(badInt)
    u = intE(badInt(k), 1);
    Yval(u) = max(Yval(u), 1.5e-3 * BhalfMax);
end

% 6. Lift 2D mesh into strictly watertight 3D closed manifold (Port + Starboard + Centerplane Bridge)
portId = zeros(nP, 1);
stbdId = zeros(nP, 1);
V3d    = zeros(0, 3);
for i = 1:nP
    if Yval(i) > 0
        V3d(end+1, :) = [P2d(i,1), +Yval(i), P2d(i,2)]; %#ok<AGROW>
        portId(i) = size(V3d, 1);
        V3d(end+1, :) = [P2d(i,1), -Yval(i), P2d(i,2)]; %#ok<AGROW>
        stbdId(i) = size(V3d, 1);
    else
        V3d(end+1, :) = [P2d(i,1), 0.0, P2d(i,2)]; %#ok<AGROW>
        portId(i) = size(V3d, 1);
        stbdId(i) = size(V3d, 1);
    end
end

F3d    = zeros(0, 3);
isClos = false(0, 1);

for t = 1:size(T2d, 1)
    a = T2d(t,1); b = T2d(t,2); c = T2d(t,3);
    det2 = (P2d(b,1)-P2d(a,1))*(P2d(c,2)-P2d(a,2)) - (P2d(b,2)-P2d(a,2))*(P2d(c,1)-P2d(a,1));
    if det2 < 0
        tmp = b; b = c; c = tmp;
    end
    fP = [portId(a), portId(c), portId(b)];
    if fP(1)~=fP(2) && fP(2)~=fP(3) && fP(3)~=fP(1)
        F3d(end+1, :) = fP; %#ok<AGROW>
        isClos(end+1, 1) = false; %#ok<AGROW>
    end
    fS = [stbdId(a), stbdId(b), stbdId(c)];
    if fS(1)~=fS(2) && fS(2)~=fS(3) && fS(3)~=fS(1)
        F3d(end+1, :) = fS; %#ok<AGROW>
        isClos(end+1, 1) = false; %#ok<AGROW>
    end
end

zSpan = max(P2d(:,2)) - min(P2d(:,2));
for e = 1:size(bndEdges, 1)
    i = bndEdges(e, 1); j = bndEdges(e, 2);
    if Yval(i) == 0 && Yval(j) == 0, continue; end
    zm = 0.5*(P2d(i,2) + P2d(j,2));
    xm = 0.5*(P2d(i,1) + P2d(j,1));
    [~, idxF] = min(abs(xsFine - xm));
    isUpperDeck = (zm > zTop(idxF) - 0.04*zSpan) && (abs(P2d(j,1) - P2d(i,1)) > 0.15*abs(P2d(j,2) - P2d(i,2)));
    closFlag = cfg.flatDeckClip && isUpperDeck;

    if Yval(i) > 0 && Yval(j) > 0
        F3d(end+1, :) = [portId(i), portId(j), stbdId(j)]; %#ok<AGROW>
        isClos(end+1, 1) = closFlag; %#ok<AGROW>
        F3d(end+1, :) = [portId(i), stbdId(j), stbdId(i)]; %#ok<AGROW>
        isClos(end+1, 1) = closFlag; %#ok<AGROW>
    elseif Yval(i) == 0 && Yval(j) > 0
        F3d(end+1, :) = [portId(i), portId(j), stbdId(j)]; %#ok<AGROW>
        isClos(end+1, 1) = closFlag; %#ok<AGROW>
    elseif Yval(i) > 0 && Yval(j) == 0
        F3d(end+1, :) = [portId(i), portId(j), stbdId(i)]; %#ok<AGROW>
        isClos(end+1, 1) = closFlag; %#ok<AGROW>
    end
end

certOpts = struct('name', cfg.name, 'isClosure', isClos, 'weldTol', 1e-9*Lspan, ...
                  'Lref', cfg.Lpp, 'Bref', cfg.Bwl, 'Dref', cfg.Dref, 'Tdesign', cfg.Tdesign);
mesh = certify_watertight_mesh(V3d, F3d, certOpts);

% 7. Extract matched 2D transverse station offset tables for 2D strip/station baselines
xSt = linspace(xmin + 1e-4*Lspan, xmax - 1e-4*Lspan, cfg.nStations2D);
stations = repmat(struct('x', 0, 'z', [], 'y', [], 'zMin', 0, 'zMax', 0), cfg.nStations2D, 1);
for is = 1:cfg.nStations2D
    xk = xSt(is);
    [~, idxF] = min(abs(xsFine - xk));
    segs = sliceSegs{idxF};
    stations(is).x = xk;
    if isempty(segs), continue; end
    zlo = min([segs(:,2); segs(:,4)]);
    zhi = max([segs(:,2); segs(:,4)]);
    zq  = zlo + 0.5*(zhi - zlo)*(1 - cos(pi * linspace(0, 1, 121)'));
    yq  = eval_y_from_segs(segs, zq);
    stations(is).z    = zq;
    stations(is).y    = yq;
    stations(is).zMin = zlo;
    stations(is).zMax = zhi;
end
mesh.stations = stations;
mesh.igesSource = igesPath;
mesh.cfg = cfg;
end

% =========================================================================
function ptsOut = resample_closed_polyline(bx, bz, nTarget)
P = [bx(:), bz(:); bx(1), bz(1)];
ds = hypot(diff(P(:,1)), diff(P(:,2)));
keep = [true; ds > 1e-12];
P = P(keep, :);
ds = hypot(diff(P(:,1)), diff(P(:,2)));
s = [0; cumsum(ds)];
sQuery = linspace(0, s(end), nTarget + 1)';
sQuery(end) = [];
ptsOut = interp1(s, P, sQuery, 'linear');
end

function Yval = eval_y_at_xz(P2d, xsFine, sliceSegs, isBndVert)
nP = size(P2d, 1);
Yval = zeros(nP, 1);
dx = xsFine(2) - xsFine(1);
nxF = numel(xsFine);
for k = 1:nP
    x = P2d(k, 1); z = P2d(k, 2);
    fIdx = (x - xsFine(1)) / dx + 1;
    i1 = min(max(floor(fIdx), 1), nxF - 1);
    i2 = i1 + 1;
    w2 = min(max(fIdx - i1, 0), 1);
    y1 = eval_y_from_segs(sliceSegs{i1}, z, isBndVert(k));
    y2 = eval_y_from_segs(sliceSegs{i2}, z, isBndVert(k));
    if y1 > 0 && y2 > 0
        Yval(k) = (1 - w2)*y1 + w2*y2;
    else
        Yval(k) = max(y1, y2);
    end
end
end

function [Vout, Fout] = clip_cad_tris_below_z(V, F, zMax)
Vout = V;
Fout = zeros(0, 3);
for k = 1:size(F, 1)
    ids = F(k, :);
    pts = V(ids, :);
    z = pts(:, 3);
    if all(z <= zMax + 1e-9)
        Fout(end+1, :) = ids; %#ok<AGROW>
    elseif all(z > zMax + 1e-9)
        continue;
    else
        poly = zeros(0, 3);
        for e = 1:3
            A = pts(e, :); B = pts(mod(e,3)+1, :);
            inA = (A(3) <= zMax); inB = (B(3) <= zMax);
            if inA && inB
                poly(end+1, :) = B; %#ok<AGROW>
            elseif inA && ~inB
                t = (zMax - A(3)) / (B(3) - A(3));
                poly(end+1, :) = A + t*(B - A); %#ok<AGROW>
            elseif ~inA && inB
                t = (zMax - A(3)) / (B(3) - A(3));
                poly(end+1, :) = A + t*(B - A); %#ok<AGROW>
                poly(end+1, :) = B; %#ok<AGROW>
            end
        end
        if size(poly, 1) >= 3
            off = size(Vout, 1);
            Vout = [Vout; poly]; %#ok<AGROW>
            for m = 2:size(poly, 1)-1
                Fout(end+1, :) = [off+1, off+m, off+m+1]; %#ok<AGROW>
            end
        end
    end
end
end

function [Vraw, Fraw] = eval_cad_nurbs_patches(ig, scale, xSign, xMid, zOffset)
Vraw = zeros(0, 3); Fraw = zeros(0, 3);
for s = 1:numel(ig.surfaces)
    sf = ig.surfaces(s); nb = sf.nurbs;
    if sf.isTrimmed && ~isempty(sf.trimLoopsUV)
        bestArea = -1; bestLoop = [];
        for il = 1:numel(sf.trimLoopsUV)
            lpk = sf.trimLoopsUV{il};
            dk = [true; vecnorm(diff(lpk,1,1),2,2) > 1e-10];
            lpk = lpk(dk,:);
            if size(lpk,1) >= 3
                aUV = polyarea(lpk(:,1), lpk(:,2));
                if aUV > bestArea, bestArea = aUV; bestLoop = lpk; end
            end
        end
        if isempty(bestLoop), continue; end
        if vecnorm(bestLoop(end,:)-bestLoop(1,:)) < 1e-10, bestLoop(end,:) = []; end
        warning('off', 'MATLAB:polyshape:repairedBySimplify');
        ps = polyshape(bestLoop(:,1), bestLoop(:,2), 'Simplify', true);
        if ps.NumRegions == 0, continue; end
        trUV = triangulation(ps);
        uvPts = trUV.Points; uvTri = trUV.ConnectivityList;
        for ref = 1:3
            [uvPts, uvTri] = subdiv_uv_tris(uvPts, uvTri, (nb.U1-nb.U0)/44, (nb.V1-nb.V0)/44);
        end
        Bu = bspline_basis_matrix(uvPts(:,1), nb.S, nb.K1, nb.M1);
        Bv = bspline_basis_matrix(uvPts(:,2), nb.T, nb.K2, nb.M2);
        BW = (Bu * nb.W) .* Bv; den = max(sum(BW, 2), 1e-15);
        Xp = sum((Bu * (nb.W .* nb.Px)) .* Bv, 2) ./ den;
        Yp = sum((Bu * (nb.W .* nb.Py)) .* Bv, 2) ./ den;
        Zp = sum((Bu * (nb.W .* nb.Pz)) .* Bv, 2) ./ den;
        off = size(Vraw,1);
        Vraw = [Vraw; scale*xSign*(Xp - xMid), scale*Yp, zOffset + scale*Zp]; %#ok<AGROW>
        Fraw = [Fraw; uvTri + off]; %#ok<AGROW>
    else
        nu = 60; nv = 60;
        us = linspace(nb.U0, nb.U1, nu); vs = linspace(nb.V0, nb.V1, nv);
        [X, Y, Z] = eval_nurbs_surface_grid(nb, us, vs);
        off = size(Vraw,1);
        Vraw = [Vraw; scale*xSign*(X(:) - xMid), scale*Y(:), zOffset + scale*Z(:)]; %#ok<AGROW>
        Fp = zeros(2*(nu-1)*(nv-1), 3); cnt = 0;
        for i = 1:nu-1
            for j = 1:nv-1
                id00 = off + i + (j-1)*nu; id10 = off + i+1 + (j-1)*nu;
                id01 = off + i + j*nu;     id11 = off + i+1 + j*nu;
                cnt = cnt+1; Fp(cnt,:) = [id00, id10, id11];
                cnt = cnt+1; Fp(cnt,:) = [id00, id11, id01];
            end
        end
        Fraw = [Fraw; Fp]; %#ok<AGROW>
    end
end
end

function [P, T] = subdiv_uv_tris(P, T, duMax, dvMax)
Pnew = P; Tnew = zeros(0,3);
for k = 1:size(T,1)
    v1 = P(T(k,1),:); v2 = P(T(k,2),:); v3 = P(T(k,3),:);
    sp = max([v1;v2;v3],[],1) - min([v1;v2;v3],[],1);
    if sp(1) > duMax || sp(2) > dvMax
        m12 = 0.5*(v1+v2); m23 = 0.5*(v2+v3); m31 = 0.5*(v3+v1);
        i1 = T(k,1); i2 = T(k,2); i3 = T(k,3);
        i12 = size(Pnew,1)+1; i23 = i12+1; i31 = i12+2;
        Pnew = [Pnew; m12; m23; m31]; %#ok<AGROW>
        Tnew = [Tnew; i1 i12 i31; i12 i2 i23; i31 i23 i3; i12 i23 i31]; %#ok<AGROW>
    else
        Tnew = [Tnew; T(k,:)]; %#ok<AGROW>
    end
end
[P, ~, ic] = unique(round(Pnew, 12), 'rows', 'stable');
T = ic(Tnew);
end

function pts = slice_tri_at_x(tri, xk)
pts = zeros(0,3); ed = [1 2; 2 3; 3 1];
for e = 1:3
    A = tri(ed(e,1),:); B = tri(ed(e,2),:);
    if (A(1)-xk)*(B(1)-xk) <= 0 && abs(B(1)-A(1)) > 1e-12
        t = min(max((xk-A(1))/(B(1)-A(1)),0),1);
        P = A + t*(B-A);
        if isempty(pts) || min(vecnorm(pts-P,2,2)) > 1e-8, pts(end+1,:) = P; end %#ok<AGROW>
    end
end
if size(pts,1) > 2, pts = pts(1:2,:); end
end

function yOut = eval_y_from_segs(segs, zq, clampToNearestEnd)
if nargin < 3, clampToNearestEnd = false; end
yOut = zeros(size(zq));
if isempty(segs), return; end
z1 = segs(:,2); z2 = segs(:,4); y1 = segs(:,1); y2 = segs(:,3);
zMin = min(z1,z2); zMax = max(z1,z2); dz = z2 - z1;
zLoAll = min(zMin); zHiAll = max(zMax);
spanZ = max(1e-6, zHiAll - zLoAll);
tol = 2e-5 * spanZ;
for k = 1:numel(zq)
    z = zq(k);
    if clampToNearestEnd
        if z < zLoAll && z >= zLoAll - 0.015*spanZ, z = zLoAll; end
        if z > zHiAll && z <= zHiAll + 0.015*spanZ, z = zHiAll; end
    end
    hit = find(zMin <= z+tol & zMax >= z-tol);
    ym = 0;
    for ii = 1:numel(hit)
        id = hit(ii);
        if abs(dz(id)) < 1e-10, ym = max([ym, y1(id), y2(id)]);
        else, t = min(max((z-z1(id))/dz(id),0),1); ym = max(ym, y1(id)+t*(y2(id)-y1(id))); end
    end
    yOut(k) = ym;
end
end
