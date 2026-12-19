function mesh = certify_watertight_mesh(V, F, opts)
%CERTIFY_WATERTIGHT_MESH Certifies, repairs vertex welding, checks manifold watertightness,
% enforces outward normal orientation, and computes geometric invariants of a 3D hull mesh.
%
% Inputs:
%   V    : Nv x 3 vertex coordinates [m] (Body frame: x forward, y port, z up from baseline)
%   F    : Nf x 3 triangle vertex indices
%   opts : optional struct:
%          .name       string identifier
%          .isClosure  Nf x 1 logical mask flagging mathematical closure faces (deck/transom lids)
%          .stationX   vector of longitudinal stations for 2D baseline comparisons (optional)
%          .weldTol    relative vertex welding tolerance (default 1e-8 * Lref)
%          .Lref, .Bref, .Dref, .Tdesign (optional principal dimensions)

if nargin < 3, opts = struct(); end
if ~isfield(opts, 'name'), opts.name = 'UnnamedHull'; end
if ~isfield(opts, 'isClosure') || isempty(opts.isClosure)
    isClosure = false(size(F, 1), 1);
else
    isClosure = logical(opts.isClosure(:));
end

bboxMin = min(V, [], 1);
bboxMax = max(V, [], 1);
span    = bboxMax - bboxMin;
Lspan   = max(span(1), 1e-6);

if ~isfield(opts, 'weldTol')
    weldTol = 1e-8 * Lspan;
else
    weldTol = opts.weldTol;
end

nVertsRaw = size(V, 1);
nFacesRaw = size(F, 1);

% 1. Weld duplicate vertices via quantized spatial grid
if weldTol > 0
    Vq = round((V - bboxMin) / weldTol);
    [~, uniqIdx, mapBack] = unique(Vq, 'rows', 'stable');
    V = V(uniqIdx, :);
    F = mapBack(F);
end
nDupVertsRemoved = nVertsRaw - size(V, 1);

% 2. Remove triangles with repeated vertex indices or zero area
validIdx = (F(:,1) ~= F(:,2)) & (F(:,2) ~= F(:,3)) & (F(:,3) ~= F(:,1));
F = F(validIdx, :);
isClosure = isClosure(validIdx);

P1 = V(F(:,1), :); P2 = V(F(:,2), :); P3 = V(F(:,3), :);
cr = cross(P2 - P1, P3 - P1, 2);
ar = 0.5 * vecnorm(cr, 2, 2);
areaMask = ar > (1e-13 * Lspan^2);
F = F(areaMask, :);
isClosure = isClosure(areaMask);
nDegenerateRemoved = nFacesRaw - size(F, 1);

% Remove unreferenced vertices
usedV = false(size(V, 1), 1);
usedV(F(:)) = true;
newVid = zeros(size(V, 1), 1);
newVid(usedV) = 1:sum(usedV);
V = V(usedV, :);
F = newVid(F);

Nf = size(F, 1);
Nv = size(V, 1);

% 3. Build undirected edge-to-face adjacency and enforce consistent orientation across components
dirEdges = [F(:, [1 2]); F(:, [2 3]); F(:, [3 1])];
faceOfHE = [(1:Nf)'; (1:Nf)'; (1:Nf)'];
undirE   = sort(dirEdges, 2);
isForward = (dirEdges(:,1) == undirE(:,1)); % true if half-edge goes min->max

[uniqE, ~, edgeIdOfHE] = unique(undirE, 'rows');
Ne = size(uniqE, 1);
edgeCounts = accumarray(edgeIdOfHE, 1, [Ne, 1]);

nBoundaryEdges    = sum(edgeCounts == 1);
nManifoldEdges    = sum(edgeCounts == 2);
nNonManifoldEdges = sum(edgeCounts > 2);

% Map each manifold edge to its two incident faces and relative half-edge directions
ePairs = cell(Ne, 1);
for he = 1:numel(edgeIdOfHE)
    eid = edgeIdOfHE(he);
    ePairs{eid}(end+1, :) = [faceOfHE(he), double(isForward(he))];
end

adjFaces = cell(Nf, 1);
for eid = 1:Ne
    ep = ePairs{eid};
    if size(ep, 1) == 2
        f1 = ep(1,1); d1 = ep(1,2);
        f2 = ep(2,1); d2 = ep(2,2);
        % Consistent winding across a shared edge requires OPPOSITE half-edge traversal (d1 ~= d2)
        sameTraverse = (d1 == d2);
        adjFaces{f1}(end+1, :) = [f2, double(sameTraverse)];
        adjFaces{f2}(end+1, :) = [f1, double(sameTraverse)];
    end
end

% BFS connected components to enforce consistent winding and positive enclosed volume
visited = false(Nf, 1);
flipFace = false(Nf, 1);
nComponents = 0;

for fStart = 1:Nf
    if visited(fStart), continue; end
    nComponents = nComponents + 1;
    compFaces = zeros(Nf, 1);
    cLen = 1;
    compFaces(1) = fStart;
    visited(fStart) = true;
    head = 1;
    while head <= cLen
        fc = compFaces(head);
        head = head + 1;
        nb = adjFaces{fc};
        for k = 1:size(nb, 1)
            fn = nb(k, 1);
            needRelFlip = logical(nb(k, 2));
            desiredFlip = xor(flipFace(fc), needRelFlip);
            if ~visited(fn)
                visited(fn) = true;
                flipFace(fn) = desiredFlip;
                cLen = cLen + 1;
                compFaces(cLen) = fn;
            end
        end
    end
    cIdx = compFaces(1:cLen);
    Fcomp = F(cIdx, :);
    flp   = flipFace(cIdx);
    Fcomp(flp, [2 3]) = Fcomp(flp, [3 2]);

    % Signed volume of component: must be > 0 for outward normals
    A1 = V(Fcomp(:,1), :); A2 = V(Fcomp(:,2), :); A3 = V(Fcomp(:,3), :);
    volComp = sum(dot(A1, cross(A2, A3, 2), 2)) / 6.0;
    if volComp < 0
        flipFace(cIdx) = ~flipFace(cIdx);
    end
end

F(flipFace, [2 3]) = F(flipFace, [3 2]);

% Re-audit half-edge orientation consistency after BFS
dirEdges2  = [F(:, [1 2]); F(:, [2 3]); F(:, [3 1])];
undirE2    = sort(dirEdges2, 2);
isFwd2     = (dirEdges2(:,1) == undirE2(:,1));
[~, ~, eid2] = unique(undirE2, 'rows');
fwdCount   = accumarray(eid2, double(isFwd2), [Ne, 1]);
bwdCount   = accumarray(eid2, double(~isFwd2), [Ne, 1]);
nOrientationConflicts = sum((edgeCounts == 2) & ~((fwdCount == 1) & (bwdCount == 1)));

% 4. Final outward normals, areas, enclosed volume, and Stokes/divergence closure residual
P1 = V(F(:,1), :); P2 = V(F(:,2), :); P3 = V(F(:,3), :);
cr = cross(P2 - P1, P3 - P1, 2);
area0 = 0.5 * vecnorm(cr, 2, 2);
n0    = cr ./ (2 * area0);

closureVecRes = sum(n0 .* area0, 1); % must vanish for closed polyhedron: \oint n dS = 0
closureRelErr = norm(closureVecRes) / sum(area0);
enclosedVol   = sum(dot(P1, cr, 2)) / 6.0;

bboxMin = min(V, [], 1);
bboxMax = max(V, [], 1);

mesh.name      = opts.name;
mesh.V         = V;
mesh.F         = F;
mesh.n0        = n0;
mesh.area0     = area0;
mesh.isClosure = isClosure;
mesh.bboxMin   = bboxMin;
mesh.bboxMax   = bboxMax;

if isfield(opts, 'Lref'), mesh.Lref = opts.Lref; else, mesh.Lref = bboxMax(1) - bboxMin(1); end
if isfield(opts, 'Bref'), mesh.Bref = opts.Bref; else, mesh.Bref = bboxMax(2) - bboxMin(2); end
if isfield(opts, 'Dref'), mesh.Dref = opts.Dref; else, mesh.Dref = bboxMax(3) - bboxMin(3); end
if isfield(opts, 'Tdesign'), mesh.Tdesign = opts.Tdesign; else, mesh.Tdesign = 0.5 * mesh.Dref; end

cert.nVertices             = Nv;
cert.nFaces                = Nf;
cert.nEdges                = Ne;
cert.nPhysicalFaces        = sum(~isClosure);
cert.nClosureFaces         = sum(isClosure);
cert.nDupVertsWelded       = nDupVertsRemoved;
cert.nDegenerateRemoved    = nDegenerateRemoved;
cert.nComponents           = nComponents;
cert.nBoundaryEdges        = nBoundaryEdges;
cert.nManifoldEdges        = nManifoldEdges;
cert.nNonManifoldEdges     = nNonManifoldEdges;
cert.nOrientationConflicts = nOrientationConflicts;
cert.isWatertight          = (nBoundaryEdges == 0) && (nNonManifoldEdges == 0) && ...
                             (nOrientationConflicts == 0) && (closureRelErr < 1e-11);
cert.totalSurfaceArea      = sum(area0);
cert.enclosedVolume        = enclosedVol;
cert.normalClosureNorm     = norm(closureVecRes);
cert.normalClosureRelErr   = closureRelErr;
cert.eulerCharacteristic   = Nv - Ne + Nf;

mesh.cert = cert;
end
