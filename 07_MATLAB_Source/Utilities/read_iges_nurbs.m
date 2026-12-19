function iges = read_iges_nurbs(filepath, levelFilter)
%READ_IGES_NURBS Pure Base-MATLAB IGES parser and exact Cox-de Boor evaluator for
% Type 128 (NURBS Surface), Type 126 (NURBS Curve), Type 110 (Line), Type 102 (Composite Curve),
% Type 141 (Boundary), and Type 143 (Bounded Surface).
%
% Inputs:
%   filepath    : absolute path to .igs / .iges file
%   levelFilter : optional vector of IGES Level numbers to retain for top-level surfaces (empty = all)

if nargin < 2, levelFilter = []; end

txt = fileread(filepath);
lines = regexp(txt, '\r\n|\n|\r', 'split');
nLines = numel(lines);

dLines = {};
pMap   = containers.Map('KeyType', 'int32', 'ValueType', 'any');

for i = 1:nLines
    ln = lines{i};
    if numel(ln) < 73, continue; end
    sec = ln(73);
    if sec == 'D'
        dLines{end+1} = ln; %#ok<AGROW>
    elseif sec == 'P'
        dPtr = int32(str2double(ln(65:72)));
        chunk = ln(1:64);
        if isKey(pMap, dPtr)
            pMap(dPtr) = [pMap(dPtr), chunk];
        else
            pMap(dPtr) = chunk;
        end
    end
end

nEnt = floor(numel(dLines) / 2);
entMap = containers.Map('KeyType', 'int32', 'ValueType', 'any');
deList = zeros(nEnt, 1, 'int32');

for k = 1:nEnt
    l1 = dLines{2*k - 1};
    l2 = dLines{2*k};
    deNum = int32(str2double(l1(74:80)));
    eType = round(str2double(l1(1:8)));
    lvl   = round(str2double(l1(33:40)));
    if isnan(lvl), lvl = 0; end
    stat  = strtrim(l1(65:72)); % bytes 65:72: blank(2), subord(2), use(2), hier(2)
    subord = 0;
    if numel(l1) >= 68
        sTmp = str2double(l1(67:68));
        if ~isnan(sTmp), subord = round(sTmp); end
    end
    lbl = strtrim(l2(57:64));

    rawP = '';
    if isKey(pMap, deNum)
        rawP = pMap(deNum);
    end
    semiIdx = find(rawP == ';', 1, 'first');
    if ~isempty(semiIdx)
        rawP = rawP(1:semiIdx-1);
    end

    e = struct('de', double(deNum), 'type', eType, 'level', lvl, ...
               'subord', subord, 'status', stat, 'label', lbl, 'rawP', rawP);
    entMap(deNum) = e;
    deList(k) = deNum;
end

% Identify active top-level surfaces:
%   1. Type 143 Bounded Surfaces matching levelFilter
%   2. Type 128 Untrimmed Surfaces with subord == 0 (not owned by a Type 143/144) matching levelFilter
surfaces = struct('de', {}, 'surfDE', {}, 'level', {}, 'label', {}, 'isTrimmed', {}, ...
                  'nurbs', {}, 'trimLoopsUV', {});

usedSurfDE = [];
for k = 1:nEnt
    e = entMap(deList(k));
    if e.type == 143
        if ~isempty(levelFilter) && ~ismember(e.level, levelFilter), continue; end
        nums = parse_num_tokens(e.rawP);
        % 143, TYPE, SPTR, N, BDPT1, ..., BDPTN
        sptr = int32(round(nums(3)));
        nBnd = round(nums(4));
        usedSurfDE(end+1) = double(sptr); %#ok<AGROW>
        if ~isKey(entMap, sptr), continue; end
        sEnt = entMap(sptr);
        if sEnt.type ~= 128, continue; end
        nurbs = parse_nurbs_128(sEnt.rawP);

        loopsUV = {};
        for ib = 1:nBnd
            bptr = int32(round(nums(4 + ib)));
            if isKey(entMap, bptr)
                bEnt = entMap(bptr);
                if bEnt.type == 141
                    uvLoop = eval_boundary_141_uv(bEnt.rawP, entMap, nurbs);
                    if size(uvLoop, 1) >= 3
                        loopsUV{end+1} = uvLoop; %#ok<AGROW>
                    end
                end
            end
        end
        surfaces(end+1) = struct('de', e.de, 'surfDE', double(sptr), 'level', e.level, ...
                                 'label', e.label, 'isTrimmed', true, ...
                                 'nurbs', nurbs, 'trimLoopsUV', {loopsUV}); %#ok<AGROW>
    end
end

for k = 1:nEnt
    e = entMap(deList(k));
    if e.type == 128 && ~ismember(e.de, usedSurfDE) && (e.subord == 0)
        if ~isempty(levelFilter) && ~ismember(e.level, levelFilter), continue; end
        nurbs = parse_nurbs_128(e.rawP);
        surfaces(end+1) = struct('de', e.de, 'surfDE', e.de, 'level', e.level, ...
                                 'label', e.label, 'isTrimmed', false, ...
                                 'nurbs', nurbs, 'trimLoopsUV', {{}}); %#ok<AGROW>
    end
end

iges.filepath = filepath;
iges.nEntities = nEnt;
iges.surfaces  = surfaces;
end

% =========================================================================
function nums = parse_num_tokens(rawP)
rawClean = strrep(strrep(rawP, 'D', 'E'), 'd', 'e');
parts = strsplit(rawClean, ',');
nums = str2double(parts);
nums(isnan(nums)) = 0;
end

function nurbs = parse_nurbs_128(rawP)
v = parse_num_tokens(rawP);
% v(1) = 128
K1 = round(v(2)); K2 = round(v(3));
M1 = round(v(4)); M2 = round(v(5));
N1 = 1 + K1 - M1; N2 = 1 + K2 - M2;
A  = N1 + 2 * M1; B  = N2 + 2 * M2;
idx = 11; % start of S(-M1)...S(N1+M1)
S = v(idx : idx + A); idx = idx + A + 1;
T = v(idx : idx + B); idx = idx + B + 1;
nPts = (K1 + 1) * (K2 + 1);
W = reshape(v(idx : idx + nPts - 1), [K1 + 1, K2 + 1]);
idx = idx + nPts;
Praw = reshape(v(idx : idx + 3*nPts - 1), [3, K1 + 1, K2 + 1]);
Px = squeeze(Praw(1, :, :));
Py = squeeze(Praw(2, :, :));
Pz = squeeze(Praw(3, :, :));
if isvector(Px)
    Px = reshape(Px, [K1+1, K2+1]);
    Py = reshape(Py, [K1+1, K2+1]);
    Pz = reshape(Pz, [K1+1, K2+1]);
end
idx = idx + 3*nPts;
U0 = v(idx); U1 = v(idx+1); V0 = v(idx+2); V1 = v(idx+3);

nurbs = struct('K1', K1, 'K2', K2, 'M1', M1, 'M2', M2, ...
               'S', S(:)', 'T', T(:)', 'W', W, ...
               'Px', Px, 'Py', Py, 'Pz', Pz, ...
               'U0', U0, 'U1', U1, 'V0', V0, 'V1', V1);
end

function uvLoop = eval_boundary_141_uv(rawP, entMap, nurbs)
% Type 141: 141, TYPE, PREF, SPTR, N, CRVPT1, SENSE1, K1, PSCPT1_1, ..., PSCPT1_K1, CRVPT2, ...
v = parse_num_tokens(rawP);
N = round(v(5));
idx = 6;
segs = cell(0, 1);
for i = 1:N
    if idx + 2 > numel(v), break; end
    crvPt = int32(round(v(idx)));
    sense = round(v(idx + 1));
    kPsc  = round(v(idx + 2));
    idx   = idx + 3;
    segUV = zeros(0, 2);
    if kPsc > 0
        for j = 1:kPsc
            pscDE = int32(round(v(idx)));
            idx = idx + 1;
            if isKey(entMap, pscDE)
                cPts = eval_curve_entity(entMap(pscDE), entMap, 35);
                segUV = [segUV; cPts(:, 1:2)]; %#ok<AGROW>
            end
        end
    elseif isKey(entMap, crvPt)
        c3D = eval_curve_entity(entMap(crvPt), entMap, 25);
        segUV = invert_uv_coarse(nurbs, c3D);
        if sense == 2
            segUV = flipud(segUV);
        end
    end
    if size(segUV, 1) >= 2
        segs{end+1} = segUV; %#ok<AGROW>
    end
end
% Chain segments end-to-end by proximity so orientation mismatches never create bowties
if isempty(segs)
    uvLoop = zeros(0, 2);
    return;
end
used = false(numel(segs), 1);
uvPts = segs{1};
used(1) = true;
for step = 2:numel(segs)
    curEnd = uvPts(end, :);
    bestK = 0; bestFlip = false; bestDist = inf;
    for k = 1:numel(segs)
        if used(k), continue; end
        sk = segs{k};
        dFwd = norm(sk(1,:)   - curEnd);
        dRev = norm(sk(end,:) - curEnd);
        if dFwd < bestDist
            bestDist = dFwd; bestK = k; bestFlip = false;
        end
        if dRev < bestDist
            bestDist = dRev; bestK = k; bestFlip = true;
        end
    end
    if bestK == 0, break; end
    used(bestK) = true;
    sk = segs{bestK};
    if bestFlip, sk = flipud(sk); end
    uvPts = [uvPts; sk(2:end, :)]; %#ok<AGROW>
end
uvLoop = uvPts;
end

function pts = eval_curve_entity(cEnt, entMap, nSamples)
v = parse_num_tokens(cEnt.rawP);
switch cEnt.type
    case 126
        K = round(v(2)); M = round(v(3));
        N = 1 + K - M; A = N + 2 * M;
        idx = 8;
        T = v(idx : idx + A); idx = idx + A + 1;
        W = v(idx : idx + K); idx = idx + K + 1;
        P = reshape(v(idx : idx + 3*(K+1) - 1), [3, K+1])';
        idx = idx + 3*(K+1);
        V0 = v(idx); V1 = v(idx+1);
        ts = linspace(V0, V1, nSamples);
        B  = bspline_basis_matrix(ts, T, K, M); % nSamples x (K+1)
        wCol = W(:);
        denom = max(B * wCol, 1e-15);
        pts = [(B * (wCol .* P(:,1))) ./ denom, ...
               (B * (wCol .* P(:,2))) ./ denom, ...
               (B * (wCol .* P(:,3))) ./ denom];
    case 110
        P1 = v(2:4); P2 = v(5:7);
        s = linspace(0, 1, max(2, round(nSamples/4)))';
        pts = (1 - s) * P1(:)' + s * P2(:)';
    case 102
        nSub = round(v(2));
        pts = zeros(0, 3);
        for k = 1:nSub
            subDE = int32(round(v(2 + k)));
            if isKey(entMap, subDE)
                pts = [pts; eval_curve_entity(entMap(subDE), entMap, max(12, round(nSamples/nSub)))]; %#ok<AGROW>
            end
        end
    otherwise
        pts = zeros(0, 3);
end
end

function uv = invert_uv_coarse(nurbs, pts3D)
us = linspace(nurbs.U0, nurbs.U1, 31);
vs = linspace(nurbs.V0, nurbs.V1, 31);
[X, Y, Z] = eval_nurbs_surface_grid(nurbs, us, vs);
[UU, VV] = ndgrid(us, vs);
gridPts = [X(:), Y(:), Z(:)];
uvGrid  = [UU(:), VV(:)];
uv = zeros(size(pts3D, 1), 2);
for i = 1:size(pts3D, 1)
    d2 = sum((gridPts - pts3D(i,:)).^2, 2);
    [~, im] = min(d2);
    uv(i, :) = uvGrid(im, :);
end
end
