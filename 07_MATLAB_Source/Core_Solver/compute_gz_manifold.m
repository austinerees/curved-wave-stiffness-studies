function man = compute_gz_manifold(mesh, phiGridDeg, xcOverLambdaGrid, phys, waveBase, opts)
%COMPUTE_GZ_MANIFOLD Predictor-corrector equilibrium continuation across wave-crest phase
% (xc/lambda) and heel angle (phi) to generate 2D nonlinear righting-arm manifolds GZ(phi, xc/lambda),
% sinkage/trim equilibrium surfaces, Schur-complement tangent stiffness, and stability metrics.

if nargin < 6, opts = struct(); end
if ~isfield(opts, 'mode'),          opts.mode          = 'FreeTrim';         end
if ~isfield(opts, 'jacobianMode'),  opts.jacobianMode  = 'AnalyticalCurved'; end
if ~isfield(opts, 'tol'),           opts.tol           = 1e-10;              end
if ~isfield(opts, 'useCurvedClip'), opts.useCurvedClip = true;               end
if ~isfield(opts, 'nSubSplit'),     opts.nSubSplit     = 2;                  end
if ~isfield(opts, 'uCalm0'),        opts.uCalm0        = [0; 0];             end

phiDeg = phiGridDeg(:)';
phiRad = deg2rad(phiDeg);
xcFrac = xcOverLambdaGrid(:)';
Nphi   = numel(phiDeg);
Nxc    = numel(xcFrac);

GZ_conj    = nan(Nxc, Nphi);
GZ_horiz   = nan(Nxc, Nphi);
zsMat      = nan(Nxc, Nphi);
thetaMat   = nan(Nxc, Nphi);
KeffMat    = nan(Nxc, Nphi);
KfixMat    = nan(Nxc, Nphi);
GMeffMat   = nan(Nxc, Nphi);
iterMat    = zeros(Nxc, Nphi);
evalMat    = zeros(Nxc, Nphi);
convMat    = false(Nxc, Nphi);
validMat   = false(Nxc, Nphi);
resNormMat = nan(Nxc, Nphi);

% Locate index closest to phi = 0 for bidirectional continuation outward
[~, idx0] = min(abs(phiRad));
posIndices = idx0:Nphi;
negIndices = idx0-1:-1:1;

tStart = tic;
uPrevPhase0 = opts.uCalm0(:);

for ix = 1:Nxc
    wave = waveBase;
    if ~strcmp(wave.model, 'CalmWater') && isfield(wave, 'lambda') && wave.lambda > 0
        wave.xc = xcFrac(ix) * wave.lambda;
    else
        wave.xc = 0;
    end

    % 1. Solve at phi(idx0) using previous wave-phase upright state as initial guess
    eqOpts = opts;
    eqOpts.u0 = uPrevPhase0;
    eq0 = solve_freetrim_equilibrium(mesh, phiRad(idx0), phys, wave, eqOpts);
    record_point(ix, idx0, eq0);
    if eq0.converged
        uPrevPhase0 = eq0.u;
    end

    % 2. Positive heel branch (idx0+1 -> Nphi) with tangent predictor u_pred = u + du/dphi * dphi
    eqPrev = eq0;
    for ip = posIndices(2:end)
        eqOpts = opts;
        dphi = phiRad(ip) - phiRad(ip-1);
        if eqPrev.converged && all(isfinite(eqPrev.du_dphi))
            eqOpts.u0 = eqPrev.u + eqPrev.du_dphi * dphi;
        elseif eqPrev.converged
            eqOpts.u0 = eqPrev.u;
        else
            eqOpts.u0 = uPrevPhase0;
        end
        if strcmp(opts.mode, 'FixedTrim')
            eqOpts.u0(2) = opts.uCalm0(2);
        end
        eqCur = solve_freetrim_equilibrium(mesh, phiRad(ip), phys, wave, eqOpts);
        record_point(ix, ip, eqCur);
        if eqCur.converged
            eqPrev = eqCur;
        end
    end

    % 3. Negative heel branch (idx0-1 -> 1)
    eqPrev = eq0;
    for ip = negIndices
        eqOpts = opts;
        dphi = phiRad(ip) - phiRad(ip+1);
        if eqPrev.converged && all(isfinite(eqPrev.du_dphi))
            eqOpts.u0 = eqPrev.u + eqPrev.du_dphi * dphi;
        elseif eqPrev.converged
            eqOpts.u0 = eqPrev.u;
        else
            eqOpts.u0 = uPrevPhase0;
        end
        if strcmp(opts.mode, 'FixedTrim')
            eqOpts.u0(2) = opts.uCalm0(2);
        end
        eqCur = solve_freetrim_equilibrium(mesh, phiRad(ip), phys, wave, eqOpts);
        record_point(ix, ip, eqCur);
        if eqCur.converged
            eqPrev = eqCur;
        end
    end
end

% Extract phase-by-phase stability metrics across positive heel range (phi >= 0)
posMask = phiDeg >= -1e-9;
phiPosD = phiDeg(posMask);
phiPosR = phiRad(posMask);

GM_phase     = GMeffMat(:, idx0);
GZmax_phase  = nan(Nxc, 1);
phiMax_phase = nan(Nxc, 1);
phiV_phase   = nan(Nxc, 1); % Angle of vanishing stability [deg]
phiSW_phase  = nan(Nxc, 1); % Static wave-induced equilibrium heel angle (GZ = 0 near upright) [deg]
area30_phase = nan(Nxc, 1); % Dynamic stability area 0..30 deg [m*rad]
area40_phase = nan(Nxc, 1); % Dynamic stability area 0..40 deg [m*rad]

for ix = 1:Nxc
    gzRow = GZ_conj(ix, posMask);
    if all(isnan(gzRow)), continue; end

    [gMax, iMax] = max(gzRow);
    GZmax_phase(ix)  = gMax;
    phiMax_phase(ix) = phiPosD(iMax);

    % Angle of vanishing stability: first zero crossing AFTER phiMax (or full cap if always > 0)
    if gMax > 0
        postIdx = iMax:numel(phiPosD);
        negAfter = find(gzRow(postIdx) <= 0, 1, 'first');
        if ~isempty(negAfter) && negAfter > 1
            k2 = postIdx(negAfter);
            k1 = k2 - 1;
            phiV_phase(ix) = phiPosD(k1) + (0 - gzRow(k1)) * (phiPosD(k2) - phiPosD(k1)) / (gzRow(k2) - gzRow(k1));
        elseif isempty(negAfter)
            phiV_phase(ix) = phiPosD(end);
        else
            phiV_phase(ix) = 0.0;
        end
    else
        phiV_phase(ix) = 0.0;
    end

    % Static loll / wave-induced heel angle phi_SW where GZ crosses from <=0 to >0 (or minimal |GZ| root)
    if gzRow(1) < -1e-7 && gMax > 0
        posCross = find(gzRow > 0, 1, 'first');
        if ~isempty(posCross) && posCross > 1
            k2 = posCross; k1 = k2 - 1;
            phiSW_phase(ix) = phiPosD(k1) + (0 - gzRow(k1)) * (phiPosD(k2) - phiPosD(k1)) / (gzRow(k2) - gzRow(k1));
        end
    elseif abs(gzRow(1)) <= 1e-7 && GM_phase(ix) >= 0
        phiSW_phase(ix) = 0.0;
    elseif GM_phase(ix) < 0 && gMax > 0
        % Negative upright GM (loll): find positive crossing of GZ after initial negative dip
        negDip = find(gzRow < 0, 1, 'first');
        if ~isempty(negDip)
            remIdx = negDip:iMax;
            pCross = find(gzRow(remIdx) >= 0, 1, 'first');
            if ~isempty(pCross) && pCross > 1
                k2 = remIdx(pCross); k1 = k2 - 1;
                phiSW_phase(ix) = phiPosD(k1) + (0 - gzRow(k1)) * (phiPosD(k2) - phiPosD(k1)) / (gzRow(k2) - gzRow(k1));
            end
        end
    end

    % Dynamic righting-arm areas [m*rad] up to 30 deg and 40 deg
    okRow = ~isnan(gzRow);
    if sum(okRow) >= 2 && max(phiPosD(okRow)) >= 30
        p30 = linspace(0, deg2rad(30), 121);
        g30 = interp1(phiPosR(okRow), gzRow(okRow), p30, 'pchip');
        area30_phase(ix) = trapz(p30, g30);
    end
    if sum(okRow) >= 2 && max(phiPosD(okRow)) >= 40
        p40 = linspace(0, deg2rad(40), 161);
        g40 = interp1(phiPosR(okRow), gzRow(okRow), p40, 'pchip');
        area40_phase(ix) = trapz(p40, g40);
    end
end

man.phiDeg          = phiDeg;
man.phiRad          = phiRad;
man.xcOverLambda    = xcFrac;
man.mode            = opts.mode;
man.jacobianMode    = opts.jacobianMode;
man.GZ_conj         = GZ_conj;
man.GZ_horiz        = GZ_horiz;
man.zs              = zsMat;
man.theta           = thetaMat;
man.thetaDeg        = rad2deg(thetaMat);
man.K_eff           = KeffMat;
man.K_fixed         = KfixMat;
man.GM_eff          = GMeffMat;
man.iterations      = iterMat;
man.nSurfEvals      = evalMat;
man.converged       = convMat;
man.geometryValid   = validMat;
man.residualNorm    = resNormMat;
man.GM_phase        = GM_phase;
man.GM_min          = min(GM_phase);
man.GM_max          = max(GM_phase);
man.dGM_amp         = 0.5 * (max(GM_phase) - min(GM_phase));
man.GZmax_phase     = GZmax_phase;
man.phiMax_phase    = phiMax_phase;
man.phiV_phase      = phiV_phase;
man.phiSW_phase     = phiSW_phase;
man.area30_phase    = area30_phase;
man.area40_phase    = area40_phase;
man.totalRuntimeSec = toc(tStart);
man.meanIterations  = mean(iterMat(:));
man.totalSurfEvals  = sum(evalMat(:));

    function record_point(iRow, iCol, eqPt)
        convMat(iRow, iCol)    = eqPt.converged;
        validMat(iRow, iCol)   = eqPt.geometryValid;
        iterMat(iRow, iCol)    = eqPt.iterations;
        evalMat(iRow, iCol)    = eqPt.nSurfEvals;
        resNormMat(iRow, iCol) = eqPt.residualNorm;
        if eqPt.converged
            GZ_conj(iRow, iCol)  = eqPt.GZ_conj;
            GZ_horiz(iRow, iCol) = eqPt.GZ_horiz;
            zsMat(iRow, iCol)    = eqPt.zs;
            thetaMat(iRow, iCol) = eqPt.theta;
            KeffMat(iRow, iCol)  = eqPt.K_eff;
            KfixMat(iRow, iCol)  = eqPt.K_fixed;
            GMeffMat(iRow, iCol) = eqPt.GM_eff;
        end
    end
end
