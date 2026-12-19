function eq = solve_freetrim_equilibrium(mesh, phi, phys, wave, opts)
%SOLVE_FREETRIM_EQUILIBRIUM Damped Newton-Raphson solver with Armijo backtracking
% line-search for nonlinear coupled heave-trim (or fixed-trim) hydrostatic equilibrium
% on an exact curved wave surface, returning Schur-complement effective roll stiffness.
%
% Inputs:
%   mesh : certified watertight hull mesh struct (.V, .F, .n0, .area0, .Lref)
%   phi  : prescribed heel angle [rad] (+ starboard down)
%   phys : struct with .rho, .g, .W [N], .xG (3x1), .XG0 (3x1)
%   wave : wave parameter struct
%   opts : optional struct:
%          .mode          in {'FreeTrim' (default), 'FixedTrim'}
%          .jacobianMode  in {'AnalyticalCurved' (default), 'FlatWaterplane', 'FiniteDifference'}
%          .u0            2x1 initial guess [z_s0; theta0] (default [0; 0])
%          .tol           dimensionless residual norm tolerance (default 1e-10)
%          .maxIter       maximum Newton iterations (default 35)
%          .useCurvedClip logical (default true)
%          .nSubSplit     sub-triangle split on intersected panels (default 2)
%          .fdStep        step size for FiniteDifference Jacobian mode (default 1e-6)

if nargin < 5, opts = struct(); end
if ~isfield(opts, 'mode'),          opts.mode          = 'FreeTrim';         end
if ~isfield(opts, 'jacobianMode'),  opts.jacobianMode  = 'AnalyticalCurved'; end
if ~isfield(opts, 'u0'),            opts.u0            = [0; 0];             end
if ~isfield(opts, 'tol'),           opts.tol           = 1e-10;              end
if ~isfield(opts, 'maxIter'),       opts.maxIter       = 35;                 end
if ~isfield(opts, 'useCurvedClip'), opts.useCurvedClip = true;               end
if ~isfield(opts, 'nSubSplit'),     opts.nSubSplit     = 2;                  end
if ~isfield(opts, 'fdStep'),        opts.fdStep        = 1e-6;               end

tStart = tic;
W = phys.W;
if isfield(mesh, 'Lref') && mesh.Lref > 0
    Lref = mesh.Lref;
else
    Lref = max(mesh.V(:,1)) - min(mesh.V(:,1));
end
if isfield(mesh, 'Dref') && mesh.Dref > 0
    Dref = mesh.Dref;
else
    Dref = max(mesh.V(:,3)) - min(mesh.V(:,3));
end

isFreeTrim = strcmp(opts.mode, 'FreeTrim');
u = opts.u0(:);
thetaFixed = u(2);

intOpts = struct('computeJacobian', ~strcmp(opts.jacobianMode, 'FiniteDifference'), ...
                 'useCurvedClip',   opts.useCurvedClip, ...
                 'nSubSplit',       opts.nSubSplit);
intNoJac = intOpts;
intNoJac.computeJacobian = false;

nSurfEvals = 0;
resHist    = zeros(opts.maxIter + 1, 1);
condHist   = nan(opts.maxIter, 1);
status     = 'NON_CONVERGED';
converged  = false;

maxDz  = max(0.35 * Dref, 1.0);
maxDth = deg2rad(12.0);
scaleD = diag([Lref, 1.0]); % column scaling for dimensionless condition number
scaleR = diag([1/W, 1/(W * Lref)]);

res = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2); phi], phys, wave, intOpts);
nSurfEvals = nSurfEvals + 1;

rVec = get_res_vec(res, W, isFreeTrim);
rNorm = get_scaled_norm(rVec, W, Lref, isFreeTrim);
resHist(1) = rNorm;

iter = 0;
if rNorm <= opts.tol
    converged = true;
    status = 'CONVERGED';
end

while ~converged && iter < opts.maxIter
    iter = iter + 1;

    if res.areaWP < 1e-8
        status = 'SINGULAR_WATERPLANE';
        break;
    end

    % Assemble active 2x2 (or 1x1) Jacobian Jr = dr/du
    switch opts.jacobianMode
        case 'AnalyticalCurved'
            if isFreeTrim
                Jr = res.J_an([3, 5], [1, 2]);
            else
                Jr = res.J_an(3, 1);
            end

        case 'FlatWaterplane'
            if isFreeTrim
                Jr = res.J_flat_2x2;
            else
                Jr = res.J_flat_2x2(1, 1);
            end

        case 'FiniteDifference'
            hZ = opts.fdStep * max(1.0, 0.05 * Dref);
            rpZ = integrate_curved_wave_hydrostatics(mesh, [u(1)+hZ; u(2); phi], phys, wave, intNoJac);
            rmZ = integrate_curved_wave_hydrostatics(mesh, [u(1)-hZ; u(2); phi], phys, wave, intNoJac);
            nSurfEvals = nSurfEvals + 2;
            if isFreeTrim
                hT = opts.fdStep;
                rpT = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2)+hT; phi], phys, wave, intNoJac);
                rmT = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2)-hT; phi], phys, wave, intNoJac);
                nSurfEvals = nSurfEvals + 2;
                Jr = [(rpZ.F(3) - rmZ.F(3))/(2*hZ), (rpT.F(3) - rmT.F(3))/(2*hT); ...
                      (rpZ.M(2) - rmZ.M(2))/(2*hZ), (rpT.M(2) - rmT.M(2))/(2*hT)];
            else
                Jr = (rpZ.F(3) - rmZ.F(3)) / (2 * hZ);
            end

        otherwise
            error('solve_freetrim_equilibrium:UnknownJacobianMode', ...
                  'Unsupported jacobianMode: %s', opts.jacobianMode);
    end

    % Dimensionless condition number check
    if isFreeTrim
        Jscaled = scaleR * Jr * scaleD;
        cNum = cond(Jscaled);
    else
        cNum = 1.0;
    end
    condHist(iter) = cNum;
    if ~isfinite(cNum) || cNum > 1e12
        status = 'ILL_CONDITIONED_JACOBIAN';
        break;
    end

    duFull = -(Jr \ rVec);
    if ~isFreeTrim
        du = [duFull(1); 0];
    else
        du = duFull;
    end

    % Clamp maximum step size before Armijo backtracking
    stepScale = min([1.0, maxDz / max(abs(du(1)), 1e-15), maxDth / max(abs(du(2)), 1e-15)]);
    du = stepScale * du;

    % Armijo backtracking line search on merit function 0.5*||r_tilde||_2^2
    merit0 = get_merit(rVec, W, Lref, isFreeTrim);
    alpha  = 1.0;
    accepted = false;
    bestAlpha = 1.0;
    bestMerit = inf;
    bestRes   = [];
    bestU     = u;

    for ls = 1:10
        uTry = u + alpha * du;
        if ~isFreeTrim, uTry(2) = thetaFixed; end
        resTry = integrate_curved_wave_hydrostatics(mesh, [uTry(1); uTry(2); phi], phys, wave, intNoJac);
        nSurfEvals = nSurfEvals + 1;
        rTry = get_res_vec(resTry, W, isFreeTrim);
        mTry = get_merit(rTry, W, Lref, isFreeTrim);
        if mTry < bestMerit
            bestMerit = mTry;
            bestAlpha = alpha;
            bestRes   = resTry;
            bestU     = uTry;
        end
        if mTry <= (1 - 1e-4 * alpha) * merit0 || get_scaled_norm(rTry, W, Lref, isFreeTrim) <= opts.tol
            u = uTry;
            accepted = true;
            break;
        end
        alpha = 0.5 * alpha;
    end

    if ~accepted
        if bestMerit < merit0
            u = bestU;
            resTry = bestRes;
        else
            % Re-evaluate with full analytical Jacobian if quasi-Newton stalled, otherwise stop
            status = 'LINE_SEARCH_STALLED';
            break;
        end
    end

    rVec  = get_res_vec(resTry, W, isFreeTrim);
    rNorm = get_scaled_norm(rVec, W, Lref, isFreeTrim);
    resHist(iter + 1) = rNorm;

    if rNorm <= opts.tol
        % Perform final evaluation WITH analytical Jacobian so stiffness outputs are exact
        intFinal = intOpts;
        intFinal.computeJacobian = true;
        res = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2); phi], phys, wave, intFinal);
        nSurfEvals = nSurfEvals + 1;
        rVec  = get_res_vec(res, W, isFreeTrim);
        rNorm = get_scaled_norm(rVec, W, Lref, isFreeTrim);
        resHist(iter + 1) = rNorm;
        if rNorm <= 10 * opts.tol
            converged = true;
            status = 'CONVERGED';
            break;
        end
    else
        % Evaluate Jacobian at new u for next Newton iteration if needed
        if intOpts.computeJacobian
            res = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2); phi], phys, wave, intOpts);
            nSurfEvals = nSurfEvals + 1;
        else
            res = resTry;
        end
    end
end

% Ensure analytical Jacobian is available at final state for stiffness post-processing
if ~isfield(res, 'J_an')
    intFinal = intOpts;
    intFinal.computeJacobian = true;
    res = integrate_curved_wave_hydrostatics(mesh, [u(1); u(2); phi], phys, wave, intFinal);
    nSurfEvals = nSurfEvals + 1;
end

% Post-process implicit sensitivity du/dphi and Schur-complement roll stiffness
Kconj   = res.K_conj; % 3x3 = -d[Fz; My; Qphi]/d[zs, theta, phi]
K_fixed = Kconj(3, 3);

if isFreeTrim
    Juu = res.J_an([3, 5], [1, 2]);
    Jup = res.J_an([3, 5], 3);
    if rcond(scaleR * Juu * scaleD) > 1e-12
        du_dphi = -(Juu \ Jup);
        % Exact Schur complement: K_eff = -dQphi/dphi|_{r=0} = -(dQphi/dphi + dQphi/du * du/dphi)
        dQ_du   = res.J_an(7, [1, 2]);
        dQ_dphi = res.J_an(7, 3);
        K_eff   = -(dQ_dphi + dQ_du * du_dphi);
    else
        du_dphi = [nan; nan];
        K_eff   = nan;
    end
else
    Jzz = res.J_an(3, 1);
    Jzp = res.J_an(3, 3);
    if abs(Jzz) > 1e-12
        dz_dphi = -Jzp / Jzz;
        du_dphi = [dz_dphi; 0];
        K_eff   = -(res.J_an(7, 3) + res.J_an(7, 1) * dz_dphi);
    else
        du_dphi = [nan; 0];
        K_eff   = nan;
    end
end

% Righting-arm definitions:
% Sign convention: +phi is starboard-down heel (+e_x). A restoring moment opposes +phi,
% so restoring moment has M_roll < 0 for phi > 0 -> GZ = -M_roll / W > 0 when stable!
eq.converged         = converged;
eq.status            = status;
eq.phi               = phi;
eq.u                 = u;
eq.zs                = u(1);
eq.theta             = u(2);
eq.q                 = [u(1); u(2); phi];
eq.iterations        = iter;
eq.nSurfEvals        = nSurfEvals;
eq.runtimeSec        = toc(tStart);
eq.residualVec       = rVec;
eq.residualNorm      = rNorm;
eq.residualHistory   = resHist(1:iter+1);
eq.condHistory       = condHist(1:max(1,iter));
eq.du_dphi           = du_dphi;
eq.K_conj            = Kconj;
eq.K_fixed           = K_fixed;      % [N*m/rad] fixed-(zs,theta) roll stiffness
eq.K_eff             = K_eff;        % [N*m/rad] Schur-complement free-trim (or heave-free) roll stiffness
eq.GM_eff            = K_eff / W;    % [m] effective local tangent metacentric height d(GZ_conj)/dphi
eq.GM_fixed          = K_fixed / W;  % [m]
eq.Qphi              = res.Qphi;     % [N*m] Euler-conjugate roll moment
eq.MX_earth          = res.M(1);     % [N*m] Earth horizontal X moment
eq.GZ_conj           = -res.Qphi / W;    % [m] work-conjugate righting arm
eq.GZ_horiz          = -res.M(1) / W;    % [m] horizontal earth-X righting arm
eq.volWet            = res.volWet;
eq.COB               = res.COB;
eq.areaWP            = res.areaWP;
eq.COF               = res.COF;
eq.closureWettedArea = res.closureWettedArea;
eq.geometryValid     = (res.closureWettedArea < 1e-6);
eq.hydro             = res;
end

function r = get_res_vec(res, W, isFreeTrim)
if isFreeTrim
    r = [res.F(3) - W; res.M(2)];
else
    r = res.F(3) - W;
end
end

function rn = get_scaled_norm(r, W, Lref, isFreeTrim)
if isFreeTrim
    rn = max(abs(r(1))/W, abs(r(2))/(W * Lref));
else
    rn = abs(r(1)) / W;
end
end

function m = get_merit(r, W, Lref, isFreeTrim)
if isFreeTrim
    rt = [r(1)/W; r(2)/(W * Lref)];
    m = 0.5 * (rt' * rt);
else
    m = 0.5 * (r(1)/W)^2;
end
end
