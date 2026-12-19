function sim = simulate_coupled_3dof_roll(tSpan, dt, phi0Rad, dphi0Rad, man, dynParams)
%SIMULATE_COUPLED_3DOF_ROLL Nonlinear time-domain parametric/synchronous roll simulator
% driven by the exact 3D curved-wave free-trim hydrostatic restoring manifold GZ(phi, xc/lambda),
% where coupled heave z_s(phi, xc/lambda) and trim theta(phi, xc/lambda) satisfy exact
% instantaneous curved-wave hydrostatic equilibrium r(u, phi) = 0 at every roll angle and phase.
%
% Governing roll dynamics (with quasi-statically condensed heave-pitch equilibrium):
%   (I44 + A44) * phi_ddot + B1 * phi_dot + B2 * phi_dot * |phi_dot| + B3 * phi_dot^3
%       + W * [ GZ_manifold(phi, mod(xc(t)/lambda, 1)) - l_heel_ext(t) ] = 0
%
% Inputs:
%   tSpan     : [t0, tEnd] [s]
%   dt        : RK4 time step [s]
%   phi0Rad   : initial roll angle [rad]
%   dphi0Rad  : initial roll velocity [rad/s]
%   man       : precomputed manifold struct from compute_gz_manifold (.phiRad, .xcOverLambda, .GZ_conj, .zs, .theta)
%   dynParams : struct with fields:
%               .I44_total  [kg*m^2] total roll moment of inertia (I44 + A44)
%               .W          [N] vessel weight
%               .B1         [N*m*s/rad] linear roll damping coefficient
%               .B2         [N*m*s^2/rad^2] quadratic roll damping coefficient (default 0)
%               .B3         [N*m*s^3/rad^3] cubic roll damping coefficient (default 0)
%               .lambda     [m] regular wavelength
%               .Vs         [m/s] ship forward speed
%               .heading    in {'Head', 'Following'} (Head: encounter speed cw + Vs; Following: cw - Vs)
%               .g          [m/s^2] gravity (default 9.80665)
%               .xc0Frac    [-] initial wave-crest phase x_c(0)/lambda (default 0)
%               .capsizeRad [rad] capsize threshold (default deg2rad(70))

if ~isfield(dynParams, 'B2'),         dynParams.B2         = 0.0;         end
if ~isfield(dynParams, 'B3'),         dynParams.B3         = 0.0;         end
if ~isfield(dynParams, 'g'),          dynParams.g          = 9.80665;     end
if ~isfield(dynParams, 'xc0Frac'),    dynParams.xc0Frac    = 0.0;         end
if ~isfield(dynParams, 'capsizeRad'), dynParams.capsizeRad = deg2rad(70); end

kw = 2 * pi / dynParams.lambda;
ww = sqrt(dynParams.g * kw);
cw = ww / kw;

if strcmpi(dynParams.heading, 'Head')
    % Wave propagates aft (-X) at c_w while ship advances (+X) at V_s -> relative crest velocity -(cw + Vs)
    dxcFrac_dt = -(cw + dynParams.Vs) / dynParams.lambda;
    omega_e    = ww + kw * dynParams.Vs;
else
    % Wave propagates forward (+X) at c_w while ship advances (+X) at V_s -> relative crest velocity +(cw - Vs)
    dxcFrac_dt = (cw - dynParams.Vs) / dynParams.lambda;
    omega_e    = abs(ww - kw * dynParams.Vs);
end

% Prepare periodic phase grid [0, 1] and odd-symmetric roll angle grid [-phiMax, +phiMax]
xcGrid  = man.xcOverLambda(:);
phiGrid = man.phiRad(:)';
GZmat   = man.GZ_conj;
zsMat   = man.zs;
thMat   = man.theta;

% Ensure odd-symmetric roll coverage if manifold was computed for phi >= 0 only
if min(phiGrid) >= -1e-12
    posMask = phiGrid > 1e-12;
    phiFull = [-fliplr(phiGrid(posMask)), 0, phiGrid(posMask)];
    idxZero = find(abs(phiGrid) <= 1e-12, 1, 'first');
    if isempty(idxZero), idxZero = 1; end
    GZfull  = [-fliplr(GZmat(:, posMask)), zeros(size(GZmat,1), 1), GZmat(:, posMask)];
    zsFull  = [ fliplr(zsMat(:, posMask)), zsMat(:, idxZero),       zsMat(:, posMask)];
    thFull  = [ fliplr(thMat(:, posMask)), thMat(:, idxZero),       thMat(:, posMask)];
else
    phiFull = phiGrid;
    GZfull  = GZmat;
    zsFull  = zsMat;
    thFull  = thMat;
end

% Replace any isolated non-converged NaNs at extreme post-vanishing angles by row-wise pchip/nearest fill
for r = 1:size(GZfull, 1)
    row = GZfull(r, :);
    if any(isnan(row)) && sum(~isnan(row)) >= 2
        ok = ~isnan(row);
        GZfull(r, ~ok) = interp1(phiFull(ok), row(ok), phiFull(~ok), 'linear', 'extrap');
        zsFull(r, ~ok) = interp1(phiFull(ok), zsFull(r, ok), phiFull(~ok), 'nearest', 'extrap');
        thFull(r, ~ok) = interp1(phiFull(ok), thFull(r, ok), phiFull(~ok), 'nearest', 'extrap');
    end
end

% Wrap periodic phase 0 -> 1 if endpoint 1.0 is not already duplicated
[xcGrid, iSort] = sort(mod(xcGrid, 1.0));
[xcGrid, iUniq] = unique(xcGrid, 'stable');
idxUse = iSort(iUniq);
GZfull = GZfull(idxUse, :);
zsFull = zsFull(idxUse, :);
thFull = thFull(idxUse, :);

if xcGrid(1) > 1e-9
    xcExt = [xcGrid(end)-1.0; xcGrid; xcGrid(1)+1.0];
    GZext = [GZfull(end,:);   GZfull; GZfull(1,:)];
    zsext = [zsFull(end,:);   zsFull; zsFull(1,:)];
    thext = [thFull(end,:);   thFull; thFull(1,:)];
else
    xcExt = [xcGrid; 1.0];
    GZext = [GZfull; GZfull(1,:)];
    zsext = [zsFull; zsFull(1,:)];
    thext = [thFull; thFull(1,:)];
end

F_GZ = griddedInterpolant({xcExt, phiFull}, GZext, 'linear', 'nearest');
F_zs = griddedInterpolant({xcExt, phiFull}, zsext, 'linear', 'nearest');
F_th = griddedInterpolant({xcExt, phiFull}, thext, 'linear', 'nearest');

t    = (tSpan(1):dt:tSpan(2))';
Nt   = numel(t);
phi  = zeros(Nt, 1);
dphi = zeros(Nt, 1);
phi(1)  = phi0Rad;
dphi(1) = dphi0Rad;

Ieff = dynParams.I44_total;
W    = dynParams.W;
B1   = dynParams.B1;
B2   = dynParams.B2;
B3   = dynParams.B3;
xc0  = dynParams.xc0Frac;

capsized = false;
iStop    = Nt;

for k = 1:Nt-1
    tk = t(k);
    yk = [phi(k); dphi(k)];

    k1 = rhs_3dof(tk,          yk);
    k2 = rhs_3dof(tk + 0.5*dt, yk + 0.5*dt*k1);
    k3 = rhs_3dof(tk + 0.5*dt, yk + 0.5*dt*k2);
    k4 = rhs_3dof(tk + dt,     yk + dt*k3);

    yn = yk + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
    phi(k+1)  = yn(1);
    dphi(k+1) = yn(2);

    if abs(yn(1)) >= dynParams.capsizeRad
        capsized = true;
        phi(k+1:end)  = sign(yn(1)) * dynParams.capsizeRad;
        dphi(k+1:end) = 0.0;
        iStop = k + 1;
        break;
    end
end

xcTrace = mod(xc0 + dxcFrac_dt * t, 1.0);
zsTrace = F_zs(xcTrace, min(max(phi, phiFull(1)), phiFull(end)));
thTrace = F_th(xcTrace, min(max(phi, phiFull(1)), phiFull(end)));

iSteady = max(1, round(0.60 * iStop)):iStop;
sim.t             = t;
sim.phiRad        = phi;
sim.phiDeg        = rad2deg(phi);
sim.dphiRad       = dphi;
sim.xcOverLambda  = xcTrace;
sim.zs_m          = zsTrace;
sim.thetaDeg      = rad2deg(thTrace);
sim.omega_e       = omega_e;
sim.capsized      = capsized;
sim.maxAbsRollDeg = max(abs(sim.phiDeg));
sim.steadyAmpDeg  = max(abs(sim.phiDeg(iSteady)));
sim.rmsSteadyDeg  = sqrt(mean(sim.phiDeg(iSteady).^2));

    function dy = rhs_3dof(tt, yy)
        ang = yy(1);
        vel = yy(2);
        phFrac = mod(xc0 + dxcFrac_dt * tt, 1.0);
        angClamped = min(max(ang, phiFull(1)), phiFull(end));
        gzVal = F_GZ(phFrac, angClamped);
        Mrest = W * gzVal;
        Mdamp = B1 * vel + B2 * vel * abs(vel) + B3 * (vel^3);
        dy = [vel; -(Mdamp + Mrest) / Ieff];
    end
end
