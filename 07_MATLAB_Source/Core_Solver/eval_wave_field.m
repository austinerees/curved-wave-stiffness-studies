function [eta, gradEta, p, gradP, gradH] = eval_wave_field(X, Y, Z, phys, wave)
%EVAL_WAVE_FIELD Vectorized evaluation of wave elevation, slope, pressure, and spatial gradients.
% Inputs:
%   X, Y, Z : Nx1 column vectors of earth-fixed coordinates [m] (Z=0 at SWL, +Z upward)
%   phys    : struct with fields rho [kg/m^3], g [m/s^2]
%   wave    : struct with fields:
%             .model  in {'CalmWater','QuasiStaticWave','QuasiStaticStokes2', ...
%                         'WheelerFK','UnstretchedAiryFK','Stokes2FK'}
%             .lambda [m], .H [m], .a (=H/2) [m], .k (=2*pi/lambda) [1/m],
%             .chi [rad] (0 = following wave +X, pi = head wave -X),
%             .xc [m] (wave crest coordinate along propagation axis)
% Outputs:
%   eta     : Nx1 free-surface elevation [m]
%   gradEta : Nx2 [d_X eta, d_Y eta] [-]
%   p       : Nx1 gauge fluid pressure [Pa] (only computed if nargout > 2)
%   gradP   : Nx3 [d_X p, d_Y p, d_Z p] [Pa/m]
%   gradH   : Nx3 [d_X h, d_Y h, d_Z h] = [d_X eta, d_Y eta, -1] [-]

N = numel(X);
X = X(:); Y = Y(:);

if strcmp(wave.model, 'CalmWater') || wave.H == 0
    eta = zeros(N, 1);
    gradEta = zeros(N, 2);
    if nargout > 2
        Z = Z(:);
        rg = phys.rho * phys.g;
        p = -rg * Z;
        gradP = [zeros(N, 2), -rg * ones(N, 1)];
        gradH = [zeros(N, 2), -ones(N, 1)];
    end
    return;
end

cx = cos(wave.chi);
sy = sin(wave.chi);
k  = wave.k;
a  = 0.5 * wave.H;
psi = k * (X * cx + Y * sy - wave.xc);

isStokesGeom = ismember(wave.model, {'Stokes2FK', 'QuasiStaticStokes2'});
if isStokesGeom
    eta = a * cos(psi) + 0.5 * k * a^2 * cos(2 * psi);
    deta_dpsi = -a * sin(psi) - k * a^2 * sin(2 * psi);
else
    eta = a * cos(psi);
    deta_dpsi = -a * sin(psi);
end
gradEta = [deta_dpsi * (k * cx), deta_dpsi * (k * sy)];

if nargout <= 2
    return;
end

Z  = Z(:);
rg = phys.rho * phys.g;
gradH = [gradEta, -ones(N, 1)];

switch wave.model
    case {'QuasiStaticWave', 'QuasiStaticStokes2'}
        p = rg * (eta - Z);
        gradP = [rg * gradEta(:,1), rg * gradEta(:,2), -rg * ones(N,1)];

    case 'WheelerFK'
        ex = exp(k * (Z - eta));
        p = -rg * Z + rg * eta .* ex;
        fac = rg * ex .* (1 - k * eta);
        gradP = [fac .* gradEta(:,1), fac .* gradEta(:,2), -rg + rg * k * (eta .* ex)];

    case 'UnstretchedAiryFK'
        ex = exp(k * Z);
        p = -rg * Z + rg * (eta .* ex);
        gradP = [rg * ex .* gradEta(:,1), rg * ex .* gradEta(:,2), -rg + rg * k * (eta .* ex)];

    case 'Stokes2FK'
        ex  = exp(k * Z);
        ex2 = exp(2 * k * Z);
        c1  = cos(psi);
        s1  = sin(psi);
        p   = -rg * Z + rg * a * (ex .* c1) - 0.5 * rg * k * a^2 * ex2;
        dp_dpsi = -rg * a * (ex .* s1);
        gradP = [dp_dpsi * (k * cx), ...
                 dp_dpsi * (k * sy), ...
                 -rg + rg * k * a * (ex .* c1) - rg * (k^2 * a^2) * ex2];

    otherwise
        error('eval_wave_field:UnknownModel', 'Unsupported wave model: %s', wave.model);
end
end
