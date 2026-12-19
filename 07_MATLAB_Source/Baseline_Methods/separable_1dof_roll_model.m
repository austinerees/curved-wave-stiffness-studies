function sim = separable_1dof_roll_model(tSpan, dt, phi0Rad, dphi0Rad, modelParams)
%SEPARABLE_1DOF_ROLL_MODEL Conventional 1-DOF parametric roll solver using separable
% calm-water GZ(phi) plus sinusoidal GM(t) modulation (cf. Dundar & Cakici 2024/2025 Eq. 3):
%
%   (I44 + A44) * phi_ddot + B1 * phi_dot + B2 * phi_dot * |phi_dot| + B3 * phi_dot^3
%       + W * [ GZ_calm(phi) + (GM_m - GM_calm + GM_a * cos(omega_e * t + phase0)) * sin(phi) ] = 0
%
% Inputs:
%   tSpan       : [t0, tEnd] [s]
%   dt          : fixed RK4 time step [s]
%   phi0Rad     : initial roll angle [rad]
%   dphi0Rad    : initial roll rate [rad/s]
%   modelParams : struct with fields:
%                 .I44_total [kg*m^2] (I44 + A44)
%                 .W         [N]
%                 .B1        [N*m*s/rad] linear roll damping
%                 .B2        [N*m*s^2/rad^2] quadratic roll damping (default 0)
%                 .B3        [N*m*s^3/rad^3] cubic roll damping (default 0)
%                 .phiCalmRad, .GZcalm [m] tabulated calm-water GZ curve (odd-extended)
%                 .GM_calm   [m] calm-water upright GM
%                 .GM_m      [m] mean wave-modified GM
%                 .GM_a      [m] wave-induced GM amplitude
%                 .omega_e   [rad/s] wave encounter frequency
%                 .phase0    [rad] initial wave phase (default 0)
%                 .capsizeRad [rad] capsize cutoff (default deg2rad(70))

if ~isfield(modelParams, 'B2'),         modelParams.B2         = 0.0;          end
if ~isfield(modelParams, 'B3'),         modelParams.B3         = 0.0;          end
if ~isfield(modelParams, 'phase0'),     modelParams.phase0     = 0.0;          end
if ~isfield(modelParams, 'capsizeRad'), modelParams.capsizeRad = deg2rad(70);  end

t = (tSpan(1):dt:tSpan(2))';
Nt = numel(t);
phi  = zeros(Nt, 1);
dphi = zeros(Nt, 1);
phi(1)  = phi0Rad;
dphi(1) = dphi0Rad;

pTab = modelParams.phiCalmRad(:);
gTab = modelParams.GZcalm(:);
if min(pTab) >= 0
    posIdx = pTab > 1e-12;
    pFull = [-flipud(pTab(posIdx)); 0; pTab(posIdx)];
    gFull = [-flipud(gTab(posIdx)); 0; gTab(posIdx)];
else
    pFull = pTab;
    gFull = gTab;
end

Ieff = modelParams.I44_total;
W    = modelParams.W;
B1   = modelParams.B1;
B2   = modelParams.B2;
B3   = modelParams.B3;
dGM0 = modelParams.GM_m - modelParams.GM_calm;
GMa  = modelParams.GM_a;
we   = modelParams.omega_e;
ph0  = modelParams.phase0;

capsized = false;
iStop = Nt;

for k = 1:Nt-1
    tk = t(k);
    yk = [phi(k); dphi(k)];

    k1 = rhs_1dof(tk,          yk);
    k2 = rhs_1dof(tk + 0.5*dt, yk + 0.5*dt*k1);
    k3 = rhs_1dof(tk + 0.5*dt, yk + 0.5*dt*k2);
    k4 = rhs_1dof(tk + dt,     yk + dt*k3);

    yn = yk + (dt / 6.0) * (k1 + 2*k2 + 2*k3 + k4);
    phi(k+1)  = yn(1);
    dphi(k+1) = yn(2);

    if abs(yn(1)) >= modelParams.capsizeRad
        capsized = true;
        phi(k+1:end)  = sign(yn(1)) * modelParams.capsizeRad;
        dphi(k+1:end) = 0.0;
        iStop = k + 1;
        break;
    end
end

% Steady-state amplitude over final 40% of simulation
iSteady = max(1, round(0.60 * iStop)):iStop;
sim.t              = t;
sim.phiRad         = phi;
sim.phiDeg         = rad2deg(phi);
sim.dphiRad        = dphi;
sim.capsized       = capsized;
sim.maxAbsRollDeg  = max(abs(sim.phiDeg));
sim.steadyAmpDeg   = max(abs(sim.phiDeg(iSteady)));
sim.rmsSteadyDeg   = sqrt(mean(sim.phiDeg(iSteady).^2));

    function dy = rhs_1dof(tt, yy)
        ang = yy(1);
        vel = yy(2);
        pClamp = min(max(ang, pFull(1)), pFull(end));
        gzCalm = interp1(pFull, gFull, pClamp, 'linear');
        dGM_t  = dGM0 + GMa * cos(we * tt + ph0);
        Mrest  = W * (gzCalm + dGM_t * sin(ang));
        Mdamp  = B1 * vel + B2 * vel * abs(vel) + B3 * (vel^3);
        dy = [vel; -(Mdamp + Mrest) / Ieff];
    end
end
