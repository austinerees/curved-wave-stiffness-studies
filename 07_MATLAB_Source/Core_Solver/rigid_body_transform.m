function kin = rigid_body_transform(V0, n0, q, phys)
%RIGID_BODY_TRANSFORM Exact finite-angle SO(3) rigid-body kinematics R(theta,phi) = R_Y(theta)*R_X(phi).
% Sign conventions:
%   Body frame B: x forward (AP->FP), y port, z upward from baseline.
%   Earth frame E: X forward, Y port, Z upward from SWL (Z=0).
%   q = [z_s; theta; phi]:
%     z_s   [m]   : vertical translation of CG from reference X_G0 (+ upward heave)
%     theta [rad] : pitch/trim about earth E_Y (+ bow-down, - bow-up)
%     phi   [rad] : heel/roll about ship e_x (+ starboard-down)

zs = q(1);
th = q(2);
ph = q(3);

ct = cos(th); st = sin(th);
cp = cos(ph); sp = sin(ph);

RY = [ct, 0, st; 0, 1, 0; -st, 0, ct];
RX = [1, 0, 0; 0, cp, -sp; 0, sp, cp];
R  = RY * RX;

XG = phys.XG0(:) + [0; 0; zs];
xG = phys.xG(:);

kin.R          = R;
kin.XG         = XG;
kin.eY         = [0; 1; 0];
kin.eZ         = [0; 0; 1];
kin.eRoll      = [ct; 0; -st];
kin.deRoll_dth = [-st; 0; -ct];

if ~isempty(V0)
    dV0 = V0 - xG';
    kin.rV = (R * dV0')';
    kin.VW = kin.rV + XG';
end
if ~isempty(n0)
    kin.nW = (R * n0')';
end
end
