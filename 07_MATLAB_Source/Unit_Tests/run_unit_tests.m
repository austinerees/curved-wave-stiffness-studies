function ut = run_unit_tests()
%RUN_UNIT_TESTS Deterministic unit-test suite for Core_Solver and Utilities modules.
% Verifies kinematics, wave pressure gradients, watertight topology, interior crest
% intersection without vertex sign change, and Schur-complement roll stiffness identity.

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(srcDir, fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

tests = {};

% UT-01: Finite-angle ZYX rotation orthogonality & det(R) == +1
phys0 = struct('rho',1025,'g',9.80665,'W',1e6,'xG',[1;0;5],'XG0',[1;0;2]);
qTest = [-0.4; deg2rad(7.5); deg2rad(33.0)];
kin   = rigid_body_transform([0 0 0; 1 0 0; 0 1 0], [0 0 1], qTest, phys0);
errOrth = norm(kin.R' * kin.R - eye(3), 'fro') + abs(det(kin.R) - 1.0);
errAxis = norm(kin.eRoll - [cos(qTest(2)); 0; -sin(qTest(2))]);
tests(end+1,:) = {'UT01_Kinematics_Orthogonality', max(errOrth, errAxis) < 1e-14, max(errOrth, errAxis)};

% UT-02: Wave pressure spatial gradient gradP vs complex-step (h = 1e-30) across all models
models = {'QuasiStaticWave','QuasiStaticStokes2','WheelerFK','UnstretchedAiryFK','Stokes2FK'};
maxGradErr = 0;
hCS = 1e-30;
for im = 1:numel(models)
    w = struct('model',models{im},'H',3.2,'lambda',80.0,'k',2*pi/80.0,'chi',deg2rad(25),'xc',11.0);
    X0 = 12.3; Y0 = -4.7; Z0 = -2.1;
    [~, ~, ~, gP] = eval_wave_field(X0, Y0, Z0, phys0, w);
    [~, ~, pX] = eval_wave_field(X0 + 1i*hCS, Y0, Z0, phys0, w);
    [~, ~, pY] = eval_wave_field(X0, Y0 + 1i*hCS, Z0, phys0, w);
    [~, ~, pZ] = eval_wave_field(X0, Y0, Z0 + 1i*hCS, phys0, w);
    gCS = [imag(pX), imag(pY), imag(pZ)] / hCS;
    maxGradErr = max(maxGradErr, norm(gP - gCS) / max(norm(gCS), 1.0));
end
tests(end+1,:) = {'UT02_WaveField_GradP_ComplexStep', maxGradErr < 1e-14, maxGradErr};

% UT-03: Interior wave crest piercing a triangle whose 3 vertices are all strictly dry (h_i < 0)!
% Triangle spanning X in [-20, +20] m at Z = +0.5 m under wave crest eta(0) = +1.0 m (lambda = 60 m):
% At X = +-20 m, eta(+-20) = 1.0*cos(2*pi*20/60) = -0.5 m < Z = +0.5 m -> all 3 vertices have h = -1.0 m < 0!
% Yet near X = 0, eta(0) = +1.0 m > +0.5 m -> interior is WET and MUST produce non-zero upward pressure force!
Vtri = [-20, -5, 0.5; 20, -5, 0.5; 0, 5, 0.5; 0, 0, -5];
Ftri = [1 3 2; 1 2 4; 2 3 4; 3 1 4]; % simple closed tetrahedron, top face [1 3 2] at Z = 0.5 has outward n = [0 0 +1]
mTet = certify_watertight_mesh(Vtri, Ftri, struct('name','InteriorCrestTet'));
% Keep only top face test by submerging nothing except checking top face vs analytic or checking mTet:
% Even simpler: test a single horizontal top triangle at Z = +0.6 m with n = [0 0 -1]:
mOne = struct('V', [-20,-4,0.6; 20,-4,0.6; 20,4,0.6], 'F', [1 2 3], ...
              'n0', [0 0 -1], 'area0', 0.5*40*8, 'isClosure', false);
pOne = struct('rho',1025,'g',9.80665,'W',1e5,'xG',[0;0;0],'XG0',[0;0;0]);
wCrest = struct('model','QuasiStaticWave','H',2.0,'lambda',60.0,'k',2*pi/60.0,'chi',0,'xc',0.0);
% Check vertex h values: at X = +-20, eta = cos(2*pi/3) = -0.5 -> h = -0.5 - 0.6 = -1.1 < 0 at ALL 3 vertices!
rInt = integrate_curved_wave_hydrostatics(mOne, [0;0;0], pOne, wCrest, struct('computeJacobian',false,'nSubSplit',2));
tests(end+1,:) = {'UT03_InteriorCrest_NoVertexSignChange', rInt.F(3) > 100.0, rInt.F(3)};

% UT-04: Schur-complement effective roll stiffness identity d(GZ_conj)/d(phi) == GM_eff
[mWig, pWig] = build_canonical_geometries('Wigley', 2);
wWig = struct('model','QuasiStaticWave','H',4.0,'lambda',100.0,'k',2*pi/100.0,'chi',0,'xc',18.0);
phi0 = deg2rad(14.0);
dphi = 1e-6;
eqC  = solve_freetrim_equilibrium(mWig, phi0,        pWig, wWig, struct('tol',1e-12));
eqP  = solve_freetrim_equilibrium(mWig, phi0 + dphi, pWig, wWig, struct('tol',1e-12,'u0',eqC.u));
eqM  = solve_freetrim_equilibrium(mWig, phi0 - dphi, pWig, wWig, struct('tol',1e-12,'u0',eqC.u));
dGZ_fd = (eqP.GZ_conj - eqM.GZ_conj) / (2 * dphi);
errSchur = abs(eqC.GM_eff - dGZ_fd) / max(abs(dGZ_fd), 1e-9);
tests(end+1,:) = {'UT04_SchurComplement_FreeTrim_dGZdphi', errSchur < 1e-6, errSchur};

ut.results = cell2table(tests, 'VariableNames', {'TestName','Passed','MetricValue'});
ut.allPassed = all(ut.results.Passed);
disp(ut.results);
assert(ut.allPassed, 'One or more unit tests failed!');
end
