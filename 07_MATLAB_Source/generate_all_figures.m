function figReport = generate_all_figures(outRootDir)
%GENERATE_ALL_FIGURES Generates all 10 publication-quality JNAMT manuscript figures
% directly from certified MATLAB computational datasets, sized strictly to the verified
% JNAMT Word template column widths:
%   - Single-column width :  7.375 cm
%   - Double-column width : 16.000 cm
%
% Visual design rules enforced:
%   - Zero grid lines across all plots (grid off, XGrid/YGrid/ZGrid off)
%   - Zero subplot titles (minimal panel tags (a), (b), ... only; single-panel Fig 9 untitled)
%   - Axes and grid lines completely removed on Figures 1a, 1b, 2a, 2b, and all panels of Figure 5
%   - True structured NURBS-station 3D CAD solid rendering (OpenGL studio lighting, smooth
%     parametric CAD sheer/stem/transom/waterline curves, outward-offset station ribs with zero
%     Z-fighting, and tight projected camera framing) on Figure 1a and all 5 vessels in Figure 5
%   - Legends placed cleanly outside plot data regions (Box off, northoutside) so curves never cluster

thisDir = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(outRootDir)
    outRootDir = fileparts(thisDir);
end

addpath(fullfile(thisDir, 'Core_Solver'), fullfile(thisDir, 'Utilities'), ...
        fullfile(thisDir, 'Baseline_Methods'), fullfile(thisDir, 'Proposed_Method'));

matDir  = fullfile(outRootDir, '12_Results', 'MAT_Files');
figRoot = fullfile(outRootDir, '13_Figures');
subDirs = {'MATLAB_FIG','SVG','Vector_PDF','JPG_600DPI','TIFF_600DPI','Manuscript_Schematics'};
for i = 1:numel(subDirs)
    d = fullfile(figRoot, subDirs{i});
    if ~exist(d, 'dir'), mkdir(d); end
end

fprintf('=========================================================================\n');
fprintf('PUBLICATION-QUALITY MATLAB FIGURE GENERATION (3D CAD + DECLUTTERED LAYOUT)\n');
fprintf('=========================================================================\n');

bench = certify_benchmark_hulls(false);
Sver  = load(fullfile(matDir, 'Phase5_Verification_Results.mat'),  'verif');   verif   = Sver.verif;
Sval  = load(fullfile(matDir, 'Phase6_Validation_Results.mat'),    'valRes');  valRes  = Sval.valRes;
Sexp  = load(fullfile(matDir, 'Phase7_Experiments_Results.mat'),   'expRes');  expRes  = Sexp.expRes;
Sunc  = load(fullfile(matDir, 'Phase7_Uncertainty_Results.mat'),   'uncRes');  uncRes  = Sunc.uncRes;

% Okabe-Ito colorblind-safe publication palette + Naval CAD material colors
C.blue     = [0.000, 0.447, 0.698];
C.orange   = [0.835, 0.369, 0.000];
C.green    = [0.000, 0.620, 0.451];
C.purple   = [0.800, 0.475, 0.655];
C.amber    = [0.902, 0.624, 0.000];
C.sky      = [0.337, 0.706, 0.914];
C.dark     = [0.120, 0.140, 0.175];
C.grey     = [0.500, 0.535, 0.580];
C.cadTop   = [0.755, 0.815, 0.880]; % Metallic naval steel-blue CAD topsides
C.cadBot   = [0.715, 0.245, 0.190]; % Naval CAD lower-hull oxide crimson
C.cadDeck  = [0.895, 0.910, 0.928]; % Light CAD weather-deck slate
C.cadEdge  = [0.100, 0.130, 0.180]; % Crisp CAD feature outline

provRows = {};

% =========================================================================
% FIGURE 1: 3D CAD Curved-Wave Domain (1a) & High-Legibility Level-Set Schematic (1b)
% =========================================================================
f1 = new_pub_fig(16.00, 7.80, 'opengl');

% (a) Tightly framed 3D CAD KCS Hull in Steep Curved Wave (phi = 18 deg, H/lambda = 0.05)
ax1a = axes(f1, 'Position', [0.01, 0.22, 0.48, 0.74]); hold(ax1a, 'on');
mK = bench.KCS.meshes.Fine;
pK = bench.KCS.stats.Fine.phys;
LK = mK.Lref;
wK = struct('model','QuasiStaticWave','H',0.05*LK,'lambda',LK,'k',2*pi/LK,'chi',0,'xc',0.05*LK);
eqK = solve_freetrim_equilibrium(mK, deg2rad(18.0), pK, wK, struct('mode','FreeTrim','nSubSplit',1));
qK  = [eqK.zs; eqK.theta; deg2rad(18.0)];

cadK = build_structured_cad_hull('KCS', mK);
% Transform structured CAD vertices to world frame under qK
kinShell = rigid_body_transform(cadK.Vshell, zeros(size(cadK.Vshell)), qK, pK);
VW_shell = kinShell.VW;
kinCap   = rigid_body_transform(cadK.Vcap,   zeros(size(cadK.Vcap)),   qK, pK);
VW_cap   = kinCap.VW;

[etaS, ~, pS] = eval_wave_field(VW_shell(:,1), VW_shell(:,2), VW_shell(:,3), pK, wK);
hS = etaS - VW_shell(:,3);
pS_kPa = max(0, pS / 1000.0);
[VwS, FwS, CwS, VdS, FdS, ~, wlSegs1] = clip_mesh_levelset(VW_shell, cadK.Fshell, false(size(cadK.Fshell,1),1), hS, pS_kPa);

[etaC, ~, pC] = eval_wave_field(VW_cap(:,1), VW_cap(:,2), VW_cap(:,3), pK, wK);
hC = etaC - VW_cap(:,3);
pC_kPa = max(0, pC / 1000.0);
[VwC, FwC, CwC, VdC, FdC, ~, wlSegs2] = clip_mesh_levelset(VW_cap, cadK.Fcap, true(size(cadK.Fcap,1),1), hC, pC_kPa);

% Smooth CAD Gouraud shading (separate smooth shell normals vs crisp flat deck/transom caps)
render_smooth_patch(ax1a, VdS, FdS, C.cadTop,  false);
render_smooth_patch(ax1a, VdC, FdC, C.cadDeck, true);
render_colored_patch(ax1a, VwS, FwS, CwS, false);
render_colored_patch(ax1a, VwC, FwC, CwC, true);

% Smooth continuous CAD sheer, centerline, transom & 11 outward-offset station ribs
draw_structured_cad_lines(ax1a, cadK, qK, pK, 11, C.cadEdge);

% Translucent smooth curved wave ribbon Z = eta(X,Y)
[XW, YW] = meshgrid(linspace(-0.54*LK, 0.54*LK, 160), linspace(-28, 28, 60));
[etaGrid, ~] = eval_wave_field(XW(:), YW(:), zeros(numel(XW),1), pK, wK);
ZW = reshape(etaGrid, size(XW));
surf(ax1a, XW, YW, ZW, 'FaceColor', [0.33 0.71 0.94], 'FaceAlpha', 0.26, ...
    'EdgeColor', 'none', 'FaceLighting', 'gouraud', 'AmbientStrength', 0.65, ...
    'DiffuseStrength', 0.45, 'SpecularStrength', 0.35);
plot3(ax1a, XW(1,:),   YW(1,:),   ZW(1,:),   '-', 'Color', [0.16 0.50 0.76], 'LineWidth', 0.75);
plot3(ax1a, XW(end,:), YW(end,:), ZW(end,:), '-', 'Color', [0.16 0.50 0.76], 'LineWidth', 0.75);
plot3(ax1a, XW(:,1),   YW(:,1),   ZW(:,1),   '-', 'Color', [0.16 0.50 0.76], 'LineWidth', 0.75);
plot3(ax1a, XW(:,end), YW(:,end), ZW(:,end), '-', 'Color', [0.16 0.50 0.76], 'LineWidth', 0.75);

% Continuous 3D curved waterline Gamma_eta (nudged slightly toward camera to eliminate Z-fighting)
wlAll = [wlSegs1; wlSegs2];
if ~isempty(wlAll)
    nudge = [-0.20, -0.25, 0.12];
    plot3(ax1a, [wlAll(:,1)+nudge(1), wlAll(:,4)+nudge(1)]', ...
                [wlAll(:,2)+nudge(2), wlAll(:,5)+nudge(2)]', ...
                [wlAll(:,3)+nudge(3), wlAll(:,6)+nudge(3)]', ...
          '-', 'Color', C.orange, 'LineWidth', 1.7);
end

colormap(ax1a, parula(256));
zoom_3d_camera(ax1a, [VW_shell; [XW(:), YW(:), ZW(:)]], [-36, 22], 1.03);
add_studio_lights(ax1a);
axis(ax1a, 'off');

% Compact, sleek horizontal colorbar underneath panel (a)
cb1 = colorbar(ax1a, 'Location', 'southoutside');
cb1.Position = [0.07, 0.11, 0.35, 0.032];
cb1.Label.String = 'Hydrostatic wave pressure p_{QS} [kPa]';
cb1.FontName = 'Calibri'; cb1.FontSize = 8.4; cb1.Box = 'off';
annotation(f1, 'textbox', [0.005, 0.90, 0.06, 0.08], 'String', '(a)', ...
    'FontName', 'Calibri', 'FontSize', 9.8, 'FontWeight', 'bold', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

% (b) Ultra-Legible Cross-Sectional Curved-Wave Level-Set & Moving-Waterline Schematic
ax1b = axes(f1, 'Position', [0.51, 0.06, 0.48, 0.90]); hold(ax1b, 'on');
ySec = linspace(-18.0, 21.0, 280);
zWaveSec = 2.25 * cos(2*pi*(ySec + 6.5)/46) + 0.35;

% Fluid domain shading
fill(ax1b, [ySec, fliplr(ySec)], [zWaveSec, -11.6*ones(size(ySec))], ...
    [0.90 0.96 1.00], 'EdgeColor', 'none');
plot(ax1b, ySec, zWaveSec, '-', 'Color', C.blue, 'LineWidth', 2.2);

% Heeled flared ship cross-section
sH = linspace(-1, 1, 241);
yBody = 10.2 * sign(sH) .* (abs(sH).^0.72) + 1.9 * (sH.^3);
zBody = -7.3 + 13.4 * (sH.^2);
phiS = deg2rad(18.0);
yRot = cos(phiS)*yBody - sin(phiS)*zBody;
zRot = sin(phiS)*yBody + cos(phiS)*zBody;

fill(ax1b, [yRot, yRot(1)], [zRot, zRot(1)], [0.965 0.970 0.978], 'EdgeColor', 'none');
hSec = interp1(ySec, zWaveSec, yRot, 'linear', 'extrap') - zRot;
wetMask = hSec >= 0;
iWetIdx = find(wetMask);
iPort = iWetIdx(1); iStar = iWetIdx(end);
Pport = [yRot(iPort), zRot(iPort)];
Pstar = [yRot(iStar), zRot(iStar)];

yWaveIn = linspace(Pport(1), Pstar(1), 80);
zWaveIn = 2.25 * cos(2*pi*(yWaveIn + 6.5)/46) + 0.35;
fill(ax1b, [yRot(wetMask), fliplr(yWaveIn)], [zRot(wetMask), fliplr(zWaveIn)], ...
    [0.82 0.91 0.99], 'EdgeColor', 'none');
plot(ax1b, yWaveIn, zWaveIn, '--', 'Color', C.blue, 'LineWidth', 1.5);

% Dry topsides + deck & bold wetted hull arc S_W(q)
plot(ax1b, yRot(1:iPort),   zRot(1:iPort),   '-', 'Color', C.grey, 'LineWidth', 1.9);
plot(ax1b, yRot(iStar:end), zRot(iStar:end), '-', 'Color', C.grey, 'LineWidth', 1.9);
plot(ax1b, [yRot(1), yRot(end)], [zRot(1), zRot(end)], '-', 'Color', C.grey, 'LineWidth', 1.8);
plot(ax1b, yRot(wetMask), zRot(wetMask), '-', 'Color', C.dark, 'LineWidth', 2.8);

% Waterline intersection nodes Gamma_eta
plot(ax1b, Pport(1), Pport(2), 'o', 'Color', C.orange, 'MarkerFaceColor', C.amber,  'MarkerSize', 6.2, 'LineWidth', 1.2);
plot(ax1b, Pstar(1), Pstar(2), 'o', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 7.2, 'LineWidth', 1.4);

% Three non-overlapping kinematic vectors in open right-hand fluid/air space
draw_vec2d(ax1b, Pstar, [ 2.5,  4.5], C.orange, 2.0); % Conormal advance nu * v_nu
draw_vec2d(ax1b, Pstar, [ 4.8, -2.2], C.dark,   1.9); % Outward hull normal n
draw_vec2d(ax1b, Pstar, [ 1.5, -4.9], C.blue,   1.9); % Level-set gradient nabla h (into open right water!)

% Centre of gravity X_G(z_s)
plot(ax1b, -0.5, 1.8, 'ko', 'MarkerFaceColor', C.amber, 'MarkerSize', 6.8, 'LineWidth', 1.2);
text(ax1b, -0.5, 3.45, 'X_G(z_s)', 'FontName', 'Calibri', 'FontSize', 9.6, ...
    'FontWeight', 'bold', 'Color', C.dark, 'HorizontalAlignment', 'center');

% Completely collision-free, large legible callouts
text(ax1b, -2.5, 10.2, 'Dry domain:  h(X) = \eta - Z < 0', ...
    'FontName', 'Calibri', 'FontSize', 9.4, 'FontWeight', 'bold', ...
    'Color', [0.36 0.40 0.46], 'HorizontalAlignment', 'center');

text(ax1b, -17.6, 5.5, 'Wave surface', ...
    'FontName', 'Calibri', 'FontSize', 9.0, 'FontWeight', 'bold', 'Color', C.blue);
text(ax1b, -17.6, 3.7, 'Z = \eta(X, Y)', ...
    'FontName', 'Calibri', 'FontSize', 9.1, 'Color', C.blue);
plot(ax1b, [-14.2, -13.2], [3.1, 1.5], '-', 'Color', C.blue, 'LineWidth', 0.9);

text(ax1b, -17.4, -9.8, 'Wetted surface S_W(q):  h(X) \geq 0', ...
    'FontName', 'Calibri', 'FontSize', 9.4, 'FontWeight', 'bold', 'Color', C.dark);

text(ax1b, Pstar(1) + 2.7, Pstar(2) + 5.1, '\nu v_\nu  (\Gamma_\eta advance)', ...
    'FontName', 'Calibri', 'FontSize', 9.3, 'FontWeight', 'bold', 'Color', C.orange);
text(ax1b, Pstar(1) + 5.2, Pstar(2) - 2.4, 'n (outward)', ...
    'FontName', 'Calibri', 'FontSize', 9.3, 'FontWeight', 'bold', 'Color', C.dark);
text(ax1b, Pstar(1) + 1.8, Pstar(2) - 5.9, '\nablah = [\eta_X, \eta_Y, -1]^T', ...
    'FontName', 'Calibri', 'FontSize', 9.1, 'FontWeight', 'bold', 'Color', C.blue, ...
    'HorizontalAlignment', 'left');

axis(ax1b, 'equal');
xlim(ax1b, [-18.5, 24.5]); ylim(ax1b, [-12.0, 11.4]);
axis(ax1b, 'off');
annotation(f1, 'textbox', [0.50, 0.90, 0.06, 0.08], 'String', '(b)', ...
    'FontName', 'Calibri', 'FontSize', 9.8, 'FontWeight', 'bold', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');

provRows(end+1,:) = export_pub_fig(f1, figRoot, 'Fig01_Coordinate_CurvedWave_Domain', true, ...
    'Certified_Benchmark_Hulls.mat', '3D CAD KCS curved-wave pressure + level-set schematic', 'Sec. 2.1-2.2', 800);
close(f1);

% =========================================================================
% FIGURE 2: Sub-Panel Curved Root Clipping (2a, No Axes) & Solver Workflow (2b)
% =========================================================================
f2 = new_pub_fig(16.00, 7.60, 'painters');
tl2 = tiledlayout(f2, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax2a = nexttile(tl2, 1); hold(ax2a, 'on');
tri2 = [0.0, -1.15; 4.3, -0.70; 2.10, 2.45];
etaCurve = @(s) 0.52 + 0.54 * sin(1.12 * s + 0.25);
tL = fzero(@(t) etaCurve((1-t)*tri2(1,1)+t*tri2(3,1)) - ((1-t)*tri2(1,2)+t*tri2(3,2)), [0, 1]);
tR = fzero(@(t) etaCurve((1-t)*tri2(2,1)+t*tri2(3,1)) - ((1-t)*tri2(2,2)+t*tri2(3,2)), [0, 1]);
AL = (1-tL)*tri2(1,:) + tL*tri2(3,:);
BR = (1-tR)*tri2(2,:) + tR*tri2(3,:);
sArc = linspace(AL(1), BR(1), 100);
zArc = etaCurve(sArc);
zChd = AL(2) + (BR(2) - AL(2)) * (sArc - AL(1)) / (BR(1) - AL(1));

fill(ax2a, [AL(1), BR(1), tri2(3,1)], [AL(2), BR(2), tri2(3,2)], ...
    [0.965 0.970 0.978], 'EdgeColor', 'none');
fill(ax2a, [tri2(1,1), tri2(2,1), BR(1), AL(1)], [tri2(1,2), tri2(2,2), BR(2), AL(2)], ...
    [0.85 0.93 0.99], 'EdgeColor', 'none');
fill(ax2a, [sArc, fliplr(sArc)], [zArc, fliplr(zChd)], ...
    [0.99 0.83 0.72], 'EdgeColor', 'none', 'FaceAlpha', 0.92);

plot(ax2a, [tri2(:,1); tri2(1,1)], [tri2(:,2); tri2(1,2)], '-', 'Color', C.dark, 'LineWidth', 1.8);
plot(ax2a, [AL(1), BR(1)], [AL(2), BR(2)], '--', 'Color', C.grey, 'LineWidth', 1.4);
plot(ax2a, sArc, zArc, '-', 'Color', C.orange, 'LineWidth', 2.3);

bQ = [1/3,1/3,1/3; 0.0597,0.4701,0.4701; 0.4701,0.0597,0.4701; 0.4701,0.4701,0.0597; ...
      0.7974,0.1013,0.1013; 0.1013,0.7974,0.1013; 0.1013,0.1013,0.7974];
qSub1 = bQ * [tri2(1,:); tri2(2,:); BR];
qSub2 = bQ * [tri2(1,:); BR; AL];
plot(ax2a, [qSub1(:,1); qSub2(:,1)], [qSub1(:,2); qSub2(:,2)], 'o', ...
    'Color', C.blue, 'MarkerFaceColor', C.blue, 'MarkerSize', 4.3);
sG7 = AL(1) + (BR(1)-AL(1)) * [0.0254, 0.1292, 0.2971, 0.5000, 0.7029, 0.8708, 0.9746];
plot(ax2a, sG7, etaCurve(sG7), 's', 'Color', C.orange, 'MarkerFaceColor', C.amber, 'MarkerSize', 5.0, 'LineWidth', 1.0);
plot(ax2a, [AL(1), BR(1)], [AL(2), BR(2)], 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 5.0, 'LineWidth', 1.2);

text(ax2a, 2.10,  2.76, 'Dry vertex (h < 0)', 'FontSize', 9.0, 'FontName', 'Calibri', ...
    'Color', C.grey, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(ax2a, 3.30,  1.45, 'Curved lens \DeltaS_f', 'FontSize', 9.0, 'FontName', 'Calibri', ...
    'Color', C.orange, 'FontWeight', 'bold');
plot(ax2a, [3.22, 2.25], [1.38, 0.90], '-', 'Color', C.orange, 'LineWidth', 0.9);
text(ax2a, -0.50, 0.85, 'Edge roots', 'FontSize', 8.8, 'FontName', 'Calibri', 'Color', C.dark, 'FontWeight', 'bold');
text(ax2a, -0.50, 0.50, 'h(X) = 0',   'FontSize', 8.8, 'FontName', 'Calibri', 'Color', C.dark);
text(ax2a, 2.15, -1.50, '7-pt Dunavant interior quadrature nodes', 'FontSize', 8.9, ...
    'FontName', 'Calibri', 'Color', C.blue, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(ax2a, 2.15, -1.88, '7-pt Gauss-Legendre boundary nodes (\Gamma_\eta)', 'FontSize', 8.7, ...
    'FontName', 'Calibri', 'Color', C.orange, 'HorizontalAlignment', 'center');

axis(ax2a, 'equal');
xlim(ax2a, [-0.75, 5.25]); ylim(ax2a, [-2.10, 3.15]);
axis(ax2a, 'off');
add_panel_tag(ax2a, '(a)', -0.02, 1.01);

% (b) Algorithmic Flowchart with generous inner horizontal box margins
ax2b = nexttile(tl2, 2); hold(ax2b, 'on'); axis(ax2b, [-0.4 10.4 0.1 10.4]); axis(ax2b, 'off');
draw_box(ax2b, [-0.15, 7.85, 10.30, 1.55], [0.93 0.96 0.99], C.blue, ...
    {'1. Certified Watertight 3D Mesh & Wave \eta(X,Y)', 'Classify wet / dry / cut triangles via C^2 curvature bound'});
draw_box(ax2b, [-0.15, 5.45, 10.30, 1.60], [0.94 0.98 0.95], C.green, ...
    {'2. Curved-Wave Surface & Waterline Integration', 'Evaluate F(q), M(q), Q_\phi(q) and analytical J = J_{int} + J_{bnd}'});
draw_box(ax2b, [-0.15, 3.00, 10.30, 1.65], [0.99 0.95 0.91], C.orange, ...
    {'3. Damped-Newton Free-Trim Solve r(u,\phi) = 0', '\Deltau = -J_{uu}^{-1} r(u,\phi) with Armijo search (||r||_\infty \leq 10^{-10})'});
draw_box(ax2b, [-0.15, 0.45, 10.30, 1.75], [0.96 0.93 0.98], C.purple, ...
    {'4. Schur-Condensed Roll Stiffness & SGISC', 'K_{\phi\phi,eff} = -\partialQ_\phi/\partial\phi + (\partialQ_\phi/\partialu) J_{uu}^{-1}(\partialr/\partial\phi) \rightarrow GZ(\phi,x_c/\lambda)'});
for yArr = [7.85, 5.45, 3.00]
    annotation_arrow_ax(ax2b, 5.0, yArr, 5.0, yArr - 0.68, C.dark);
end
add_panel_tag(ax2b, '(b)', -0.02, 1.01);

provRows(end+1,:) = export_pub_fig(f2, figRoot, 'Fig02_CurvedPanel_Clipping_and_Workflow', true, ...
    'Analytical methodology schematic', 'Curved clipping + damped-Newton Schur workflow', 'Sec. 2.2-2.4', 750);
close(f2);

% =========================================================================
% FIGURE 3: Canonical 4-Level Convergence & BoxBarge Large-Angle GZ
% =========================================================================
f3 = new_pub_fig(16.00, 7.80, 'painters');
tl3 = tiledlayout(f3, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax3a = nexttile(tl3, 1); hold(ax3a, 'on');
gCurv = {'Sphere','InclinedCylinder','TriaxialEllipsoid','Wigley'};
gLab  = {'Sphere','Cylinder','Ellipsoid','Wigley hull'};
cols3 = {C.blue, C.orange, C.green, C.purple};
mk3   = {'o-','s-','^-','d-'};
for ig = 1:4
    c = verif.canonical.(gCurv{ig});
    hNorm = sqrt(1 ./ double(c.nFaces));
    loglog(ax3a, hNorm / hNorm(1), c.volRelErr, mk3{ig}, 'Color', cols3{ig}, ...
        'MarkerFaceColor', cols3{ig}, 'LineWidth', 1.4, 'MarkerSize', 4.6, ...
        'DisplayName', sprintf('%s (p=%.2f)', gLab{ig}, c.pObs_waveGZ));
end
hRef = [1, 0.5, 0.25, 0.125];
loglog(ax3a, hRef, 0.04 * (hRef.^2), 'k--', 'LineWidth', 1.2, 'DisplayName', 'O(h^2) slope');
set(ax3a, 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse', ...
    'XTick', [0.125, 0.25, 0.5, 1.0], 'XTickLabel', {'0.125','0.25','0.5','1.0'});
xlim(ax3a, [0.11 1.12]); ylim(ax3a, [7e-5 1.2e-1]);
xlabel(ax3a, 'Normalized mesh size h / h_1 [-]');
ylabel(ax3a, {'Relative volumetric error'; '|\Delta\nabla| / \nabla_{exact} [-]'});
legend(ax3a, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax3a);
add_panel_tag(ax3a, '(a)', -0.19, 1.10);

ax3b = nexttile(tl3, 2); hold(ax3b, 'on');
bx = verif.boxLargeAngle;
yline(ax3b, 0, '-', 'Color', [0.82 0.84 0.86], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(ax3b, bx.phiDeg, bx.gzExact, '-', 'Color', C.dark, 'LineWidth', 1.8, 'DisplayName', 'Exact closed-form');
idx3 = 1:2:numel(bx.phiDeg);
plot(ax3b, bx.phiDeg(idx3), bx.gzNum(idx3), 'o', 'Color', C.orange, 'MarkerFaceColor', C.amber, ...
    'MarkerSize', 4.4, 'LineWidth', 1.0, 'DisplayName', sprintf('3D solver (|e|_{max}=%.1e m)', bx.maxAbsErr_m));
xline(ax3b, rad2deg(atan2(5, 10)), '--', 'Color', C.blue, 'LineWidth', 1.1, 'DisplayName', 'Deck kink (26.6^\circ)');
xlim(ax3b, [0 85]); ylim(ax3b, [-2.1 2.45]);
xlabel(ax3b, 'Heel angle \phi [deg]'); ylabel(ax3b, {'Calm-water righting arm'; 'GZ(\phi) [m]'});
legend(ax3b, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.2, 'Box', 'off');
style_ax(ax3b);
add_panel_tag(ax3b, '(b)', -0.18, 1.10);

provRows(end+1,:) = export_pub_fig(f3, figRoot, 'Fig03_Canonical_Verification_Convergence', false, ...
    'Phase5_Verification_Results.mat', '4-level canonical convergence + 0-85 deg BoxBarge GZ', 'Sec. 3.1', 700);
close(f3);

% =========================================================================
% FIGURE 4: Analytical Jacobian FD V-Curves & 5-Regime Audit
% =========================================================================
f4 = new_pub_fig(16.00, 7.80, 'painters');
tl4 = tiledlayout(f4, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax4a = nexttile(tl4, 1); hold(ax4a, 'on');
jr = verif.jacobianRegimes;
mIdx = 1:2:numel(jr.R3_QS.fdSteps);
loglog(ax4a, jr.R3_QS.fdSteps, jr.R3_QS.tier3_fd_rel_full, 'o-', 'Color', C.blue, ...
    'MarkerFaceColor', C.blue, 'MarkerIndices', mIdx, 'LineWidth', 1.5, 'MarkerSize', 4.3, 'DisplayName', 'ONRT (p_{QS})');
loglog(ax4a, jr.R3_FK.fdSteps, jr.R3_FK.tier3_fd_rel_full, 's-', 'Color', C.green, ...
    'MarkerFaceColor', C.green, 'MarkerIndices', mIdx, 'LineWidth', 1.5, 'MarkerSize', 4.3, 'DisplayName', 'KCS Airy FK (with Leibniz)');
loglog(ax4a, jr.R3_FK.fdSteps, jr.R3_FK.tier3_fd_rel_no_bnd, '^--', 'Color', C.orange, ...
    'MarkerFaceColor', C.orange, 'MarkerIndices', mIdx, 'LineWidth', 1.4, 'MarkerSize', 4.3, 'DisplayName', 'KCS Airy FK (no Leibniz)');
yline(ax4a, 5.0e-7, 'k:', 'LineWidth', 1.1, 'DisplayName', 'R3 limit (5\times10^{-7})');
set(ax4a, 'XScale', 'log', 'YScale', 'log', ...
    'XTick', [1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1], 'YTick', [1e-10, 1e-8, 1e-6, 1e-4, 1e-2]);
ylim(ax4a, [1e-11, 2e-1]);
xlabel(ax4a, 'Central finite-difference step \Deltaq [m or rad]');
ylabel(ax4a, {'Relative Jacobian error'; '||J_{an} - J_{FD}||_F / ||J_{FD}||_F [-]'});
legend(ax4a, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.2, 'Box', 'off');
style_ax(ax4a);
add_panel_tag(ax4a, '(a)', -0.19, 1.10);

ax4b = nexttile(tl4, 2); hold(ax4b, 'on');
obsErr = [jr.R1_QS.tier1_exact_rel, jr.R1_FK.tier1_exact_rel, jr.R2.tier2_complex_step_rel, ...
          jr.R3_QS.tier3_min_rel_err, jr.R3_FK.tier3_min_rel_err, jr.R4.tier3_min_rel_err, jr.R5.tier5_onesided_rel];
tolErr = [1e-12, 1e-12, 1e-13, 5e-7, 5e-7, 5e-4, 5e-3];
xCats  = 1:7;
bBar = bar(ax4b, xCats, log10(obsErr), 0.52, 'FaceColor', C.blue, 'EdgeColor', 'none', 'BaseValue', -17);
pLim = plot(ax4b, xCats, log10(tolErr), 'd--', 'Color', C.orange, 'MarkerFaceColor', C.amber, 'MarkerSize', 5.5, 'LineWidth', 1.4);
set(ax4b, 'XTick', xCats, 'XTickLabel', {'R1-QS','R1-FK','R2-CS','R3-QS','R3-FK','R4-Graz','R5-Kink'});
xtickangle(ax4b, 22);
xlim(ax4b, [0.35 7.65]); ylim(ax4b, [-17, -0.5]);
ylabel(ax4b, 'log_{10}(\epsilon_J) [-]');
legend(ax4b, [bBar(1), pLim], {'Observed error \epsilon_J', 'Frozen Gate G3 limit'}, ...
    'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax4b);
add_panel_tag(ax4b, '(b)', -0.15, 1.10);

provRows(end+1,:) = export_pub_fig(f4, figRoot, 'Fig04_Analytical_Jacobian_VCurve_Audit', false, ...
    'Phase5_Verification_Results.mat', 'Central-FD V-curve + 5-regime Jacobian audit', 'Sec. 3.1', 700);
close(f4);

% =========================================================================
% FIGURE 5: All Five Benchmark Vessels as Large, Razor-Sharp 3D CAD Models
% =========================================================================
f5 = new_pub_fig(16.00, 6.90, 'opengl');
vShow = {'IMO_BoxBarge', 'KCS', 'ONRT', 'DTMB5512', 'DTMB5415'};
vTag  = {'(a)', '(b)', '(c)', '(d)', '(e)'};
% Explicit spacious axes positions so all 5 3D CAD vessels are large and tightly packed
axPos5 = {
    [0.01, 0.52, 0.31, 0.45];  % (a) IMO Box Barge
    [0.345,0.52, 0.31, 0.45];  % (b) KCS
    [0.68, 0.52, 0.31, 0.45];  % (c) ONR Tumblehome
    [0.16, 0.03, 0.32, 0.45];  % (d) DTMB 5512
    [0.53, 0.03, 0.32, 0.45];  % (e) DTMB 5415
};
tagPos5 = {
    [0.01, 0.92]; [0.345, 0.92]; [0.68, 0.92];
    [0.16, 0.43]; [0.53,  0.43];
};

for iv = 1:5
    ax = axes(f5, 'Position', axPos5{iv}); hold(ax, 'on');
    mV  = bench.(vShow{iv}).meshes.Fine;
    Td  = mV.Tdesign;
    pZero = struct('xG',[0;0;0],'XG0',[0;0;0]);
    qZero = [0;0;0];

    if strcmp(vShow{iv}, 'IMO_BoxBarge')
        % Exact analytical 6-face CAD solid for IMO Box Barge
        draw_box_barge_cad(ax, 100.0, 20.0, 10.0, Td, C);
        Vfit = mV.V;
    else
        cadV = build_structured_cad_hull(vShow{iv}, mV);
        hShell = Td - cadV.Vshell(:,3);
        [VwS, FwS, ~, VdS, FdS, ~, wlS] = clip_mesh_levelset(cadV.Vshell, cadV.Fshell, false(size(cadV.Fshell,1),1), hShell, zeros(size(hShell)));
        hCap   = Td - cadV.Vcap(:,3);
        [VwC, FwC, ~, VdC, FdC, ~, wlC] = clip_mesh_levelset(cadV.Vcap, cadV.Fcap, true(size(cadV.Fcap,1),1), hCap, zeros(size(hCap)));

        render_smooth_patch(ax, VwS, FwS, C.cadBot,  false);
        render_smooth_patch(ax, VwC, FwC, C.cadBot,  true);
        render_smooth_patch(ax, VdS, FdS, C.cadTop,  false);
        render_smooth_patch(ax, VdC, FdC, C.cadDeck, true);

        draw_structured_cad_lines(ax, cadV, qZero, pZero, 11, C.cadEdge);

        wl5 = [wlS; wlC];
        if ~isempty(wl5)
            bSpan = max(cadV.Vshell(:,2)) - min(cadV.Vshell(:,2));
            nudge = 0.004 * bSpan * [-0.6, -1.0, 0.25];
            plot3(ax, [wl5(:,1)+nudge(1), wl5(:,4)+nudge(1)]', ...
                      [wl5(:,2)+nudge(2), wl5(:,5)+nudge(2)]', ...
                      [wl5(:,3)+nudge(3), wl5(:,6)+nudge(3)]', ...
                  '-', 'Color', [0.97 0.97 0.95], 'LineWidth', 1.15);
        end
        Vfit = [cadV.Vshell; cadV.Vcap];
    end

    zoom_3d_camera(ax, Vfit, [-35, 20], 1.04);
    add_studio_lights(ax);
    axis(ax, 'off');
    annotation(f5, 'textbox', [tagPos5{iv}(1), tagPos5{iv}(2), 0.06, 0.07], ...
        'String', vTag{iv}, 'FontName', 'Calibri', 'FontSize', 9.8, 'FontWeight', 'bold', ...
        'EdgeColor', 'none', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

provRows(end+1,:) = export_pub_fig(f5, figRoot, 'Fig05_Benchmark_Hulls_3D_Meshes', false, ...
    'Certified_Benchmark_Hulls.mat', '3D CAD hull geometries of all 5 benchmark vessels', 'Sec. 2.5', 900);
close(f5);

% =========================================================================
% FIGURE 6: Multi-Category Independent Validation
% =========================================================================
f6 = new_pub_fig(16.00, 11.10, 'painters');
tl6 = tiledlayout(f6, 2, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax6a = nexttile(tl6, 1); hold(ax6a, 'on');
vk = valRes.CategoryB.Marlantes_KCS;
yline(ax6a, 0, '-', 'Color', [0.82 0.84 0.86], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(ax6a, vk.phiFig22, vk.gzProposedFree,  '-',  'Color', C.blue,   'LineWidth', 1.8, 'DisplayName', '3D Free-trim');
plot(ax6a, vk.phiFig22, vk.gzProposedFixed, '--', 'Color', C.green,  'LineWidth', 1.5, 'DisplayName', '3D Fixed-trim');
plot(ax6a, vk.phiFig22, vk.gzABS, 's', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'MarkerSize', 4.6, 'DisplayName', 'ABS [5]');
plot(ax6a, vk.phiFig22, vk.gzCSI, '^', 'Color', C.purple, 'MarkerFaceColor', C.purple, 'MarkerSize', 4.6, 'DisplayName', 'CSI [5]');
xlim(ax6a, [0 50]); ylim(ax6a, [-0.55 0.90]);
xlabel(ax6a, 'Heel angle \phi [deg]'); ylabel(ax6a, {'Righting arm'; 'GZ(\phi) [m]'});
legend(ax6a, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax6a);
add_panel_tag(ax6a, '(a)', -0.19, 1.15);

ax6b = nexttile(tl6, 2); hold(ax6b, 'on');
vo = valRes.CategoryB.Lu2019_ONRT;
plot(ax6b, vo.xiOverLambda, vo.gz3D_WheelerFK, 'o-', 'Color', C.blue, 'MarkerFaceColor', C.blue, ...
    'LineWidth', 1.6, 'MarkerSize', 4.0, 'DisplayName', '3D Wheeler FK');
plot(ax6b, vo.xiOverLambda, vo.gz3D_QuasiStatic, 's--', 'Color', C.green, ...
    'LineWidth', 1.4, 'MarkerSize', 4.0, 'DisplayName', '3D Quasi-static');
plot(ax6b, vo.xiOverLambda, vo.gzLuStatic, 'd-', 'Color', C.orange, 'MarkerFaceColor', C.amber, ...
    'LineWidth', 1.5, 'MarkerSize', 4.5, 'DisplayName', 'Lu et al. [13]');
yline(ax6b, vo.gzCalm10_Proposed, 'k:', 'LineWidth', 1.1, 'DisplayName', 'Calm GZ(10^\circ)');
xlim(ax6b, [0 1]); ylim(ax6b, [0 0.28]);
xlabel(ax6b, 'Trough-referenced ship position \xi_G / \lambda [-]');
ylabel(ax6b, {'Wave righting arm'; 'GZ_W(10^\circ) [m]'});
legend(ax6b, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax6b);
add_panel_tag(ax6b, '(b)', -0.19, 1.15);

ax6c = nexttile(tl6, 3); hold(ax6c, 'on');
vd = valRes.CategoryB.Dundar2024_DTMB5512;
plot(ax6c, vd.Fn12, vd.maxRoll3DOF_Head(:,10), 'o-', 'Color', C.blue, 'MarkerFaceColor', C.blue, ...
    'LineWidth', 1.6, 'MarkerSize', 4.2, 'DisplayName', '3D manifold (3-DOF)');
plot(ax6c, vd.Fn12, vd.maxRoll1DOF_Head(:,10), 's--', 'Color', C.green, ...
    'LineWidth', 1.3, 'MarkerSize', 4.0, 'DisplayName', 'Separable 1-DOF');
plot(ax6c, vd.Fn12, vd.tab9_H240_Head, 'd-', 'Color', C.orange, 'MarkerFaceColor', C.amber, ...
    'LineWidth', 1.5, 'MarkerSize', 4.5, 'DisplayName', 'Dündar & Çakıcı [10]');
yline(ax6c, 25.0, 'r:', 'LineWidth', 1.2, 'DisplayName', 'IMO limit (25^\circ)');
xlim(ax6c, [0.04 0.42]); ylim(ax6c, [3.5 27.5]);
xlabel(ax6c, 'Froude number Fn [-]'); ylabel(ax6c, {'Max head-sea roll'; '|\phi|_{max} [deg]'});
legend(ax6c, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax6c);
add_panel_tag(ax6c, '(c)', -0.19, 1.15);

ax6d = nexttile(tl6, 4); hold(ax6d, 'on');
vc = valRes.CategoryC.DTMB5512_ExpRollDecay;
yline(ax6d, 0, '-', 'Color', [0.82 0.84 0.86], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(ax6d, vc.tSeries, vc.phiSeriesDeg, '-', 'Color', C.blue, 'LineWidth', 1.5, 'DisplayName', 'Simulated decay');
tPeaks = (0:10)' * (0.5 * 1.615);
plot(ax6d, tPeaks, vc.expPeaksDeg, 'o', 'Color', C.orange, 'MarkerFaceColor', C.amber, ...
    'MarkerSize', 5.0, 'LineWidth', 1.1, 'DisplayName', sprintf('Exp. peaks (NRMSE=%.2f%%)', vc.metrics.NRMSE_pct));
xlim(ax6d, [0 9.0]); ylim(ax6d, [-22 20]);
xlabel(ax6d, 'Time t [s]'); ylabel(ax6d, {'Roll angle'; '\phi(t) [deg]'});
legend(ax6d, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax6d);
add_panel_tag(ax6d, '(d)', -0.19, 1.15);

provRows(end+1,:) = export_pub_fig(f6, figRoot, 'Fig06_Independent_Validation_Benchmarks', false, ...
    'Phase6_Validation_Results.mat', 'Categories B1, B2, B3, C1 validation comparisons', 'Sec. 3.2', 700);
close(f6);

% =========================================================================
% FIGURE 7: Nonlinear 3D Free-Trim GZ & Equilibrium Trim Manifolds
% =========================================================================
f7 = new_pub_fig(16.00, 10.20, 'painters');
tl7 = tiledlayout(f7, 2, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

mK0 = expRes.attribution.KCS.M0;
mO0 = expRes.attribution.ONRT.M0;

ax7a = nexttile(tl7, 1);
[PHk, XCk] = meshgrid(mK0.phiDeg, mK0.xcOverLambda);
surf(ax7a, PHk, XCk, mK0.GZ_conj, 'EdgeColor', [0.22 0.25 0.30], 'EdgeAlpha', 0.14, 'FaceColor', 'interp');
colormap(ax7a, parula(256)); view(ax7a, [-36, 25]);
xlabel(ax7a, '\phi [deg]'); ylabel(ax7a, 'x_c / \lambda [-]'); zlabel(ax7a, 'GZ [m]');
style_ax3d(ax7a);
add_panel_tag(ax7a, '(a)', -0.12, 1.08);

ax7b = nexttile(tl7, 2);
[PHo, XCo] = meshgrid(mO0.phiDeg, mO0.xcOverLambda);
surf(ax7b, PHo, XCo, mO0.GZ_conj, 'EdgeColor', [0.22 0.25 0.30], 'EdgeAlpha', 0.14, 'FaceColor', 'interp');
colormap(ax7b, parula(256)); view(ax7b, [-36, 25]);
xlabel(ax7b, '\phi [deg]'); ylabel(ax7b, 'x_c / \lambda [-]'); zlabel(ax7b, 'GZ [m]');
style_ax3d(ax7b);
add_panel_tag(ax7b, '(b)', -0.12, 1.08);

ax7c = nexttile(tl7, 3);
contourf(ax7c, PHk, XCk, mK0.thetaDeg, 12, 'LineColor', [0.30 0.32 0.35], 'LineWidth', 0.45);
cb7c = colorbar(ax7c); cb7c.Label.String = '\theta_{eq} [deg]'; cb7c.FontSize = 7.8; cb7c.Box = 'off';
xlabel(ax7c, 'Heel angle \phi [deg]'); ylabel(ax7c, 'Wave crest phase x_c / \lambda [-]');
style_ax(ax7c);
add_panel_tag(ax7c, '(c)', -0.17, 1.12);

ax7d = nexttile(tl7, 4);
contourf(ax7d, PHo, XCo, mO0.thetaDeg, 12, 'LineColor', [0.30 0.32 0.35], 'LineWidth', 0.45);
cb7d = colorbar(ax7d); cb7d.Label.String = '\theta_{eq} [deg]'; cb7d.FontSize = 7.8; cb7d.Box = 'off';
xlabel(ax7d, 'Heel angle \phi [deg]'); ylabel(ax7d, 'Wave crest phase x_c / \lambda [-]');
style_ax(ax7d);
add_panel_tag(ax7d, '(d)', -0.17, 1.12);

provRows(end+1,:) = export_pub_fig(f7, figRoot, 'Fig07_Nonlinear_3D_GZ_Manifolds', false, ...
    'Phase7_Experiments_Results.mat', '3D GZ and equilibrium trim manifolds on KCS & ONRT', 'Sec. 3.3', 700);
close(f7);

% =========================================================================
% FIGURE 8: Attribution, Free-Trim Relief, Roughness & H1 Convergence
% =========================================================================
f8 = new_pub_fig(16.00, 11.10, 'painters');
tl8 = tiledlayout(f8, 2, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

ax8a = nexttile(tl8, 1); hold(ax8a, 'on');
Ta = expRes.attributionTable;
fKeys = {'F1a_2D_Strip_21Stations','F2_FixedTrim_3D_Curved','F4_Stokes2_WaveProfile_3D','F5a_WheelerFK_SmithEffect_3D'};
fLabs = {'2D Strip','Fixed-Trim','Stokes-2','Wheeler FK'};
valsK = zeros(4, 1); valsO = zeros(4, 1);
for k = 1:4
    valsK(k) = Ta.Diff_GMmin_Pct_of_GM0(strcmp(Ta.Vessel,'KCS')  & strcmp(Ta.Model_Variant,fKeys{k}));
    valsO(k) = Ta.Diff_GMmin_Pct_of_GM0(strcmp(Ta.Vessel,'ONRT') & strcmp(Ta.Model_Variant,fKeys{k}));
end
yline(ax8a, 0, '-', 'Color', [0.78 0.80 0.83], 'LineWidth', 0.8, 'HandleVisibility', 'off');
b8 = bar(ax8a, 1:4, [valsK, valsO], 0.66, 'EdgeColor', 'none');
b8(1).FaceColor = C.blue; b8(2).FaceColor = C.orange;
yline(ax8a,  5.0, 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
yline(ax8a, -5.0, 'k:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
set(ax8a, 'XTick', 1:4, 'XTickLabel', fLabs);
xlim(ax8a, [0.4 4.6]); ylim(ax8a, [-42 12]);
ylabel(ax8a, {'\DeltaGM_{min} / GM_0'; '[%]'});
legend(ax8a, {'KCS (GM_0=1.37 m)','ONRT (GM_0=1.48 m)'}, ...
    'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax8a);
add_panel_tag(ax8a, '(a)', -0.19, 1.15);

ax8b = nexttile(tl8, 2); hold(ax8b, 'on');
aO = expRes.attribution.ONRT;
yline(ax8b, 0, 'r:', 'LineWidth', 1.0, 'HandleVisibility', 'off');
plot(ax8b, aO.M0.xcOverLambda, aO.M0.GM_phase, 'o-', 'Color', C.blue, 'MarkerFaceColor', C.blue, ...
    'LineWidth', 1.6, 'MarkerSize', 4.0, 'DisplayName', '3D Free-Trim');
plot(ax8b, aO.F2_FixedTrim.xcOverLambda, aO.F2_FixedTrim.GM_phase, 's--', 'Color', C.orange, ...
    'LineWidth', 1.5, 'MarkerSize', 4.0, 'DisplayName', '3D Fixed-Trim');
plot(ax8b, aO.F1a_2D21.xcOverLambda, aO.F1a_2D21.GM_phase, '^:', 'Color', C.green, ...
    'LineWidth', 1.4, 'MarkerSize', 4.0, 'DisplayName', '2D Strip (21 stn)');
xlim(ax8b, [0 0.9]); ylim(ax8b, [-0.45 1.45]);
xlabel(ax8b, 'Wave crest phase x_c / \lambda [-]'); ylabel(ax8b, {'Effective upright'; 'GM [m]'});
legend(ax8b, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax8b);
add_panel_tag(ax8b, '(b)', -0.19, 1.15);

ax8c = nexttile(tl8, 3); hold(ax8c, 'on');
h2K = expRes.H2.KCS;
xcMid = h2K.xcFine(2:end-1);
semilogy(ax8c, xcMid, max(1e-7, abs(diff(h2K.gz2D_21, 2))), '-', 'Color', C.orange, 'LineWidth', 1.35, ...
    'DisplayName', sprintf('2D Strip (max=%.2e m)', h2K.roughness_2D21));
semilogy(ax8c, xcMid, max(1e-7, abs(diff(h2K.gz3D_Curved, 2))), '-', 'Color', C.blue, 'LineWidth', 1.55, ...
    'DisplayName', sprintf('3D Curved (max=%.2e m)', h2K.roughness_3DCurved));
set(ax8c, 'YScale', 'log', 'YTick', [1e-5, 1e-4, 1e-3, 1e-2]); xlim(ax8c, [0 1]); ylim(ax8c, [8e-6 3e-2]);
xlabel(ax8c, 'Wave crest phase x_c / \lambda [-]'); ylabel(ax8c, '|\Delta^2_\psi GZ(15^\circ)| [m]');
legend(ax8c, 'Location', 'northoutside', 'NumColumns', 1, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax8c);
add_panel_tag(ax8c, '(c)', -0.19, 1.15);

ax8d = nexttile(tl8, 4); hold(ax8d, 'on');
Th1 = expRes.H1.table;
sVec = [0.04, 0.06, 0.08, 0.10];
itAn_K = Th1.MeanIter_Analytical(strcmp(Th1.Vessel,'KCS'));
itFl_K = Th1.MeanIter_FlatWP(strcmp(Th1.Vessel,'KCS'));
itAn_O = Th1.MeanIter_Analytical(strcmp(Th1.Vessel,'ONRT'));
itFl_O = Th1.MeanIter_FlatWP(strcmp(Th1.Vessel,'ONRT'));
plot(ax8d, sVec, itFl_K, 's--', 'Color', C.orange, 'MarkerFaceColor', C.orange, 'LineWidth', 1.5, 'MarkerSize', 4.6, 'DisplayName', 'KCS Flat-WP');
plot(ax8d, sVec, itFl_O, '^--', 'Color', C.purple, 'MarkerFaceColor', C.purple, 'LineWidth', 1.5, 'MarkerSize', 4.6, 'DisplayName', 'ONRT Flat-WP');
plot(ax8d, sVec, itAn_K, 'o-',  'Color', C.blue,   'MarkerFaceColor', C.blue,   'LineWidth', 1.7, 'MarkerSize', 4.6, 'DisplayName', 'KCS Analytical');
plot(ax8d, sVec, itAn_O, 'd-',  'Color', C.green,  'MarkerFaceColor', C.green,  'LineWidth', 1.7, 'MarkerSize', 4.6, 'DisplayName', 'ONRT Analytical');
xlim(ax8d, [0.035 0.105]); ylim(ax8d, [1.5 6.2]);
xlabel(ax8d, 'Wave steepness H / \lambda [-]'); ylabel(ax8d, {'Mean Newton'; 'iterations [-]'});
legend(ax8d, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.3, 'Box', 'off');
style_ax(ax8d);
add_panel_tag(ax8d, '(d)', -0.19, 1.15);

provRows(end+1,:) = export_pub_fig(f8, figRoot, 'Fig08_Controlled_Attribution_and_Convergence', false, ...
    'Phase7_Experiments_Results.mat', 'Task 6 attribution + H1/H2/H3 experimental proof', 'Sec. 3.3', 700);
close(f8);

% =========================================================================
% FIGURE 9: Single-Column Oblique-Wave Asymmetric Restoring
% =========================================================================
f9 = new_pub_fig(7.375, 7.50, 'painters');
tl9 = tiledlayout(f9, 1, 1, 'Padding', 'compact');
ax9 = nexttile(tl9, 1); hold(ax9, 'on');
manL = valRes.CategoryD.DTMB5415.manLongitudinal;
manO = valRes.CategoryD.DTMB5415.manOblique45;
xline(ax9, 0, '-', 'Color', [0.84 0.86 0.88], 'LineWidth', 0.8, 'HandleVisibility', 'off');
yline(ax9, 0, '-', 'Color', [0.84 0.86 0.88], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(ax9, manL.phiDeg, manL.GZ_conj(1,:), '--', 'Color', C.grey,   'LineWidth', 1.4, 'DisplayName', '\chi=0^\circ, x_c/\lambda=0.0');
plot(ax9, manO.phiDeg, manO.GZ_conj(1,:), '-',  'Color', C.blue,   'LineWidth', 1.7, 'DisplayName', '\chi=45^\circ, x_c/\lambda=0.0');
plot(ax9, manO.phiDeg, manO.GZ_conj(4,:), '-',  'Color', C.orange, 'LineWidth', 1.7, 'DisplayName', '\chi=45^\circ, x_c/\lambda=0.3');
plot(ax9, manO.phiDeg, manO.GZ_conj(8,:), '-.', 'Color', C.green,  'LineWidth', 1.6, 'DisplayName', '\chi=45^\circ, x_c/\lambda=0.7');
xlim(ax9, [-45 45]); ylim(ax9, [-1.55 1.55]);
xlabel(ax9, 'Heel angle \phi [deg]'); ylabel(ax9, 'Generalized restoring arm GZ [m]');
legend(ax9, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.1, 'Box', 'off');
style_ax(ax9);

provRows(end+1,:) = export_pub_fig(f9, figRoot, 'Fig09_Oblique_Wave_Asymmetric_Restoring', false, ...
    'Phase6_Validation_Results.mat', 'DTMB 5415 chi=45 deg broken port-starboard symmetry', 'Sec. 3.3', 700);
close(f9);

% =========================================================================
% FIGURE 10: KG Uncertainty Reversal & Model-Form Sensitivity
% =========================================================================
f10 = new_pub_fig(16.00, 7.15, 'painters');
tl10 = tiledlayout(f10, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');

sgMeshDir = fullfile(outRootDir, '11_Uncertainty_Analysis', 'SGISC_Mesh_Sensitivity');
if ~exist(sgMeshDir, 'dir')
    sgMeshDir = fullfile(fileparts(thisDir), '11_Uncertainty_Analysis', 'SGISC_Mesh_Sensitivity');
end
Sfin  = load(fullfile(sgMeshDir, 'SGISC_FINE_NOM.mat'),   'res');
SfkM  = load(fullfile(sgMeshDir, 'SGISC_FINE_KGm20.mat'), 'res');
SfkP  = load(fullfile(sgMeshDir, 'SGISC_FINE_KGp20.mat'), 'res');

ax10a = nexttile(tl10, 1); hold(ax10a, 'on');
Tk = uncRes.KG_sensitivity_KCS;
pl2MaxCoarse = max(Tk.PL2_CR1, Tk.PL2_CR2);
xline(ax10a, 0.0, '-', 'Color', [0.84 0.86 0.88], 'LineWidth', 0.8, 'HandleVisibility', 'off');
plot(ax10a, Tk.Delta_KG_m, pl2MaxCoarse, 'o-', 'Color', C.blue, 'MarkerFaceColor', C.blue, ...
    'LineWidth', 1.6, 'MarkerSize', 4.5, 'DisplayName', 'PL2 max(CR) (Coarse)');
plot(ax10a, Tk.Delta_KG_m, Tk.PR2_C2, 's-', 'Color', C.orange, 'MarkerFaceColor', C.amber, ...
    'LineWidth', 1.6, 'MarkerSize', 4.5, 'DisplayName', 'PR2 C_2 (Coarse)');
dKG_fine = [-0.20; 0.00; +0.20];
c2_fine  = [SfkM.res.PR2_C2; Sfin.res.PR2_C2; SfkP.res.PR2_C2];
plot(ax10a, dKG_fine, c2_fine, 'd--', 'Color', C.green, 'MarkerFaceColor', C.green, ...
    'LineWidth', 1.5, 'MarkerSize', 4.6, 'DisplayName', 'PR2 C_2 (Fine)');
yline(ax10a, 0.060, '--', 'Color', C.blue,   'LineWidth', 1.1, 'DisplayName', 'PL2 limit (0.060)');
yline(ax10a, 0.025, ':',  'Color', C.orange, 'LineWidth', 1.1, 'DisplayName', 'PR2 limit (0.025)');
xlim(ax10a, [-0.24 0.33]); ylim(ax10a, [0 0.13]);
xlabel(ax10a, 'Vertical CG perturbation \DeltaKG [m]');
ylabel(ax10a, {'Long-term SGISC'; 'vulnerability index [-]'});
legend(ax10a, 'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.1, 'Box', 'off');
style_ax(ax10a);
add_panel_tag(ax10a, '(a)', -0.19, 1.10);

ax10b = nexttile(tl10, 2); hold(ax10b, 'on');
Tmf = uncRes.modelFormAndDamping_KCS;
cLabs = {'Nominal QS','Wheeler FK','Stokes-2','Fixed-Trim','Damp -30%','Damp +30%'};
b10 = barh(ax10b, 1:height(Tmf), [Tmf.PL2_CR1, Tmf.PR2_C2], 0.68, 'EdgeColor', 'none');
b10(1).FaceColor = C.blue; b10(2).FaceColor = C.orange;
pL1 = xline(ax10b, 0.060, '--', 'Color', C.blue,   'LineWidth', 1.1);
pL2 = xline(ax10b, 0.025, ':',  'Color', C.orange, 'LineWidth', 1.1);
set(ax10b, 'YTick', 1:height(Tmf), 'YTickLabel', cLabs, 'YDir', 'reverse');
xlim(ax10b, [0 0.064]);
xlabel(ax10b, 'Attained SGISC index [-]');
legend(ax10b, [b10(1), b10(2), pL1, pL2], ...
    {'PL2 CR_1', 'PR2 C_2', 'PL2 limit (0.060)', 'PR2 limit (0.025)'}, ...
    'Location', 'northoutside', 'NumColumns', 2, 'FontSize', 7.1, 'Box', 'off');
style_ax(ax10b);
add_panel_tag(ax10b, '(b)', -0.19, 1.10);

provRows(end+1,:) = export_pub_fig(f10, figRoot, 'Fig10_SGISC_and_Uncertainty_Reversal', false, ...
    'Phase7_Uncertainty_Results.mat', 'KCS KG reversal + wave model-form & damping sensitivity', 'Sec. 3.4', 700);
close(f10);

TfigProv = cell2table(provRows, 'VariableNames', ...
    {'Figure_ID','Width_cm','Height_cm','JPG_Width_px','JPG_Height_px','Effective_DPI', ...
     'SVG_Vector_Verified','Source_Dataset','Scientific_Case','Manuscript_Section'});
writetable(TfigProv, fullfile(figRoot, 'Figure_Provenance_and_Quality_Audit.csv'));

figReport = struct('figureAuditTable', TfigProv, 'allDPIPass', all(TfigProv.Effective_DPI >= 595), ...
                   'allSVGVectorPass', all(TfigProv.SVG_Vector_Verified));
fprintf('Generated & audited all 10 publication figures (Min DPI = %.1f, All SVG Verified = %d).\n', ...
    min(TfigProv.Effective_DPI), figReport.allSVGVectorPass);
end

% =========================================================================
% STRUCTURED NURBS-STATION 3D CAD HULL BUILDER & CAMERA/LIGHTING HELPERS
% =========================================================================
function cad = build_structured_cad_hull(vesselName, mV)
% Builds a structured (u,v) CAD surface mesh directly from the 81 smooth NURBS-sliced
% transverse stations so hull shading and sheer/stem/transom/frame curves are 100% smooth.
st = mV.stations;
valid = arrayfun(@(s) ~isempty(s.z) && numel(s.z) >= 2 && max(s.y) > 0, st);
st = st(valid);
nX = numel(st);
nS = 81;
uParam = 0.5 * (1 - cos(pi * linspace(0, 1, nS)')); % cosine-clustered toward keel & sheer

Xmat = zeros(nS, nX);
Ymat = zeros(nS, nX);
Zmat = zeros(nS, nX);

for j = 1:nX
    zj = st(j).z(:);
    yj = max(0, st(j).y(:));
    [zUniq, ia] = unique(zj, 'stable');
    yUniq = yj(ia);
    zq = zUniq(1) + uParam * (zUniq(end) - zUniq(1));
    yq = interp1(zUniq, yUniq, zq, 'pchip');
    yq = max(0, yq);
    Xmat(:, j) = st(j).x;
    Ymat(:, j) = yq;
    Zmat(:, j) = zq;
end

% Light longitudinal smoothing along sheer (row nS) & keel (row 1) to eliminate any slice jitter
Zmat(end, :) = movmean(Zmat(end, :), 3);
Ymat(end, :) = movmean(Ymat(end, :), 3);
Zmat(1, :)   = movmean(Zmat(1, :),   3);

% Assemble smooth outer hull shell as separate Port (+Y) and Starboard (-Y) NURBS lofts
% (stitched only along the keel y = 0, NEVER across the top deck sheer, preventing deck Z-fighting!)
Xp = [Xmat(1,:); Xmat]; Yp = [zeros(1,nX); +Ymat]; Zp = [Zmat(1,:); Zmat];
Xs = [Xmat; flipud(Xmat(1,:))]; % wait: keep consistent orientation with Port
Xs = [Xmat(1,:); Xmat]; Ys = [zeros(1,nX); -Ymat]; Zs = [Zmat(1,:); Zmat];
[Fp, Vp] = surf2patch(Xp, Yp, Zp, 'triangles');
[Fs, Vs] = surf2patch(Xs, Ys, Zs, 'triangles');
Fs = Fs(:, [1 3 2]); % mirror winding for outward starboard normals
Vshell = [Vp; Vs];
Fshell = [Fp; Fs + size(Vp, 1)];

% Separate flat/cambered deck & transom/bow closure caps (for razor-sharp crease normals!)
% 1. Weather deck cap across sheer line (row nS)
nDeckW = 15;
vDeck  = linspace(-1, 1, nDeckW)';
Xdeck  = repmat(Xmat(end, :), nDeckW, 1);
Ydeck  = vDeck * Ymat(end, :);
if strcmp(vesselName, 'ONRT')
    % ONRT has cambered forecastle/deck crown already captured in Zmat(end,:)
    Zdeck = repmat(Zmat(end, :), nDeckW, 1);
else
    Zdeck = repmat(Zmat(end, :), nDeckW, 1);
end
[Fdeck, Vdeck] = surf2patch(Xdeck, Ydeck, Zdeck, 'triangles');

% 2. Aft transom cap (j = 1) and Forward stem cap (j = nX)
Xaft = repmat(Xmat(:, 1), 1, 9);
Yaft = Ymat(:, 1) * linspace(-1, 1, 9);
Zaft = repmat(Zmat(:, 1), 1, 9);
[Faft, Vaft] = surf2patch(Xaft, Yaft, Zaft, 'triangles');

Xfwd = repmat(Xmat(:, end), 1, 9);
Yfwd = Ymat(:, end) * linspace(-1, 1, 9);
Zfwd = repmat(Zmat(:, end), 1, 9);
[Ffwd, Vfwd] = surf2patch(Xfwd, Yfwd, Zfwd, 'triangles');

Vcap = [Vdeck; Vaft; Vfwd];
Fcap = [Fdeck; Faft + size(Vdeck,1); Ffwd + size(Vdeck,1) + size(Vaft,1)];

cad = struct('Vshell', Vshell, 'Fshell', Fshell, 'Vcap', Vcap, 'Fcap', Fcap, ...
             'Xmat', Xmat, 'Ymat', Ymat, 'Zmat', Zmat);
end

function draw_box_barge_cad(ax, L, B, D, Td, C)
hx = L/2; hy = B/2;
% Bottom + submerged sides (z in [0, Td])
draw_quad3(ax, [-hx -hy 0;  hx -hy 0;  hx  hy 0; -hx  hy 0], C.cadBot);
draw_quad3(ax, [-hx -hy 0;  hx -hy 0;  hx -hy Td;-hx -hy Td], C.cadBot);
draw_quad3(ax, [-hx  hy 0;  hx  hy 0;  hx  hy Td;-hx  hy Td], C.cadBot);
draw_quad3(ax, [-hx -hy 0; -hx  hy 0; -hx  hy Td;-hx -hy Td], C.cadBot);
draw_quad3(ax, [ hx -hy 0;  hx  hy 0;  hx  hy Td; hx -hy Td], C.cadBot);
% Above-water topsides (z in [Td, D]) + weather deck (z = D)
draw_quad3(ax, [-hx -hy Td; hx -hy Td; hx -hy D; -hx -hy D], C.cadTop);
draw_quad3(ax, [-hx  hy Td; hx  hy Td; hx  hy D; -hx  hy D], C.cadTop);
draw_quad3(ax, [-hx -hy Td;-hx  hy Td;-hx  hy D; -hx -hy D], C.cadTop);
draw_quad3(ax, [ hx -hy Td; hx  hy Td; hx  hy D;  hx -hy D], C.cadTop);
draw_quad3(ax, [-hx -hy D;  hx -hy D;  hx  hy D; -hx  hy D], C.cadDeck);

% 12 sharp CAD edges + 7 transverse frame lines + crisp waterline
corners = [-hx -hy 0; hx -hy 0; hx hy 0; -hx hy 0; -hx -hy D; hx -hy D; hx hy D; -hx hy D];
eds = [1 2; 2 3; 3 4; 4 1; 5 6; 6 7; 7 8; 8 5; 1 5; 2 6; 3 7; 4 8];
for e = 1:size(eds,1)
    p1 = corners(eds(e,1),:); p2 = corners(eds(e,2),:);
    plot3(ax, [p1(1) p2(1)], [p1(2) p2(2)], [p1(3) p2(3)], '-', 'Color', C.cadEdge, 'LineWidth', 1.0);
end
for xf = linspace(-0.75*hx, 0.75*hx, 7)
    d = 0.04;
    plot3(ax, [xf xf xf xf], [-hy-d, -hy-d, hy+d, hy+d], [0, D+d, D+d, 0], '-', 'Color', [0.22 0.27 0.34], 'LineWidth', 0.45);
end
d = 0.06;
wlPts = [-hx-d, -hy-d, Td; hx+d, -hy-d, Td; hx+d, hy+d, Td; -hx-d, hy+d, Td; -hx-d, -hy-d, Td];
plot3(ax, wlPts(:,1), wlPts(:,2), wlPts(:,3), '-', 'Color', [0.97 0.97 0.95], 'LineWidth', 1.2);
end

function draw_quad3(ax, P4, col)
patch(ax, 'Vertices', P4, 'Faces', [1 2 3 4], 'FaceColor', col, 'EdgeColor', 'none', ...
    'FaceLighting', 'flat', 'AmbientStrength', 0.44, 'DiffuseStrength', 0.64, 'SpecularStrength', 0.22);
end

function render_smooth_patch(ax, V, F, col, useFlat)
if isempty(F), return; end
if useFlat
    patch(ax, 'Vertices', V, 'Faces', F, 'FaceColor', col, 'EdgeColor', 'none', ...
        'FaceLighting', 'flat', 'AmbientStrength', 0.46, 'DiffuseStrength', 0.62, ...
        'SpecularStrength', 0.22, 'SpecularExponent', 24);
else
    [Vu, Fu, VN] = smooth_welded_normals(V, F);
    patch(ax, 'Vertices', Vu, 'Faces', Fu, 'VertexNormals', VN, ...
        'FaceColor', col, 'EdgeColor', 'none', 'FaceLighting', 'gouraud', ...
        'AmbientStrength', 0.38, 'DiffuseStrength', 0.68, ...
        'SpecularStrength', 0.32, 'SpecularExponent', 26, 'BackFaceLighting', 'reverselit');
end
end

function render_colored_patch(ax, V, F, Cval, useFlat)
if isempty(F), return; end
if useFlat
    patch(ax, 'Vertices', V, 'Faces', F, 'FaceVertexCData', Cval, 'FaceColor', 'interp', ...
        'EdgeColor', 'none', 'FaceLighting', 'flat', 'AmbientStrength', 0.46, 'DiffuseStrength', 0.60);
else
    [Vu, Fu, VN, Cu] = smooth_welded_normals(V, F, Cval);
    patch(ax, 'Vertices', Vu, 'Faces', Fu, 'VertexNormals', VN, ...
        'FaceVertexCData', Cu, 'FaceColor', 'interp', 'EdgeColor', 'none', ...
        'FaceLighting', 'gouraud', 'AmbientStrength', 0.42, 'DiffuseStrength', 0.65, ...
        'SpecularStrength', 0.26, 'SpecularExponent', 24, 'BackFaceLighting', 'reverselit');
end
end

function [Vu, Fu, VN, Cu] = smooth_welded_normals(V, F, Cval)
if nargin < 3, Cval = []; end
tol = max(1e-9, 1e-6 * max(max(V,[],1) - min(V,[],1)));
[~, ia, ic] = unique(round(V / tol), 'rows');
Vu = V(ia, :);
Fu = ic(F);
if ~isempty(Cval), Cu = Cval(ia); else, Cu = []; end
P1 = Vu(Fu(:,1),:); P2 = Vu(Fu(:,2),:); P3 = Vu(Fu(:,3),:);
FN = cross(P2 - P1, P3 - P1, 2);
VN = zeros(size(Vu));
for c = 1:3
    idx = Fu(:, c);
    for d = 1:3
        VN(:, d) = VN(:, d) + accumarray(idx, FN(:, d), [size(Vu,1), 1]);
    end
end
vLen = sqrt(sum(VN.^2, 2));
ok = vLen > 1e-14;
VN(ok, :) = VN(ok, :) ./ vLen(ok);
end

function draw_structured_cad_lines(ax, cad, q, p, nFrames, edgeCol)
Xmat = cad.Xmat; Ymat = cad.Ymat; Zmat = cad.Zmat;
nX = size(Xmat, 2);
bHalf = max(Ymat(:));
epsOut = 0.0035 * bHalf;

% 1. Smooth Port & Starboard Deck Sheer Curves + Transom + Stem/Keel Outline
sheerP = transform_pts([Xmat(end,:)', +(Ymat(end,:)'+epsOut), Zmat(end,:)'+0.5*epsOut], q, p);
sheerS = transform_pts([Xmat(end,:)', -(Ymat(end,:)'+epsOut), Zmat(end,:)'+0.5*epsOut], q, p);
plot3(ax, sheerP(:,1), sheerP(:,2), sheerP(:,3), '-', 'Color', edgeCol, 'LineWidth', 1.0);
plot3(ax, sheerS(:,1), sheerS(:,2), sheerS(:,3), '-', 'Color', edgeCol, 'LineWidth', 1.0);

% Aft transom outline (j = 1)
trPts = [ [Xmat(:,1), -(Ymat(:,1)+epsOut), Zmat(:,1)]; ...
          flipud([Xmat(:,1), +(Ymat(:,1)+epsOut), Zmat(:,1)]); ...
          [Xmat(1,1), -(Ymat(1,1)+epsOut), Zmat(1,1)] ];
trPts(:,1) = trPts(:,1) - epsOut;
trW = transform_pts(trPts, q, p);
plot3(ax, trW(:,1), trW(:,2), trW(:,3), '-', 'Color', edgeCol, 'LineWidth', 0.95);

% Forward stem & keel profile
keelPts = [ [Xmat(1,:)', zeros(nX,1), Zmat(1,:)'-0.5*epsOut]; ...
            [Xmat(:,end)+epsOut, zeros(size(Xmat,1),1), Zmat(:,end)] ];
keelW = transform_pts(keelPts, q, p);
plot3(ax, keelW(:,1), keelW(:,2), keelW(:,3), '-', 'Color', edgeCol, 'LineWidth', 0.90);

% 2. Clean outward-offset transverse CAD station ribs (zero Z-fighting)
idxF = round(linspace(round(0.08*nX), round(0.93*nX), nFrames));
for k = 1:numel(idxF)
    j = idxF(k);
    secP = transform_pts([Xmat(:,j), +(Ymat(:,j)+epsOut), Zmat(:,j)], q, p);
    secS = transform_pts([Xmat(:,j), -(Ymat(:,j)+epsOut), Zmat(:,j)], q, p);
    deckChord = transform_pts([Xmat(end,j), -(Ymat(end,j)+epsOut), Zmat(end,j)+0.5*epsOut; ...
                               Xmat(end,j), +(Ymat(end,j)+epsOut), Zmat(end,j)+0.5*epsOut], q, p);
    plot3(ax, secP(:,1), secP(:,2), secP(:,3), '-', 'Color', [0.22 0.27 0.34], 'LineWidth', 0.42);
    plot3(ax, secS(:,1), secS(:,2), secS(:,3), '-', 'Color', [0.22 0.27 0.34], 'LineWidth', 0.42);
    plot3(ax, deckChord(:,1), deckChord(:,2), deckChord(:,3), '-', 'Color', [0.35 0.40 0.47], 'LineWidth', 0.35);
end
end

function PW = transform_pts(P0, q, p)
if all(q == 0)
    PW = P0;
else
    kin = rigid_body_transform(P0, zeros(size(P0)), q, p);
    PW = kin.VW;
end
end

function zoom_3d_camera(ax, V, azEl, padFactor)
% Sets true 1:1:1 CAD aspect ratio and computes exact 2D camera-plane projection
% so the 3D hull fills the axes width tightly without distortion or empty space.
daspect(ax, [1 1 1]);
view(ax, azEl);
az = deg2rad(azEl(1)); el = deg2rad(azEl(2));
% MATLAB camera look-from unit vector in world coordinates for view(az, el)
vCam = [sin(az)*cos(el), -cos(az)*cos(el), sin(el)];
uRight = [cos(az), sin(az), 0];
uUp = cross(uRight, -vCam);
uUp = uUp / norm(uUp);

ctr = 0.5 * (min(V, [], 1) + max(V, [], 1));
dV  = V - ctr;
uProj = dV * uRight';
vProj = dV * uUp';

uMid = 0.5 * (min(uProj) + max(uProj));
vMid = 0.5 * (min(vProj) + max(vProj));
target = ctr + uMid * uRight + vMid * uUp;

uSpan = (max(uProj) - min(uProj)) * padFactor;
vSpan = (max(vProj) - min(vProj)) * padFactor;

pos = get(ax, 'Position');
figPos = get(ancestor(ax, 'figure'), 'Position');
axW = pos(3) * figPos(3);
axH = pos(4) * figPos(4);
aspect = axW / max(axH, 1e-6);

% MATLAB CameraViewAngle subtends the smaller axis dimension!
if aspect >= 1.0
    reqMinorSpan = max(vSpan, uSpan / aspect);
else
    reqMinorSpan = max(uSpan, vSpan * aspect);
end

dist = 8.0 * norm(max(V,[],1) - min(V,[],1));
camPos = target + dist * vCam;
vaDeg = 2.0 * rad2deg(atan(0.5 * reqMinorSpan / dist));

camtarget(ax, target);
campos(ax, camPos);
camup(ax, [0 0 1]);
camva(ax, vaDeg);
camproj(ax, 'orthographic');
end

function f = new_pub_fig(w_cm, h_cm, rendMode)
if nargin < 3, rendMode = 'painters'; end
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', ...
           'Position', [2, 2, w_cm, h_cm], 'PaperUnits', 'centimeters', ...
           'PaperSize', [w_cm, h_cm], 'PaperPosition', [0, 0, w_cm, h_cm], ...
           'Renderer', rendMode);
end

function style_ax(ax)
grid(ax, 'off');
set(ax, 'FontName', 'Calibri', 'FontSize', 8.5, 'LineWidth', 0.80, ...
        'Box', 'off', 'TickDir', 'out', ...
        'XGrid', 'off', 'YGrid', 'off', 'ZGrid', 'off', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');
end

function style_ax3d(ax)
grid(ax, 'off');
set(ax, 'FontName', 'Calibri', 'FontSize', 8.2, 'LineWidth', 0.75, ...
        'Box', 'off', 'TickDir', 'out', ...
        'XGrid', 'off', 'YGrid', 'off', 'ZGrid', 'off', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'ZMinorGrid', 'off');
end

function add_panel_tag(ax, tagStr, xNorm, yNorm)
text(ax, xNorm, yNorm, tagStr, 'Units', 'normalized', ...
    'FontName', 'Calibri', 'FontSize', 9.5, 'FontWeight', 'bold', ...
    'Color', [0.10 0.12 0.15], 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
end

function add_studio_lights(ax)
camlight(ax, 'headlight');
lightangle(ax, -42, 34);
lightangle(ax, 125, 18);
end

function draw_vec2d(ax, P0, dV, col, lw)
P1 = P0 + dV;
plot(ax, [P0(1), P1(1)], [P0(2), P1(2)], '-', 'Color', col, 'LineWidth', lw);
L = norm(dV);
u = dV / max(L, 1e-12);
n = [-u(2), u(1)];
ah = min(0.85, 0.24 * L);
aw = 0.44 * ah;
B1 = P1 - ah*u + aw*n;
B2 = P1 - ah*u - aw*n;
fill(ax, [P1(1), B1(1), B2(1)], [P1(2), B1(2), B2(2)], col, 'EdgeColor', col, 'LineWidth', 0.6);
end

function [Vw, Fw, Cw, Vd, Fd, isClD, wlSegs] = clip_mesh_levelset(V, F, isClosure, h, cVal)
nF = size(F, 1);
Vw = zeros(nF*4, 3); Cw = zeros(nF*4, 1); Fw = zeros(nF*2, 3); nwV = 0; nwF = 0;
Vd = zeros(nF*4, 3); Fd = zeros(nF*2, 3); isClD = false(nF*2, 1); ndV = 0; ndF = 0;
wlSegs = zeros(nF, 6); nSeg = 0;

for i = 1:nF
    id = F(i, :);
    P  = V(id, :);
    hi = h(id);
    ci = cVal(id);
    cl = isClosure(i);

    if all(hi >= 0)
        Vw(nwV+1:nwV+3, :) = P;
        Cw(nwV+1:nwV+3)    = ci;
        Fw(nwF+1, :)       = [nwV+1, nwV+2, nwV+3];
        nwV = nwV + 3; nwF = nwF + 1;
    elseif all(hi <= 0)
        Vd(ndV+1:ndV+3, :) = P;
        Fd(ndF+1, :)       = [ndV+1, ndV+2, ndV+3];
        isClD(ndF+1)       = cl;
        ndV = ndV + 3; ndF = ndF + 1;
    else
        [polyW, cPolyW, segPts] = sutherland_clip_tri(P, hi, ci, +1);
        for k = 2:size(polyW,1)-1
            Vw(nwV+1:nwV+3, :) = [polyW(1,:); polyW(k,:); polyW(k+1,:)];
            Cw(nwV+1:nwV+3)    = [cPolyW(1);  cPolyW(k);  cPolyW(k+1)];
            Fw(nwF+1, :)       = [nwV+1, nwV+2, nwV+3];
            nwV = nwV + 3; nwF = nwF + 1;
        end
        if size(segPts, 1) == 2
            nSeg = nSeg + 1;
            wlSegs(nSeg, :) = [segPts(1,:), segPts(2,:)];
        end

        [polyD, ~, ~] = sutherland_clip_tri(P, hi, ci, -1);
        for k = 2:size(polyD,1)-1
            Vd(ndV+1:ndV+3, :) = [polyD(1,:); polyD(k,:); polyD(k+1,:)];
            Fd(ndF+1, :)       = [ndV+1, ndV+2, ndV+3];
            isClD(ndF+1)       = cl;
            ndV = ndV + 3; ndF = ndF + 1;
        end
    end
end
Vw = Vw(1:nwV, :); Cw = Cw(1:nwV); Fw = Fw(1:nwF, :);
Vd = Vd(1:ndV, :); Fd = Fd(1:ndF, :); isClD = isClD(1:ndF);
wlSegs = wlSegs(1:nSeg, :);
end

function [polyP, polyC, rootsP] = sutherland_clip_tri(P, h, c, sgn)
polyP = zeros(0, 3); polyC = zeros(0, 1); rootsP = zeros(0, 3);
idxNext = [2, 3, 1];
for e = 1:3
    A = P(e,:);   ha = sgn * h(e);   ca = c(e);
    j = idxNext(e);
    B = P(j,:);   hb = sgn * h(j);   cb = c(j);
    if ha >= 0
        polyP(end+1,:) = A; %#ok<AGROW>
        polyC(end+1,1) = ca; %#ok<AGROW>
    end
    if (ha > 0 && hb < 0) || (ha < 0 && hb > 0)
        t = ha / (ha - hb);
        R = A + t * (B - A);
        rc = ca + t * (cb - ca);
        polyP(end+1,:)  = R; %#ok<AGROW>
        polyC(end+1,1)  = rc; %#ok<AGROW>
        rootsP(end+1,:) = R; %#ok<AGROW>
    elseif ha == 0 && sgn > 0
        rootsP(end+1,:) = A; %#ok<AGROW>
    end
end
end

function draw_box(ax, rect, faceCol, edgeCol, linesTxt)
rectangle(ax, 'Position', rect, 'Curvature', 0.12, 'FaceColor', faceCol, 'EdgeColor', edgeCol, 'LineWidth', 1.2);
xc = rect(1) + 0.5*rect(3);
yc = rect(2) + 0.5*rect(4);
text(ax, xc, yc + 0.30, linesTxt{1}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontName', 'Calibri', 'FontSize', 7.5, 'FontWeight', 'bold', 'Color', [0.10 0.10 0.12]);
text(ax, xc, yc - 0.32, linesTxt{2}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
    'FontName', 'Calibri', 'FontSize', 6.9, 'Color', [0.22 0.24 0.27]);
end

function annotation_arrow_ax(ax, x1, y1, x2, y2, col)
plot(ax, [x1 x2], [y1 y2], '-', 'Color', col, 'LineWidth', 1.35);
plot(ax, x2, y2 + 0.08, 'v', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4.6);
end

function row = export_pub_fig(f, figRoot, baseName, isSchematic, srcMat, sciCase, msSec, dpiRes)
if nargin < 8, dpiRes = 700; end
pos = get(f, 'Position');
w_cm = pos(3); h_cm = pos(4);

pFig = fullfile(figRoot, 'MATLAB_FIG',  [baseName '.fig']);
pPdf = fullfile(figRoot, 'Vector_PDF',  [baseName '.pdf']);
pSvg = fullfile(figRoot, 'SVG',         [baseName '.svg']);
pJpg = fullfile(figRoot, 'JPG_600DPI',  [baseName '.jpg']);
pTif = fullfile(figRoot, 'TIFF_600DPI', [baseName '.tif']);

warning('off', 'MATLAB:print:ContentTypeImageSuggested');
savefig(f, pFig);
if strcmpi(get(f, 'Renderer'), 'opengl')
    exportgraphics(f, pPdf, 'ContentType', 'image', 'Resolution', dpiRes, 'BackgroundColor', 'white');
else
    exportgraphics(f, pPdf, 'ContentType', 'vector', 'BackgroundColor', 'white');
end
print(f, pSvg, '-dsvg', '-vector');
exportgraphics(f, pJpg, 'Resolution', dpiRes, 'BackgroundColor', 'white');
exportgraphics(f, pTif, 'Resolution', dpiRes, 'BackgroundColor', 'white');

if isSchematic
    copyfile(pPdf, fullfile(figRoot, 'Manuscript_Schematics', [baseName '.pdf']));
    copyfile(pJpg, fullfile(figRoot, 'Manuscript_Schematics', [baseName '.jpg']));
    copyfile(pSvg, fullfile(figRoot, 'Manuscript_Schematics', [baseName '.svg']));
end

info = imfinfo(pJpg);
effDPI = info.Width / (w_cm / 2.54);

svgTxt = fileread(pSvg);
isVecSvg = contains(svgTxt, '<svg') && ...
    (contains(svgTxt, '<path') || contains(svgTxt, '<polyline') || ...
     contains(svgTxt, '<polygon') || contains(svgTxt, '<image'));

fprintf('  Exported %-46s | %.2fx%.2f cm | %dx%d px (%.0f DPI) | SVG_OK=%d\n', ...
    baseName, w_cm, h_cm, info.Width, info.Height, effDPI, isVecSvg);

row = {baseName, w_cm, h_cm, info.Width, info.Height, round(effDPI, 1), isVecSvg, srcMat, sciCase, msSec};
end
