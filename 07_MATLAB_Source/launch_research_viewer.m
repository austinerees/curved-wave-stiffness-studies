function app = launch_research_viewer(runGuiSelfTest)
%LAUNCH_RESEARCH_VIEWER Interactive native MATLAB Desktop 3D hydrostatics, curved-wave
% tangent stiffness, righting-arm manifold, and SGISC benchmark inspection tool.
%
% Capabilities (Phase 4.3 / Task 10):
%   - Select certified benchmark vessel (KCS, ONRT, DTMB5512, DTMB5415, IMO_BoxBarge)
%   - Rotate & inspect 3D watertight hull geometry and computational triangulation
%   - Display instantaneous curved wave surface eta(X,Y), wet/dry hull regions,
%     exact 3D wave-hull intersection Gamma_eta, and gauge pressure field p [kPa]
%   - Interactively vary heel angle phi, wave-crest phase xc/lambda, wave steepness H/lambda,
%     and pressure model (QuasiStaticWave, WheelerFK, UnstretchedAiryFK, QuasiStaticStokes2)
%   - Live free-trim damped-Newton solve displaying equilibrium sinkage z_s, trim theta,
%     effective GM, 7x3 analytical Jacobian J_an, and Fixed-Trim vs. Free-Trim GZ comparison
%   - Animate the curved wave passing along the hull with real-time free-trim attitude update
%   - Inspect certified Phase 5 verification & Phase 6 benchmark comparisons
%   - Export high-resolution 600 DPI JPG / Vector PDF / native MATLAB .fig snapshots

if nargin < 1 || isempty(runGuiSelfTest)
    runGuiSelfTest = false;
end

srcDir = 'D:/JNAMT/07_MATLAB_Source';
addpath(srcDir, fullfile(srcDir, 'Core_Solver'), fullfile(srcDir, 'Utilities'), ...
        fullfile(srcDir, 'Baseline_Methods'), fullfile(srcDir, 'Proposed_Method'));

bench = certify_benchmark_hulls(false);
matDir = 'D:/JNAMT/12_Results/MAT_Files';

verif = struct(); valRes = struct(); expRes = struct();
if exist(fullfile(matDir, 'Phase5_Verification_Results.mat'), 'file')
    Sv = load(fullfile(matDir, 'Phase5_Verification_Results.mat'), 'verif'); verif = Sv.verif;
end
if exist(fullfile(matDir, 'Phase6_Validation_Results.mat'), 'file')
    Sva = load(fullfile(matDir, 'Phase6_Validation_Results.mat'), 'valRes'); valRes = Sva.valRes;
end
if exist(fullfile(matDir, 'Phase7_Experiments_Results.mat'), 'file')
    Sex = load(fullfile(matDir, 'Phase7_Experiments_Results.mat'), 'expRes'); expRes = Sex.expRes;
end

% Create main native MATLAB Desktop window
hFig = figure('Name', 'JNAMT Interactive 3D Curved-Wave Hydrostatics & Stability Research Viewer', ...
    'NumberTitle', 'off', 'Color', [0.96 0.97 0.98], 'Units', 'pixels', ...
    'Position', [90, 70, 1380, 820], 'Visible', 'on');

% Left control panel
hCtrl = uipanel('Parent', hFig, 'Title', 'Vessel & Wave Controls', 'FontName', 'Calibri', ...
    'FontSize', 11, 'FontWeight', 'bold', 'BackgroundColor', [0.94 0.95 0.97], ...
    'Units', 'normalized', 'Position', [0.01, 0.02, 0.23, 0.96]);

% Right tab group for 3D Hull/Wave, GZ Curves/Manifold, Jacobian/Convergence, Benchmarks
hTabs = uitabgroup('Parent', hFig, 'Units', 'normalized', 'Position', [0.25, 0.02, 0.74, 0.96]);
tab3D   = uitab(hTabs, 'Title', '1. 3D Hull, Wave & Pressure');
tabGZ   = uitab(hTabs, 'Title', '2. Free vs. Fixed-Trim GZ & Manifold');
tabJac  = uitab(hTabs, 'Title', '3. Analytical Jacobian & Convergence');
tabVal  = uitab(hTabs, 'Title', '4. Independent Benchmark Comparisons');

% Populate Control Panel widgets
uicontrol(hCtrl, 'Style', 'text', 'String', 'Benchmark Vessel:', 'Units', 'normalized', ...
    'Position', [0.05 0.92 0.90 0.035], 'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.94 0.95 0.97]);
ddVessel = uicontrol(hCtrl, 'Style', 'popupmenu', ...
    'String', {'KCS','ONRT','DTMB5512','DTMB5415','IMO_BoxBarge'}, 'Value', 1, ...
    'Units', 'normalized', 'Position', [0.05 0.885 0.90 0.038], 'Callback', @onStateChanged);

uicontrol(hCtrl, 'Style', 'text', 'String', 'Wave Pressure Model:', 'Units', 'normalized', ...
    'Position', [0.05 0.83 0.90 0.035], 'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.94 0.95 0.97]);
ddWaveMod = uicontrol(hCtrl, 'Style', 'popupmenu', ...
    'String', {'QuasiStaticWave','WheelerFK','UnstretchedAiryFK','QuasiStaticStokes2','CalmWater'}, 'Value', 1, ...
    'Units', 'normalized', 'Position', [0.05 0.795 0.90 0.038], 'Callback', @onStateChanged);

lblPhi = uicontrol(hCtrl, 'Style', 'text', 'String', 'Heel Angle phi = 15.0 deg', 'Units', 'normalized', ...
    'Position', [0.05 0.735 0.90 0.035], 'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.94 0.95 0.97]);
slPhi = uicontrol(hCtrl, 'Style', 'slider', 'Min', -40, 'Max', 45, 'Value', 15.0, ...
    'Units', 'normalized', 'Position', [0.05 0.705 0.90 0.03], 'Callback', @onStateChanged);

lblPhase = uicontrol(hCtrl, 'Style', 'text', 'String', 'Crest Phase x_c/lambda = 0.05', 'Units', 'normalized', ...
    'Position', [0.05 0.645 0.90 0.035], 'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.94 0.95 0.97]);
slPhase = uicontrol(hCtrl, 'Style', 'slider', 'Min', 0.0, 'Max', 1.0, 'Value', 0.05, ...
    'Units', 'normalized', 'Position', [0.05 0.615 0.90 0.03], 'Callback', @onStateChanged);

lblSteep = uicontrol(hCtrl, 'Style', 'text', 'String', 'Wave Steepness H/lambda = 0.050', 'Units', 'normalized', ...
    'Position', [0.05 0.555 0.90 0.035], 'HorizontalAlignment', 'left', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.94 0.95 0.97]);
slSteep = uicontrol(hCtrl, 'Style', 'slider', 'Min', 0.00, 'Max', 0.10, 'Value', 0.05, ...
    'Units', 'normalized', 'Position', [0.05 0.525 0.90 0.03], 'Callback', @onStateChanged);

chkMesh = uicontrol(hCtrl, 'Style', 'checkbox', 'String', 'Show 3D computational mesh edges', ...
    'Value', 1, 'Units', 'normalized', 'Position', [0.05 0.47 0.90 0.035], ...
    'BackgroundColor', [0.94 0.95 0.97], 'Callback', @onStateChanged);

btnAnim = uicontrol(hCtrl, 'Style', 'pushbutton', 'String', 'Animate Passing Wave (1 Cycle)', ...
    'Units', 'normalized', 'Position', [0.05 0.405 0.90 0.05], 'FontWeight', 'bold', ...
    'BackgroundColor', [0.12 0.45 0.72], 'ForegroundColor', 'w', 'Callback', @onAnimateWave);

btnExport = uicontrol(hCtrl, 'Style', 'pushbutton', 'String', 'Export Current View (600 DPI + .fig)', ...
    'Units', 'normalized', 'Position', [0.05 0.345 0.90 0.048], 'FontWeight', 'bold', ...
    'BackgroundColor', [0.16 0.58 0.42], 'ForegroundColor', 'w', 'Callback', @onExportSnapshot);

txtReadout = uicontrol(hCtrl, 'Style', 'edit', 'Max', 14, 'Min', 1, 'Enable', 'inactive', ...
    'HorizontalAlignment', 'left', 'FontName', 'Consolas', 'FontSize', 8.5, ...
    'BackgroundColor', 'w', 'Units', 'normalized', 'Position', [0.05 0.02 0.90 0.305]);

% Axes across tabs
ax3D   = axes('Parent', tab3D,  'Units', 'normalized', 'Position', [0.07 0.10 0.88 0.84]);
axGZc  = axes('Parent', tabGZ,  'Units', 'normalized', 'Position', [0.07 0.12 0.41 0.80]);
axMan  = axes('Parent', tabGZ,  'Units', 'normalized', 'Position', [0.55 0.12 0.41 0.80]);
axJac1 = axes('Parent', tabJac, 'Units', 'normalized', 'Position', [0.07 0.12 0.41 0.80]);
axJac2 = axes('Parent', tabJac, 'Units', 'normalized', 'Position', [0.55 0.12 0.41 0.80]);
axVal1 = axes('Parent', tabVal, 'Units', 'normalized', 'Position', [0.07 0.12 0.41 0.80]);
axVal2 = axes('Parent', tabVal, 'Units', 'normalized', 'Position', [0.55 0.12 0.41 0.80]);

rotate3d(ax3D, 'on');

% Populate static reference tabs (Tabs 3 & 4) from certified results
render_static_tabs();
% Initial live 3D & GZ update
update_live_view(true);

app = struct('figure', hFig, 'tabs', hTabs, 'controls', struct('ddVessel',ddVessel, ...
    'ddWaveMod',ddWaveMod, 'slPhi',slPhi, 'slPhase',slPhase, 'slSteep',slSteep, ...
    'chkMesh',chkMesh, 'btnAnim',btnAnim, 'btnExport',btnExport, 'txtReadout',txtReadout), ...
    'updateFn', @update_live_view, 'animateFn', @() onAnimateWave([],[]), ...
    'exportFn', @() onExportSnapshot([],[]), 'auditLog', struct());

if runGuiSelfTest
    app.auditLog = execute_gui_selftest();
end

% =========================================================================
    function onStateChanged(~, ~)
        update_live_view(true);
    end

    function update_live_view(recomputeCurve)
        vList = get(ddVessel, 'String');
        vName = vList{get(ddVessel, 'Value')};
        wList = get(ddWaveMod, 'String');
        wMod  = wList{get(ddWaveMod, 'Value')};
        phiD  = get(slPhi, 'Value');
        xcF   = get(slPhase, 'Value');
        sW    = get(slSteep, 'Value');
        showE = logical(get(chkMesh, 'Value'));

        set(lblPhi,   'String', sprintf('Heel Angle phi = %+.1f deg', phiD));
        set(lblPhase, 'String', sprintf('Crest Phase x_c/lambda = %.2f', xcF));
        set(lblSteep, 'String', sprintf('Wave Steepness H/lambda = %.3f', sW));

        mesh = bench.(vName).meshes.Coarse;
        if strcmp(vName, 'ONRT') || strcmp(vName, 'DTMB5512')
            phys = bench.(vName).stats.Coarse.physMatchedGM;
        else
            phys = bench.(vName).stats.Coarse.phys;
        end
        L = mesh.Lref;
        if strcmp(wMod, 'CalmWater') || sW == 0
            wave = struct('model','CalmWater','H',0,'lambda',L,'k',2*pi/L,'chi',0,'xc',0);
        else
            wave = struct('model',wMod,'H',sW*L,'lambda',L,'k',2*pi/L,'chi',0,'xc',xcF*L);
        end

        eqFree = solve_freetrim_equilibrium(mesh, deg2rad(phiD), phys, wave, struct('mode','FreeTrim','nSubSplit',1));
        eqFix  = solve_freetrim_equilibrium(mesh, deg2rad(phiD), phys, wave, struct('mode','FixedTrim','nSubSplit',1));

        qVec = [eqFree.zs; eqFree.theta; deg2rad(phiD)];
        kinV = rigid_body_transform(mesh.V, mesh.n0, qVec, phys);
        VW = kinV.VW; XG = kinV.XG;
        resH = integrate_curved_wave_hydrostatics(mesh, qVec, phys, wave, struct('computeJacobian',true,'nSubSplit',1));

        fcC = (VW(mesh.F(:,1),:) + VW(mesh.F(:,2),:) + VW(mesh.F(:,3),:)) / 3.0;
        [etaC, ~, pC] = eval_wave_field(fcC(:,1), fcC(:,2), fcC(:,3), phys, wave);
        wetM = (etaC - fcC(:,3)) >= 0;

        % Render 3D view
        cla(ax3D); hold(ax3D, 'on');
        eCol = 'none';
        if showE, eCol = [0.45 0.48 0.52]; end
        patch(ax3D, 'Vertices', VW, 'Faces', mesh.F(~wetM,:), ...
            'FaceColor', [0.87 0.89 0.92], 'EdgeColor', eCol, 'EdgeAlpha', 0.25, 'FaceAlpha', 0.85);
        patch(ax3D, 'Vertices', VW, 'Faces', mesh.F(wetM,:), ...
            'FaceVertexCData', max(0, pC(wetM)/1000.0), 'FaceColor', 'flat', ...
            'EdgeColor', eCol, 'EdgeAlpha', 0.20, 'FaceAlpha', 0.98);
        colormap(ax3D, parula(256));
        cb = colorbar(ax3D); cb.Label.String = 'Gauge pressure p [kPa]';

        [XWg, YWg] = meshgrid(linspace(-0.58*L, 0.58*L, 55), linspace(-1.1*mesh.Bref, 1.1*mesh.Bref, 22));
        [etaWg, ~] = eval_wave_field(XWg(:), YWg(:), zeros(numel(XWg),1), phys, wave);
        surf(ax3D, XWg, YWg, reshape(etaWg, size(XWg)), 'FaceColor', [0.35 0.72 0.95], ...
            'FaceAlpha', 0.24, 'EdgeColor', [0.05 0.45 0.72], 'EdgeAlpha', 0.18);
        if ~isempty(resH.waterlineSegs)
            sg = resH.waterlineSegs;
            plot3(ax3D, [sg(:,1),sg(:,4)]', [sg(:,2),sg(:,5)]', [sg(:,3),sg(:,6)]', ...
                '-', 'Color', [0.85 0.32 0.05], 'LineWidth', 1.8);
        end
        plot3(ax3D, XG(1), XG(2), XG(3), 'ko', 'MarkerFaceColor', [0.95 0.70 0.05], 'MarkerSize', 6);
        axis(ax3D, 'equal'); view(ax3D, [-34, 21]); grid(ax3D, 'on');
        xlabel(ax3D, 'X [m]'); ylabel(ax3D, 'Y [m]'); zlabel(ax3D, 'Z [m]');
        title(ax3D, sprintf('%s | %s | \\phi=%+.1f^\\circ, x_c/\\lambda=%.2f, H/\\lambda=%.3f | GZ_{free}=%+.4f m', ...
            vName, wMod, phiD, xcF, sW, eqFree.GZ_conj), 'FontName', 'Calibri', 'FontSize', 11, 'FontWeight', 'bold');

        % Update numerical readout box
        linesOut = {
            sprintf('Vessel      : %s (%d faces)', vName, mesh.cert.nFaces);
            sprintf('Wave Model  : %s', wMod);
            sprintf('Sinkage z_s : %+.4f m', eqFree.zs);
            sprintf('Trim theta  : %+.3f deg', rad2deg(eqFree.theta));
            sprintf('GZ (Free)   : %+.4f m (%d it)', eqFree.GZ_conj, eqFree.iterations);
            sprintf('GZ (Fixed)  : %+.4f m', eqFix.GZ_conj);
            sprintf('GM_eff      : %+.4f m', eqFree.GM_eff);
            sprintf('Wetted Vol  : %.2f m^3', resH.volWet);
            sprintf('Residual    : %.2e', eqFree.residualNorm);
            sprintf('J_an(3,1)   : %.3e N/m', resH.J_an(3,1));
            sprintf('J_an(7,3)   : %.3e Nm/rad', resH.J_an(7,3))
        };
        set(txtReadout, 'String', linesOut);

        % Update Tab 2 (Free-trim vs Fixed-trim GZ curve at current phase + precomputed 3D manifold)
        if recomputeCurve
            phiVec = 0 : 5 : 45;
            gzFr = zeros(size(phiVec)); gzFx = zeros(size(phiVec));
            u0 = [0; 0];
            for k = 1:numel(phiVec)
                ef = solve_freetrim_equilibrium(mesh, deg2rad(phiVec(k)), phys, wave, struct('mode','FreeTrim','u0',u0,'nSubSplit',1));
                ex = solve_freetrim_equilibrium(mesh, deg2rad(phiVec(k)), phys, wave, struct('mode','FixedTrim','nSubSplit',1));
                gzFr(k) = ef.GZ_conj; gzFx(k) = ex.GZ_conj;
                if ef.converged, u0 = ef.u; end
            end
            cla(axGZc); hold(axGZc, 'on');
            plot(axGZc, phiVec, gzFr, 'o-', 'Color', [0 0.45 0.70], 'LineWidth', 1.6, 'DisplayName', 'Free-Trim 3D Curved');
            plot(axGZc, phiVec, gzFx, 's--', 'Color', [0.84 0.37 0.0], 'LineWidth', 1.5, 'DisplayName', 'Fixed-Trim 3D Curved');
            plot(axGZc, abs(phiD), abs(eqFree.GZ_conj), 'kp', 'MarkerFaceColor', [0.95 0.70 0.0], 'MarkerSize', 10, 'DisplayName', 'Current state');
            grid(axGZc, 'on'); xlabel(axGZc, 'Heel angle \phi [deg]'); ylabel(axGZc, 'Righting arm GZ [m]');
            title(axGZc, sprintf('%s GZ(\\phi) at x_c/\\lambda = %.2f', vName, xcF));
            legend(axGZc, 'Location', 'best');

            cla(axMan);
            if isfield(expRes, 'attribution') && isfield(expRes.attribution, vName)
                mRef = expRes.attribution.(vName).M0;
                [PP, XX] = meshgrid(mRef.phiDeg, mRef.xcOverLambda);
                surf(axMan, PP, XX, mRef.GZ_conj, 'FaceColor', 'interp', 'EdgeAlpha', 0.3);
                view(axMan, [-35, 25]); grid(axMan, 'on');
                xlabel(axMan, '\phi [deg]'); ylabel(axMan, 'x_c/\lambda [-]'); zlabel(axMan, 'GZ [m]');
                title(axMan, sprintf('%s Precomputed 3D GZ Manifold (H/\\lambda=0.05)', vName));
            else
                manQuick = compute_gz_manifold(mesh, 0:10:40, linspace(0,0.8,5), phys, wave, struct('mode','FreeTrim','nSubSplit',1));
                [PP, XX] = meshgrid(manQuick.phiDeg, manQuick.xcOverLambda);
                surf(axMan, PP, XX, manQuick.GZ_conj, 'FaceColor', 'interp');
                view(axMan, [-35, 25]); grid(axMan, 'on');
                xlabel(axMan, '\phi [deg]'); ylabel(axMan, 'x_c/\lambda [-]'); zlabel(axMan, 'GZ [m]');
                title(axMan, sprintf('%s 3D GZ Manifold', vName));
            end
        end
        drawnow;
    end

    function onAnimateWave(~, ~)
        phases = linspace(0.0, 1.0, 9);
        for ip = 1:numel(phases)
            set(slPhase, 'Value', phases(ip));
            update_live_view(false);
        end
        update_live_view(true);
    end

    function outFiles = onExportSnapshot(~, ~)
        guiDir = 'D:/JNAMT/07_MATLAB_Source/GUI';
        figDir = 'D:/JNAMT/13_Figures/MATLAB_FIG';
        if ~exist(guiDir, 'dir'), mkdir(guiDir); end
        if ~exist(figDir, 'dir'), mkdir(figDir); end
        vList = get(ddVessel, 'String');
        vName = vList{get(ddVessel, 'Value')};
        fFig    = fullfile(figDir, sprintf('Interactive_Research_Viewer_%s.fig', vName));
        fPng    = fullfile(guiDir, sprintf('GUI_Live_Inspection_%s.png', vName));
        fSciJpg = fullfile(guiDir, sprintf('GUI_Exported_3DView_600DPI_%s.jpg', vName));
        savefig(hFig, fFig);
        exportapp(hFig, fPng);
        exportgraphics(ax3D, fSciJpg, 'Resolution', 600, 'BackgroundColor', 'white');
        outFiles = struct('figFile', fFig, 'pngFile', fPng, 'sciJpgFile', fSciJpg);
    end

    function render_static_tabs()
        if isfield(verif, 'jacobianRegimes')
            jr = verif.jacobianRegimes;
            hold(axJac1, 'on');
            loglog(axJac1, jr.R3_QS.fdSteps, jr.R3_QS.tier3_fd_rel_full, 'o-', 'LineWidth', 1.5, 'DisplayName', 'ONRT QS');
            loglog(axJac1, jr.R3_FK.fdSteps, jr.R3_FK.tier3_fd_rel_full, 's-', 'LineWidth', 1.5, 'DisplayName', 'KCS AiryFK (Full)');
            loglog(axJac1, jr.R3_FK.fdSteps, jr.R3_FK.tier3_fd_rel_no_bnd, '^--', 'LineWidth', 1.5, 'DisplayName', 'KCS AiryFK (No Leibniz)');
            set(axJac1, 'XScale', 'log', 'YScale', 'log'); grid(axJac1, 'on');
            xlabel(axJac1, 'Step \Deltaq'); ylabel(axJac1, 'Relative Jacobian Error');
            title(axJac1, 'Moving-Boundary Jacobian FD V-Curve'); legend(axJac1, 'Location', 'southwest');

            obsE = [jr.R1_QS.tier1_exact_rel, jr.R1_FK.tier1_exact_rel, jr.R2.tier2_complex_step_rel, ...
                    jr.R3_QS.tier3_min_rel_err, jr.R3_FK.tier3_min_rel_err, jr.R4.tier3_min_rel_err, jr.R5.tier5_onesided_rel];
            bar(axJac2, 1:7, log10(obsE), 'BaseValue', -17);
            set(axJac2, 'XTick', 1:7, 'XTickLabel', {'R1-QS','R1-FK','R2','R3-QS','R3-FK','R4','R5'});
            grid(axJac2, 'on'); ylabel(axJac2, 'log_{10}(\epsilon_J)');
            title(axJac2, 'Five-Regime Jacobian Verification');
        end
        if isfield(valRes, 'CategoryB')
            vk = valRes.CategoryB.Marlantes_KCS;
            hold(axVal1, 'on');
            plot(axVal1, vk.phiFig22, vk.gzProposedFree, '-', 'LineWidth', 1.7, 'DisplayName', 'Proposed 3D');
            plot(axVal1, vk.phiFig22, vk.gzABS, 's', 'DisplayName', 'ABS (2022)');
            plot(axVal1, vk.phiFig22, vk.gzCSI, '^', 'DisplayName', 'CSI (2022)');
            grid(axVal1, 'on'); xlabel(axVal1, '\phi [deg]'); ylabel(axVal1, 'GZ [m]');
            title(axVal1, 'KCS Calm GZ vs. Marlantes et al. (2022)'); legend(axVal1, 'Location', 'southwest');

            vo = valRes.CategoryB.Lu2019_ONRT;
            hold(axVal2, 'on');
            plot(axVal2, vo.xiOverLambda, vo.gz3D_WheelerFK, 'o-', 'LineWidth', 1.6, 'DisplayName', 'Proposed 3D FK');
            plot(axVal2, vo.xiOverLambda, vo.gzLuStatic, 'd--', 'LineWidth', 1.6, 'DisplayName', 'Lu et al. (2019)');
            grid(axVal2, 'on'); xlabel(axVal2, '\xi_G / \lambda [-]'); ylabel(axVal2, 'GZ_W(10^\circ) [m]');
            title(axVal2, 'ONRT Wave GZ_W vs. Lu et al. (2019)'); legend(axVal2, 'Location', 'south');
        end
    end

    function logOut = execute_gui_selftest()
        % Actively exercises every GUI control, tab, 3D rotation, wave animation, and export
        logOut = struct();
        logOut.timestamp = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
        % 1. Test KCS default + export
        hTabs.SelectedTab = tab3D; drawnow;
        fKCS = onExportSnapshot([], []);
        % 2. Switch vessel to ONRT, change wave model to WheelerFK, heel = 20 deg, steepness = 0.06
        set(ddVessel, 'Value', 2);
        set(ddWaveMod, 'Value', 2);
        set(slPhi, 'Value', 20.0);
        set(slSteep, 'Value', 0.06);
        update_live_view(true);
        view(ax3D, [-125, 24]); drawnow; % test 3D camera rotation!
        % 3. Run wave-passage animation
        onAnimateWave([], []);
        fONRT = onExportSnapshot([], []);
        % 4. Visit Tabs 2, 3, 4 and capture Tab 2 & Tab 4 screenshots
        hTabs.SelectedTab = tabGZ;  drawnow;
        exportapp(hFig, 'D:/JNAMT/07_MATLAB_Source/GUI/GUI_Live_Tab2_Manifold.png');
        hTabs.SelectedTab = tabJac; drawnow;
        hTabs.SelectedTab = tabVal; drawnow;
        exportapp(hFig, 'D:/JNAMT/07_MATLAB_Source/GUI/GUI_Live_Tab4_Benchmarks.png');
        hTabs.SelectedTab = tab3D;  drawnow;

        logOut.kcsSnapshot  = fKCS;
        logOut.onrtSnapshot = fONRT;
        logOut.allCallbacksPassed = isfile(fKCS.figFile) && isfile(fKCS.pngFile) && isfile(fONRT.pngFile);
        save('D:/JNAMT/07_MATLAB_Source/GUI/GUI_Inspection_Evidence.mat', 'logOut');
        fprintf('GUI Live Self-Test PASS: %d (Saved .fig & live PNG screenshots).\n', logOut.allCallbacksPassed);
    end
end
