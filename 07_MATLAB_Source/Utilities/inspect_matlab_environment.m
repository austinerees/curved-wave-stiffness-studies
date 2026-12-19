function inspect_matlab_environment(outFile)
%INSPECT_MATLAB_ENVIRONMENT Probe local MATLAB release, toolboxes, memory, CPU, precision, and graphics export.
if nargin < 1 || isempty(outFile)
    outFile = 'D:\JNAMT\01_Project_Management\MATLAB_Environment_Report.txt';
end

fid = fopen(outFile, 'w');
if fid < 0
    error('Cannot open output report file: %s', outFile);
end
cleanupObj = onCleanup(@() fclose(fid));

fprintf(fid, '====================================================================\n');
fprintf(fid, 'MATLAB ENVIRONMENT INSPECTION REPORT\n');
fprintf(fid, 'Generated (UTC): %s\n', char(datetime('now', 'TimeZone', 'UTC', 'Format', 'yyyy-MM-dd''T''HH:mm:ss''Z''')));
fprintf(fid, '====================================================================\n\n');

fprintf(fid, '1. RELEASE & EXECUTABLE\n');
fprintf(fid, '   MATLAB Version      : %s\n', version);
fprintf(fid, '   Release             : R%s\n', version('-release'));
fprintf(fid, '   MATLAB Root         : %s\n', matlabroot);
fprintf(fid, '   Architecture        : %s\n', computer);
fprintf(fid, '   License Number      : %s\n', license);
fprintf(fid, '   Base License Checkout: %d\n\n', license('test', 'MATLAB'));

fprintf(fid, '2. CPU & PARALLEL CAPABILITIES\n');
fprintf(fid, '   maxNumCompThreads   : %d\n', maxNumCompThreads);
try
    numCores = feature('numcores');
    fprintf(fid, '   Physical Cores      : %d\n', numCores);
catch
end
fprintf(fid, '\n');

fprintf(fid, '3. MEMORY & NUMERICAL PRECISION\n');
try
    [userView, sysView] = memory;
    fprintf(fid, '   Max Possible Array  : %.2f GB\n', userView.MaxPossibleArrayBytes / 1024^3);
    fprintf(fid, '   Mem Available All   : %.2f GB\n', userView.MemAvailableAllArrays / 1024^3);
    fprintf(fid, '   Mem Used MATLAB     : %.2f GB\n', userView.MemUsedMATLAB / 1024^3);
    fprintf(fid, '   Physical RAM Avail  : %.2f GB / %.2f GB\n', ...
        sysView.PhysicalMemory.Available / 1024^3, sysView.PhysicalMemory.Total / 1024^3);
catch ME
    fprintf(fid, '   Memory query warning: %s\n', ME.message);
end
fprintf(fid, '   Double eps(1.0)     : %.16e\n', eps(1.0));
fprintf(fid, '   Single eps(single(1)): %.8e\n', eps(single(1.0)));
fprintf(fid, '   realmax / realmin   : %.6e / %.6e\n\n', realmax, realmin);

fprintf(fid, '4. INSTALLED TOOLBOXES (ver)\n');
v = ver;
for k = 1:numel(v)
    fprintf(fid, '   [%02d] %-48s | Version %-10s | %s\n', ...
        k, v(k).Name, v(k).Version, v(k).Release);
end
fprintf(fid, '\n');

fprintf(fid, '5. GRAPHICS EXPORT VERIFICATION\n');
tmpDir = 'D:\JNAMT\21_Temporary_Working_Files\env_graphics_test';
if ~exist(tmpDir, 'dir')
    mkdir(tmpDir);
end
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 10 7]);
ax = axes(fig);
x = linspace(0, 2*pi, 200);
plot(ax, x, sin(x), 'LineWidth', 1.5);
xlabel(ax, 'x [rad]');
ylabel(ax, 'sin(x) [-]');
title(ax, 'Graphics Export Capability Probe');
grid(ax, 'on');

formats = { ...
    'FIG',        fullfile(tmpDir, 'probe.fig'),  @(f,p) savefig(f, p); ...
    'PNG_600DPI', fullfile(tmpDir, 'probe.png'),  @(f,p) exportgraphics(f, p, 'Resolution', 600); ...
    'JPG_600DPI', fullfile(tmpDir, 'probe.jpg'),  @(f,p) exportgraphics(f, p, 'Resolution', 600); ...
    'TIF_600DPI', fullfile(tmpDir, 'probe.tif'),  @(f,p) exportgraphics(f, p, 'Resolution', 600); ...
    'PDF_Vector', fullfile(tmpDir, 'probe.pdf'),  @(f,p) exportgraphics(f, p, 'ContentType', 'vector'); ...
    'SVG_Vector', fullfile(tmpDir, 'probe.svg'),  @(f,p) print(f, p, '-dsvg', '-vector') ...
};

for i = 1:size(formats, 1)
    lbl = formats{i, 1};
    pth = formats{i, 2};
    fn  = formats{i, 3};
    try
        fn(fig, pth);
        d = dir(pth);
        fprintf(fid, '   %-12s : PASS (%d bytes)\n', lbl, d.bytes);
    catch ME
        fprintf(fid, '   %-12s : FAIL (%s)\n', lbl, ME.message);
    end
end
close(fig);

fprintf(fid, '\nEnvironment probe completed successfully.\n');
fprintf('MATLAB Environment Report written to: %s\n', outFile);
end
