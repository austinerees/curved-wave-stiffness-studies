function out = solve_planar_chord_hydrostatics(mesh, phiGridDeg, xcOverLambdaGrid, phys, waveBase, opts)
%SOLVE_PLANAR_CHORD_HYDROSTATICS Baseline 3D planar straight-chord panel clipping
% paired with conventional flat-waterplane hydrostatic stiffness approximation.
%
% Used in Task 6 controlled discrepancy attribution to isolate:
%   (a) Straight-chord planar waterline approximation vs. curved-wave sub-panel quadrature,
%   (b) Conventional flat-waterplane 2x2 Jacobian vs. exact analytical curved-wave Jacobian.

if nargin < 6, opts = struct(); end
if ~isfield(opts, 'mode'),          opts.mode          = 'FreeTrim';       end
if ~isfield(opts, 'jacobianMode'),  opts.jacobianMode  = 'FlatWaterplane'; end
if ~isfield(opts, 'useCurvedClip'), opts.useCurvedClip = false;            end
if ~isfield(opts, 'nSubSplit'),     opts.nSubSplit     = 1;                end
if ~isfield(opts, 'tol'),           opts.tol           = 1e-10;            end

if isscalar(phiGridDeg) && (isempty(xcOverLambdaGrid) || isscalar(xcOverLambdaGrid))
    wave = waveBase;
    if ~isempty(xcOverLambdaGrid) && isfield(wave, 'lambda') && wave.lambda > 0
        wave.xc = xcOverLambdaGrid * wave.lambda;
    end
    out = solve_freetrim_equilibrium(mesh, deg2rad(phiGridDeg), phys, wave, opts);
else
    out = compute_gz_manifold(mesh, phiGridDeg, xcOverLambdaGrid, phys, waveBase, opts);
end
end
