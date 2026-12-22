function fit = fitAOPolarModel(combined, xDeg, yDeg, options)
% Fit the polar cone density model to one subject's combined map
%
% Syntax:
%   fit = fitAOPolarModel(combined, xDeg, yDeg)
%   fit = fitAOPolarModel(..., nStarts = 5)
%   fit = fitAOPolarModel(..., sourceMap = sourceMap)
%
% Description:
%   Reduces the combined map to polar cells (aoPolarCells) and fits
%   aoDensityModel to the cells' median log10 density by nonlinear least
%   squares (lsqnonlin), so each cell counts equally and residuals are
%   proportional differences. The fit is repeated from several starting
%   points and the best is kept.
%
%   Modality offsets: if sourceMap is given, fovea-map and split data
%   are divided by fixed scales (foveaScale, splitScale) before fitting,
%   in proportion to the fraction of each cell's points from that map,
%   so the fit describes density on the confocal scale. The defaults are
%   the across-subject median ratios where the maps overlap on the same
%   cones (summarizeModalityOverlap). Decided 2026-12-22: fixed rather
%   than fitted per subject, because per-subject fitted offsets absorb
%   real differences in profile shape between subjects.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes).
%
% Inputs:
%   combined              - Matrix. Cone density (cones/deg²).
%   xDeg, yDeg            - Matrices. Grid coordinates (deg).
%
% Optional key/value pairs:
%   eccRangeDeg           - 1x2 vector. Passed to aoPolarCells.
%   nEccBins              - Scalar. Passed to aoPolarCells.
%   angleBinDeg           - Scalar. Passed to aoPolarCells.
%   minCount              - Scalar. Passed to aoPolarCells.
%   sourceMap             - Matrix from combineAOMaps. If given, apply
%                           the modality scales. Default [] (none).
%   foveaScale            - Scalar. Fovea/confocal density ratio.
%   splitScale            - Scalar. Split/confocal density ratio.
%   e0Deg                 - Scalar. Fixed value of the power-law scale
%                           e0 (deg); NaN to fit it. Default 0.5:
%                           fitted freely, e0 and k trade off (e0 hit
%                           its bound in 14 of 50 subjects), while with
%                           e0 fixed at the median of the free fits k is
%                           well determined at a median cost of 0.0002
%                           log10 in RMS (decided by the user
%                           2026-12-22).
%   nStarts               - Scalar. Number of starting points.
%   p0                    - 1x13 vector. First starting point.
%
% Outputs:
%   fit                   - Struct with fields p (1x13, see
%                           aoDensityModel), paramNames, rmsLog10
%                           (RMS residual over cells), nCells, cells
%                           (table from aoPolarCells with added
%                           columns fitLogDensity and residual, on the
%                           confocal scale), exitflag.
%
% Examples:
%{
    o = load(fullfile(aoResultsDir("mapSubjects"), '11028_OD.mat'), 'combined', 'xDeg', 'yDeg');
    fit = fitAOPolarModel(o.combined, o.xDeg, o.yDeg);
    disp(fit.p); disp(fit.rmsLog10);
%}

arguments
    combined double
    xDeg double
    yDeg double
    options.eccRangeDeg (1,2) double = [0.2 7]
    options.nEccBins (1,1) double = 30
    options.angleBinDeg (1,1) double = 15
    options.minCount (1,1) double = 5
    options.sourceMap double = []
    options.foveaScale (1,1) double {mustBePositive} = 1.046
    options.splitScale (1,1) double {mustBePositive} = 0.945
    options.e0Deg (1,1) double = 0.5
    options.nStarts (1,1) double {mustBePositive, mustBeInteger} = 6
    options.p0 (1,13) double = ...
        [8000 0.4 5000 0.5 0.8  0.02 0.01 0.07 0.04  0.04 0.01 -0.03 0.09]
end

paramNames = ["a1" "tau1" "a2" "e0" "k" ...
    "alphaCos1" "alphaSin1" "alphaCos2" "alphaCos4" ...
    "betaCos1" "betaSin1" "betaCos2" "betaCos4"];

cells = aoPolarCells(combined, xDeg, yDeg, ...
    eccRangeDeg = options.eccRangeDeg, nEccBins = options.nEccBins, ...
    angleBinDeg = options.angleBinDeg, minCount = options.minCount, ...
    sourceMap = options.sourceMap);
e = cells.eccDeg;
t = cells.angleDeg;
y = cells.logDensity;

% Put fovea and split data on the confocal scale
if ~isempty(options.sourceMap)
    y = y - cells.fracFovea .* log10(options.foveaScale) ...
          - cells.fracSplit .* log10(options.splitScale);
    cells.logDensity = y;
end

lb = [0   0.02 0   0.01 0.05  -0.5*ones(1, 8)];
ub = [1e5 5    1e5 50   5      0.5*ones(1, 8)];
if ~isnan(options.e0Deg)
    lb(4) = options.e0Deg;
    ub(4) = options.e0Deg;
end
resid = @(p) log10(max(aoDensityModel(e, t, p), realmin)) - y;
opt = optimoptions('lsqnonlin', 'Display', 'off', ...
    'MaxFunctionEvaluations', 2e4, 'MaxIterations', 2e3);

rng(1);
best = Inf;
for s = 1:options.nStarts
    p0 = options.p0;
    if s > 1
        p0(1:5) = p0(1:5) .* exp(0.5 * randn(1, 5));
    end
    p0 = min(max(p0, lb), ub);
    [p, rss, ~, flag] = lsqnonlin(resid, p0, lb, ub, opt);
    if rss < best
        best = rss;
        pBest = p;
        flagBest = flag;
    end
end

r = resid(pBest);
cells.fitLogDensity = y + r;
cells.residual = -r;
fit = struct('p', pBest, 'paramNames', paramNames, ...
    'rmsLog10', sqrt(mean(r.^2)), 'nCells', numel(y), ...
    'cells', cells, 'exitflag', flagBest);

end
