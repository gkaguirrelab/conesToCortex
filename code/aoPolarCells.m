function cells = aoPolarCells(combined, xDeg, yDeg, options)
% Reduce a combined density map to median density in polar cells
%
% Syntax:
%   cells = aoPolarCells(combined, xDeg, yDeg)
%   cells = aoPolarCells(..., eccRangeDeg = [0.2 7], nEccBins = 30)
%   cells = aoPolarCells(..., sourceMap = sourceMap)
%
% Description:
%   Bins the grid points of a combined cone density map by log
%   eccentricity and polar angle, and takes the median log10 density in
%   each cell. Cells with fewer than minCount grid points are dropped.
%   This is the polar form of the map used for model fitting: each cell
%   counts equally, so the many grid points in the periphery do not
%   dominate the few near the fovea.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes).
%
% Inputs:
%   combined              - Matrix. Cone density (cones/deg²), NaN where
%                           there is no data.
%   xDeg, yDeg            - Matrices, same size. Grid coordinates (deg),
%                           x positive nasal, y positive superior.
%
% Optional key/value pairs:
%   eccRangeDeg           - 1x2 vector. Eccentricity range (deg).
%   nEccBins              - Scalar. Number of log-spaced eccentricity
%                           bins over eccRangeDeg.
%   angleBinDeg           - Scalar. Width of polar-angle bins (deg).
%   minCount              - Scalar. Minimum grid points per cell.
%   sourceMap             - Matrix, same size as combined, from
%                           combineAOMaps (1 fovea, 2 confocal, 3 split).
%                           If given, cells gains the fraction of each
%                           cell's points from each map.
%
% Outputs:
%   cells                 - Table with one row per cell: eccDeg
%                           (geometric bin centre), angleDeg (bin
%                           centre), logDensity (median log10 density),
%                           count (grid points), eccBin, angleBin,
%                           and if sourceMap is given fracFovea,
%                           fracConfocal and fracSplit.
%
% Examples:
%{
    o = load(fullfile(aoResultsDir("mapSubjects"), '11028_OD.mat'), 'combined', 'xDeg', 'yDeg');
    cells = aoPolarCells(o.combined, o.xDeg, o.yDeg);
    scatter(log10(cells.eccDeg), cells.logDensity, 10, cells.angleDeg);
%}

arguments
    combined double
    xDeg double
    yDeg double
    options.eccRangeDeg (1,2) double = [0.2 7]
    options.nEccBins (1,1) double {mustBePositive, mustBeInteger} = 30
    options.angleBinDeg (1,1) double {mustBePositive} = 15
    options.minCount (1,1) double {mustBeNonnegative} = 5
    options.sourceMap double = []
end

ecc = hypot(xDeg, yDeg);
ang = mod(atan2d(yDeg, xDeg), 360);
logEdges = linspace(log10(options.eccRangeDeg(1)), ...
    log10(options.eccRangeDeg(2)), options.nEccBins + 1);
angEdges = 0:options.angleBinDeg:360;

ok = isfinite(combined) & combined > 0 & ...
    ecc >= options.eccRangeDeg(1) & ecc <= options.eccRangeDeg(2);
eBin = discretize(log10(ecc(ok)), logEdges);
aBin = discretize(ang(ok), angEdges);
v = log10(combined(ok));
g = ~isnan(eBin) & ~isnan(aBin);

[key, ~, id] = unique([eBin(g) aBin(g)], 'rows');
count = accumarray(id, 1);
med = accumarray(id, v(g), [], @median);
keep = count >= options.minCount;
key = key(keep, :);

eccCenters = 10 .^ ((logEdges(1:end-1) + logEdges(2:end)) / 2);
angCenters = angEdges(1:end-1) + options.angleBinDeg / 2;
cells = table(eccCenters(key(:,1))', angCenters(key(:,2))', ...
    med(keep), count(keep), key(:,1), key(:,2), ...
    'VariableNames', {'eccDeg', 'angleDeg', 'logDensity', 'count', ...
    'eccBin', 'angleBin'});

if ~isempty(options.sourceMap)
    src = options.sourceMap(ok);
    src = src(g);
    names = ["fracFovea" "fracConfocal" "fracSplit"];
    for k = 1:3
        frac = accumarray(id, double(src == k), [], @mean);
        cells.(names(k)) = frac(keep);
    end
end

end
