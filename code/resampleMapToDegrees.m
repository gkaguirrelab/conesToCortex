function [gridMap, xDeg, yDeg] = resampleMapToDegrees(densityMap, center, pixelsPerDeg, eye, options)
% Resample a canvas density map onto a fovea-centered grid in degrees
%
% Syntax:
%   [gridMap, xDeg, yDeg] = resampleMapToDegrees(densityMap, center, ...
%       pixelsPerDeg, eye)
%   ... = resampleMapToDegrees(..., stepDeg = 0.025, maxEccDeg = 12)
%
% Description:
%   Puts a density map from the native montage canvas onto a square grid
%   in visual degrees centered on the fovea, so that maps from different
%   sources and different subjects share one coordinate frame. The map is
%   first averaged in blocks of about stepDeg (ignoring NaN; a block with
%   less than minValidFraction of its pixels valid is NaN) and then
%   linearly interpolated at the grid points.
%
%   Left eyes are mirrored so that all maps are in pseudo-right-eye
%   coordinates. The montages are in fundus view (superior retina at the
%   top of the canvas; for a right eye the optic disc, and so nasal
%   retina, to the right of the fovea; confirmed by the user 2026-12-22).
%   On the output grid:
%       x > 0  nasal retina,     x < 0  temporal retina
%       y > 0  superior retina,  y < 0  inferior retina
%   so that polar angle atan2(y,x) is 0° nasal, 90° superior, 180°
%   temporal and 270° inferior.
%
% Inputs:
%   densityMap            - Matrix. Density on the native canvas, NaN where
%                           there is no estimate.
%   center                - 1x2 vector. Foveal [col row] on the canvas.
%   pixelsPerDeg          - Scalar. Canvas pixels per degree.
%   eye                   - Char or string. 'OD' or 'OS'.
%
% Optional key/value pairs:
%   stepDeg               - Scalar. Grid spacing, degrees.
%   maxEccDeg             - Scalar. The grid spans ±maxEccDeg in x and y.
%   minValidFraction      - Scalar. Minimum fraction of valid pixels for a
%                           block average to be kept.
%
% Outputs:
%   gridMap               - Matrix. Density on the grid. Rows run from
%                           superior (top) to inferior; columns from
%                           temporal (left) to nasal (right).
%   xDeg                  - Row vector. x of each column, degrees.
%   yDeg                  - Column vector. y of each row, degrees
%                           (descending).
%
% Examples:
%{
    maps = loadAOMaps('11028_OD');
    c = findFoveaCenter(maps.confocal, maps.storedCenter.confocal, ...
        maps.pixelsPerDeg);
    [G, x, y] = resampleMapToDegrees(maps.confocal, c, ...
        maps.pixelsPerDeg, maps.eye);
    imagesc(x, y, G); axis image xy; xlabel('nasal (deg)');
    ylabel('superior (deg)');
%}

arguments
    densityMap (:,:) double
    center (1,2) double
    pixelsPerDeg (1,1) double {mustBePositive}
    eye {mustBeMember(eye, {'OD','OS'})}
    options.stepDeg (1,1) double {mustBePositive} = 0.025
    options.maxEccDeg (1,1) double {mustBePositive} = 12
    options.minValidFraction (1,1) double {mustBeBetween(options.minValidFraction,0,1)} = 0.5
end

% Block average on the native canvas
b = max(1, round(options.stepDeg * pixelsPerDeg));
[nRows, nCols] = size(densityMap);
padR = mod(-nRows, b);
padC = mod(-nCols, b);
M = padarray(densityMap, [padR padC], NaN, 'post');
valid = ~isnan(M);
M(~valid) = 0;
sz = size(M) / b;
blockSum = squeeze(sum(sum(reshape(M, b, sz(1), b, sz(2)), 1), 3));
blockN = squeeze(sum(sum(reshape(valid, b, sz(1), b, sz(2)), 1), 3));
blockMean = blockSum ./ blockN;
blockMean(blockN < options.minValidFraction * b^2) = NaN;

% Canvas coordinates of the block centers
blockCol = ((1:sz(2)) - 1) * b + (b + 1) / 2;
blockRow = ((1:sz(1)) - 1) * b + (b + 1) / 2;

% Output grid and the canvas location of each grid point
xDeg = -options.maxEccDeg : options.stepDeg : options.maxEccDeg;
yDeg = flip(xDeg)';
mirror = 1;
if strcmp(eye, 'OS')
    mirror = -1;
end
[X, Y] = meshgrid(xDeg, yDeg);
canvasCol = center(1) + mirror * X * pixelsPerDeg;
canvasRow = center(2) - Y * pixelsPerDeg;

gridMap = interp2(blockCol, blockRow, blockMean, canvasCol, canvasRow, 'linear', NaN);

end
