function [center, diagnostics] = findFoveaCenter(densityMap, startCenter, pixelsPerDeg, options)
% Locate the foveal center as the center of the ring of peak cone density
%
% Syntax:
%   center = findFoveaCenter(densityMap, startCenter, pixelsPerDeg)
%   [center, diagnostics] = findFoveaCenter(..., maxRadiusDeg = 1.25)
%
% Description:
%   Fouriest underestimates cone density at the very center of the fovea,
%   where cones are too small to resolve, so a density map shows a ring of
%   high density around a central low-density hole rather than a single
%   peak. The foveal center is taken as the center of that ring.
%
%   The map is smoothed with a Gaussian that ignores NaN pixels. From the
%   current estimate, the smoothed map is sampled along rays every
%   angleStepDeg between minRadiusDeg and maxRadiusDeg, and the radius of
%   the maximum along each ray is found (the ridge). Rays whose maximum
%   lies at either end of the search range, or that have too little data,
%   are discarded; the others are refined to sub-sample precision by a
%   parabola through the maximum. A circle is fit to the ridge points by
%   least squares and its center becomes the new estimate. This repeats
%   until the center moves by less than tolerancePx. If it has not
%   converged after maxIter iterations (it can settle into a small cycle),
%   the mean of the last five estimates is returned and
%   diagnostics.converged is false.
%
%   Fitting the geometry of the ridge, rather than a density-weighted
%   centroid, keeps the estimate from being pulled toward the side of the
%   ring where density is higher.
%
% Inputs:
%   densityMap            - Matrix. Cone density on the montage canvas,
%                           NaN where there is no estimate.
%   startCenter           - 1x2 vector. Starting [col row] estimate, e.g.
%                           the fovea_coords stored by Fouriest.
%   pixelsPerDeg          - Scalar. Canvas pixels per degree.
%
% Optional key/value pairs:
%   minRadiusDeg          - Scalar. Inner end of each ray, degrees.
%   maxRadiusDeg          - Scalar. Outer end of each ray, degrees.
%   angleStepDeg          - Scalar. Spacing of the rays, degrees.
%   smoothDeg             - Scalar. Gaussian sigma for smoothing, degrees.
%   minRays               - Scalar. Fewest usable rays for a circle fit.
%   tolerancePx           - Scalar. Convergence criterion, canvas pixels.
%   maxIter               - Scalar. Maximum number of iterations.
%
% Outputs:
%   center                - 1x2 vector. [col row] of the foveal center on
%                           the canvas.
%   diagnostics           - Struct with fields:
%                             path - [col row] estimate at each iteration
%                             ridgePoints - [col row] of the ridge points
%                                 used in the final fit
%                             ringRadiusDeg - radius of the fit circle
%                             residualDeg - RMS distance of ridge points
%                                 from the circle
%                             nIter, converged
%
% Examples:
%{
    maps = loadAOMaps('11028_OD');
    [c, diag] = findFoveaCenter(maps.confocal, ...
        maps.storedCenter.confocal, maps.pixelsPerDeg);
    fprintf('Center [col row] = [%.1f %.1f], ring radius %.2f deg\n', ...
        c, diag.ringRadiusDeg);
%}

arguments
    densityMap (:,:) double
    startCenter (1,2) double
    pixelsPerDeg (1,1) double {mustBePositive}
    options.minRadiusDeg (1,1) double {mustBeNonnegative} = 0.15
    options.maxRadiusDeg (1,1) double {mustBePositive} = 1.25
    options.angleStepDeg (1,1) double {mustBePositive} = 5
    options.smoothDeg (1,1) double {mustBeNonnegative} = 0.05
    options.minRays (1,1) double {mustBeInteger, mustBePositive} = 12
    options.tolerancePx (1,1) double {mustBePositive} = 0.5
    options.maxIter (1,1) double {mustBeInteger, mustBePositive} = 30
end

% Crop a window large enough for the estimate to wander
maxRadiusPx = options.maxRadiusDeg * pixelsPerDeg;
halfWin = ceil(1.6 * maxRadiusPx);
[nRows, nCols] = size(densityMap);
c0 = round(startCenter);
rowIdx = max(1, c0(2)-halfWin) : min(nRows, c0(2)+halfWin);
colIdx = max(1, c0(1)-halfWin) : min(nCols, c0(1)+halfWin);
M = densityMap(rowIdx, colIdx);

% NaN-aware Gaussian smoothing (normalized convolution)
if options.smoothDeg > 0
    sigma = options.smoothDeg * pixelsPerDeg;
    valid = ~isnan(M);
    M0 = M; M0(~valid) = 0;
    M = imgaussfilt(M0, sigma) ./ imgaussfilt(double(valid), sigma);
    M(~valid) = NaN;
end

% Ray geometry, in canvas pixels
angles = deg2rad(0 : options.angleStepDeg : 360 - options.angleStepDeg);
radii = (options.minRadiusDeg : 0.01 : options.maxRadiusDeg) * pixelsPerDeg;
[Rad, Ang] = meshgrid(radii, angles);

center = startCenter;
path = center;
converged = false;
for iter = 1:options.maxIter
    rays = interp2(colIdx, rowIdx, M, center(1) + Rad.*cos(Ang), ...
        center(2) + Rad.*sin(Ang), 'linear', NaN);
    [~, iMax] = max(rays, [], 2);
    usable = sum(~isnan(rays), 2) >= 0.8 * numel(radii) & ...
        iMax > 1 & iMax < numel(radii);
    if nnz(usable) < options.minRays
        error('findFoveaCenter:tooFewRays', ...
            'Only %d usable rays around [%g %g]', nnz(usable), center(1), center(2));
    end
    % Refine each peak to sub-sample precision with a parabola through the
    % maximum and its neighbors
    idx = find(usable);
    r = zeros(numel(idx), 1);
    for kk = 1:numel(idx)
        i0 = iMax(idx(kk));
        y3 = rays(idx(kk), i0-1:i0+1);
        denom = y3(1) - 2*y3(2) + y3(3);
        delta = 0;
        if all(~isnan(y3)) && denom < 0
            delta = 0.5 * (y3(1) - y3(3)) / denom;
        end
        r(kk) = interp1(1:numel(radii), radii, i0 + delta);
    end
    a = angles(usable)';
    px = center(1) + r.*cos(a);
    py = center(2) + r.*sin(a);
    [newCenter, ringRadius] = fitCircle(px, py);
    path(end+1,:) = newCenter; %#ok<AGROW>
    step = hypot(newCenter(1)-center(1), newCenter(2)-center(2));
    center = newCenter;
    if step < options.tolerancePx
        converged = true;
        break
    end
end

% If the estimate settles into a small cycle rather than converging, use
% the mean of the last few estimates
if ~converged
    center = mean(path(max(1, end-4):end, :), 1);
end

residual = sqrt(mean((hypot(px-center(1), py-center(2)) - ringRadius).^2));
diagnostics = struct('path', path, 'ridgePoints', [px py], ...
    'ringRadiusDeg', ringRadius / pixelsPerDeg, ...
    'residualDeg', residual / pixelsPerDeg, ...
    'nIter', iter, 'converged', converged);

end


%% Local functions

function [c, r] = fitCircle(x, y)
% Algebraic (Kasa) least-squares circle fit
A = [x, y, ones(size(x))];
b = x.^2 + y.^2;
p = A \ b;
c = [p(1)/2, p(2)/2];
r = sqrt(p(3) + c(1)^2 + c(2)^2);
end
