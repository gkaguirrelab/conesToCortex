function [cleanMap, info] = cleanDensityMap(gridMap, xDeg, yDeg, options)
% Remove outliers and the unreliable foveal center from a gridded density map
%
% Syntax:
%   cleanMap = cleanDensityMap(gridMap, xDeg, yDeg)
%   [cleanMap, info] = cleanDensityMap(..., outlierFactor = 2.5, maskCenter = true)
%
% Description:
%   Up to seven cleaning steps are applied to a fovea-centered density map (the
%   output of resampleMapToDegrees):
%
%   0. Edges. Values within edgeErodeDeg of the edge of the region with data
%      are set to NaN, as Fouriest estimates are unreliable where the
%      analysis window runs off the montage.
%
%   1. Outliers. The median density is found in rings of width ringWidthDeg
%      around the fovea. A value more than outlierFactor times its ring's
%      median, or less than the median divided by outlierFactor, is set to
%      NaN.
%
%   2. Local outliers. The map is divided by its ring medians (removing the
%      fall of density with eccentricity without assuming its form), and
%      each value is compared with the median of this ratio over the
%      valid points within localRadiusDeg of it. A value more than
%      localFactor above or below that local median is set to NaN. This
%      catches spikes and bumps that are small against the whole ring but
%      stand out from their neighbors, e.g. at the ends of montage arms.
%      It applies beyond localMinEccDeg, and only where at least
%      localMinValidFraction of the neighborhood has data.
%
%   2b. Islands. After steps 0-2, connected regions of data smaller than
%      minIslandAreaDeg2 are set to NaN. Small patches cut off from the
%      rest of the montage (often at the far ends of the arms) tend to
%      hold spuriously high values, and a local median cannot flag them
%      because their neighborhood is themselves.
%
%   3. Foveal center. Fouriest underestimates density where cones are too
%      small to resolve, so along each direction from the fovea the density
%      rises to a peak and then falls. Values closer to the fovea than that
%      peak are unreliable. If maskCenter is true, the map is sampled along
%      rays every angleStepDeg, each ray's profile is smoothed, and the
%      eccentricity of its maximum between ridgeMinEccDeg and
%      ridgeMaxEccDeg is found. A ray whose maximum is at either end of
%      its data has no ridge; its value is filled from neighboring rays.
%      The ridge eccentricities are smoothed across angle (circular moving
%      median) and every value inside the ridge is set to NaN. If no ray
%      has a ridge (density keeps rising inward, as in fovea maps that
%      level off at the centre instead of dipping), values inside
%      ridgeMinEccDeg are set to NaN instead and info.ridgeFallback is
%      true.
%
%   4. Inward leaks (off by default; used for the foveal map). Inside the
%      ridge density is underestimated, and the angular smoothing of the
%      ridge can let such values through on a ray whose own peak is
%      farther out. The map is binned by direction (sectorDeg) and
%      eccentricity (0.05°); a value below outwardFactor times the
%      largest bin median farther out in its sector is set to NaN. If
%      outwardReference is given (another map on the same grid, e.g. the
%      cleaned confocal map), its bin medians count as well, so a value
%      is also dropped when it is well below what another source reads
%      farther out in the same direction.
%
%   5. Fragments (off by default; used for the foveal map). After all
%      other steps, connected regions of data smaller than
%      minFragmentAreaDeg2 are set to NaN.
%
%   Polar angle follows the grid convention: 0° nasal, 90° superior,
%   180° temporal, 270° inferior (pseudo right eye).
%
% Inputs:
%   gridMap               - Matrix. Density on the fovea-centered grid.
%   xDeg                  - Row vector. Grid x, degrees (nasal positive).
%   yDeg                  - Column vector. Grid y, degrees (superior
%                           positive).
%
% Optional key/value pairs:
%   edgeErodeDeg          - Scalar. Width trimmed from the edges of the
%                           region with data, degrees. 0 disables.
%   outlierFactor        - Scalar > 1. Ratio to the ring median beyond
%                           which a value is an outlier. Inf disables.
%   ringWidthDeg          - Scalar. Ring width for the median, degrees.
%   outlierMinEccDeg      - Scalar. Outlier filtering applies beyond this
%                           eccentricity only, since density changes too
%                           steeply near the fovea for a ring median.
%   localFactor           - Scalar > 1. Ratio to the local median beyond
%                           which a value is a local outlier. Inf disables.
%   localRadiusDeg        - Scalar. Radius of the neighborhood, degrees.
%   localMinEccDeg        - Scalar. Local filtering applies beyond this
%                           eccentricity only.
%   localMinValidFraction - Scalar. Fraction of the neighborhood that must
%                           have data for the local test to apply.
%   minIslandAreaDeg2     - Scalar. Smallest connected region of data kept,
%                           deg². 0 disables.
%   outwardFactor         - Scalar in (0,1]. Step 4 threshold. 0 disables.
%   sectorDeg             - Scalar. Sector width for step 4, degrees.
%   outwardReference      - Matrix on the grid, or [] (default). Another
%                           map whose values farther out also count in
%                           step 4.
%   minFragmentAreaDeg2   - Scalar. Step 5 threshold, deg². 0 disables.
%   maskCenter            - Logical. Mask values inside the density ridge.
%   ridgeMinEccDeg        - Scalar. Search for the ridge beyond this
%                           eccentricity (the very center is noisy).
%   ridgeMaxEccDeg        - Scalar. Search for the ridge out to this
%                           eccentricity.
%   angleStepDeg          - Scalar. Spacing of the rays, degrees.
%   profileSmoothDeg      - Scalar. Width of the moving mean applied along
%                           each ray before finding its maximum, degrees.
%   ridgeSmoothAngleDeg   - Scalar. Width of the circular moving median of
%                           ridge eccentricity across angle, degrees.
%
% Outputs:
%   cleanMap              - Matrix. The cleaned map.
%   info                  - Struct: nEdge, nOutliers, nLocal, nIsland,
%                           nLeak, nFragment (and the matching masks),
%                           ridgeAngleDeg, ridgeEccDeg (after filling and
%                           smoothing), ridgeFallback (true if no ray
%                           had a ridge), and the logical masks edgeMask,
%                           outlierMask, localMask, islandMask and
%                           centerMask.
%
% Examples:
%{
    maps = loadAOMaps('11028_OD');
    c = findFoveaCenter(maps.confocal, maps.storedCenter.confocal, ...
        maps.pixelsPerDeg);
    [G, x, y] = resampleMapToDegrees(maps.confocal, c, ...
        maps.pixelsPerDeg, maps.eye);
    [Gc, info] = cleanDensityMap(G, x, y);
    polarplot(deg2rad(info.ridgeAngleDeg), info.ridgeEccDeg);
%}

arguments
    gridMap (:,:) double
    xDeg (1,:) double
    yDeg (:,1) double
    options.edgeErodeDeg (1,1) double {mustBeNonnegative} = 0.1
    options.outlierFactor (1,1) double {mustBeGreaterThan(options.outlierFactor,1)} = 2.5
    options.ringWidthDeg (1,1) double {mustBePositive} = 0.1
    options.outlierMinEccDeg (1,1) double {mustBeNonnegative} = 1
    options.localFactor (1,1) double {mustBeGreaterThan(options.localFactor,1)} = 1.25
    options.localRadiusDeg (1,1) double {mustBePositive} = 0.5
    options.localMinEccDeg (1,1) double {mustBeNonnegative} = 1
    options.localMinValidFraction (1,1) double {mustBeBetween(options.localMinValidFraction,0,1)} = 0.25
    options.minIslandAreaDeg2 (1,1) double {mustBeNonnegative} = 1
    options.outwardFactor (1,1) double {mustBeBetween(options.outwardFactor,0,1)} = 0
    options.sectorDeg (1,1) double {mustBePositive} = 10
    options.outwardReference double = []
    options.minFragmentAreaDeg2 (1,1) double {mustBeNonnegative} = 0
    options.maskCenter (1,1) logical = true
    options.ridgeMinEccDeg (1,1) double {mustBeNonnegative} = 0.2
    options.ridgeMaxEccDeg (1,1) double {mustBePositive} = 1.5
    options.angleStepDeg (1,1) double {mustBePositive} = 2
    options.profileSmoothDeg (1,1) double {mustBeNonnegative} = 0.1
    options.ridgeSmoothAngleDeg (1,1) double {mustBeNonnegative} = 20
end

[X, Y] = meshgrid(xDeg, yDeg);
ecc = hypot(X, Y);
stepDeg = abs(xDeg(2) - xDeg(1));
cleanMap = gridMap;

% 0. Trim the edges of the region with data
edgeMask = false(size(gridMap));
nErode = round(options.edgeErodeDeg / stepDeg);
if nErode > 0
    valid = ~isnan(gridMap);
    edgeMask = valid & ~imerode(valid, strel('disk', nErode, 0));
    cleanMap(edgeMask) = NaN;
end

% 1. Outliers relative to the ring median
outlierMask = false(size(gridMap));
if isfinite(options.outlierFactor)
    ringIdx = floor(ecc / options.ringWidthDeg) + 1;
    valid = ~isnan(cleanMap);
    ringMedian = accumarray(ringIdx(valid), cleanMap(valid), ...
        [max(ringIdx(:)) 1], @median, NaN);
    ref = ringMedian(ringIdx);
    outlierMask = valid & ecc >= options.outlierMinEccDeg & ...
        (cleanMap > options.outlierFactor * ref | ...
        cleanMap < ref / options.outlierFactor);
    cleanMap(outlierMask) = NaN;
end

% 2. Local outliers, relative to the local median of the detrended map
localMask = false(size(gridMap));
if isfinite(options.localFactor)
    ringIdx = floor(ecc / options.ringWidthDeg) + 1;
    valid = ~isnan(cleanMap);
    ringMedian = accumarray(ringIdx(valid), cleanMap(valid), ...
        [max(ringIdx(:)) 1], @median, NaN);
    logRatio = log(cleanMap ./ ringMedian(ringIdx));
    rPx = round(options.localRadiusDeg / stepDeg);
    [localMed, fracValid] = localMedian(logRatio, rPx, ...
        valid & ecc >= options.localMinEccDeg);
    localMask = valid & ecc >= options.localMinEccDeg & ...
        fracValid >= options.localMinValidFraction & ...
        abs(logRatio - localMed) > log(options.localFactor);
    cleanMap(localMask) = NaN;
end

% 2b. Remove small disconnected islands of data
islandMask = false(size(gridMap));
minPx = round(options.minIslandAreaDeg2 / stepDeg^2);
if minPx > 0
    valid = ~isnan(cleanMap);
    islandMask = valid & ~bwareaopen(valid, minPx, 8);
    cleanMap(islandMask) = NaN;
end

% 3. Mask inside the ridge of peak density
centerMask = false(size(gridMap));
ridgeAngleDeg = 0 : options.angleStepDeg : 360 - options.angleStepDeg;
ridgeEccDeg = nan(size(ridgeAngleDeg));
ridgeFallback = false;
if options.maskCenter
    rayEcc = 0 : stepDeg/2 : options.ridgeMaxEccDeg;
    [E, A] = meshgrid(rayEcc, deg2rad(ridgeAngleDeg));
    % Interpolate on the grid; interp2 needs ascending y
    rays = interp2(xDeg, flip(yDeg), flipud(cleanMap), ...
        E.*cos(A), E.*sin(A), 'linear', NaN);
    smoothN = max(1, round(options.profileSmoothDeg / (stepDeg/2)));
    rays = movmean(rays, smoothN, 2, 'omitnan');
    % Find each ray's maximum beyond ridgeMinEccDeg. A maximum at the first
    % searched point or at the last point with data is not a ridge (the
    % ray may leave the map before the peak); such rays are left NaN and
    % filled from their neighbors below.
    searchIdx = find(rayEcc >= options.ridgeMinEccDeg);
    for aa = 1:numel(ridgeAngleDeg)
        prof = rays(aa, searchIdx);
        lastValid = find(~isnan(prof), 1, 'last');
        if isempty(lastValid) || nnz(~isnan(prof)) < 3
            continue
        end
        [~, iMax] = max(prof);
        if iMax > 1 && iMax < lastValid
            ridgeEccDeg(aa) = rayEcc(searchIdx(iMax));
        end
    end
    % Smooth across angle with wrap-around
    nA = numel(ridgeAngleDeg);
    win = max(1, round(options.ridgeSmoothAngleDeg / options.angleStepDeg));
    wrapped = movmedian([ridgeEccDeg ridgeEccDeg ridgeEccDeg], win, 'omitnan');
    ridgeSmooth = wrapped(nA+1 : 2*nA);
    ridgeSmooth = fillmissing([ridgeSmooth ridgeSmooth ridgeSmooth], 'linear');
    ridgeSmooth = ridgeSmooth(nA+1 : 2*nA);
    ridgeEccDeg = ridgeSmooth;
    % No ridge on any ray: fall back to the start of the search
    if all(isnan(ridgeEccDeg))
        ridgeEccDeg(:) = options.ridgeMinEccDeg;
        ridgeFallback = true;
    end
    % Ridge eccentricity at each grid point's polar angle
    theta = mod(rad2deg(atan2(Y, X)), 360);
    ridgeAtPixel = interp1([ridgeAngleDeg 360], ...
        [ridgeEccDeg ridgeEccDeg(1)], theta, 'linear');
    centerMask = ecc < ridgeAtPixel;
    cleanMap(centerMask) = NaN;
end

% 4. Values below those farther out in the same direction
leakMask = false(size(gridMap));
if options.outwardFactor > 0
    valid = ~isnan(cleanMap);
    theta = mod(rad2deg(atan2(Y, X)), 360);
    nA = ceil(360 / options.sectorDeg);
    aBin = min(floor(theta / options.sectorDeg) + 1, nA);
    eBin = floor(ecc / 0.05) + 1;
    nE = max(eBin(:));
    if any(valid(:))
        binMed = accumarray([aBin(valid) eBin(valid)], cleanMap(valid), ...
            [nA nE], @median, -Inf);
        if ~isempty(options.outwardReference)
            refValid = ~isnan(options.outwardReference);
            refMed = accumarray([aBin(refValid) eBin(refValid)], ...
                options.outwardReference(refValid), [nA nE], @median, -Inf);
            binMed = max(binMed, refMed);
        end
        % Largest median strictly farther out, per sector
        outerMax = [fliplr(cummax(fliplr(binMed(:, 2:end)), 2)), -inf(nA, 1)];
        idx = find(valid);
        ref = outerMax(sub2ind([nA nE], aBin(idx), eBin(idx)));
        leakMask(idx(cleanMap(idx) < options.outwardFactor * ref)) = true;
        cleanMap(leakMask) = NaN;
    end
end

% 5. Remove small fragments left after the other steps
fragmentMask = false(size(gridMap));
minPx = round(options.minFragmentAreaDeg2 / stepDeg^2);
if minPx > 0
    valid = ~isnan(cleanMap);
    fragmentMask = valid & ~bwareaopen(valid, minPx, 8);
    cleanMap(fragmentMask) = NaN;
end

info = struct('nEdge', nnz(edgeMask), 'nOutliers', nnz(outlierMask), ...
    'nLocal', nnz(localMask), 'localMask', localMask, ...
    'nIsland', nnz(islandMask), 'islandMask', islandMask, ...
    'nLeak', nnz(leakMask), 'leakMask', leakMask, ...
    'nFragment', nnz(fragmentMask), 'fragmentMask', fragmentMask, ...
    'ridgeAngleDeg', ridgeAngleDeg, 'ridgeEccDeg', ridgeEccDeg, ...
    'ridgeFallback', ridgeFallback, 'edgeMask', edgeMask, 'outlierMask', outlierMask, 'centerMask', centerMask);

end


%% Local functions

function [med, fracValid] = localMedian(A, rPx, evalMask)
% Median of the non-NaN values of A within a disk of radius rPx around
% each point in evalMask, and the fraction of the disk with data. NaN
% elsewhere.
[dc, dr] = meshgrid(-rPx:rPx);
inDisk = hypot(dc, dr) <= rPx;
dr = dr(inDisk); dc = dc(inDisk);
nOff = numel(dr);
P = padarray(A, [rPx rPx], NaN);
[nR, nC] = size(A);
[r, c] = find(evalMask);
med = nan(size(A));
fracValid = zeros(size(A));
chunk = 20000;
for k0 = 1:chunk:numel(r)
    k = k0 : min(numel(r), k0 + chunk - 1);
    rows = r(k) + rPx + dr';
    cols = c(k) + rPx + dc';
    V = P(sub2ind(size(P), rows, cols));
    idx = sub2ind([nR nC], r(k), c(k));
    med(idx) = median(V, 2, 'omitnan');
    fracValid(idx) = sum(~isnan(V), 2) / nOff;
end
end
