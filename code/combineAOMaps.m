function [combined, sourceMap] = combineAOMaps(gridMaps, xDeg, yDeg, options)
% Combine foveal, confocal and split-detection maps by eccentricity band
%
% Syntax:
%   combined = combineAOMaps(gridMaps, xDeg, yDeg)
%   [combined, sourceMap] = combineAOMaps(..., foveaMaxDeg = 0.55, ...
%       splitMinDeg = 3)
%
% Description:
%   Builds one density map from cleaned, fovea-centered maps of the three
%   sources. Each source is used in one band of eccentricity, optionally
%   with a linear cross-fade across each boundary:
%
%       fovea      ecc < foveaMaxDeg
%       confocal   foveaMaxDeg <= ecc < splitMinDeg
%       split      ecc >= splitMinDeg
%
%   Within foveaBlendDeg of foveaMaxDeg (and splitBlendDeg of splitMinDeg)
%   the value is a weighted mean of the two neighboring sources, the
%   weight of the outer source rising linearly from 0 to 1 across the
%   zone. Where only one of the two has a value in a blend zone, that value
%   is used. A blend half-width of 0 gives a hard switch.
%
%   The fovea and confocal maps have already had the unreliable center
%   (inside the ridge of peak density) removed by cleanDensityMap, so each
%   band starts no closer than that ridge. Where a subject's confocal
%   ridge lies beyond foveaMaxDeg, this would leave a gap between the fovea
%   and confocal bands. extendFoveaMask (normally the centerMask returned
%   by cleanDensityMap for the confocal map) marks the points inside the
%   confocal ridge; there the fovea map is used whatever the eccentricity,
%   so the fovea band runs out to the confocal ridge. If fillGaps is true, a grid
%   point that still has no value takes the value of the next source
%   outward that has one (fovea -> confocal -> split), then inward.
%
%   Default bands (chosen 2026-12-21): hard switches at 0.55° and 3°, with
%   no rescaling of any modality. The working assumption is that true
%   density falls as a power of eccentricity (a straight line in log-log),
%   with the fovea map authoritative nearest the fovea, confocal at middle
%   and split detection at larger eccentricities. Across 46 subjects,
%   these edges made the combined profile between 0.35° and 6° straightest
%   in log-log (mean RMS 0.025 log10 units; any split edge from about 2.2°
%   to 3.6° does about as well). Discontinuities at the band edges are
%   acceptable. Blending (foveaBlendDeg, splitBlendDeg) is available but
%   off by default.
%
% Inputs:
%   gridMaps              - Struct with fields fovea, confocal, split. Each
%                           is a matrix on the common grid, or [] if the
%                           source is missing.
%   xDeg                  - Row vector. Grid x, degrees.
%   yDeg                  - Column vector. Grid y, degrees.
%
% Optional key/value pairs:
%   foveaMaxDeg           - Scalar. Fovea/confocal boundary, degrees.
%   splitMinDeg           - Scalar. Confocal/split boundary, degrees.
%   foveaBlendDeg         - Scalar. Half-width of the fovea/confocal
%                           cross-fade, degrees.
%   splitBlendDeg         - Scalar. Half-width of the confocal/split
%                           cross-fade, degrees.
%   splitMinNoConfocalDeg - Scalar. Inner edge of the split band when the
%                           subject has no confocal map (11018_OS).
%                           Split undercounts close to the fovea but reads
%                           within 5-8% of confocal from 1.5° to 3° in the
%                           other subjects; 0.55-1.5° is left empty.
%   maxEccDeg             - Scalar. Values beyond this eccentricity are
%                           dropped from the combined map. Default 7°
%                           (user, 2026-12-21): beyond ~7° the montage arm
%                           ends often carry spikes the cleaning steps
%                           do not remove. Inf keeps everything.
%   extendFoveaMask       - Logical matrix on the grid, or [] (default).
%                           Points where the fovea map is used even beyond
%                           foveaMaxDeg, e.g. inside the confocal ridge.
%   fillGaps              - Logical. Fill points that have no value with
%                           another source.
%   fillMask              - Logical matrix the size of the grid, or [].
%                           Fill gaps as fillGaps does, but only at these
%                           points (used for exclusions marked fill in
%                           aoExclusions).
%
% Outputs:
%   combined              - Matrix. Combined density on the grid.
%   sourceMap             - Matrix of uint8. The source of each value:
%                           0 none, 1 fovea, 2 confocal, 3 split,
%                           4 fovea/confocal blend, 5 confocal/split blend.
%
% Examples:
%{
    % See processAOSubject for the full sequence
    out = processAOSubject('11028_OD');
    imagesc(out.xDeg, out.yDeg, out.sourceMap); axis image xy
%}

arguments
    gridMaps (1,1) struct
    xDeg (1,:) double
    yDeg (:,1) double
    options.foveaMaxDeg (1,1) double {mustBeNonnegative} = 0.55
    options.splitMinDeg (1,1) double {mustBeNonnegative} = 3
    options.foveaBlendDeg (1,1) double {mustBeNonnegative} = 0
    options.splitBlendDeg (1,1) double {mustBeNonnegative} = 0
    options.splitMinNoConfocalDeg (1,1) double {mustBeNonnegative} = 1.5
    options.maxEccDeg (1,1) double {mustBePositive} = 7
    options.extendFoveaMask logical = logical([])
    options.fillGaps (1,1) logical = false
    options.fillMask logical = logical([])
end

% Without a confocal map, split takes over from closer in
if ~isfield(gridMaps, 'confocal') || isempty(gridMaps.confocal)
    options.splitMinDeg = options.splitMinNoConfocalDeg;
end

if options.splitMinDeg - options.splitBlendDeg < ...
        options.foveaMaxDeg + options.foveaBlendDeg
    error('combineAOMaps:bands', 'The two blend zones overlap');
end

sources = ["fovea","confocal","split"];
[X, Y] = meshgrid(xDeg, yDeg);
ecc = hypot(X, Y);
gridSize = size(ecc);

% Stack the sources, NaN for any that are missing
stack = nan([gridSize 3]);
for ss = 1:3
    if isfield(gridMaps, sources(ss)) && ~isempty(gridMaps.(sources(ss)))
        stack(:,:,ss) = gridMaps.(sources(ss));
    end
end

% Weight of each source at each grid point. wF and wS are the weights of
% the outer source across the two boundaries.
wF = rampWeight(ecc, options.foveaMaxDeg, options.foveaBlendDeg);
wS = rampWeight(ecc, options.splitMinDeg, options.splitBlendDeg);
W = cat(3, 1 - wF, wF .* (1 - wS), wS);

% Extend the fovea band out to the confocal ridge
if ~isempty(options.extendFoveaMask)
    if ~isequal(size(options.extendFoveaMask), gridSize)
        error('combineAOMaps:maskSize', 'extendFoveaMask must match the grid');
    end
    ext = options.extendFoveaMask & ecc < options.splitMinDeg;
    for ss = 1:3
        layer = W(:,:,ss);
        layer(ext) = double(ss == 1);
        W(:,:,ss) = layer;
    end
end

% Weighted mean over the sources that have a value, so that where one of
% two blended sources is missing the other is used alone
valid = ~isnan(stack);
W(~valid) = 0;
wSum = sum(W, 3);
stack(~valid) = 0;
combined = sum(W .* stack, 3) ./ wSum;
combined(wSum == 0) = NaN;

% Label the source of each value
sourceMap = zeros(gridSize, 'uint8');
used = W > 0;
sourceMap(used(:,:,1)) = 1;
sourceMap(used(:,:,2)) = 2;
sourceMap(used(:,:,3)) = 3;
sourceMap(used(:,:,1) & used(:,:,2)) = 4;
sourceMap(used(:,:,2) & used(:,:,3)) = 5;

if options.fillGaps || any(options.fillMask(:))
    if options.fillGaps
        fillWhere = true(gridSize);
    else
        fillWhere = options.fillMask;
    end
    band = ones(gridSize);
    band(ecc >= options.foveaMaxDeg) = 2;
    band(ecc >= options.splitMinDeg) = 3;
    stack(~valid) = NaN;
    for ss = 1:3
        % Outward first, then inward
        for oo = [ss+1:3, ss-1:-1:1]
            layer = stack(:,:,oo);
            fill = band == ss & fillWhere & isnan(combined) & ~isnan(layer);
            combined(fill) = layer(fill);
            sourceMap(fill) = oo;
        end
    end
end


% Drop everything beyond the outer eccentricity limit
beyond = ecc > options.maxEccDeg;
combined(beyond) = NaN;
sourceMap(beyond) = 0;
end


%% Local functions

function w = rampWeight(ecc, boundary, halfWidth)
% 0 inside boundary-halfWidth, 1 beyond boundary+halfWidth, linear between
if halfWidth == 0
    w = double(ecc >= boundary);
else
    w = min(max((ecc - (boundary - halfWidth)) / (2*halfWidth), 0), 1);
end
end
