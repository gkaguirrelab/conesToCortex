function [combined, sourceMap] = combineAOMaps(gridMaps, xDeg, yDeg, options)
% Combine foveal, confocal and split-detection maps by eccentricity band
%
% Syntax:
%   combined = combineAOMaps(gridMaps, xDeg, yDeg)
%   [combined, sourceMap] = combineAOMaps(..., foveaMaxDeg = 0.75, ...
%       splitMinDeg = 1.5)
%
% Description:
%   Builds one density map from cleaned, fovea-centered maps of the three
%   sources. Each source is used in one band of eccentricity:
%
%       fovea      ecc <  foveaMaxDeg
%       confocal   foveaMaxDeg <= ecc < splitMinDeg
%       split      ecc >= splitMinDeg
%
%   The fovea and confocal maps have already had the unreliable center
%   (inside the ridge of peak density) removed by cleanDensityMap, so each
%   band starts no closer than that ridge. If fillGaps is true, a grid
%   point that has no value from its band's source takes the value of the
%   next source outward that has one (fovea -> confocal -> split), then
%   inward. By default no filling is done.
%
%   The default bands follow the prior analysis (retinaTOMEAnalysis): the
%   foveal map near the fovea, confocal to 1.5°, split detection beyond,
%   with the gaps of that analysis closed. They are a choice, not a
%   result, and should be revisited.
%
% Inputs:
%   gridMaps              - Struct with fields fovea, confocal, split. Each
%                           is a matrix on the common grid, or [] if the
%                           source is missing.
%   xDeg                  - Row vector. Grid x, degrees.
%   yDeg                  - Column vector. Grid y, degrees.
%
% Optional key/value pairs:
%   foveaMaxDeg           - Scalar. Outer edge of the fovea band, degrees.
%   splitMinDeg           - Scalar. Inner edge of the split band, degrees.
%   fillGaps              - Logical. Fill points missing from their band's
%                           source with another source.
%
% Outputs:
%   combined              - Matrix. Combined density on the grid.
%   sourceMap             - Matrix of uint8. The source of each value:
%                           0 none, 1 fovea, 2 confocal, 3 split.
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
    options.foveaMaxDeg (1,1) double {mustBeNonnegative} = 0.75
    options.splitMinDeg (1,1) double {mustBeNonnegative} = 1.5
    options.fillGaps (1,1) logical = false
end

if options.splitMinDeg < options.foveaMaxDeg
    error('combineAOMaps:bands', 'splitMinDeg must be >= foveaMaxDeg');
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

% The band each grid point belongs to
band = ones(gridSize);
band(ecc >= options.foveaMaxDeg) = 2;
band(ecc >= options.splitMinDeg) = 3;

combined = nan(gridSize);
sourceMap = zeros(gridSize, 'uint8');
for ss = 1:3
    inBand = band == ss & ~isnan(stack(:,:,ss));
    layer = stack(:,:,ss);
    combined(inBand) = layer(inBand);
    sourceMap(inBand) = ss;
end

if options.fillGaps
    for ss = 1:3
        % Outward first, then inward
        order = [ss+1:3, ss-1:-1:1];
        for oo = order
            layer = stack(:,:,oo);
            fill = band == ss & isnan(combined) & ~isnan(layer);
            combined(fill) = layer(fill);
            sourceMap(fill) = oo;
        end
    end
end

end
