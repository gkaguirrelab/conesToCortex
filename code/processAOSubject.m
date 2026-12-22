function out = processAOSubject(subject, options)
% Load, center, clean and combine the cone density maps of one subject
%
% Syntax:
%   out = processAOSubject(subject)
%   out = processAOSubject(subject, outputDir = 'results/aoMaps')
%
% Description:
%   Runs the aim 1 procedure for one subject:
%
%   1. Load the confocal, split-detection and foveal density maps
%      (loadAOMaps). All three are on one montage canvas.
%   2. Find the foveal center once, on the confocal map (split if there is
%      no confocal map), as the center of the ring of peak density
%      (findFoveaCenter), starting from the fovea_coords stored by
%      Fouriest. The same center is used for all three maps, which aligns
%      them. With centerMethod = "stored" the stored fovea_coords are used
%      instead.
%   3. Check the registration of the foveal map: find the center of the
%      foveal map's own ring of peak density (findFoveaCenter, rays 0.1 to
%      0.45°) and report its offset from the center in step 2. This is
%      reported, not applied; it is NaN when the foveal patch covers too
%      little of its ring to fit.
%   4. Resample each map onto a fovea-centered grid in degrees, mirroring
%      left eyes to pseudo right eyes (resampleMapToDegrees). Polar angle
%      convention: 0° nasal, 90° superior, 180° temporal, 270° inferior.
%   5. Clean each map (cleanDensityMap): trim edges, remove outliers and
%      (confocal, split) small islands; for the confocal and foveal maps
%      remove the unreliable center inside the ridge of peak density; for
%      the foveal map also drop values below 0.8x those farther out in the
%      same direction (in the foveal or the cleaned confocal map), and
%      fragments under 0.01 deg².
%   6. Combine the maps by eccentricity band (combineAOMaps). The fovea
%      band is extended out to the confocal ridge wherever that lies
%      beyond foveaMaxDeg, so no gap is left between the two.
%
%   If outputDir is given, the result is saved there as <subject>.mat with
%   a diagnostic figure <subject>.png.
%
% Inputs:
%   subject               - Char or string. Subject folder, e.g. '11028_OD'.
%
% Optional key/value pairs:
%   dataRoot              - Char or string. The TOME_c2cx folder.
%   outputDir             - Char or string. Where to save the result and
%                           figure; "" (default) saves nothing.
%   centerMethod          - "ring" (default) or "stored".
%   stepDeg               - Scalar. Grid spacing, degrees.
%   maxEccDeg             - Scalar. Grid half-width, degrees.
%   outlierFactor         - Scalar. Passed to cleanDensityMap.
%   localFactor           - Scalar. Passed to cleanDensityMap.
%   minIslandAreaDeg2     - Scalar. Passed to cleanDensityMap for the
%                           confocal and split maps; not applied to the
%                           foveal map, which is one small patch.
%   foveaMaxDeg           - Scalar. Passed to combineAOMaps.
%   splitMinDeg           - Scalar. Passed to combineAOMaps.
%   foveaBlendDeg         - Scalar. Passed to combineAOMaps.
%   splitBlendDeg         - Scalar. Passed to combineAOMaps.
%   fillGaps              - Logical. Passed to combineAOMaps.
%   foveaOutwardFactor    - Scalar. cleanDensityMap outwardFactor, for the
%                           foveal map only.
%   foveaMinFragmentDeg2  - Scalar. cleanDensityMap minFragmentAreaDeg2,
%                           for the foveal map only.
%   combinedMaxEccDeg     - Scalar. Passed to combineAOMaps as maxEccDeg.
%   showFigure            - Logical. Make the diagnostic figure visible.
%   applyExclusions       - Logical. Drop the source maps or regions
%                           listed for this subject in aoExclusions.
%
% Outputs:
%   out                   - Struct with fields:
%                             subject, eye, pixelsPerDeg (canvas scale,
%                             1/scaling, divided by
%                             spectacleMagnification), micronsPerDeg and
%                             axialLength
%                             (the subject's own, from the lookup table),
%                             sessionPixelsPerDeg, lutId,
%                             spectacleMagnification (aoOpticsCorrection)
%                             excluded - table of the aoExclusions
%                                 entries applied (source and region)
%                             center - [col row] used, on the canvas
%                             centerEstimates - struct of the ring and
%                                 stored centers, [col row]
%                             foveaOffsetDeg - [x y] of the foveal map's
%                                 ring center minus the center used
%                                 (canvas axes, x right, y down), degrees
%                             foveaScale, foveaUnitsConverted - from
%                                 loadAOMaps
%                             xDeg, yDeg - grid coordinates
%                             maps - struct of cleaned maps on the grid
%                                 (fovea, confocal, split)
%                             cleanInfo - struct of cleanDensityMap info
%                             combined, sourceMap - from combineAOMaps
%                             options - the options used
%
% Examples:
%{
    out = processAOSubject('11028_OD', outputDir = fullfile(pwd,'results','aoMaps'));
    imagesc(out.xDeg, out.yDeg, log10(out.combined)); axis image xy
    xlabel('nasal (deg)'); ylabel('superior (deg)');
%}

arguments
    subject {mustBeTextScalar}
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
    options.outputDir {mustBeTextScalar} = ""
    options.centerMethod {mustBeMember(options.centerMethod, {'ring','stored'})} = 'ring'
    options.stepDeg (1,1) double {mustBePositive} = 0.025
    options.maxEccDeg (1,1) double {mustBePositive} = 12
    options.outlierFactor (1,1) double = 2.5
    options.localFactor (1,1) double = 1.25
    options.minIslandAreaDeg2 (1,1) double = 1
    options.foveaOutwardFactor (1,1) double = 0.8
    options.foveaMinFragmentDeg2 (1,1) double = 0.01
    options.foveaMaxDeg (1,1) double = 0.55
    options.splitMinDeg (1,1) double = 3
    options.foveaBlendDeg (1,1) double = 0
    options.splitBlendDeg (1,1) double = 0
    options.fillGaps (1,1) logical = false
    options.combinedMaxEccDeg (1,1) double = 7
    options.showFigure (1,1) logical = false
    options.applyExclusions (1,1) logical = true
end

subject = string(subject);
maps = loadAOMaps(subject, dataRoot = options.dataRoot);
ppd = maps.pixelsPerDeg;

% Hand-tuned exclusions (aoExclusions). A whole-map entry drops the map,
% which is then treated as absent; a region entry is applied on the grid,
% before cleaning. A region marked fill takes the next source's values
% there when combining.
excl = aoExclusions(subject);
if ~options.applyExclusions
    excl = excl([], :);
end
isWhole = excl.eccMinDeg <= 0 & isinf(excl.eccMaxDeg) & ...
    excl.angleMinDeg <= 0 & excl.angleMaxDeg >= 360;
for jj = find(isWhole)'
    maps.(excl.source(jj)) = [];
end
excluded = excl(:, {'source','eccMinDeg','eccMaxDeg','angleMinDeg','angleMaxDeg','fill'});

% 2. Foveal center
if ~isempty(maps.confocal)
    refSource = "confocal";
else
    refSource = "split";
end
stored = maps.storedCenter.(refSource);
[ringCenter, ringDiag] = findFoveaCenter(maps.(refSource), stored, ppd);
switch options.centerMethod
    case 'ring'
        center = ringCenter;
    case 'stored'
        center = stored;
end
centerEstimates = struct('ring', ringCenter, 'ringSource', refSource, ...
    'ringConverged', ringDiag.converged, ...
    'ringRadiusDeg', ringDiag.ringRadiusDeg, ...
    'ringResidualDeg', ringDiag.residualDeg, ...
    'storedConfocal', maps.storedCenter.confocal, ...
    'storedSplit', maps.storedCenter.split);

% 3. Registration check of the foveal map
foveaOffsetDeg = [NaN NaN];
if ~isempty(maps.fovea) && ~isempty(maps.confocal)
    foveaOffsetDeg = foveaRingOffset(maps.fovea, center, ppd);
end

% 4-5. Resample and clean
gridMaps = struct();
cleanInfo = struct();
% Clean the confocal map before the foveal map, which uses it as a
% reference farther out
for src = ["confocal","split","fovea"]
    if isempty(maps.(src))
        gridMaps.(src) = [];
        cleanInfo.(src) = [];
        continue
    end
    [G, xDeg, yDeg] = resampleMapToDegrees(maps.(src), center, ppd, ...
        maps.eye, stepDeg = options.stepDeg, maxEccDeg = options.maxEccDeg);
    G(exclusionMask(excl(excl.source == src & ~isWhole, :), xDeg, yDeg)) = NaN;
    [gridMaps.(src), cleanInfo.(src)] = cleanDensityMap(G, xDeg, yDeg, ...
        outlierFactor = options.outlierFactor, ...
        localFactor = options.localFactor, ...
        minIslandAreaDeg2 = options.minIslandAreaDeg2 * (src ~= "fovea"), ...
        outwardFactor = options.foveaOutwardFactor * (src == "fovea"), ...
        minFragmentAreaDeg2 = options.foveaMinFragmentDeg2 * (src == "fovea"), ...
        outwardReference = outwardRef(src, gridMaps), ...
        maskCenter = src ~= "split");
end

% 6. Combine
% The fovea band runs out to the confocal ridge where that lies beyond
% foveaMaxDeg
extendMask = logical([]);
if ~isempty(gridMaps.confocal)
    extendMask = cleanInfo.confocal.centerMask;
end
[combined, sourceMap] = combineAOMaps(gridMaps, xDeg, yDeg, ...
    foveaMaxDeg = options.foveaMaxDeg, splitMinDeg = options.splitMinDeg, ...
    foveaBlendDeg = options.foveaBlendDeg, ...
    splitBlendDeg = options.splitBlendDeg, ...
    extendFoveaMask = extendMask, fillGaps = options.fillGaps, ...
    fillMask = exclusionMask(excl(excl.fill & ~isWhole, :), xDeg, yDeg), ...
    maxEccDeg = options.combinedMaxEccDeg);

out = struct('subject', subject, 'eye', maps.eye, 'excluded', {excluded}, ...
    'pixelsPerDeg', ppd, 'micronsPerDeg', maps.micronsPerDeg, ...
    'axialLength', maps.axialLength, ...
    'sessionPixelsPerDeg', maps.sessionPixelsPerDeg, 'lutId', maps.lutId, ...
    'spectacleMagnification', maps.spectacleMagnification, ...
    'center', center, ...
    'centerEstimates', centerEstimates, 'foveaOffsetDeg', foveaOffsetDeg, ...
    'foveaScale', maps.foveaScale, ...
    'foveaUnitsConverted', maps.foveaUnitsConverted, ...
    'xDeg', xDeg, 'yDeg', yDeg, 'maps', gridMaps, 'cleanInfo', cleanInfo, ...
    'combined', combined, 'sourceMap', sourceMap, 'options', options, ...
    'files', maps.files);

% Diagnostic figure and saving
if options.outputDir ~= "" || options.showFigure
    fig = diagnosticFigure(out, maps, ringDiag, options.showFigure);
    if options.outputDir ~= ""
        if ~isfolder(options.outputDir)
            mkdir(options.outputDir);
        end
        save(fullfile(options.outputDir, subject + ".mat"), '-struct', 'out', '-v7.3');
        exportgraphics(fig, fullfile(options.outputDir, subject + ".png"), ...
            'Resolution', 110);
    end
    if ~options.showFigure
        close(fig);
    end
end

end


%% Local functions

function ref = outwardRef(src, gridMaps)
% The cleaned confocal map serves as the outward reference for the foveal
% map; no reference otherwise
ref = [];
if src == "fovea" && isfield(gridMaps, 'confocal') && ~isempty(gridMaps.confocal)
    ref = gridMaps.confocal;
end
end

function offsetDeg = foveaRingOffset(foveaMap, center, ppd)
% Offset of the foveal map's own ring center from the center used, in
% degrees (canvas x right, y down). NaN if the ring cannot be fit.
offsetDeg = [NaN NaN];
try
    c = findFoveaCenter(foveaMap, center, ppd, minRadiusDeg = 0.1, ...
        maxRadiusDeg = 0.45, minRays = 8);
    offsetDeg = (c - center) / ppd;
catch err
    if ~strcmp(err.identifier, 'findFoveaCenter:tooFewRays')
        rethrow(err);
    end
end
end

function fig = diagnosticFigure(out, maps, ringDiag, visible)
% Eight panels: the center on the canvas, the cleaned foveal and confocal
% maps near the fovea, the combined map, and four meridian profiles.
fig = figure('Visible', visible, 'Position', [50 50 1700 820], 'Color', 'w');
tl = tiledlayout(fig, 2, 4, 'TileSpacing', 'compact');
title(tl, sprintf('%s   ppd %.1f   µm/deg %.1f   fovea ring offset [%.3f %.3f]°', ...
    out.subject, out.pixelsPerDeg, out.micronsPerDeg, out.foveaOffsetDeg), ...
    'Interpreter', 'none');
ppd = out.pixelsPerDeg;
x = out.xDeg; y = out.yDeg;

% Center on the native canvas
ax = nexttile(tl);
src = out.centerEstimates.ringSource;
w = round(1.5 * ppd);
c0 = round(out.center);
rr = max(1,c0(2)-w) : min(size(maps.(src),1), c0(2)+w);
cc = max(1,c0(1)-w) : min(size(maps.(src),2), c0(1)+w);
imagesc(ax, (cc-c0(1))/ppd, (rr-c0(2))/ppd, maps.(src)(rr,cc));
axis(ax, 'image'); hold(ax, 'on'); colorbar(ax);
P = (ringDiag.ridgePoints - out.center) / ppd;
plot(ax, P(:,1), P(:,2), 'k.', 'MarkerSize', 10);
th = linspace(0, 2*pi, 100);
rc = (ringDiag.path(end,:) - out.center) / ppd;
plot(ax, rc(1) + ringDiag.ringRadiusDeg*cos(th), ...
    rc(2) + ringDiag.ringRadiusDeg*sin(th), 'k-');
plot(ax, 0, 0, 'r+', 'MarkerSize', 16, 'LineWidth', 2);
leg = {'ridge points','ring fit','center used'};
if ~isempty(out.centerEstimates.storedConfocal)
    s = (out.centerEstimates.storedConfocal - out.center) / ppd;
    plot(ax, s(1), s(2), 'wo', 'MarkerSize', 10, 'LineWidth', 1.5);
    leg{end+1} = 'stored confocal';
end
if ~isempty(out.centerEstimates.storedSplit)
    s = (out.centerEstimates.storedSplit - out.center) / ppd;
    plot(ax, s(1), s(2), 'ws', 'MarkerSize', 10, 'LineWidth', 1.5);
    leg{end+1} = 'stored split';
end
legend(ax, leg, 'Location', 'southoutside', 'NumColumns', 2);
title(ax, sprintf('%s, native canvas (deg)', src));

% Cleaned foveal and confocal maps near the fovea, with ridges
for src = ["fovea","confocal"]
    ax = nexttile(tl);
    if ~isempty(out.maps.(src))
        imagesc(ax, x, y, out.maps.(src), [0 10000]);
        axis(ax, 'image', 'xy'); hold(ax, 'on'); colorbar(ax);
        ci = out.cleanInfo.(src);
        th = deg2rad([ci.ridgeAngleDeg ci.ridgeAngleDeg(1)]);
        re = [ci.ridgeEccDeg ci.ridgeEccDeg(1)];
        plot(ax, re.*cos(th), re.*sin(th), 'r-');
        lim = 1.5;
        xlim(ax, [-lim lim]); ylim(ax, [-lim lim]);
    end
    title(ax, src + " cleaned (pseudo OD; x nasal)");
end

% Combined map
ax = nexttile(tl);
imagesc(ax, x, y, log10(out.combined));
axis(ax, 'image', 'xy'); colorbar(ax);
title(ax, 'combined, log_{10} cones/deg^2');
xlabel(ax, 'nasal (deg)'); ylabel(ax, 'superior (deg)');

% Meridian profiles of each cleaned source
merAngles = [0 90 180 270];
merNames = ["nasal","superior","temporal","inferior"];
[X, Y] = meshgrid(x, y);
ecc = hypot(X, Y);
theta = mod(rad2deg(atan2(Y, X)), 360);
edges = 0 : 0.05 : max(x);
mid = edges(1:end-1) + diff(edges)/2;
colors = lines(3);
srcNames = ["fovea","confocal","split"];
for mm = 1:4
    ax = nexttile(tl);
    hold(ax, 'on');
    inWedge = abs(mod(theta - merAngles(mm) + 180, 360) - 180) <= 15;
    for ss = 1:3
        M = out.maps.(srcNames(ss));
        if isempty(M); continue; end
        sel = inWedge & ~isnan(M);
        bin = discretize(ecc(sel), edges);
        vals = M(sel);
        ok = ~isnan(bin);
        prof = accumarray(bin(ok), vals(ok), [numel(mid) 1], @median, NaN);
        plot(ax, mid, prof, '-', 'Color', colors(ss,:), 'LineWidth', 1.5, ...
            'DisplayName', srcNames(ss));
    end
    o = out.options;
    xregion(ax, o.foveaMaxDeg + [-1 1]*max(o.foveaBlendDeg, 0.005), 'FaceColor', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xregion(ax, o.splitMinDeg + [-1 1]*max(o.splitBlendDeg, 0.02), 'FaceColor', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    Mc = out.combined; selC = inWedge & ~isnan(Mc);
    binC = discretize(ecc(selC), edges); valsC = Mc(selC); okC = ~isnan(binC);
    plot(ax, mid, accumarray(binC(okC), valsC(okC), [numel(mid) 1], @median, NaN), ...
        'k:', 'LineWidth', 1.5, 'DisplayName', 'combined');
    set(ax, 'YScale', 'log', 'XScale', 'log');
    xlim(ax, [0.2 max(x)]); ylim(ax, [500 20000]);
    grid(ax, 'on');
    xlabel(ax, 'eccentricity (deg)'); ylabel(ax, 'cones/deg^2');
    title(ax, merNames(mm) + " ±15°");
    if mm == 1
        legend(ax, 'Location', 'southwest');
    end
end
end


function mask = exclusionMask(excl, xDeg, yDeg)
% Grid points inside any of the excluded regions (0° nasal, 90° superior)
[X, Y] = meshgrid(xDeg, yDeg);
E = hypot(X, Y);
P = mod(atan2d(Y, X), 360);
mask = false(size(X));
for jj = 1:height(excl)
    a0 = excl.angleMinDeg(jj);
    a1 = excl.angleMaxDeg(jj);
    if a0 <= a1
        inAngle = P >= a0 & P <= a1;
    else
        inAngle = P >= a0 | P <= a1;
    end
    mask = mask | (inAngle & E >= excl.eccMinDeg(jj) & E <= excl.eccMaxDeg(jj));
end
end
