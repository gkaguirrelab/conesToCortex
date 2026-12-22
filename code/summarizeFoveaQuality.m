function quality = summarizeFoveaQuality(options)
% Screen each subject's fovea map for signs that it was made imperfectly
%
% Syntax:
%   quality = summarizeFoveaQuality()
%   quality = summarizeFoveaQuality(resultDir = dirName)
%
% Description:
%   Reads each processAOSubject result in resultDir and the imbox of the
%   subject's fovea file, and measures:
%
%   Patch placement (from imbox, on the montage canvas):
%     patchOffsetDeg    - distance from the fovea centre to the patch centre
%     centerToEdgeDeg   - distance from the fovea centre to the nearest
%                         patch edge; negative if the centre lies outside
%     patchSizeDeg      - mean side length of the patch
%   Registration and shape (cleaned grid maps):
%     foveaOffsetDeg    - fovea map's own ring centre minus the centre used
%                         (NaN when its ring cannot be fit)
%     foveaRidgeDeg     - median eccentricity of the fovea map's ridge of
%                         peak density; confRidgeDeg likewise for confocal
%     foveaSlope        - log-log slope of fovea density beyond its ridge
%   Agreement with the other modalities:
%     overlapRatio      - median fovea / confocal where both cleaned maps
%                         have values
%     levelRatio        - median fovea value over the confocal (else split)
%                         power law fitted at 0.8-3° in the same 10° sector
%                         and carried inward, at eccentricity >= 0.45°
%     levelSpread       - IQR of that log10 ratio
%     fracRemovedLeak   - fraction of fovea values removed by the inward-
%                         leak and fragment rules of cleanDensityMap
%
%   The table is saved as foveaQuality.csv in resultDir. Subjects without
%   a fovea map are omitted. Polar angle: 0° nasal, 90° superior.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   resultDir             - Char or string. Folder of processAOSubject
%                           results. Default aoResultsDir("mapSubjects").
%   outputDir             - Char or string. Where outputs are written.
%                           Default aoResultsDir("mapGroup").
%   sectorDeg             - Scalar. Sector width for levelRatio, degrees.
%
% Outputs:
%   quality               - Table, one row per subject, of the measures
%                           above plus nFovea, nOverlap and foveaScale.
%
% Examples:
%{
    Q = summarizeFoveaQuality();
    Q(Q.centerToEdgeDeg < 0.1 | Q.overlapRatio > 1.25, :)
%}

arguments
    options.resultDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.sectorDeg (1,1) double {mustBePositive} = 10
end

d = dir(fullfile(options.resultDir, '1*_O*.mat'));
rows = cell(numel(d), 1);
w = options.sectorDeg;

for ii = 1:numel(d)
    o = load(fullfile(d(ii).folder, d(ii).name), 'subject', 'maps', 'xDeg', ...
        'yDeg', 'cleanInfo', 'foveaOffsetDeg', 'foveaScale', 'files', ...
        'center', 'pixelsPerDeg');
    fv = o.maps.fovea;
    if isempty(fv) || all(isnan(fv(:)))
        continue
    end
    cf = o.maps.confocal;
    if ~isequal(size(cf), size(fv)), cf = nan(size(fv)); end
    ref = cf;
    if all(isnan(ref(:))), ref = o.maps.split; end
    [X, Y] = meshgrid(o.xDeg, o.yDeg);
    E = hypot(X, Y);
    P = mod(atan2d(Y, X), 360);
    ci = o.cleanInfo.fovea;
    r = struct('subject', string(o.subject));

    % Patch placement from imbox, mapped to the montage canvas
    ws = warning('off', 'all');
    b = load(o.files.fovea, 'imbox');
    warning(ws);
    k = o.foveaScale;
    bx = double(b.imbox);
    x0 = (bx(1)-0.5)/k + 0.5;  y0 = (bx(2)-0.5)/k + 0.5;
    wd = bx(3)/k;  ht = bx(4)/k;
    c = o.center;  ppd = o.pixelsPerDeg;
    r.patchOffsetDeg = hypot(x0 + wd/2 - c(1), y0 + ht/2 - c(2)) / ppd;
    r.centerToEdgeDeg = min([c(1)-x0, x0+wd-c(1), c(2)-y0, y0+ht-c(2)]) / ppd;
    r.patchSizeDeg = mean([wd ht]) / ppd;

    % Registration and shape
    r.foveaOffsetDeg = hypot(o.foveaOffsetDeg(1), o.foveaOffsetDeg(2));
    r.foveaRidgeDeg = median(ci.ridgeEccDeg, 'omitnan');
    if isstruct(o.cleanInfo.confocal)
        r.confRidgeDeg = median(o.cleanInfo.confocal.ridgeEccDeg, 'omitnan');
    else
        r.confRidgeDeg = NaN;
    end
    q = ~isnan(fv) & E >= max(r.foveaRidgeDeg, 0.3);
    r.foveaSlope = NaN;
    if nnz(q) > 30 && range(E(q)) > 0.15
        pf = polyfit(log10(E(q)), log10(fv(q)), 1);
        r.foveaSlope = pf(1);
    end

    % Agreement with the other modalities
    r.nFovea = nnz(~isnan(fv));
    r.fracRemovedLeak = (ci.nLeak + ci.nFragment) / (r.nFovea + ci.nLeak + ci.nFragment);
    ov = ~isnan(fv) & ~isnan(cf);
    r.nOverlap = nnz(ov);
    r.overlapRatio = median(fv(ov) ./ cf(ov));
    lr = nan(size(fv));
    for s0 = 0:w:360-w
        inS = P >= s0 & P < s0 + w;
        m = inS & E >= 0.8 & E <= 3 & ~isnan(ref);
        f = inS & ~isnan(fv);
        if nnz(m) < 20 || ~any(f(:)), continue; end
        pf = polyfit(log10(E(m)), log10(ref(m)), 1);
        lr(f) = log10(fv(f)) - polyval(pf, log10(E(f)));
    end
    beyond = ~isnan(lr) & E >= 0.45;
    r.levelRatio = 10^median(lr(beyond), 'omitnan');
    r.levelSpread = iqr(lr(beyond));
    r.foveaScale = k;
    rows{ii} = struct2table(r);
end

quality = vertcat(rows{:});
if ~isfolder(options.outputDir)
    mkdir(options.outputDir);
end
writetable(quality, fullfile(options.outputDir, 'foveaQuality.csv'));

end
