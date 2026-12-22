function maps = loadAOMaps(subject, options)
% Load the confocal, split-detection and foveal cone density maps
%
% Syntax:
%   maps = loadAOMaps(subject)
%   maps = loadAOMaps(subject, dataRoot = dataRoot)
%
% Description:
%   Loads, for one subject, the cone density maps produced by the Fouriest
%   algorithm from the three sources that may be available:
%
%     confocal - peripheral confocal pass (Results_foveated)
%     split    - peripheral split-detection pass (Results_foveated)
%     fovea    - foveal confocal pass (Results_fovea_map)
%
%   Only the variables that are needed are read from each file. The maps
%   are returned on their native montage canvas, in cones/deg², with NaN
%   where there is no estimate (zeros in the foveal map, which mark the
%   area outside the foveal patch, are set to NaN).
%
%   The function checks that the confocal and split maps share one canvas
%   and one pixels-per-degree value.
%
%   Scale. Fouriest rescaled each subject's images by their own session's
%   pixels per degree (from its lookup table, `lut`) to a common scale,
%   `scaling` deg/px, and computed density_map in cones/deg² at that
%   scale. The canvas therefore has 1/scaling pixels per degree, which is
%   what pixelsPerDeg returns. The result files' own `pixelsperdegree`,
%   `micronsperdegree` and `axiallength` are copied from the last row of
%   `lut`, not from the subject, and are not used. The subject's measured
%   axial length is read from their own row of `lut` (matched on the
%   session id in `prefix`), and micronsPerDeg = 291 * axialLength / 24,
%   the relation Fouriest uses.
%
%   Optics. For a subject imaged through a spectacle lens
%   (aoOpticsCorrection), the canvas is in the imaging system's degrees,
%   which are M of the eye's own degrees (M = spectacle magnification).
%   After loading, pixelsPerDeg is divided by M and every density map by
%   M², so all outputs are in the eye's visual angle.
%
%   For most subjects the foveal map is on the same canvas, in cones/deg².
%   For some (11002_OS, 11015_OD, 11018_OS) the foveal canvas is the
%   montage canvas uniformly enlarged by a factor k (rows and columns agree
%   to <0.1%; top-left corners coincide), and the values are in cones/µm².
%   Such a map is resampled onto the montage canvas (a foveal-canvas pixel
%   at [c r] lies at [(c-0.5)/k+0.5, (r-0.5)/k+0.5] on the montage) and
%   converted to cones/deg² by multiplying by micronsPerDeg² (the
%   subject's own). This
%   registration was checked by the foveal map's ring of peak density,
%   whose center lands within 0.03-0.2° of the montage center. Any other
%   mismatch raises an error.
%
% Inputs:
%   subject               - Char or string. Subject folder name, e.g.
%                           '11028_OD'.
%
% Optional key/value pairs:
%   dataRoot              - Char or string. The TOME_c2cx folder. Defaults
%                           to c2cxDataRoot().
%
% Outputs:
%   maps                  - Struct with fields:
%                             subject, eye
%                             confocal, split, fovea - density maps
%                                 (cones/deg²) on the native canvas, or []
%                                 if the source is missing
%                             foveamask - logical, true inside the region
%                                 Fouriest flagged as fovea (confocal, or
%                                 split if confocal is missing)
%                             storedCenter - struct of [col row] fovea
%                                 coordinates stored in the confocal and
%                                 split result files
%                             foveaBox - imbox of the foveal patch
%                                 [col row width height], on the montage
%                                 canvas
%                             foveaScale - k, the foveal canvas size over
%                                 the montage canvas size (1 if they match)
%                             foveaUnitsConverted - true if the foveal map
%                                 was converted from cones/µm²
%                             pixelsPerDeg - canvas scale, 1/scaling,
%                                 divided by spectacleMagnification
%                             spectacleMagnification - M from
%                                 aoOpticsCorrection (1 for most)
%                             axialLength - mm, the subject's row of lut
%                             micronsPerDeg - 291 * axialLength / 24
%                             sessionPixelsPerDeg - the subject's session
%                                 ppd from lut (before rescaling)
%                             lutId - the matched lut session id
%                             canvasSize - [rows cols]
%                             files - struct of source file paths
%
% Examples:
%{
    maps = loadAOMaps('11028_OD');
    imagesc(maps.confocal); axis image; colorbar
%}

arguments
    subject {mustBeTextScalar}
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

subject = string(subject);
T = listAOSubjects(dataRoot = options.dataRoot);
row = T(T.subject == subject, :);
if isempty(row)
    error('loadAOMaps:noSubject', 'No data folder for subject %s', subject);
end

% Fouriest result files store a function handle to a Windows path; loading
% them warns about it. Silence that warning here only.
warnState = warning('off', 'MATLAB:dispatcher:UnresolvedFunctionHandle');
cleanupObj = onCleanup(@() warning(warnState));

maps = struct();
maps.subject = subject;
maps.eye = row.eye;
maps.files = struct('confocal', row.confocal, 'split', row.split, ...
    'fovea', row.fovea);
maps.storedCenter = struct('confocal', [], 'split', []);

% Peripheral maps
periphVars = {'density_map','foveamask','fovea_coords', ...
    'scaling','lut','prefix'};
ref = [];
present = struct('confocal', row.hasConfocal, 'split', row.hasSplit);
for src = ["confocal","split"]
    if ~present.(src)
        maps.(src) = [];
        continue
    end
    S = load(row.(src), periphVars{:});
    S.density_map(~isfinite(S.density_map) | S.density_map <= 0) = NaN;
    maps.(src) = S.density_map;
    maps.storedCenter.(src) = double(S.fovea_coords(:))';
    if isempty(ref)
        ref = S;
        ref.source = src;
    else
        checkMatch(subject, src, ref, S);
    end
end
if isempty(ref)
    error('loadAOMaps:noPeripheral', ...
        'Subject %s has neither confocal nor split results', subject);
end

maps.foveamask = logical(~ref.foveamask);
maps.pixelsPerDeg = 1 / double(ref.scaling);
[maps.axialLength, maps.sessionPixelsPerDeg, maps.lutId] = ...
    ownLutRow(subject, ref.lut, ref.prefix);
maps.micronsPerDeg = 291 * maps.axialLength / 24;
maps.canvasSize = size(ref.density_map);

% Foveal map. densim may hold up to 4 planes; only plane 1 has data. Read
% only that plane when the file format allows it.
maps.fovea = [];
maps.foveaBox = [];
maps.foveaScale = NaN;
maps.foveaUnitsConverted = false;
if row.hasFovea
    mf = matfile(row.fovea);
    densimSize = size(mf, 'densim');
    box = double(mf.imbox);
    k = densimSize(1:2) ./ maps.canvasSize;
    if abs(k(1) - k(2)) > 1e-3 * mean(k)
        error('loadAOMaps:foveaCanvas', ...
            ['Subject %s: fovea canvas %s is not a uniform scaling of the ' ...
            '%s canvas %s'], subject, mat2str(densimSize(1:2)), ...
            ref.source, mat2str(maps.canvasSize));
    end
    k = mean(k);
    if abs(k - 1) < 1e-6
        D = double(mf.densim(:,:,1));
    else
        % Read only the patch, then resample it onto the montage canvas
        rows = box(2) : min(densimSize(1), box(2) + box(4));
        cols = box(1) : min(densimSize(2), box(1) + box(3));
        patch = double(mf.densim(rows, cols, 1));
        patch(~isfinite(patch) | patch <= 0) = NaN;
        toMontage = @(x) (x - 0.5) / k + 0.5;
        mRows = ceil(toMontage(rows(1))) : floor(toMontage(rows(end)));
        mCols = ceil(toMontage(cols(1))) : floor(toMontage(cols(end)));
        [Cq, Rq] = meshgrid((mCols - 0.5) * k + 0.5, (mRows - 0.5) * k + 0.5);
        D = nan(maps.canvasSize);
        D(mRows, mCols) = interp2(cols, rows, patch, Cq, Rq, 'linear', NaN);
        box = [mCols(1), mRows(1), numel(mCols) - 1, numel(mRows) - 1];
    end
    D(~isfinite(D) | D <= 0) = NaN;
    unitsConverted = false;
    if max(D(:)) < 1
        % cones/µm² -> cones/deg²
        D = D * maps.micronsPerDeg^2;
        unitsConverted = true;
    end
    maps.fovea = D;
    maps.foveaBox = box;
    maps.foveaScale = k;
    maps.foveaUnitsConverted = unitsConverted;
end

% Spectacle magnification: system degrees -> the eye's degrees
corr = aoOpticsCorrection(subject);
M = corr.magnification;
maps.spectacleMagnification = M;
if M ~= 1
    maps.pixelsPerDeg = maps.pixelsPerDeg / M;
    for src = ["confocal","split","fovea"]
        if ~isempty(maps.(src))
            maps.(src) = maps.(src) / M^2;
        end
    end
end

end


%% Local functions

function checkMatch(subject, src, ref, S)
% Confirm that two peripheral results share canvas and scale
if ~isequal(size(S.density_map), size(ref.density_map))
    error('loadAOMaps:canvasMismatch', ...
        'Subject %s: %s canvas %s differs from %s canvas %s', subject, src, ...
        mat2str(size(S.density_map)), ref.source, mat2str(size(ref.density_map)));
end
if abs(S.scaling - ref.scaling) > 1e-6 * ref.scaling
    error('loadAOMaps:scaleMismatch', ...
        'Subject %s: %s scaling %g differs from %s %g', subject, src, ...
        S.scaling, ref.source, ref.scaling);
end
end


function [axialLength, sessionPPD, id] = ownLutRow(subject, lut, prefix)
% Find the subject's own row of the Fouriest lookup table
ids = string(lut{1}(:));
id = string(regexp(char(prefix), '\d{5}_\d+_O[DS]', 'match', 'once'));
k = find(ids == id);
if numel(k) ~= 1 || ~endsWith(id, extractAfter(subject, "_"))
    error('loadAOMaps:lutRow', ...
        'Subject %s: no unique lookup-table row for session "%s"', subject, id);
end
al = lut{2};
ppd = lut{3};
axialLength = double(al(k));
sessionPPD = double(ppd(k));
end
