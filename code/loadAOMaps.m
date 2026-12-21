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
%   The function checks that the three maps share one canvas and one
%   pixels-per-degree value and that the foveal map is in cones/deg².
%   Subjects that fail these checks (different canvas size, apparent
%   cones/µm² units) raise an error for now; they will be handled once the
%   procedure is settled on a representative subject.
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
%                                 [col row width height]
%                             pixelsPerDeg, micronsPerDeg, axialLength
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
    'pixelsperdegree','micronsperdegree','axiallength'};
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
maps.pixelsPerDeg = double(ref.pixelsperdegree);
maps.micronsPerDeg = double(ref.micronsperdegree);
maps.axialLength = double(ref.axiallength);
maps.canvasSize = size(ref.density_map);

% Foveal map. densim may hold up to 4 planes; only plane 1 has data. Read
% only that plane when the file format allows it.
maps.fovea = [];
maps.foveaBox = [];
if row.hasFovea
    mf = matfile(row.fovea);
    densimSize = size(mf, 'densim');
    if ~isequal(densimSize(1:2), maps.canvasSize)
        error('loadAOMaps:foveaCanvas', ...
            ['Subject %s: fovea canvas %s differs from the %s canvas %s. ' ...
            'Registration of mismatched fovea maps is not yet implemented.'], ...
            subject, mat2str(densimSize(1:2)), ref.source, mat2str(maps.canvasSize));
    end
    D = mf.densim(:,:,1);
    D = double(D);
    D(~isfinite(D) | D <= 0) = NaN;
    peak = max(D(:));
    if peak < 1
        error('loadAOMaps:foveaUnits', ...
            ['Subject %s: fovea map peaks at %g, which looks like ' ...
            'cones/µm² rather than cones/deg². Not yet handled.'], subject, peak);
    end
    maps.fovea = D;
    maps.foveaBox = double(mf.imbox);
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
if abs(S.pixelsperdegree - ref.pixelsperdegree) > 1e-6 * ref.pixelsperdegree
    error('loadAOMaps:scaleMismatch', ...
        'Subject %s: %s pixelsperdegree %g differs from %s %g', subject, src, ...
        S.pixelsperdegree, ref.source, ref.pixelsperdegree);
end
end
