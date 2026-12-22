function ov = summarizeModalityOverlap(options)
% Measure fovea/confocal and split/confocal density ratios where they overlap
%
% Syntax:
%   ov = summarizeModalityOverlap
%   ov = summarizeModalityOverlap(splitRangeDeg = [1.5 3])
%
% Description:
%   For each subject, compares the cleaned maps of two modalities at the
%   same grid points, where both have data. Because both modalities see
%   the same cones there, any difference is methodological. The median
%   log10 ratio per subject and the median across subjects are
%   returned. The group medians are the fixed offsets used by
%   fitAOPolarModel (decided 2026-12-22): a per-subject fitted offset
%   would also absorb real differences in profile shape between
%   subjects.
%
%   Fovea/confocal uses every grid point where both cleaned maps have
%   data (outside the confocal ridge, inside the fovea patch). Split/
%   confocal uses splitRangeDeg, where the two agree most closely and
%   confocal is not yet affected by rods. The split/confocal ratio is
%   also reported separately for the horizontal and vertical arms, as a
%   check of reliability.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   resultsDir            - Char or string. Folder of per-subject .mat
%                           results. Default aoResultsDir("mapSubjects").
%   outputDir             - Char or string. Where outputs are written.
%                           Default aoResultsDir("mapGroup").
%   splitRangeDeg         - 1x2 vector. Eccentricity range for the
%                           split/confocal ratio (deg).
%   minPoints             - Scalar. Minimum overlapping grid points for
%                           a subject's ratio to be reported.
%   saveOutputs           - Logical. Write modalityOverlap.csv to
%                           outputDir. Default true.
%
% Outputs:
%   ov                    - Struct with fields table (one row per
%                           subject: subject, foveaLog10, nFovea,
%                           splitLog10, nSplit, splitHorizLog10,
%                           splitVertLog10), foveaLog10 and splitLog10
%                           (group medians), foveaScale and splitScale
%                           (10 to those powers).
%
% Examples:
%{
    ov = summarizeModalityOverlap;
    fprintf('fovea x%.3f, split x%.3f\n', ov.foveaScale, ov.splitScale);
%}

arguments
    options.resultsDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.splitRangeDeg (1,2) double = [1.5 3]
    options.minPoints (1,1) double = 50
    options.saveOutputs (1,1) logical = true
end

files = dir(fullfile(options.resultsDir, '1*_O*.mat'));
nSub = numel(files);
T = table('Size', [nSub 7], 'VariableTypes', ...
    ["string" "double" "double" "double" "double" "double" "double"], ...
    'VariableNames', ["subject" "foveaLog10" "nFovea" "splitLog10" ...
    "nSplit" "splitHorizLog10" "splitVertLog10"]);

for i = 1:nSub
    o = load(fullfile(files(i).folder, files(i).name), ...
        'subject', 'maps', 'xDeg', 'yDeg');
    ecc = hypot(o.xDeg, o.yDeg);
    ang = mod(atan2d(o.yDeg, o.xDeg), 360);
    m = o.maps;
    for src = ["fovea" "confocal" "split"]
        if ~isequal(size(m.(src)), size(ecc))
            m.(src) = nan(size(ecc));
        end
    end
    T.subject(i) = string(o.subject);
    T{i, 2:end} = NaN;

    both = isfinite(m.fovea) & isfinite(m.confocal) & ...
        m.fovea > 0 & m.confocal > 0;
    T.nFovea(i) = nnz(both);
    if nnz(both) >= options.minPoints
        T.foveaLog10(i) = median(log10(m.fovea(both)) - ...
            log10(m.confocal(both)));
    end

    both = isfinite(m.split) & isfinite(m.confocal) & ...
        m.split > 0 & m.confocal > 0 & ...
        ecc >= options.splitRangeDeg(1) & ecc <= options.splitRangeDeg(2);
    T.nSplit(i) = nnz(both);
    if nnz(both) >= options.minPoints
        r = log10(m.split) - log10(m.confocal);
        T.splitLog10(i) = median(r(both));
        horiz = min(abs(ang - 0), abs(ang - 360)) < 45 | abs(ang - 180) < 45;
        T.splitHorizLog10(i) = median(r(both & horiz));
        T.splitVertLog10(i) = median(r(both & ~horiz));
    end
end

ov.table = T;
ov.foveaLog10 = median(T.foveaLog10, 'omitnan');
ov.splitLog10 = median(T.splitLog10, 'omitnan');
ov.foveaScale = 10 ^ ov.foveaLog10;
ov.splitScale = 10 ^ ov.splitLog10;

if options.saveOutputs
    if ~isfolder(options.outputDir)
        mkdir(options.outputDir);
    end
    writetable(T, fullfile(options.outputDir, 'modalityOverlap.csv'));
end

end
