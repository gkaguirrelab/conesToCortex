function summary = runAOAllSubjects(options)
% Run processAOSubject on every subject and tabulate quality metrics
%
% Syntax:
%   summary = runAOAllSubjects()
%   summary = runAOAllSubjects(outputDir = dirName)
%
% Description:
%   Processes each subject returned by listAOSubjects with
%   processAOSubject (default options), saving each subject's result and
%   diagnostic figure to outputDir. A subject that raises an error is
%   recorded and skipped. The summary table is saved as summary.mat and
%   summary.csv in outputDir.
%
%   Metrics per subject:
%     centerOffsetDeg     - ring-fit center minus the stored fovea_coords
%                           (confocal, or split if no confocal), degrees
%     ringRadiusDeg,      - radius and RMS residual of the circle fit to
%     ringResidualDeg       the ridge of peak density
%     foveaOffsetDeg      - [x y] of the fovea map's own ring center minus
%                           the center used (NaN if it could not be fit)
%     confRidgeDeg,       - median eccentricity of the ridge of peak
%     foveaRidgeDeg         density in the confocal and fovea maps
%     medianGapDeg,       - in 5° sectors, the gap between the outermost
%     fracSectorsGap        fovea value and innermost confocal value in the
%                           combined map: median, and fraction > 0.05°
%     fracSectorsNoFovea  - fraction of sectors with no fovea value
%     foveaScale          - fovea canvas size / montage canvas size
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   dataRoot              - Char or string. The TOME_c2cx folder.
%   outputDir             - Char or string. Where each subject's
%                           <subject>.mat and .png are written. Default
%                           aoResultsDir("mapSubjects").
%   summaryDir            - Char or string. Where summary.csv and
%                           summary.mat are written. Default
%                           aoResultsDir("mapGroup").
%   subjects              - String array. Subjects to run; default all.
%
% Outputs:
%   summary               - Table, one row per subject.
%
% Examples:
%{
    summary = runAOAllSubjects();
    disp(summary(~summary.ok, {'subject','error'}));
%}

arguments
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.summaryDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.subjects string = string.empty
end

T = listAOSubjects(dataRoot = options.dataRoot);
subjects = T.subject;
if ~isempty(options.subjects)
    subjects = options.subjects(:);
end
n = numel(subjects);

summary = table(subjects, false(n,1), strings(n,1), nan(n,1), nan(n,1), ...
    nan(n,1), nan(n,2), nan(n,1), nan(n,1), nan(n,1), nan(n,1), nan(n,1), ...
    nan(n,1), 'VariableNames', {'subject','ok','error','centerOffsetDeg', ...
    'ringRadiusDeg','ringResidualDeg','foveaOffsetDeg','confRidgeDeg', ...
    'foveaRidgeDeg','medianGapDeg','fracSectorsGap','fracSectorsNoFovea', ...
    'foveaScale'});

for ii = 1:n
    sub = subjects(ii);
    try
        out = processAOSubject(sub, dataRoot = options.dataRoot, ...
            outputDir = options.outputDir);
        ce = out.centerEstimates;
        stored = ce.storedConfocal;
        if isempty(stored)
            stored = ce.storedSplit;
        end
        summary.centerOffsetDeg(ii) = norm(ce.ring - stored) / out.pixelsPerDeg;
        summary.ringRadiusDeg(ii) = ce.ringRadiusDeg;
        summary.ringResidualDeg(ii) = ce.ringResidualDeg;
        summary.foveaOffsetDeg(ii,:) = out.foveaOffsetDeg;
        summary.foveaScale(ii) = out.foveaScale;
        if ~isempty(out.cleanInfo.confocal)
            summary.confRidgeDeg(ii) = median(out.cleanInfo.confocal.ridgeEccDeg, 'omitnan');
        end
        if ~isempty(out.cleanInfo.fovea)
            summary.foveaRidgeDeg(ii) = median(out.cleanInfo.fovea.ridgeEccDeg, 'omitnan');
        end
        [gaps, noFovea] = junctionGaps(out);
        summary.medianGapDeg(ii) = median(gaps, 'omitnan');
        summary.fracSectorsGap(ii) = mean(gaps > 0.05);
        summary.fracSectorsNoFovea(ii) = mean(noFovea);
        summary.ok(ii) = true;
    catch err
        summary.error(ii) = string(err.message);
    end
    fprintf('%s (%d/%d) %s\n', sub, ii, n, summary.error(ii));
end

if ~isfolder(options.summaryDir)
    mkdir(options.summaryDir);
end
save(fullfile(options.summaryDir, 'summary.mat'), 'summary');
writetable(summary, fullfile(options.summaryDir, 'summary.csv'));

end


%% Local functions

function [gaps, noFovea] = junctionGaps(out)
% Gap between fovea and confocal data in 5° sectors of the combined map
[X, Y] = meshgrid(out.xDeg, out.yDeg);
E = hypot(X, Y);
th = mod(atan2d(Y, X), 360);
gaps = nan(1, 72);
noFovea = false(1, 72);
for k = 1:72
    sec = abs(mod(th - (k-1)*5 + 180, 360) - 180) < 2.5;
    fo = max(E(sec & out.sourceMap == 1));
    ci = min(E(sec & out.sourceMap == 2));
    if isempty(ci)
        continue
    end
    if isempty(fo)
        noFovea(k) = true;
        fo = 0;
    end
    gaps(k) = max(0, ci - fo - 0.025);
end
end
