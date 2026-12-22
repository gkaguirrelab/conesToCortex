function [junction, allSteps] = summarizeFoveaJunction(options)
% Measure, per direction, how the fovea map meets the confocal map
%
% Legacy (2026-12-22): part of the aim 1 power-law checks, superseded by
% the aim 2 polar model and no longer run as part of a rerun.
%
% Syntax:
%   junction = summarizeFoveaJunction()
%   [junction, allSteps] = summarizeFoveaJunction(resultDir = dirName)
%
% Description:
%   For each subject's combined map (processAOSubject result) and each
%   sector of sectorDeg, compares the outermost 0.05° of fovea values with
%   the innermost 0.05° of confocal values. The step is
%
%       log10(fovea) - log10(confocal) - slope * log10(eFovea / eConfocal)
%
%   i.e. how far the fovea value lies from the confocal value carried
%   inward along the subject's power-law slope (from profileFits.csv,
%   written by plotAOProfileOverview). 0 means the two meet on the line.
%
%   It also counts leaks: fovea values below 0.8x the median fovea value
%   farther out in the same sector, which suggests values from inside the
%   fovea map's own ridge of peak density.
%
%   The table is saved as foveaJunction.csv in resultDir.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   resultDir             - Char or string. Folder of processAOSubject
%                           results. Default aoResultsDir("mapSubjects").
%   outputDir             - Char or string. Where outputs are written (and where
%                           profileFits.csv is read).
%                           Default aoResultsDir("mapGroup").
%   sectorDeg             - Scalar. Sector width, degrees.
%
% Outputs:
%   junction              - Table: subject, nSectors, medianStep, iqrStep
%                           (log10 units), fracLeak, nFoveaPts.
%   allSteps              - Vector of the steps from every sector of every
%                           subject.
%
% Examples:
%{
    [J, steps] = summarizeFoveaJunction();
    fprintf('median fovea/confocal step %.2f\n', 10^median(steps));
%}

arguments
    options.resultDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.sectorDeg (1,1) double {mustBePositive} = 10
end

d = dir(fullfile(options.resultDir, '1*.mat'));
n = numel(d);
fits = readtable(fullfile(options.outputDir, 'profileFits.csv'), 'TextType', 'string');
junction = table(strings(n,1), nan(n,1), nan(n,1), nan(n,1), nan(n,1), nan(n,1), ...
    'VariableNames', {'subject','nSectors','medianStep','iqrStep','fracLeak','nFoveaPts'});
allSteps = [];
w = options.sectorDeg;

for ii = 1:n
    o = load(fullfile(d(ii).folder, d(ii).name), 'combined', 'sourceMap', ...
        'xDeg', 'yDeg', 'subject');
    [X, Y] = meshgrid(o.xDeg, o.yDeg);
    E = hypot(X, Y);
    th = mod(atan2d(Y, X), 360);
    slope = fits.slope(fits.subject == o.subject);
    steps = [];
    leak = 0;
    nf = 0;
    for a = 0 : w : 360 - w
        sec = abs(mod(th - a - w/2 + 180, 360) - 180) <= w/2;
        F = sec & o.sourceMap == 1;
        C = sec & o.sourceMap == 2 & E < 1.5;
        if nnz(F) < 5
            continue
        end
        eF = E(F);
        vF = o.combined(F);
        eb = discretize(eF, 0:0.05:1);
        mb = accumarray(eb, vF, [20 1], @median, -Inf);
        outerMax = flip(cummax(flip(mb)));
        leak = leak + nnz(vF < 0.8 * outerMax(eb));
        nf = nf + numel(vF);
        if nnz(C) < 5 || isempty(slope)
            continue
        end
        eC = E(C);
        vC = o.combined(C);
        fo = max(eF);
        ci = min(eC);
        vfo = median(vF(eF > fo - 0.05));
        vci = median(vC(eC < ci + 0.05));
        steps(end+1) = log10(vfo) - log10(vci) - slope * log10(fo / ci); %#ok<AGROW>
    end
    junction(ii,:) = {string(o.subject), numel(steps), median(steps), iqr(steps), ...
        leak / max(nf, 1), nf};
    allSteps = [allSteps steps]; %#ok<AGROW>
end

if ~isfolder(options.outputDir)
    mkdir(options.outputDir);
end
writetable(junction, fullfile(options.outputDir, 'foveaJunction.csv'));

end
