function group = summarizeAOGroup(options)
% Summarize combined cone density across subjects by eccentricity and angle
%
% Syntax:
%   group = summarizeAOGroup
%   group = summarizeAOGroup(resultsDir = dirName)
%
% Description:
%   Loads every combined density map saved by processAOSubject and
%   summarizes it across subjects. For each subject the combined map is
%   reduced to median density in log-spaced eccentricity bins, both over
%   all polar angles and within sectors centred on the four principal
%   meridians. A power law (log density linear in log eccentricity) is
%   fitted to each subject's all-angle profile. Polar-angle profiles at
%   chosen eccentricities are expressed relative to each subject's mean
%   density on that ring, so they show anisotropy independent of overall
%   density.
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
%   eccEdgesDeg           - Vector. Eccentricity bin edges (deg).
%   sectorHalfWidthDeg    - Scalar. Half width of meridian sectors (deg).
%   fitRangeDeg           - 1x2 vector. Eccentricity range of the power
%                           law fit (deg).
%   ringEccDeg            - Vector. Eccentricities of the polar-angle
%                           profiles (deg).
%   ringHalfWidthDeg      - Scalar. Half width in eccentricity of each
%                           polar-angle ring (deg).
%   angleBinDeg           - Scalar. Width of polar-angle bins (deg).
%   saveOutputs           - Logical. Write CSVs and a figure to
%                           outputDir. Default true.
%
% Outputs:
%   group                 - Struct with fields subjects, eccCentersDeg,
%                           allAngle (subjects x bins), meridian
%                           (subjects x bins x 4), meridianNames,
%                           fits (table), ringEccDeg, angleCentersDeg,
%                           ringProfiles (subjects x angles x rings).
%
% Examples:
%{
    group = summarizeAOGroup;
%}

arguments
    options.resultsDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.eccEdgesDeg (1,:) double = logspace(log10(0.3), log10(7), 25)
    options.sectorHalfWidthDeg (1,1) double = 15
    options.fitRangeDeg (1,2) double = [0.35 7]
    options.ringEccDeg (1,:) double = [0.75 1.5 3 5]
    options.ringHalfWidthDeg (1,1) double = 0.15
    options.angleBinDeg (1,1) double = 15
    options.saveOutputs (1,1) logical = true
end

files = dir(fullfile(options.resultsDir, '1*_O*.mat'));
nSub = numel(files);
edges = options.eccEdgesDeg;
centers = sqrt(edges(1:end-1) .* edges(2:end));
nBin = numel(centers);
meridianAngles = [0 90 180 270];
meridianNames = ["nasal" "superior" "temporal" "inferior"];
angleEdges = 0:options.angleBinDeg:360;
angleCenters = angleEdges(1:end-1) + options.angleBinDeg/2;
nRing = numel(options.ringEccDeg);

subjects = strings(nSub, 1);
allAngle = NaN(nSub, nBin);
meridian = NaN(nSub, nBin, 4);
ringProfiles = NaN(nSub, numel(angleCenters), nRing);
slope = NaN(nSub, 1); densityAt1 = NaN(nSub, 1); rmsFit = NaN(nSub, 1);

for s = 1:nSub
    o = load(fullfile(files(s).folder, files(s).name), ...
        'subject', 'combined', 'xDeg', 'yDeg');
    subjects(s) = string(o.subject);
    ecc = hypot(o.xDeg, o.yDeg);
    ang = mod(atan2d(o.yDeg, o.xDeg), 360);
    D = o.combined;
    ok = isfinite(D) & D > 0;

    for b = 1:nBin
        inBin = ok & ecc >= edges(b) & ecc < edges(b+1);
        allAngle(s, b) = median(D(inBin));
        for m = 1:4
            dAng = abs(mod(ang - meridianAngles(m) + 180, 360) - 180);
            inSec = inBin & dAng <= options.sectorHalfWidthDeg;
            if nnz(inSec) >= 5
                meridian(s, b, m) = median(D(inSec));
            end
        end
    end

    inFit = isfinite(allAngle(s, :)) & centers >= options.fitRangeDeg(1) ...
        & centers <= options.fitRangeDeg(2);
    if nnz(inFit) >= 5
        p = polyfit(log10(centers(inFit)), log10(allAngle(s, inFit)), 1);
        slope(s) = p(1);
        densityAt1(s) = 10^p(2);
        rmsFit(s) = sqrt(mean((polyval(p, log10(centers(inFit))) ...
            - log10(allAngle(s, inFit))).^2));
    end

    for r = 1:nRing
        inRing = ok & abs(ecc - options.ringEccDeg(r)) <= ...
            options.ringHalfWidthDeg;
        ringMean = mean(D(inRing));
        for a = 1:numel(angleCenters)
            inA = inRing & ang >= angleEdges(a) & ang < angleEdges(a+1);
            if nnz(inA) >= 5
                ringProfiles(s, a, r) = median(D(inA)) / ringMean;
            end
        end
    end
end

fits = table(subjects, slope, densityAt1, rmsFit, ...
    'VariableNames', {'subject', 'slope', 'densityAt1Deg', 'rmsLog10'});

group = struct('subjects', subjects, 'eccCentersDeg', centers, ...
    'allAngle', allAngle, 'meridian', meridian, ...
    'meridianNames', meridianNames, 'fits', fits, ...
    'ringEccDeg', options.ringEccDeg, 'angleCentersDeg', angleCenters, ...
    'ringProfiles', ringProfiles);

if options.saveOutputs
    if ~isfolder(options.outputDir)
        mkdir(options.outputDir);
    end
    writetable(fits, fullfile(options.outputDir, 'groupFits.csv'));
    T = table(centers', sum(isfinite(allAngle))', ...
        median(allAngle, 'omitnan')', ...
        prctile(allAngle, 25)', prctile(allAngle, 75)', ...
        (std(allAngle, 'omitnan') ./ mean(allAngle, 'omitnan'))', ...
        'VariableNames', {'eccDeg', 'nSubjects', 'median', 'q25', ...
        'q75', 'cv'});
    for m = 1:4
        T.(meridianNames(m)) = median(meridian(:, :, m), 'omitnan')';
    end
    writetable(T, fullfile(options.outputDir, 'groupProfile.csv'));
    plotGroup(group, fullfile(options.outputDir, 'groupSummary.png'));
end

end


function plotGroup(group, outFile)
% Four panels: all-angle profiles, meridian profiles, meridian ratios,
% and polar-angle profiles.
c = group.eccCentersDeg;
cols = lines(4);
f = figure('Visible', 'off', 'Position', [0 0 1300 950]);

ax = subplot(2, 2, 1); hold(ax, 'on');
plot(ax, c, group.allAngle', 'Color', [0.75 0.75 0.75]);
plot(ax, c, median(group.allAngle, 'omitnan'), 'k', 'LineWidth', 2.5);
set(ax, 'XScale', 'log', 'YScale', 'log'); grid(ax, 'on');
xlabel(ax, 'Eccentricity (deg)'); ylabel(ax, 'Cones / deg^2');
title(ax, sprintf('All angles, %d subjects (grey) and median', ...
    numel(group.subjects)));

ax = subplot(2, 2, 2); hold(ax, 'on');
for m = 1:4
    plot(ax, c, median(group.meridian(:, :, m), 'omitnan'), ...
        'Color', cols(m, :), 'LineWidth', 2);
end
set(ax, 'XScale', 'log', 'YScale', 'log'); grid(ax, 'on');
legend(ax, group.meridianNames, 'Location', 'southwest');
xlabel(ax, 'Eccentricity (deg)'); ylabel(ax, 'Cones / deg^2');
title(ax, 'Group median by meridian (\pm15°)');

ax = subplot(2, 2, 3); hold(ax, 'on');
M = group.meridian;
ratios = {M(:,:,1)./M(:,:,3), M(:,:,2)./M(:,:,4), ...
    (M(:,:,1)+M(:,:,3))./(M(:,:,2)+M(:,:,4))};
names = ["nasal / temporal", "superior / inferior", ...
    "horizontal / vertical"];
for k = 1:3
    plot(ax, c, median(ratios{k}, 'omitnan'), 'LineWidth', 2);
end
yline(ax, 1, 'k:');
set(ax, 'XScale', 'log'); grid(ax, 'on');
legend(ax, names, 'Location', 'northwest');
xlabel(ax, 'Eccentricity (deg)'); ylabel(ax, 'Ratio (median of subjects)');
title(ax, 'Meridian asymmetries');

ax = subplot(2, 2, 4); hold(ax, 'on');
rc = parula(numel(group.ringEccDeg) + 1);
for r = 1:numel(group.ringEccDeg)
    plot(ax, group.angleCentersDeg, ...
        median(group.ringProfiles(:, :, r), 'omitnan'), '-o', ...
        'Color', rc(r, :), 'LineWidth', 1.5, 'MarkerSize', 4);
end
yline(ax, 1, 'k:');
xlim(ax, [0 360]); xticks(ax, 0:45:360); grid(ax, 'on');
legend(ax, compose('%.2g°', group.ringEccDeg), 'Location', 'south');
xlabel(ax, 'Polar angle (deg; 0 nasal, 90 superior)');
ylabel(ax, 'Density / ring mean');
title(ax, 'Polar-angle profile (group median)');

exportgraphics(f, outFile, 'Resolution', 110);
close(f);
end
