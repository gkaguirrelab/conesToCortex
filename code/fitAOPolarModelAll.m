function T = fitAOPolarModelAll(options)
% Fit the polar cone density model to every subject's combined map
%
% Syntax:
%   T = fitAOPolarModelAll
%   T = fitAOPolarModelAll(resultsDir = dirName, saveOutputs = false)
%
% Description:
%   Loads each combined map saved by processAOSubject, fits
%   aoDensityModel with fitAOPolarModel (fovea and split data put on
%   the confocal scale with fixed ratios), and collects the parameters,
%   fit quality and derived densities in one table. Derived values:
%   mean density over polar angle at reference eccentricities (the
%   model averaged over 0–359°; inside the oblique taper this is the
%   eccentricity function alone, beyond it the flattened cos 4θ term
%   adds A4) and density on each principal meridian at the same
%   eccentricities.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes). Beyond about 2.5° the data cover only the
%   principal meridians.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   resultsDir            - Char or string. Folder of per-subject .mat
%                           results. Default aoResultsDir("mapSubjects").
%   outputDir             - Char or string. Where outputs are written.
%                           Default aoResultsDir("modelGroup").
%   foveaScale            - Scalar. Passed to fitAOPolarModel.
%   splitScale            - Scalar. Passed to fitAOPolarModel.
%   refEccDeg             - Vector. Eccentricities for derived densities
%                           (deg).
%   saveOutputs           - Logical. Write polarModelFits.csv,
%                           polarModelFits.mat and polarModelFits.png to
%                           outputDir. Default true.
%
% Outputs:
%   T                     - Table, one row per subject: subject, the 12
%                           model parameters, rmsLog10, nCells,
%                           exitflag, meanDensity_<e>deg and
%                           <meridian>_<e>deg for each refEccDeg.
%
% Examples:
%{
    T = fitAOPolarModelAll;
%}

arguments
    options.resultsDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("modelGroup")
    options.foveaScale (1,1) double = 1.046
    options.splitScale (1,1) double = 0.945
    options.refEccDeg (1,:) double = [0.5 1 2 4 6]
    options.saveOutputs (1,1) logical = true
end

files = dir(fullfile(options.resultsDir, '1*_O*.mat'));
nSub = numel(files);
fits = cell(nSub, 1);
subjects = strings(nSub, 1);
for i = 1:nSub
    o = load(fullfile(files(i).folder, files(i).name), ...
        'subject', 'combined', 'sourceMap', 'xDeg', 'yDeg');
    subjects(i) = string(o.subject);
    fits{i} = fitAOPolarModel(o.combined, o.xDeg, o.yDeg, ...
        sourceMap = o.sourceMap, foveaScale = options.foveaScale, ...
        splitScale = options.splitScale);
    fprintf('%s  rms %.4f  cells %d\n', subjects(i), ...
        fits{i}.rmsLog10, fits{i}.nCells);
end

paramNames = fits{1}.paramNames;
P = cell2mat(cellfun(@(f) f.p, fits, 'UniformOutput', false));
T = array2table(P, 'VariableNames', cellstr(paramNames));
T = addvars(T, subjects, 'Before', 1, 'NewVariableNames', 'subject');
T.rmsLog10 = cellfun(@(f) f.rmsLog10, fits);
T.nCells = cellfun(@(f) f.nCells, fits);
T.exitflag = cellfun(@(f) f.exitflag, fits);

meridians = ["nasal" "superior" "temporal" "inferior"];
for e = options.refEccDeg
    tag = strrep(sprintf('%gdeg', e), '.', 'p');
    angles = 0:1:359;
    T.("meanDensity_" + tag) = arrayfun(@(i) mean(aoDensityModel( ...
        e + 0*angles, angles, P(i,:))), (1:nSub)');
    for k = 1:4
        T.(meridians(k) + "_" + tag) = arrayfun(@(i) ...
            aoDensityModel(e, (k-1)*90, P(i,:)), (1:nSub)');
    end
end

if options.saveOutputs
    if ~isfolder(options.outputDir)
        mkdir(options.outputDir);
    end
    writetable(T, fullfile(options.outputDir, 'polarModelFits.csv'));
    save(fullfile(options.outputDir, 'polarModelFits.mat'), ...
        'T', 'fits', 'subjects');
    fig = plotFits(P, fits, T, meridians, options);
    exportgraphics(fig, fullfile(options.outputDir, ...
        'polarModelFits.png'), 'Resolution', 110);
    close(fig);
end

end

function fig = plotFits(P, fits, T, meridians, options)
% Group figure: meridian profiles, polar amplitudes, residuals, RMS
fig = figure('Visible', 'off', 'Position', [0 0 1400 1000]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
eGrid = logspace(log10(0.2), log10(7), 60);
pMed = median(P, 1);
cols = lines(4);

ax = nexttile(tl);
hold(ax, 'on');
for k = 1:4
    th = (k-1) * 90;
    D = zeros(size(P,1), numel(eGrid));
    for i = 1:size(P,1)
        D(i,:) = aoDensityModel(eGrid, th + 0*eGrid, P(i,:));
    end
    plot(ax, eGrid, median(D, 1), 'Color', cols(k,:), 'LineWidth', 2, ...
        'DisplayName', meridians(k));
end
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Cone density (cones/deg²)');
title(ax, 'Median of subject fits on each meridian');
legend(ax, 'Location', 'southwest');
grid(ax, 'on');

ax = nexttile(tl);
hold(ax, 'on');
compNames = ["cos θ (N−T)" "sin θ (S−I)" "cos 2θ (H−V)" "cos 4θ (mer−obl)"];
L = log10(eGrid);
for k = 1:4
    A = P(:, 5+k) + P(:, 9+k) .* L;
    plot(ax, eGrid, median(A, 1), 'Color', cols(k,:), 'LineWidth', 2, ...
        'DisplayName', compNames(k));
    plot(ax, eGrid, prctile(A, 25, 1), ':', 'Color', cols(k,:), ...
        'HandleVisibility', 'off');
    plot(ax, eGrid, prctile(A, 75, 1), ':', 'Color', cols(k,:), ...
        'HandleVisibility', 'off');
end
xline(ax, 2.5, 'k--', 'arms only', 'HandleVisibility', 'off');
yline(ax, 0, 'k-', 'HandleVisibility', 'off');
set(ax, 'XScale', 'log');
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Fractional modulation');
title(ax, 'Polar-angle amplitudes (median, IQR dotted)');
legend(ax, 'Location', 'northwest');
grid(ax, 'on');

ax = nexttile(tl);
C = cell2mat(cellfun(@(f) f.cells(:, {'eccDeg', 'residual'}), fits, ...
    'UniformOutput', false));
[g, ec] = findgroups(C.eccDeg);
plot(ax, ec, splitapply(@median, C.residual, g), 'k-o', ...
    'MarkerSize', 4);
hold(ax, 'on');
plot(ax, ec, splitapply(@(r) prctile(r, 25), C.residual, g), 'k:');
plot(ax, ec, splitapply(@(r) prctile(r, 75), C.residual, g), 'k:');
yline(ax, 0);
set(ax, 'XScale', 'log');
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Residual, data − fit (log_{10})');
title(ax, 'Residuals across all subjects and angles');
grid(ax, 'on');

ax = nexttile(tl);
histogram(ax, T.rmsLog10, 15);
xlabel(ax, 'RMS residual per subject (log_{10})');
ylabel(ax, 'Subjects');
title(ax, sprintf('Fit quality: median %.3f', median(T.rmsLog10)));
grid(ax, 'on');

title(tl, sprintf(['Polar cone density model, %d subjects, confocal ' ...
    'scale (fovea ÷%.3f, split ÷%.3f; median a1 %.0f, τ1 %.2f°, ' ...
    'a2 %.0f, e0 %.2f°, k %.2f)'], size(P,1), options.foveaScale, ...
    options.splitScale, pMed(1), pMed(2), pMed(3), pMed(4), pMed(5)));
end
