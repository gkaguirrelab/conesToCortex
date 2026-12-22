function figFiles = plotAOModelGroup(options)
% Figures of the group cone density data and polar model fits
%
% Syntax:
%   figFiles = plotAOModelGroup
%   figFiles = plotAOModelGroup(resultsDir = dirName, format = "pdf")
%
% Description:
%   Makes the group figures for the polar cone density model, following
%   the figure set of the prior analysis (retinaTOMEAnalysis
%   groupModelFitFigures and polarModelFigures), adapted to the current
%   data and model. Reads polarModelFits.mat written by
%   fitAOPolarModelAll.
%
%   "Group data" is the mean over subjects of each polar cell's median
%   log10 density (on the confocal scale), using cells present in at
%   least minSubjects subjects. "Group fit" is the mean over subjects of
%   each subject's fitted log10 density, so data and fit are averaged
%   the same way. Fits are shown only over the fitted eccentricity range.
%
%   Figures (file name prefix in brackets):
%     01 [modelComponents]   Each polar-angle component with its
%                            eccentricity-dependent amplitude (median
%                            parameters), their sum, and the amplitude
%                            functions across subjects.
%     02 [polarSurface]      Group data (points) and fit (surface) over
%                            eccentricity and polar angle.
%     03 [cartesianSurface]  The same in retinal (x, y) coordinates.
%     04 [polarImages]       Group data, fit and residual as images
%                            over log eccentricity and polar angle.
%     05 [byPolarAngle]      Density against polar angle at several
%                            eccentricities.
%     06 [byMeridian]        Data and fit along each principal meridian,
%                            with the spread across subjects.
%     07 [subjectFits]       Every subject's fit along each meridian,
%                            with Curcio et al. (1990) if available.
%     08 [weightMap]         Number of subjects with data in each cell.
%     09 [distributions]     Histograms across subjects: cone count
%                            within the fitted range, density at 1°,
%                            fit RMS.
%     10 [extrapolation]     Model beyond the data, to extrapEccDeg:
%                            meridians and obliques with the oblique and
%                            periphery tapers marked, and Curcio et al.
%                            (1990) if available.
%
%   The Curcio reference in figure 07 is drawn only if
%   getSplineFitToConeDensitySqDegVisual (rgcDisplacementMap project) is
%   on the path.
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
%   resultsDir            - Char or string. Folder holding
%                           polarModelFits.mat. Default results/aoMaps.
%   figDir                - Char or string. Output folder. Default
%                           <resultsDir>/figures.
%   format                - "png" or "pdf".
%   minSubjects           - Scalar. Minimum subjects for a group cell.
%   ringEccDeg            - Vector. Eccentricities for figure 05 (deg).
%   extrapEccDeg          - Scalar. Outer eccentricity of figure 10.
%   countRangeDeg         - 1x2 vector. Eccentricity range for the cone
%                           count in figure 09 (deg).
%
% Outputs:
%   figFiles              - String array of the files written.
%
% Examples:
%{
    figFiles = plotAOModelGroup;
%}

arguments
    options.resultsDir {mustBeTextScalar} = ...
        fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'results', 'aoMaps')
    options.figDir {mustBeTextScalar} = ""
    options.format (1,1) string {mustBeMember(options.format, ...
        ["png" "pdf"])} = "png"
    options.minSubjects (1,1) double = 5
    options.ringEccDeg (1,:) double = [0.3 0.5 1 2 4 6]
    options.countRangeDeg (1,2) double = [0.3 6]
    options.extrapEccDeg (1,1) double = 20
end

figDir = string(options.figDir);
if figDir == ""
    figDir = fullfile(options.resultsDir, 'figures');
end
if ~isfolder(figDir)
    mkdir(figDir);
end

S = load(fullfile(options.resultsDir, 'polarModelFits.mat'));
nSub = numel(S.fits);
P = S.T{:, cellstr(S.fits{1}.paramNames)};
G = groupCells(S.fits, options.minSubjects);
mLabels = ["Nasal" "Superior" "Temporal" "Inferior" "Nasal"];
mAngles = [0 90 180 270 360];
eRange = [min(G.ecc) max(G.ecc)];

% Fine support for surfaces
eFine = logspace(log10(eRange(1)), log10(eRange(2)), 80);
aFine = 0:5:360;
[E, A] = meshgrid(eFine, aFine);
logFit = zeros([size(E) nSub]);
for i = 1:nSub
    logFit(:,:,i) = log10(aoDensityModel(E, A, P(i,:)));
end
meanLogFit = mean(logFit, 3);

figFiles = strings(0);
save1 = @(fig, name) saveFig(fig, figDir, name, options.format);

%% 01 Model components
fig = figure('Visible', 'off', 'Position', [0 0 1500 900]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact');
pMed = median(P, 1);
compNames = ["cos θ: nasal − temporal" "sin θ: superior − inferior" ...
    "cos 2θ: horizontal − vertical" ...
    "cos 4θ: meridians − obliques (tapered 2.2–3.2°)"];
[~, comps] = aoDensityModel(E, A, pMed);
total = zeros(size(E));
for k = 1:4
    comp = comps{k};
    total = total + comp;
    ax = nexttile(tl);
    polarSurf(ax, E, A, comp, mAngles, mLabels);
    zlabel(ax, 'Density modulation');
    zlim(ax, [-0.15 0.15]);
    clim(ax, [-0.15 0.15]);
    title(ax, compNames(k));
end
ax = nexttile(tl);
polarSurf(ax, E, A, total, mAngles, mLabels);
zlabel(ax, 'Density modulation');
clim(ax, [-0.15 0.15]);
title(ax, 'Sum: polar modulation m(e,θ)');
ax = nexttile(tl);
hold(ax, 'on');
cols = lines(4);
for k = 1:4
    amp = P(:, 5+k) + P(:, 9+k) .* log10(eFine);
    plot(ax, eFine, median(amp, 1), 'Color', cols(k,:), ...
        'LineWidth', 2, 'DisplayName', extractBefore(compNames(k), ':'));
    if k == 4
        xregion(ax, 2.2, 3.2, 'FaceColor', cols(4,:), 'FaceAlpha', 0.08, ...
            'HandleVisibility', 'off');
    end
    fill(ax, [eFine fliplr(eFine)], ...
        [prctile(amp, 25, 1) fliplr(prctile(amp, 75, 1))], ...
        cols(k,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
end
xline(ax, 2.5, 'k--', 'arms only', 'HandleVisibility', 'off');
yline(ax, 0, 'k-', 'HandleVisibility', 'off');
set(ax, 'XScale', 'log');
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Amplitude');
title(ax, 'Amplitude functions (median, IQR)');
legend(ax, 'Location', 'northwest');
grid(ax, 'on');
title(tl, sprintf(['Polar-angle components of the model ' ...
    '(median parameters of %d subjects)'], nSub));
figFiles(end+1) = save1(fig, "01_modelComponents");

%% 02 Polar surface: group data and fit
fig = figure('Visible', 'off', 'Position', [0 0 1000 750]);
ax = axes(fig);
polarSurf(ax, E, A, 10.^meanLogFit, mAngles, mLabels);
hold(ax, 'on');
plot3(ax, log10(G.ecc), G.angle, 10.^G.meanLog, '.k', 'MarkerSize', 8);
set(ax, 'ZScale', 'log');
zlabel(ax, 'Density (cones/deg²)');
title(ax, sprintf('Group data (points) and model fit (surface), %d subjects', nSub));
figFiles(end+1) = save1(fig, "02_polarSurface");

%% 03 Cartesian surface
fig = figure('Visible', 'off', 'Position', [0 0 1000 800]);
ax = axes(fig);
X = E .* cosd(A);
Y = E .* sind(A);
surf(ax, X, Y, 10.^meanLogFit, 'FaceAlpha', 0.5, 'EdgeColor', 'none');
hold(ax, 'on');
plot3(ax, G.ecc .* cosd(G.angle), G.ecc .* sind(G.angle), ...
    10.^G.meanLog, '.k', 'MarkerSize', 8);
set(ax, 'ZScale', 'log');
xlabel(ax, 'x (deg, + nasal)');
ylabel(ax, 'y (deg, + superior)');
zlabel(ax, 'Density (cones/deg²)');
view(ax, -140, 22);
colormap(ax, parula);
title(ax, 'Group data and fit in retinal coordinates (right-eye view)');
figFiles(end+1) = save1(fig, "03_cartesianSurface");

%% 04 Polar images: data, fit, residual
fig = figure('Visible', 'off', 'Position', [0 0 1500 500]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
[dataIm, fitIm, eC, aC] = cellImages(G);
lims = [min(dataIm(:), [], 'omitnan') max(dataIm(:), [], 'omitnan')];
ims = {dataIm, fitIm, dataIm - fitIm};
ttl = ["Group data (log_{10} cones/deg²)" "Group fit" "Residual (data − fit)"];
for k = 1:3
    ax = nexttile(tl);
    h = imagesc(ax, log10(eC), aC, ims{k});
    set(h, 'AlphaData', ~isnan(ims{k}));
    set(ax, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]);
    yticks(ax, mAngles);
    yticklabels(ax, mLabels);
    xt = [0.2 0.5 1 2 5];
    xticks(ax, log10(xt));
    xticklabels(ax, string(xt));
    xlabel(ax, 'Eccentricity (deg)');
    if k < 3
        clim(ax, lims);
        colormap(ax, parula);
    else
        clim(ax, [-0.05 0.05]);
        colormap(ax, redblue());
    end
    colorbar(ax);
    title(ax, ttl(k));
end
title(tl, sprintf('Polar form, cells with ≥%d subjects', options.minSubjects));
figFiles(end+1) = save1(fig, "04_polarImages");

%% 05 Density by polar angle at several eccentricities
fig = figure('Visible', 'off', 'Position', [0 0 1000 700]);
ax = axes(fig);
hold(ax, 'on');
cols = turbo(numel(options.ringEccDeg) + 1);
for r = 1:numel(options.ringEccDeg)
    [~, b] = min(abs(log10(eC) - log10(options.ringEccDeg(r))));
    plot(ax, aC, 10.^dataIm(:, b), 'o', 'Color', cols(r,:), ...
        'MarkerFaceColor', cols(r,:), 'MarkerSize', 4, ...
        'HandleVisibility', 'off');
    [~, bf] = min(abs(eFine - eC(b)));
    plot(ax, aFine, 10.^meanLogFit(:, bf), '-', 'Color', cols(r,:), ...
        'LineWidth', 1.5, 'DisplayName', sprintf('%.2g°', eC(b)));
end
set(ax, 'YScale', 'log');
xticks(ax, mAngles);
xticklabels(ax, mLabels);
xlim(ax, [0 360]);
ylabel(ax, 'Density (cones/deg²)');
legend(ax, 'Location', 'eastoutside');
grid(ax, 'on');
title(ax, {'Density across polar angle: group data (points) and fit (lines)', ...
    'Beyond ~2.5° data exist only on the principal meridians; the meridian−oblique term is tapered off over 2.2–3.2°'});
figFiles(end+1) = save1(fig, "05_byPolarAngle");

%% 06 Data and fit by meridian
fig = figure('Visible', 'off', 'Position', [0 0 1100 850]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
for m = 1:4
    ax = nexttile(tl);
    hold(ax, 'on');
    % The two angle bins either side of the meridian (±15°)
    ai = find(abs(mod(aC - mAngles(m) + 180, 360) - 180) < 15);
    sub = squeeze(mean(G.cube(:, :, ai), 3, 'omitnan'));
    q = prctile(sub, [25 75], 1);
    okq = all(isfinite(q), 1) & sum(isfinite(sub), 1) >= options.minSubjects;
    fill(ax, [eC(okq) fliplr(eC(okq))], 10.^[q(1,okq) fliplr(q(2,okq))], ...
        [0.6 0.6 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none', ...
        'DisplayName', 'data IQR');
    meanSub = mean(sub, 1, 'omitnan');
    meanSub(sum(isfinite(sub), 1) < options.minSubjects) = NaN;
    plot(ax, eC, 10.^meanSub, '.k', 'MarkerSize', 14, ...
        'DisplayName', 'data mean');
    [~, af] = min(abs(aFine - mAngles(m)));
    plot(ax, eFine, 10.^meanLogFit(af, :), '-r', 'LineWidth', 1.5, ...
        'DisplayName', 'fit');
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'Eccentricity (deg)');
    ylabel(ax, 'Density (cones/deg²)');
    title(ax, mLabels(m) + " meridian (data within ±15°)");
    grid(ax, 'on');
    if m == 1
        legend(ax, 'Location', 'southwest');
    end
end
title(tl, 'Group data and fit along the principal meridians');
figFiles(end+1) = save1(fig, "06_byMeridian");

%% 07 Individual subject fits by meridian
fig = figure('Visible', 'off', 'Position', [0 0 1100 850]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
curcio = curcioReference(mAngles(1:4));
for m = 1:4
    ax = nexttile(tl);
    hold(ax, 'on');
    for i = 1:nSub
        plot(ax, eFine, aoDensityModel(eFine, mAngles(m) + 0*eFine, P(i,:)), ...
            '-', 'Color', [0 0 0 0.25], 'HandleVisibility', 'off');
    end
    if ~isempty(curcio)
        plot(ax, eFine, curcio{m}(eFine), '-r', 'LineWidth', 3, ...
            'DisplayName', 'Curcio et al. 1990');
        legend(ax, 'Location', 'southwest');
    end
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlabel(ax, 'Eccentricity (deg)');
    ylabel(ax, 'Density (cones/deg²)');
    title(ax, mLabels(m) + " meridian: subject fits");
    grid(ax, 'on');
end
title(tl, sprintf('Model fits for %d subjects', nSub));
figFiles(end+1) = save1(fig, "07_subjectFits");

%% 08 Weight map
fig = figure('Visible', 'off', 'Position', [0 0 800 600]);
ax = axes(fig);
nIm = squeeze(sum(isfinite(G.cube), 1))';
imagesc(ax, log10(eC), aC, nIm);
set(ax, 'YDir', 'normal');
yticks(ax, mAngles);
yticklabels(ax, mLabels);
xt = [0.2 0.5 1 2 5];
xticks(ax, log10(xt));
xticklabels(ax, string(xt));
xlabel(ax, 'Eccentricity (deg)');
colorbar(ax);
title(ax, 'Number of subjects with data in each polar cell');
figFiles(end+1) = save1(fig, "08_weightMap");

%% 09 Distributions across subjects
fig = figure('Visible', 'off', 'Position', [0 0 1400 450]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
count = zeros(nSub, 1);
for i = 1:nSub
    f = @(e, a) aoDensityModel(e, a, P(i,:)) .* e .* (pi/180);
    count(i) = integral2(f, options.countRangeDeg(1), ...
        options.countRangeDeg(2), 0, 360);
end
ax = nexttile(tl);
histogram(ax, count / 1e3, 12);
xlabel(ax, sprintf('Cones within %.2g–%.2g° (thousands)', ...
    options.countRangeDeg));
ylabel(ax, 'Subjects');
ax = nexttile(tl);
histogram(ax, S.T.meanDensity_1deg, 12);
xlabel(ax, 'Mean density at 1° (cones/deg²)');
ylabel(ax, 'Subjects');
ax = nexttile(tl);
histogram(ax, S.T.rmsLog10, 12);
xlabel(ax, 'Fit RMS (log_{10})');
ylabel(ax, 'Subjects');
title(tl, 'Distributions across subjects');
figFiles(end+1) = save1(fig, "09_distributions");


%% 10 Extrapolation beyond the data
fig = figure('Visible', 'off', 'Position', [0 0 1300 600]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
eExt = logspace(log10(0.2), log10(options.extrapEccDeg), 120);
angSet = [0 45 90 135 180 225 270 315];
angCols = [lines(4); 0.55*ones(4,3)];
angOrder = [1 5 2 6 3 7 4 8];
logExt = zeros(nSub, numel(eExt), numel(angSet));
for i = 1:nSub
    for k = 1:numel(angSet)
        logExt(i,:,k) = log10(aoDensityModel(eExt, angSet(k) + 0*eExt, P(i,:)));
    end
end
meanExt = squeeze(mean(logExt, 1));
ax = nexttile(tl);
hold(ax, 'on');
names = ["Nasal" "Superior" "Temporal" "Inferior"];
for k = 1:numel(angSet)
    if mod(angSet(k), 90) == 0
        st = '-'; nm = names(angSet(k)/90 + 1);
    else
        st = ':'; nm = sprintf('%d° (oblique)', angSet(k));
    end
    plot(ax, eExt, 10.^meanExt(:,k), st, 'Color', angCols(angOrder(k),:), ...
        'LineWidth', 1.5, 'DisplayName', nm);
end
if ~isempty(curcio)
    plot(ax, eExt, curcio{1}(eExt), '-r', 'LineWidth', 2.5, ...
        'DisplayName', 'Curcio 1990, nasal');
end
shadeZones(ax);
set(ax, 'XScale', 'log', 'YScale', 'log');
xlim(ax, eExt([1 end]));
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Density (cones/deg²)');
legend(ax, 'Location', 'southwest', 'NumColumns', 2);
grid(ax, 'on');
title(ax, 'Group model (mean of subject fits in log)');
ax = nexttile(tl);
hold(ax, 'on');
rel = meanExt - log10(mean(10.^meanExt, 2));
for k = 1:numel(angSet)
    if mod(angSet(k), 90) == 0, st = '-'; else, st = ':'; end
    plot(ax, eExt, 100 * (10.^rel(:,k) - 1), st, ...
        'Color', angCols(angOrder(k),:), 'LineWidth', 1.5);
end
shadeZones(ax);
yline(ax, 0, 'k-');
set(ax, 'XScale', 'log');
xlim(ax, eExt([1 end]));
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Difference from mean over these angles (%)');
grid(ax, 'on');
title(ax, 'Polar-angle variation');
title(tl, {'Model beyond the data', ['Shaded: oblique taper ' ...
    '2.2–3.2° (meridian data only beyond); periphery taper 7–14° (no data)']});
figFiles(end+1) = save1(fig, "10_extrapolation");

end

%% Local functions

function shadeZones(ax)
% Mark the oblique and periphery taper zones
yl = ylim(ax);
xregion(ax, 2.2, 3.2, 'FaceColor', [0.5 0.3 0.8], 'FaceAlpha', 0.1, ...
    'HandleVisibility', 'off');
xregion(ax, 7, 14, 'FaceColor', [0.5 0.5 0.5], 'FaceAlpha', 0.15, ...
    'HandleVisibility', 'off');
ylim(ax, yl);
end

function G = groupCells(fits, minSubjects)
% Stack every subject's polar cells into ecc x angle cubes
allCells = vertcat(fits{:});
allCells = vertcat(allCells.cells);
nE = max(allCells.eccBin);
nA = max(allCells.angleBin);
eccC = accumarray(allCells.eccBin, allCells.eccDeg, [nE 1], @mean, NaN);
angC = accumarray(allCells.angleBin, allCells.angleDeg, [nA 1], @mean, NaN);
% Bins are uniform in log eccentricity and in angle: fill empty bins
eccC = 10 .^ fillLinear(log10(eccC));
angC = fillLinear(angC);
nSub = numel(fits);
cube = nan(nSub, nE, nA);
fitCube = nan(nSub, nE, nA);
for i = 1:nSub
    c = fits{i}.cells;
    idx = sub2ind([nE nA], c.eccBin, c.angleBin);
    d = nan(nE, nA);
    d(idx) = c.logDensity;
    cube(i,:,:) = d;
    d(idx) = c.fitLogDensity;
    fitCube(i,:,:) = d;
end
n = squeeze(sum(isfinite(cube), 1));
meanData = squeeze(mean(cube, 1, 'omitnan'));
meanFit = squeeze(mean(fitCube, 1, 'omitnan'));
meanData(n < minSubjects) = NaN;
meanFit(n < minSubjects) = NaN;
[eG, aG] = ndgrid(eccC, angC);
ok = isfinite(meanData);
G = struct('ecc', eG(ok), 'angle', aG(ok), 'meanLog', meanData(ok), ...
    'cube', cube, 'meanData', meanData, 'meanFit', meanFit, ...
    'eccC', eccC', 'angC', angC');
end

function curcio = curcioReference(angles)
% Curcio et al. (1990) cone density functions, if rgcDisplacementMap is
% on the path; empty otherwise. That code loads its data by a path
% relative to the project root (and ignores a passed file name in one
% call), so the call is made from the project root.
curcio = {};
fn = which('getSplineFitToConeDensitySqDegVisual');
if isempty(fn)
    return
end
root = fileparts(fileparts(fileparts(fn)));
here = pwd;
restoreDir = onCleanup(@() cd(here));
try
    cd(root);
    curcio = arrayfun(@(a) getSplineFitToConeDensitySqDegVisual(a), ...
        angles, 'UniformOutput', false);
catch ME
    warning('plotAOModelGroup:noCurcio', ...
        'Curcio reference skipped: %s', ME.message);
    curcio = {};
end
end

function v = fillLinear(v)
% Fill NaN entries of an evenly spaced vector by linear extrapolation
k = find(isfinite(v));
v = interp1(k, v(k), (1:numel(v))', 'linear', 'extrap');
end

function [dataIm, fitIm, eC, aC] = cellImages(G)
% Group data and fit as angle x ecc images
dataIm = G.meanData';
fitIm = G.meanFit';
eC = G.eccC;
aC = G.angC;
end

function polarSurf(ax, E, A, Z, mAngles, mLabels)
% Surface over log eccentricity and polar angle
surf(ax, log10(E), A, Z, Z, 'FaceAlpha', 0.6, 'EdgeColor', 'none');
yticks(ax, mAngles);
yticklabels(ax, mLabels);
xt = [0.2 0.5 1 2 5];
xticks(ax, log10(xt));
xticklabels(ax, string(xt));
xlabel(ax, 'Eccentricity (deg)');
xlim(ax, log10([min(E(:)) max(E(:))]));
ylim(ax, [0 360]);
view(ax, 45, 20);
grid(ax, 'on');
end

function cmap = redblue()
% Diverging blue-white-red colormap
n = 128;
r = [linspace(0.13, 1, n) ones(1, n)];
g = [linspace(0.4, 1, n) linspace(1, 0.2, n)];
b = [ones(1, n) linspace(1, 0.15, n)];
b(1:n) = linspace(0.67, 1, n);
cmap = [r' g' b'];
end

function f = saveFig(fig, figDir, name, format)
% Write a figure and close it
f = fullfile(figDir, name + "." + format);
if format == "pdf"
    exportgraphics(fig, f, 'ContentType', 'vector');
else
    exportgraphics(fig, f, 'Resolution', 120);
end
close(fig);
end
