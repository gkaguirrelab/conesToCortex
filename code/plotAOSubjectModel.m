function figFiles = plotAOSubjectModel(subjects, options)
% Figure of one subject's polar density data and model fit
%
% Syntax:
%   figFiles = plotAOSubjectModel(subject)
%   figFiles = plotAOSubjectModel("all")
%   figFiles = plotAOSubjectModel(subject, resultsDir = dirName)
%
% Description:
%   For each subject, makes one figure of the polar model fit, adapted
%   from the group figures of the prior analysis (retinaTOMEAnalysis
%   groupModelFitFigures) to a single subject. Reads polarModelFits.mat
%   written by fitAOPolarModelAll. Data are the subject's polar cells
%   (median log10 density, on the confocal scale).
%
%   Panels:
%     - Data (points) and fit (surface) over eccentricity and polar
%       angle.
%     - Data as an image over log eccentricity and polar angle.
%     - Residual (data − fit) image.
%     - Density across polar angle at several eccentricities.
%     - Density along each principal meridian (cells within ±15°),
%       with the fit.
%     - Parameters and fit summary, with the subject's rank in the
%       group.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes).
%
% Inputs:
%   subjects              - String array of subject names such as
%                           "11028_OD", or "all".
%
% Optional key/value pairs:
%   resultsDir            - Char or string. Folder holding
%                           polarModelFits.mat. Default results/aoMaps.
%   figDir                - Char or string. Output folder. Default
%                           <resultsDir>/figures/subjects.
%   format                - "png" or "pdf".
%   ringEccDeg            - Vector. Eccentricities for the polar-angle
%                           panel (deg).
%
% Outputs:
%   figFiles              - String array of the files written.
%
% Examples:
%{
    plotAOSubjectModel("11028_OD");
    plotAOSubjectModel("all");
%}

arguments
    subjects string
    options.resultsDir {mustBeTextScalar} = ...
        fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'results', 'aoMaps')
    options.figDir {mustBeTextScalar} = ""
    options.format (1,1) string {mustBeMember(options.format, ...
        ["png" "pdf"])} = "png"
    options.ringEccDeg (1,:) double = [0.3 0.5 1 2 4 6]
end

figDir = string(options.figDir);
if figDir == ""
    figDir = fullfile(options.resultsDir, 'figures', 'subjects');
end
if ~isfolder(figDir)
    mkdir(figDir);
end

S = load(fullfile(options.resultsDir, 'polarModelFits.mat'));
if isscalar(subjects) && subjects == "all"
    subjects = S.subjects;
end
paramNames = S.fits{1}.paramNames;
P = S.T{:, cellstr(paramNames)};

figFiles = strings(0);
for s = 1:numel(subjects)
    i = find(S.subjects == subjects(s));
    if isempty(i)
        warning('plotAOSubjectModel:notFound', ...
            'No fit for %s.', subjects(s));
        continue
    end
    fig = subjectFigure(S.fits{i}, P(i,:), S.T, i, subjects(s), ...
        options.ringEccDeg);
    f = fullfile(figDir, subjects(s) + "." + options.format);
    if options.format == "pdf"
        exportgraphics(fig, f, 'ContentType', 'vector');
    else
        exportgraphics(fig, f, 'Resolution', 100);
    end
    close(fig);
    figFiles(end+1) = f; %#ok<AGROW>
end

end

%% Local functions

function fig = subjectFigure(fit, p, T, i, subject, ringEcc)
c = fit.cells;
mLabels = ["Nasal" "Superior" "Temporal" "Inferior" "Nasal"];
mAngles = [0 90 180 270 360];
xt = [0.2 0.5 1 2 5];
nE = max(c.eccBin);
nA = max(c.angleBin);

% Bin centres (uniform in log eccentricity and in angle)
eC = accumarray(c.eccBin, c.eccDeg, [nE 1], @mean, NaN);
aC = accumarray(c.angleBin, c.angleDeg, [nA 1], @mean, NaN);
eC = 10 .^ fillLinear(log10(eC));
aC = fillLinear(aC);
dataIm = nan(nA, nE);
resIm = nan(nA, nE);
idx = sub2ind([nA nE], c.angleBin, c.eccBin);
dataIm(idx) = c.logDensity;
resIm(idx) = c.residual;

eRange = [min(c.eccDeg) max(c.eccDeg)];
eFine = logspace(log10(eRange(1)), log10(eRange(2)), 80);
aFine = 0:5:360;
[E, A] = meshgrid(eFine, aFine);
Z = aoDensityModel(E, A, p);

fig = figure('Visible', 'off', 'Position', [0 0 1650 950]);
tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact');

% Surface
ax = nexttile(tl);
surf(ax, log10(E), A, Z, log10(Z), 'FaceAlpha', 0.55, 'EdgeColor', 'none');
hold(ax, 'on');
plot3(ax, log10(c.eccDeg), c.angleDeg, 10.^c.logDensity, '.k', ...
    'MarkerSize', 7);
set(ax, 'ZScale', 'log');
yticks(ax, mAngles);
yticklabels(ax, mLabels);
xticks(ax, log10(xt));
xticklabels(ax, string(xt));
xlim(ax, log10(eRange));
ylim(ax, [0 360]);
xlabel(ax, 'Eccentricity (deg)');
zlabel(ax, 'Density (cones/deg²)');
view(ax, 45, 20);
grid(ax, 'on');
title(ax, 'Data (points) and fit (surface)');

% Data and residual images
ims = {dataIm, resIm};
ttl = ["Data (log_{10} cones/deg²)" "Residual, data − fit (log_{10})"];
for k = 1:2
    ax = nexttile(tl);
    h = imagesc(ax, log10(eC), aC, ims{k});
    set(h, 'AlphaData', ~isnan(ims{k}));
    set(ax, 'YDir', 'normal', 'Color', [0.85 0.85 0.85]);
    yticks(ax, mAngles);
    yticklabels(ax, mLabels);
    xticks(ax, log10(xt));
    xticklabels(ax, string(xt));
    xlabel(ax, 'Eccentricity (deg)');
    if k == 2
        clim(ax, [-0.1 0.1]);
        colormap(ax, redblue());
    end
    colorbar(ax);
    title(ax, ttl(k));
end

% Density across polar angle
ax = nexttile(tl);
hold(ax, 'on');
cols = turbo(numel(ringEcc) + 1);
for r = 1:numel(ringEcc)
    [~, b] = min(abs(log10(eC) - log10(ringEcc(r))));
    if all(isnan(dataIm(:, b)))
        continue    % no data at this eccentricity: do not extrapolate
    end
    plot(ax, aC, 10.^dataIm(:, b), 'o', 'Color', cols(r,:), ...
        'MarkerFaceColor', cols(r,:), 'MarkerSize', 4, ...
        'HandleVisibility', 'off');
    plot(ax, aFine, aoDensityModel(eC(b) + 0*aFine, aFine, p), '-', ...
        'Color', cols(r,:), 'LineWidth', 1.5, ...
        'DisplayName', sprintf('%.2g°', eC(b)));
end
set(ax, 'YScale', 'log');
xticks(ax, mAngles);
xticklabels(ax, mLabels);
xlim(ax, [0 360]);
ylabel(ax, 'Density (cones/deg²)');
legend(ax, 'Location', 'eastoutside');
grid(ax, 'on');
title(ax, 'Across polar angle (points data, lines fit)');

% Meridian profiles
ax = nexttile(tl);
hold(ax, 'on');
mc = lines(4);
for m = 1:4
    near = abs(mod(c.angleDeg - mAngles(m) + 180, 360) - 180) < 15;
    [g, ec] = findgroups(c.eccDeg(near));
    if ~isempty(ec)
        plot(ax, ec, 10.^splitapply(@mean, c.logDensity(near), g), ...
            'o', 'Color', mc(m,:), 'MarkerSize', 4, ...
            'HandleVisibility', 'off');
    end
    plot(ax, eFine, aoDensityModel(eFine, mAngles(m) + 0*eFine, p), ...
        '-', 'Color', mc(m,:), 'LineWidth', 1.5, ...
        'DisplayName', mLabels(m));
end
set(ax, 'XScale', 'log', 'YScale', 'log');
xlabel(ax, 'Eccentricity (deg)');
ylabel(ax, 'Density (cones/deg²)');
legend(ax, 'Location', 'southwest');
grid(ax, 'on');
title(ax, 'Principal meridians (points ±15°, lines fit)');

% Parameter summary
ax = nexttile(tl);
axis(ax, 'off');
rk = @(v) sprintf('%d/%d', sum(T.(v) <= T.(v)(i)), height(T));
lines_ = [sprintf('RMS %.4f log_{10}  (rank %s, 1 = best)', ...
    fit.rmsLog10, rk('rmsLog10'))
    sprintf('Cells %d', fit.nCells)
    sprintf('Mean density at 1°: %.0f cones/deg²  (rank %s)', ...
    T.meanDensity_1deg(i), rk('meanDensity_1deg'))
    ""
    sprintf('a_1 %.0f, \\tau_1 %.3f°', p(1), p(2))
    sprintf('a_2 %.0f, e_0 %.2f°, k %.2f', p(3), p(4), p(5))
    ""
    "Polar amplitudes  \alpha (at 1°)   \beta (per log_{10} e)"];
comp = ["cos θ  (N−T)" "sin θ  (S−I)" "cos 2θ (H−V)" "cos 4θ (mer−obl)"];
for k = 1:4
    lines_(end+1) = sprintf('%-18s %+.3f    %+.3f', comp(k), ...
        p(5+k), p(9+k)); %#ok<AGROW>
end
text(ax, 0, 1, lines_, 'VerticalAlignment', 'top', 'FontSize', 11, ...
    'FontName', 'Courier New', ...
    'Interpreter', 'tex');
title(ax, 'Fit summary');

title(tl, sprintf('%s: polar cone density model', ...
    strrep(subject, '_', '\_')));
end

function v = fillLinear(v)
% Fill NaN entries of an evenly spaced vector by linear extrapolation
k = find(isfinite(v));
v = interp1(k, v(k), (1:numel(v))', 'linear', 'extrap');
end

function cmap = redblue()
% Diverging blue-white-red colormap
n = 128;
r = [linspace(0.13, 1, n) ones(1, n)];
g = [linspace(0.4, 1, n) linspace(1, 0.2, n)];
b = [linspace(0.67, 1, n) linspace(1, 0.15, n)];
cmap = [r' g' b'];
end
