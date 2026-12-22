function stats = plotAOProfileOverview(options)
% Plot every subject's combined density profile with a power-law fit
%
% Legacy (2026-12-22): part of the aim 1 power-law checks, superseded by
% the aim 2 polar model and no longer run as part of a rerun.
%
% Syntax:
%   stats = plotAOProfileOverview()
%   stats = plotAOProfileOverview(resultDir = dirName)
%
% Description:
%   Reads the <subject>.mat results written by processAOSubject and, for
%   each subject, takes the median of the combined map in rings of 0.05°,
%   colored by source (fovea, confocal, split). A straight line is fit to
%   log10 density against log10 eccentricity between fitMinDeg and
%   fitMaxDeg. All subjects are shown as small multiples in overview.png,
%   and the fits are saved in profileFits.csv, both in resultDir.
%
%   The ring median pools all directions. Near the fovea, where only some
%   directions have data and density differs by direction, this can show a
%   misfit that is not present along any one direction (see
%   summarizeFoveaJunction for a per-direction check).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   resultDir             - Char or string. Folder of processAOSubject
%                           results. Default aoResultsDir("mapSubjects").
%   outputDir             - Char or string. Where outputs are written.
%                           Default aoResultsDir("mapGroup").
%   fitMinDeg, fitMaxDeg  - Scalars. Eccentricity range of the fit.
%
% Outputs:
%   stats                 - Table: subject, slope, rms (log10 units),
%                           maxResid and maxResidEcc (the largest absolute
%                           residual and where it lies).
%
% Examples:
%{
    stats = plotAOProfileOverview();
    disp(sortrows(stats, 'rms', 'descend'));
%}

arguments
    options.resultDir {mustBeTextScalar} = aoResultsDir("mapSubjects")
    options.outputDir {mustBeTextScalar} = aoResultsDir("mapGroup")
    options.fitMinDeg (1,1) double {mustBePositive} = 0.35
    options.fitMaxDeg (1,1) double {mustBePositive} = 7
end

d = dir(fullfile(options.resultDir, '1*.mat'));
n = numel(d);
edges = 0 : 0.05 : 10;
mid = edges(1:end-1) + 0.025;
nCols = 8;
fig = figure('Visible', 'off', 'Position', [20 20 2200 1700], 'Color', 'w');
tl = tiledlayout(fig, ceil(n/nCols), nCols, 'TileSpacing', 'tight', 'Padding', 'compact');
c = lines(3);
stats = table(strings(n,1), nan(n,1), nan(n,1), nan(n,1), nan(n,1), ...
    'VariableNames', {'subject','slope','rms','maxResid','maxResidEcc'});

for ii = 1:n
    o = load(fullfile(d(ii).folder, d(ii).name), 'combined', 'sourceMap', ...
        'xDeg', 'yDeg', 'subject');
    [X, Y] = meshgrid(o.xDeg, o.yDeg);
    E = hypot(X, Y);
    ax = nexttile(tl);
    hold(ax, 'on');
    prof = nan(1, numel(mid));
    for s = 1:3
        sel = o.sourceMap == s & ~isnan(o.combined);
        b = discretize(E(sel), edges);
        v = o.combined(sel);
        k = ~isnan(b);
        p = accumarray(b(k), v(k), [numel(mid) 1], @median, NaN)';
        plot(ax, mid, p, '.', 'Color', c(s,:), 'MarkerSize', 4);
        prof(~isnan(p)) = p(~isnan(p));
    end
    f = mid >= options.fitMinDeg & mid <= options.fitMaxDeg & ~isnan(prof);
    pf = polyfit(log10(mid(f)), log10(prof(f)), 1);
    r = log10(prof(f)) - polyval(pf, log10(mid(f)));
    [mr, im] = max(abs(r));
    ef = mid(f);
    stats(ii,:) = {string(o.subject), pf(1), sqrt(mean(r.^2)), mr, ef(im)};
    plot(ax, [0.2 10], 10.^polyval(pf, log10([0.2 10])), 'k-');
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XTickLabel', [], 'YTickLabel', []);
    xlim(ax, [0.2 10]);
    ylim(ax, [500 15000]);
    grid(ax, 'on');
    title(ax, sprintf('%s  s=%.2f  rms=%.3f', o.subject, pf(1), stats.rms(ii)), ...
        'FontSize', 8, 'Interpreter', 'none');
end

title(tl, sprintf(['Combined ring-median profiles (fovea blue, confocal ' ...
    'orange, split yellow); log-log 0.2-10°, 500-15000 cones/deg²; ' ...
    'line = power-law fit %.2f-%g°'], options.fitMinDeg, options.fitMaxDeg));
if ~isfolder(options.outputDir)
    mkdir(options.outputDir);
end
exportgraphics(fig, fullfile(options.outputDir, 'overview.png'), 'Resolution', 80);
close(fig);
writetable(stats, fullfile(options.outputDir, 'profileFits.csv'));

end
