function plotAsymmetryComparison(C)
% Figures comparing V1 asymmetries and map features of TOME, NYU and HCP
%
% Syntax:
%   plotAsymmetryComparison(C)
%
% Description:
%   Draws the output of runAsymmetryComparison and saves PNGs in
%   cmfResultsDir("comparison"):
%
%   asym_byWidth.png
%       Median HVA and VMA (with interquartile range) against wedge
%       half-width, for each dataset and V1/V2 border source, and for the
%       NYU maps smoothed on the surface.
%   asym_wedgeAreas.png
%       Median wedge surface areas (HM, UVM, LVM; both hemispheres,
%       1-7 deg) at each width, per dataset and border source.
%   asym_mapFeatures.png
%       Per-hemisphere V1 map features (retinoMapFeatures) by dataset.
%
%   Polar angle convention: folded, 0 = UVM, 90 = HM, 180 = LVM.
%
% Inputs:
%   C                     - Struct from runAsymmetryComparison (or loaded
%                           from asymmetryComparison.mat).
%
% Outputs:
%   none
%
% Examples:
%{
    load(fullfile(cmfResultsDir("comparison"), 'asymmetryComparison.mat'), 'C');
    plotAsymmetryComparison(C);
%}

arguments
    C (1,1) struct
end

folder = cmfResultsDir("comparison");
if ~isfolder(folder), mkdir(folder); end
W = C.wedges;

conds = {
    "HCP",  "drawn",     0, [0 0 0],          '-',  'HCP 7T, hand-drawn (Benson 2021)'
    "NYU",  "drawn",     0, [0.85 0.2 0.6],   '-',  'NYU 3T, hand-drawn'
    "NYU",  "inferred",  0, [0.85 0.2 0.6],   '--', 'NYU, inferred borders'
    "NYU",  "fieldsign", 0, [0.85 0.2 0.6],   ':',  'NYU, field-sign borders'
    "NYU",  "cnn_fnyu",  0, [0.55 0.1 0.75],  '-',  'NYU, CNN retrained on NYU (Benson 2025)'
    "NYU",  "cnn_funcYup", 0, [0.55 0.1 0.75], '--', 'NYU, CNN HCP-trained, pRF input'
    "NYU",  "cnn_anat",  0, [0.55 0.1 0.75],  ':',  'NYU, CNN HCP-trained, anatomy only'
    "TOME", "inferred",  0, [0.15 0.45 0.85], '--', 'TOME 3T, inferred borders'
    "TOME", "fieldsign", 0, [0.15 0.45 0.85], ':',  'TOME, field-sign borders'
    "TOME32k", "inferred",  0, [0.1 0.65 0.6], '--', 'TOME 32k mesh, inferred borders'
    "TOME32k", "fieldsign", 0, [0.1 0.65 0.6], ':',  'TOME 32k mesh, field-sign borders'
    "TOME32k", "cnn_fnyu", 0, [0.95 0.55 0.1], '-',  'TOME 32k mesh, CNN retrained on NYU'
    "TOME32k", "cnn_func", 0, [0.95 0.55 0.1], '--', 'TOME 32k mesh, CNN HCP-trained, pRF input'
    "TOME",    "cnn_fnyu", 0, [0.75 0.4 0.05], '-',  'TOME native, CNN retrained on NYU'
    "TOME",    "cnn_func", 0, [0.75 0.4 0.05], '--', 'TOME native, CNN HCP-trained, pRF input'
    };
sm = unique(W.smoothing(W.smoothing > 0))';
smCol = [0.95 0.6 0.75; 0.9 0.45 0.65; 0.75 0.3 0.55];
for i = 1:numel(sm)
    conds(end+1, :) = {"NYU", "drawn", sm(i), smCol(min(i, 3), :), '-.', ...
        sprintf('NYU hand-drawn, map smoothed %g mm', sm(i))}; %#ok<AGROW>
end
pick = @(c) W.dataset == c{1} & W.borders == c{2} & W.smoothing == c{3};

% ---------- asymmetry against wedge width ----------
fig = figure('Visible', 'off', 'Position', [0 0 1700 760]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
for idx = ["HVA", "VMA"]
    ax = nexttile(tl);
    hold(ax, 'on');
    hs = gobjects(0);
    for c = 1:size(conds, 1)
        T = W(pick(conds(c, :)), :);
        if isempty(T), continue; end
        ws = unique(T.width)';
        m = arrayfun(@(w) median(T.(idx)(T.width == w), 'omitnan'), ws);
        q1 = arrayfun(@(w) prctile(T.(idx)(T.width == w), 25), ws);
        q3 = arrayfun(@(w) prctile(T.(idx)(T.width == w), 75), ws);
        off = (c - size(conds, 1)/2) * 0.25;
        errorbar(ax, ws + off, m, m - q1, q3 - m, 'Color', conds{c, 4}, ...
            'LineStyle', 'none', 'HandleVisibility', 'off');
        hs(end+1) = plot(ax, ws + off, m, 'o', 'Color', conds{c, 4}, ...
            'MarkerFaceColor', conds{c, 4}, 'LineStyle', conds{c, 5}, ...
            'LineWidth', 1.5, 'DisplayName', ...
            sprintf('%s (n=%d)', conds{c, 6}, numel(unique(T.subject)))); %#ok<AGROW>
    end
    yline(ax, 0, ':', 'HandleVisibility', 'off');
    xlabel(ax, 'wedge half-width (deg)');
    ylabel(ax, [char(idx) ' (%), median and IQR']);
    title(ax, sprintf('V1 %s, wedges 1-7 deg, empirical maps', idx));
    grid(ax, 'on');
    if idx == "HVA"
        legend(ax, hs, 'Location', 'northeast', 'FontSize', 8);
    end
end
title(tl, 'Distance-based V1 wedges with matched widths and eccentricities');
exportgraphics(fig, fullfile(folder, 'asym_byWidth.png'), 'Resolution', 120);
close(fig);

% ---------- wedge areas ----------
ws = unique(W.width)';
fig = figure('Visible', 'off', 'Position', [0 0 2300 560]);
tl = tiledlayout(fig, 1, numel(ws), 'TileSpacing', 'compact');
base = conds(1:15, :);
for iw = 1:numel(ws)
    ax = nexttile(tl);
    M = nan(size(base, 1), 3);
    for c = 1:size(base, 1)
        T = W(pick(base(c, :)) & W.width == ws(iw), :);
        if isempty(T), continue; end
        M(c, :) = [median(T.HM), median(T.UVM), median(T.LVM)];
    end
    b = bar(ax, M, 'grouped');
    b(1).FaceColor = [0.3 0.7 0.3];
    b(2).FaceColor = [0.2 0.4 0.85];
    b(3).FaceColor = [0.85 0.3 0.2];
    xticks(ax, 1:size(base, 1));
    xticklabels(ax, base(:, 6));
    xtickangle(ax, 35);
    ylabel(ax, 'median surface area (mm²)');
    title(ax, sprintf('±%g deg wedges, 1-7 deg', ws(iw)));
    if iw == 1, legend(ax, {'HM', 'UVM', 'LVM'}, 'Location', 'northwest'); end
    grid(ax, 'on');
end
title(tl, 'V1 wedge surface areas (both hemispheres)');
exportgraphics(fig, fullfile(folder, 'asym_wedgeAreas.png'), 'Resolution', 120);
close(fig);

% ---------- map features ----------
F = C.features;
dsets = unique(F.dataset, 'stable')';
vars = {'fracUVM', 'fracLVM', 'angleP02', 'angleP98', 'gradEmpirical', ...
    'angleDiffEmpInf', 'medianR2', 'sigma2to4', 'edgeLength'};
labels = {'fraction within 15° of UVM', 'fraction within 15° of LVM', ...
    'folded angle, 2nd pct (deg)', 'folded angle, 98th pct (deg)', ...
    'median |Δangle| per mm (deg/mm)', 'median |empirical - inferred| angle (deg)', ...
    'median R²', 'pRF size at 2-4° (deg)', 'mean edge length (mm)'};
fig = figure('Visible', 'off', 'Position', [0 0 1500 900]);
tl = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact');
for i = 1:numel(vars)
    ax = nexttile(tl);
    hold(ax, 'on');
    for d = 1:numel(dsets)
        v = F.(vars{i})(F.dataset == dsets(d));
        swarmchart(ax, d * ones(size(v)), v, 8, 'filled', ...
            'MarkerFaceAlpha', 0.5, 'XJitterWidth', 0.5);
        plot(ax, d + [-0.3 0.3], median(v, 'omitnan') * [1 1], 'k-', ...
            'LineWidth', 2);
    end
    xticks(ax, 1:numel(dsets));
    xticklabels(ax, dsets);
    xtickangle(ax, 25);
    title(ax, labels{i}, 'FontWeight', 'normal');
    grid(ax, 'on');
end
title(tl, {'V1 empirical pRF maps, 1-8 deg, R² ≥ 0.1, inferred V1 label', ...
    'one point per hemisphere; bar = median'});
exportgraphics(fig, fullfile(folder, 'asym_mapFeatures.png'), 'Resolution', 120);
close(fig);

end
