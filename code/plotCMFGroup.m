function plotCMFGroup(group, options)
% Group cortical magnification figures, compared with published values
%
% Syntax:
%   plotCMFGroup(group)
%   plotCMFGroup(group, mapSource="inferred")
%
% Description:
%   Makes the group figures for aim 3 from the output of
%   runCMFAllSubjects and saves them as PNG in cmfResultsDir("group"):
%
%   cmf_eccentricity_<source>.png
%       Areal CMF (mm²/deg²) against eccentricity, log-log, one panel per
%       visual area: each subject (thin), group median with the
%       interquartile range, and published functions (publishedCMF).
%   cmf_sources.png
%       Group median CMF with each map source (empirical, inferred,
%       cleaned).
%   cmf_surfaceArea.png
%       Surface area within 7 deg per visual area (both hemispheres)
%       against Benson et al. 2022 and Himmelberg et al. 2023.
%   cmf_polarAngle_<source>.png
%       Sector CMF against polar angle (1-8 deg, folded over hemifields:
%       0 = upper vertical meridian, 90 = horizontal, 180 = lower
%       vertical), group median and IQR, per visual area; and the
%       eccentricity dependence by polar-angle band.
%   cmf_asymmetry.png
%       V1 wedge asymmetries (HVA, VMA) per subject for each wedge width
%       and map source, against published group values; top row with the
%       inferred V1/V2 borders, bottom row with the field-sign borders.
%   cmf_borders.png
%       Disagreement between the inferred and field-sign V1/V2 borders
%       (estimateV1Border): V1 surface area by each, border displacement
%       by eccentricity band, and the Dice overlap.
%   cmf_fitParameters.png
%       Fitted (A/(e+e2))^2 parameters per subject and area.
%
% Inputs:
%   group                 - Struct from runCMFAllSubjects (or loaded from
%                           results/cmf/group/cmfGroup.mat).
%
% Optional key/value pairs:
%   mapSource             - Unused; kept for old calls. Per-source
%                           figures are drawn for every source in the
%                           results.
%   eccRange              - [min max] deg for the plotted CMF. [1 8].
%
% Outputs:
%   none
%
% Examples:
%{
    load(fullfile(cmfResultsDir("group"), 'cmfGroup.mat'), 'group');
    plotCMFGroup(group);
%}

arguments
    group (1,1) struct
    options.mapSource (1,1) string {mustBeMember(options.mapSource, ...
        ["empirical", "inferred", "cleaned"])} = "empirical"
    options.eccRange (1,2) double = [1 8]
end

dataset = "tome";
if isfield(group, 'dataset'), dataset = group.dataset; end
folder = cmfResultsDir("group", dataset);
if ~isfolder(folder), mkdir(folder); end
pub = publishedCMF();
R = group.results;
n = numel(R);
names = R{1}.areaNames;
nA = numel(names);
ecc = R{1}.empirical.ring.ecc;
inRange = ecc >= options.eccRange(1) & ecc <= options.eccRange(2);
pubColors = lines(6);
if isfield(R{1}.options, 'sources')
    srcs = R{1}.options.sources;
else
    srcs = ["empirical", "inferred"];
end
srcCol = struct('empirical', [0.1 0.2 0.7], 'inferred', [0.8 0.3 0.1], ...
    'cleaned', [0.1 0.6 0.2]);

for source = srcs
    % ---------- CMF vs eccentricity ----------
    fig = figure('Visible', 'off', 'Position', [0 0 1400 900]);
    tl = tiledlayout(fig, 2, ceil(nA/2), 'TileSpacing', 'compact');
    for a = 1:nA
        ax = nexttile(tl);
        hold(ax, 'on');
        Y = cell2mat(cellfun(@(r) r.(source).ring.cmf(a,:), R, 'UniformOutput', false));
        plot(ax, ecc(inRange), Y(:, inRange)', '-', 'Color', [0.75 0.75 0.75], ...
            'HandleVisibility', 'off');
        q = prctile(Y, [25 50 75], 1);
        fill(ax, [ecc(inRange) fliplr(ecc(inRange))], ...
            [q(1,inRange) fliplr(q(3,inRange))], [0.2 0.3 0.8], ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'IQR');
        plot(ax, ecc(inRange), q(2,inRange), '-', 'Color', [0.1 0.2 0.7], ...
            'LineWidth', 2.5, 'DisplayName', sprintf('median (n=%d)', n));
        addPublished(ax, pub, names{a}, pubColors);
        set(ax, 'XScale', 'log', 'YScale', 'log');
        xlim(ax, options.eccRange .* [0.9 1.1]);
        ylim(ax, [1 300]);
        xticks(ax, [1 2 4 8]);
        xlabel(ax, 'Eccentricity (deg)');
        ylabel(ax, 'Areal CMF (mm^2/deg^2)');
        title(ax, names{a});
        legend(ax, 'Location', 'southwest', 'FontSize', 8);
        grid(ax, 'on');
    end
    title(tl, sprintf(['Cortical magnification, moving-ring method ' ...
        '(%s pRF maps; visual areas from Bayesian inference)'], source));
    savePng(fig, fullfile(folder, "cmf_eccentricity_" + source + ".png"));

    % ---------- polar angle ----------
    sec = R{1}.(source).sectors(1);
    angC = sec.angleCentre;
    fig = figure('Visible', 'off', 'Position', [0 0 1500 800]);
    tl = tiledlayout(fig, 2, nA, 'TileSpacing', 'compact');
    for a = 1:nA
        % Whole 1-8 deg: total area / total field area per angle bin
        C = cell2mat(cellfun(@(r) sum(r.(source).sectors(a).surfaceArea, 1) ./ ...
            sum(r.(source).sectors(a).fieldArea, 1), R, 'UniformOutput', false));
        ax = nexttile(tl, a);
        hold(ax, 'on');
        q = prctile(C, [25 50 75], 1);
        fill(ax, [angC fliplr(angC)], [q(1,:) fliplr(q(3,:))], [0.2 0.3 0.8], ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none');
        plot(ax, angC, q(2,:), 'o-', 'Color', [0.1 0.2 0.7], 'LineWidth', 2);
        xline(ax, 90, ':');
        xlim(ax, [0 180]);
        xticks(ax, 0:45:180);
        xticklabels(ax, {'UVM', '45', 'HM', '135', 'LVM'});
        ylabel(ax, 'CMF 1-8 deg (mm^2/deg^2)');
        title(ax, names{a});
        grid(ax, 'on');
        % By eccentricity band, normalised to each band's mean
        ax = nexttile(tl, nA + a);
        hold(ax, 'on');
        eE = R{1}.options.sectorEccEdges;
        cols = parula(numel(eE));
        for b = 1:numel(eE)-1
            Cb = cell2mat(cellfun(@(r) r.(source).sectors(a).cmf(b,:), R, ...
                'UniformOutput', false));
            Cb = Cb ./ mean(Cb, 2);
            plot(ax, angC, median(Cb, 1, 'omitnan'), 'o-', 'Color', cols(b,:), ...
                'LineWidth', 1.5, 'DisplayName', sprintf('%g-%g deg', eE(b), eE(b+1)));
        end
        yline(ax, 1, ':', 'HandleVisibility', 'off');
        xlim(ax, [0 180]);
        xticks(ax, 0:45:180);
        xticklabels(ax, {'UVM', '45', 'HM', '135', 'LVM'});
        ylabel(ax, 'CMF / band mean (median)');
        xlabel(ax, 'Polar angle (deg from UVM)');
        legend(ax, 'Location', 'best', 'FontSize', 8);
        grid(ax, 'on');
    end
    title(tl, sprintf(['CMF by polar angle, sectors of 15 deg ' ...
        '(%s maps; both hemifields pooled)'], source));
    savePng(fig, fullfile(folder, "cmf_polarAngle_" + source + ".png"));
end

% ---------- map sources compared ----------
fig = figure('Visible', 'off', 'Position', [0 0 1400 450]);
tl = tiledlayout(fig, 1, nA, 'TileSpacing', 'compact');
for a = 1:nA
    ax = nexttile(tl);
    hold(ax, 'on');
    for source = srcs
        Y = cell2mat(cellfun(@(r) r.(source).ring.cmf(a,:), R, 'UniformOutput', false));
        q = prctile(Y, [25 50 75], 1);
        fill(ax, [ecc(inRange) fliplr(ecc(inRange))], ...
            [q(1,inRange) fliplr(q(3,inRange))], srcCol.(source), ...
            'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        plot(ax, ecc(inRange), q(2,inRange), '-', 'Color', srcCol.(source), ...
            'LineWidth', 2, 'DisplayName', source);
    end
    plot(ax, ecc(inRange), pub.cmf(1).fun(ecc(inRange)), 'k--', ...
        'DisplayName', 'Horton & Hoyt 1991');
    set(ax, 'XScale', 'log', 'YScale', 'log');
    xlim(ax, options.eccRange .* [0.9 1.1]);
    xticks(ax, [1 2 4 8]);
    ylim(ax, [1 300]);
    title(ax, names{a});
    xlabel(ax, 'Eccentricity (deg)');
    if a == 1, ylabel(ax, 'Areal CMF (mm^2/deg^2)'); end
    legend(ax, 'Location', 'southwest', 'FontSize', 8);
    grid(ax, 'on');
end
title(tl, 'Group median and IQR by map source (empirical, Bayesian-inferred, cleaned)');
savePng(fig, fullfile(folder, "cmf_sources.png"));

% ---------- surface area ----------
fig = figure('Visible', 'off', 'Position', [0 0 900 550]);
ax = axes(fig);
hold(ax, 'on');
SA = cell2mat(cellfun(@(r) r.surfaceArea7, R, 'UniformOutput', false));
xg = repmat(1:nA, n, 1);
boxchart(ax, xg(:), SA(:), 'BoxFaceColor', [0.6 0.6 0.6], ...
    'DisplayName', sprintf('this study (n=%d)', n));
swarmchart(ax, repmat(1:nA, n, 1), SA, 12, 'k', 'filled', ...
    'XJitterWidth', 0.3, 'HandleVisibility', 'off');
pubSrc = unique(pub.surfaceArea.source, 'stable');
mk = {'s', 'd'};
for s = 1:numel(pubSrc)
    P = pub.surfaceArea(pub.surfaceArea.source == pubSrc(s), :);
    x = find(ismember(names, P.area)) + 0.3;
    errorbar(ax, x, P.mean_mm2(ismember(P.area, names)), ...
        P.sd_mm2(ismember(P.area, names)), mk{s}, 'MarkerSize', 9, ...
        'LineWidth', 1.5, 'Color', pubColors(s+1,:), ...
        'MarkerFaceColor', pubColors(s+1,:), 'DisplayName', pubSrc(s));
end
xticks(ax, 1:nA);
xticklabels(ax, names);
ylabel(ax, 'Surface area within 7 deg, both hemispheres (mm^2)');
title(ax, {'Visual-area surface area (midgray), Bayesian-inferred labels', ...
    'published: mean ± SD where reported'});
legend(ax, 'Location', 'northeast');
grid(ax, 'on');
savePng(fig, fullfile(folder, "cmf_surfaceArea.png"));

% ---------- asymmetry ----------
widths = R{1}.options.wedgeWidths;
fig = figure('Visible', 'off', 'Position', [0 0 1500 1000]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
wf = ["wedges", "wedgesFS"];
wfName = ["inferred V1/V2 borders", "field-sign V1/V2 borders"];
for ib = 1:2
for idx = ["HVA", "VMA"]
    ax = nexttile(tl);
    hold(ax, 'on');
    x = 0;
    labels = {};
    for source = srcs
        for iw = 1:numel(widths)
            x = x + 1;
            v = cellfun(@(r) r.(source).(wf(ib))(iw).(idx), R);
            swarmchart(ax, x*ones(n,1), v, 14, srcCol.(source), 'filled', ...
                'XJitterWidth', 0.4, 'MarkerFaceAlpha', 0.6);
            plot(ax, x + [-0.3 0.3], median(v, 'omitnan')*[1 1], 'k-', ...
                'LineWidth', 2.5);
            labels{end+1} = sprintf('%s ±%d', source, widths(iw)); %#ok<AGROW>
        end
    end
    for p = 1:height(pub.asymmetry)
        x = x + 1;
        plot(ax, x, pub.asymmetry.(idx)(p), 'p', 'MarkerSize', 14, ...
            'Color', 'k', 'MarkerFaceColor', [1 0.8 0]);
        lbl = sprintf('%s ±%d, %s', pub.asymmetry.source(p), ...
            pub.asymmetry.wedgeWidth(p), pub.asymmetry.eccRange(p));
        if pub.asymmetry.approximate(p), lbl = [lbl ' (approx)']; end %#ok<AGROW>
        labels{end+1} = lbl; %#ok<AGROW>
    end
    yline(ax, 0, ':');
    xticks(ax, 1:x);
    xticklabels(ax, labels);
    ylabel(ax, [char(idx) ' (%)']);
    title(ax, sprintf('V1 %s, %s (1-8 deg; bar = median)', idx, ...
        wfName(ib)));
    grid(ax, 'on');
end
end
title(tl, {'V1 polar-angle asymmetry: distance-based meridian wedges', ...
    'HVA = 100(HM - VM)/mean, VMA = 100(LVM - UVM)/mean'});
savePng(fig, fullfile(folder, "cmf_asymmetry.png"));

% ---------- V1/V2 borders: inferred vs field sign ----------
fig = figure('Visible', 'off', 'Position', [0 0 1500 450]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
hc = [0.2 0.4 0.8; 0.85 0.4 0.1];
ax = nexttile(tl);
hold(ax, 'on');
for k = 1:2
    ai = cellfun(@(r) r.borders(k).area.inferredV1, R);
    af = cellfun(@(r) r.borders(k).area.empiricalV1, R);
    scatter(ax, ai, af, 25, hc(k,:), 'filled', 'MarkerFaceAlpha', 0.7);
end
lim = [min(ax.XLim(1), ax.YLim(1)), max(ax.XLim(2), ax.YLim(2))];
plot(ax, lim, lim, 'k:');
axis(ax, 'equal');
xlim(ax, lim);
ylim(ax, lim);
xlabel(ax, 'V1 1-8 deg, inferred borders (mm²)');
ylabel(ax, 'V1 1-8 deg, field-sign borders (mm²)');
legend(ax, {'lh', 'rh'}, 'Location', 'northwest');
title(ax, 'V1 surface area per hemisphere');
grid(ax, 'on');

ax = nexttile(tl);
hold(ax, 'on');
bands = [1 2; 2 4; 4 8];
parts = ["dorsal", "ventral"];
pc = [0.8 0.3 0.2; 0.2 0.4 0.8];
labels = {};
x = 0;
for b = 1:3
    for p = 1:2
        x = x + 1;
        v = nan(n, 2);
        for i = 1:n
            for k = 1:2
                D = R{i}.borders(k).displacement;
                e = D.(parts(p) + "Ecc");
                s = e >= bands(b,1) & e < bands(b,2);
                v(i, k) = mean(D.(parts(p))(s));
            end
        end
        v = v(:);
        swarmchart(ax, x*ones(size(v)), v, 12, pc(p,:), 'filled', ...
            'XJitterWidth', 0.5, 'MarkerFaceAlpha', 0.6);
        plot(ax, x + [-0.3 0.3], median(v, 'omitnan')*[1 1], 'k-', ...
            'LineWidth', 2.5);
        labels{end+1} = sprintf('%s %g-%g°', parts(p), bands(b,:)); %#ok<AGROW>
    end
end
yline(ax, 0, ':');
xticks(ax, 1:x);
xticklabels(ax, labels);
ylabel(ax, 'mean signed shift per hemisphere (mm)');
title(ax, {'Field-sign border relative to inferred', ...
    '(+ = V1 larger; cap ±' + string(R{1}.borders(1).maxShift) + ' mm)'});
grid(ax, 'on');

ax = nexttile(tl);
dc = cellfun(@(r) [r.borders.area], R, 'UniformOutput', false);
dc = cellfun(@(a) [a.dice], dc, 'UniformOutput', false);
dc = [dc{:}];
histogram(ax, dc, 0.7:0.01:1, 'FaceColor', [0.4 0.4 0.4]);
xlabel(ax, 'Dice overlap of the two V1s (1-8 deg)');
ylabel(ax, 'hemispheres');
title(ax, sprintf('V1 overlap (median %.2f)', median(dc)));
grid(ax, 'on');
title(tl, sprintf(['V1/V2 border: Bayesian-inferred (data + anatomical ' ...
    'prior) vs empirical field sign (FWHM %g mm), n = %d'], ...
    R{1}.borders(1).fwhm, n));
savePng(fig, fullfile(folder, "cmf_borders.png"));

% ---------- fit parameters ----------
fig = figure('Visible', 'off', 'Position', [0 0 1100 450]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
for par = ["A", "e2"]
    ax = nexttile(tl);
    hold(ax, 'on');
    for is = 1:numel(srcs)
        source = srcs(is);
        off = 0.5 * ((is - 0.5) / numel(srcs) - 0.5);
        V = cell2mat(cellfun(@(r) r.(source).fit.(par)', R, 'UniformOutput', false));
        swarmchart(ax, repmat((1:nA) + off, n, 1), V, 12, srcCol.(source), ...
            'filled', 'XJitterWidth', 0.5 / numel(srcs), 'DisplayName', source);
    end
    ref = struct('A', [17.3 29.2 22.8 19.4], 'e2', [0.75 3.67 2.54 2.69]);
    plot(ax, 1, ref.(par)(1), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'y', ...
        'DisplayName', 'Horton & Hoyt 1991');
    plot(ax, 1:3, ref.(par)(2:4), 'kd', 'MarkerSize', 9, ...
        'MarkerFaceColor', [0.6 0.9 0.6], 'DisplayName', 'Dougherty 2003');
    xticks(ax, 1:nA);
    xticklabels(ax, names);
    if par == "A"
        ylabel(ax, 'A (mm)');
    else
        ylabel(ax, 'e_2 (deg)');
    end
    legend(ax, 'Location', 'best');
    grid(ax, 'on');
end
title(tl, sprintf('Fit of areal CMF = (A/(e + e_2))^2, %g-%g deg', ...
    R{1}.options.fitRange));
savePng(fig, fullfile(folder, "cmf_fitParameters.png"));

end

function addPublished(ax, pub, areaName, colors)
e = logspace(0, log10(8), 50);
style = {'--', '-.', ':', '--', '-.', ':'};
for p = 1:numel(pub.cmf)
    if strcmp(pub.cmf(p).area, areaName)
        plot(ax, e, pub.cmf(p).fun(e), style{p}, 'Color', colors(p,:), ...
            'LineWidth', 1.5, 'DisplayName', pub.cmf(p).name);
    end
end
for p = 1:numel(pub.point)
    if strcmp(pub.point(p).area, areaName)
        errorbar(ax, pub.point(p).ecc, pub.point(p).cmf, pub.point(p).sd, ...
            'ks', 'MarkerFaceColor', 'k', 'DisplayName', pub.point(p).name);
    end
end
end

function savePng(fig, f)
exportgraphics(fig, f, 'Resolution', 120);
close(fig);
end
