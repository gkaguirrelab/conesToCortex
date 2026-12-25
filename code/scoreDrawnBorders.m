function S = scoreDrawnBorders(rater, options)
% Score a rater's hand-drawn NYU borders against the NYU hand-drawn labels
%
% Syntax:
%   S = scoreDrawnBorders(rater)
%   S = scoreDrawnBorders(rater, set="practice", eccMax=7)
%
% Description:
%   For each NYU subject of the set that the rater has drawn
%   (drawBorders), compares the rater's V1-V3 labels with the NYU
%   hand-drawn labels, and does the same for benchmark label sources
%   (by default Benson et al.'s NYU-retrained CNN, "cnn_fnyu", and the
%   Bayesian inferred labels), so that rater and benchmarks are scored
%   by identical measures on the same hemispheres:
%   - Dice overlap of V1, V2 and V3, by surface area, within eccMax
%     (inferred eccentricity; labels are cut there).
%   - V1/V2 border distance (mm): border vertices are V1 vertices with
%     a V2 neighbour at 1 deg <= inferred eccentricity <= eccMax; the
%     mean, over both directions, of each border vertex's distance
%     (midgray, straight line) to the nearest vertex of the other border.
%   - Per subject, with both hemispheres drawn: V1 meridian-wedge HVA and
%     VMA (cmfMeridianWedges, empirical map, stripes 1:7 deg, as
%     runAsymmetryComparison) for each wedge width, with each label
%     source's V1/V2 borders and with the NYU drawn borders; then, over
%     subjects, the correlation of each source's HVA with the drawn HVA
%     and the median difference (bias).
%   The default pass marks are provisional (see HANDOFF): about as good
%   as the NYU-retrained CNN on the test set (V1 Dice 0.92, border
%   1.55 mm, HVA r 0.91, bias +7 at ±20 deg). They should be fixed,
%   ideally from inter-rater agreement, before the test set is scored.
%
%   NYU has one set of drawn labels per subject, so agreement with it
%   includes the NYU rater's own errors; perfect agreement is not
%   expected even for an expert.
%
% Inputs:
%   rater                 - String. Rater ID used with drawBorders.
%
% Optional key/value pairs:
%   set                   - "test" (default) or "practice"
%                           (borderTrainingSets).
%   eccMax                - Eccentricity limit (deg). Default 7.
%   widths                - Wedge half-widths (deg). Default [10 20 30].
%   compare               - Benchmark sources: "cnn_<model>" (needs
%                           addCNNLabels files) or "inferred". Default
%                           ["cnn_fnyu", "inferred"].
%   passDiceV1            - Default 0.90 (median over hemispheres).
%   passBorderMm          - Default 2 (median).
%   passHvaR              - Default 0.8 (wedge width hvaWidth).
%   passHvaBias           - Default 10 (|median bias|, HVA points).
%   hvaWidth              - Wedge width for the HVA pass marks. Default 20.
%   save                  - Logical. Default true: writes
%                           score_<set>_<time>.mat and the hemisphere
%                           table as .csv in drawnBordersDir(rater).
%
% Outputs:
%   S                     - Struct: hemis (table: subject, hemi, source,
%                           diceV1-3, borderMm, minutes, saved),
%                           subjects (table: subject, source, width, HVA,
%                           VMA, HVAdrawn, VMAdrawn), summary (table per
%                           source), pass (struct of logicals for the
%                           rater), options.
%
% Examples:
%{
    S = scoreDrawnBorders("GKA", set="practice");
    disp(S.summary)
%}

arguments
    rater (1,1) string
    options.set (1,1) string {mustBeMember(options.set, ["test", "practice"])} = "test"
    options.eccMax (1,1) double {mustBePositive} = 7
    options.widths (1,:) double = [10 20 30]
    options.compare (1,:) string = ["cnn_fnyu", "inferred"]
    options.passDiceV1 (1,1) double = 0.90
    options.passBorderMm (1,1) double = 2
    options.passHvaR (1,1) double = 0.8
    options.passHvaBias (1,1) double = 10
    options.hvaWidth (1,1) double = 20
    options.save (1,1) logical = true
end

sets = borderTrainingSets();
subjects = sets.(options.set);
folder = drawnBordersDir(rater, "nyu");
sources = ["rater", options.compare];
cnnModels = extractAfter(options.compare(startsWith(options.compare, ...
    "cnn_")), "cnn_");

hemiRows = {};
subjRows = {};
for s = subjects'
    files = fullfile(folder, s + "_" + ["lh" "rh"] + ".mat");
    have = isfile(files);
    if ~any(have)
        continue
    end
    subj = loadNYUSubject(s);
    if ~isempty(cnnModels)
        subj = addCNNLabels(subj, models=cnnModels);
    end
    D = cell(1, 2);
    for k = 1:2
        if ~have(k)
            continue
        end
        L = load(files(k), 'D');
        D{k} = L.D;
        subj.hemi(k).altLabels.rater = D{k}.varea;
    end
    for k = find(have)
        h = subj.hemi(k);
        ref = clip(h.drawn.varea, h, options.eccMax);
        for src = sources
            va = labelsOf(h, src);
            if isempty(va)
                continue
            end
            va = clip(va, h, options.eccMax);
            d = arrayfun(@(a) dice(h, va == a, ref == a), 1:3);
            bm = borderDistance(h, va, ref, options.eccMax);
            hemiRows(end+1, :) = {s, string(h.name), src, d(1), d(2), ...
                d(3), bm, D{k}.minutes, D{k}.saved, D{k}.complete}; %#ok<AGROW>
        end
    end
    if all(have) && all(cellfun(@(x) x.complete, D))
        for w = options.widths
            wd = cmfMeridianWedges(subj, mapSource="empirical", ...
                borders="drawn", wedgeWidth=w, eccEdges=1:7);
            [hvaD, vmaD] = indices(wd);
            for src = sources
                b = src;
                if src == "inferred"
                    b = "inferred";
                elseif ~isfield(subj.hemi(1), 'altLabels') || ...
                        ~isfield(subj.hemi(1).altLabels, src)
                    continue
                end
                wr = cmfMeridianWedges(subj, mapSource="empirical", ...
                    borders=b, wedgeWidth=w, eccEdges=1:7);
                [hva, vma] = indices(wr);
                subjRows(end+1, :) = {s, src, w, hva, vma, hvaD, vmaD}; %#ok<AGROW>
            end
        end
    end
end

if isempty(hemiRows)
    error('scoreDrawnBorders:none', 'No %s drawings by %s in %s', ...
        options.set, rater, folder);
end
hemis = cell2table(hemiRows, 'VariableNames', {'subject', 'hemi', ...
    'source', 'diceV1', 'diceV2', 'diceV3', 'borderMm', 'minutes', ...
    'saved', 'complete'});
hemis.minutes(hemis.source ~= "rater") = NaN;
if isempty(subjRows)
    subjT = cell2table(cell(0, 7), 'VariableNames', {'subject', ...
        'source', 'width', 'HVA', 'VMA', 'HVAdrawn', 'VMAdrawn'});
else
    subjT = cell2table(subjRows, 'VariableNames', {'subject', ...
        'source', 'width', 'HVA', 'VMA', 'HVAdrawn', 'VMAdrawn'});
end

% Summary per source
sumRows = {};
for src = sources
    hs = hemis(hemis.source == src, :);
    if isempty(hs)
        continue
    end
    ss = subjT(subjT.source == src & subjT.width == options.hvaWidth, :);
    if height(ss) >= 3
        r = corr(ss.HVA, ss.HVAdrawn);
    else
        r = NaN;
    end
    bias = median(ss.HVA - ss.HVAdrawn);
    sumRows(end+1, :) = {src, height(hs), median(hs.diceV1), ...
        median(hs.diceV2), median(hs.diceV3), median(hs.borderMm), ...
        height(ss), r, bias}; %#ok<AGROW>
end
summary = cell2table(sumRows, 'VariableNames', {'source', 'nHemis', ...
    'diceV1', 'diceV2', 'diceV3', 'borderMm', 'nSubjects', 'hvaR', ...
    'hvaBias'});

rs = summary(summary.source == "rater", :);
pass.diceV1 = rs.diceV1 >= options.passDiceV1;
pass.borderMm = rs.borderMm <= options.passBorderMm;
pass.hvaR = rs.hvaR >= options.passHvaR;
pass.hvaBias = abs(rs.hvaBias) <= options.passHvaBias;
pass.all = pass.diceV1 && pass.borderMm && pass.hvaR && pass.hvaBias;
if options.set == "test" && rs.nSubjects < numel(subjects)
    pass.all = false;
    pass.note = sprintf('only %d of %d test subjects complete', ...
        rs.nSubjects, numel(subjects));
end

S = struct('rater', rater, 'set', options.set, 'hemis', hemis, ...
    'subjects', subjT, 'summary', summary, 'pass', pass, ...
    'options', options);

fprintf('\n%s, %s set: %d hemispheres, %d subjects with both drawn\n', ...
    rater, options.set, rs.nHemis, rs.nSubjects);
fprintf('%-10s %6s %6s %6s %9s %7s %8s\n', 'source', 'V1', 'V2', 'V3', ...
    'border mm', 'HVA r', 'HVA bias');
for i = 1:height(summary)
    fprintf('%-10s %6.2f %6.2f %6.2f %9.2f %7.2f %8.1f\n', ...
        summary.source(i), summary.diceV1(i), summary.diceV2(i), ...
        summary.diceV3(i), summary.borderMm(i), summary.hvaR(i), ...
        summary.hvaBias(i));
end
fprintf(['Pass marks (provisional): V1 Dice >= %.2f %s, border <= %.1f ' ...
    'mm %s, HVA r >= %.2f %s, |bias| <= %g %s\n'], options.passDiceV1, ...
    yn(pass.diceV1), options.passBorderMm, yn(pass.borderMm), ...
    options.passHvaR, yn(pass.hvaR), options.passHvaBias, yn(pass.hvaBias));
if isfield(pass, 'note')
    fprintf('Not passed: %s\n', pass.note);
end

if options.save
    stamp = string(datetime('now', 'Format', 'yyyyMMdd_HHmm'));
    base = fullfile(drawnBordersDir(rater), ...
        "score_" + options.set + "_" + stamp);
    save(base + ".mat", 'S');
    writetable(hemis, base + "_hemis.csv");
end

end

function va = labelsOf(h, src)
switch src
    case "inferred"
        va = h.inferred.varea;
    otherwise
        if isfield(h, 'altLabels') && isfield(h.altLabels, src)
            va = h.altLabels.(src);
        else
            va = [];
        end
end
end

function va = clip(va, h, eccMax)
va = double(va);
va(va > 3 | h.inferred.eccen > eccMax | ~isfinite(h.inferred.eccen)) = 0;
end

function d = dice(h, A, B)
a = h.vertexArea;
d = 2 * sum(a(A & B)) / (sum(a(A)) + sum(a(B)));
end

function m = borderDistance(h, va, ref, eccMax)
b1 = v1v2(h, va, eccMax);
b2 = v1v2(h, ref, eccMax);
if isempty(b1) || isempty(b2)
    m = NaN;
    return
end
[~, d1] = knnsearch(h.midgray(b2, :), h.midgray(b1, :));
[~, d2] = knnsearch(h.midgray(b1, :), h.midgray(b2, :));
m = (mean(d1) + mean(d2)) / 2;
end

function v = v1v2(h, va, eccMax)
E = [h.faces(:, [1 2]); h.faces(:, [2 3]); h.faces(:, [3 1])];
k = va(E(:,1)) == 1 & va(E(:,2)) == 2;
v = unique(E(k, 1));
e = h.inferred.eccen(v);
v = v(e >= 1 & e <= eccMax);
end

function [hva, vma] = indices(w)
HM = sum(w.HM.surfaceArea);
UVM = sum(w.UVM.surfaceArea);
LVM = sum(w.LVM.surfaceArea);
hva = 100 * (HM - (UVM + LVM)) / ((HM + UVM + LVM) / 2);
vma = 100 * (LVM - UVM) / ((LVM + UVM) / 2);
end

function s = yn(t)
if t
    s = '(yes)';
else
    s = '(no)';
end
end
