function group = runCMFAllSubjects(options)
% Compute cortical magnification for every subject and collect the results
%
% Syntax:
%   group = runCMFAllSubjects()
%   group = runCMFAllSubjects(subjects=["TOME_3001" "TOME_3002"])
%   group = runCMFAllSubjects(dataset="nyu")
%
% Description:
%   Runs computeSubjectCMF for each subject (saving
%   results/cmf/subjects/<subject>.mat), then gathers the group results
%   into one struct, saved as results/cmf/group/cmfGroup.mat, and a
%   table with one row per subject, results/cmf/group/cmfSummary.csv,
%   holding for each visual area the surface area within 7 deg and the
%   Horton & Hoyt-form fit (A, e2) for each map source (columns tagged
%   emp, inf and cln for the empirical, inferred and cleaned maps), and
%   the V1 wedge asymmetries (HVA, VMA; suffix _fs with the field-sign
%   V1/V2 borders), and per hemisphere the V1 area (1-8 deg) with the
%   inferred and field-sign borders, their Dice overlap and the median
%   signed border shifts (estimateV1Border); for "nyu" also the
%   hand-drawn V1 area and the Dice overlap of inferred and field-sign V1
%   with it, and asymmetries with hand-drawn borders (suffix _drawn).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   dataset               - "tome" (default), "nyu" (NYU Retinotopy
%                           Dataset) or "tome32k" (TOME maps on the 32k
%                           mesh); results in cmfResultsDir(.., dataset).
%   subjects              - String vector. Default listRetinoSubjects()
%                           or listNYUSubjects().
%   dataRoot              - Data folder. Default from the dataset.
%
% Outputs:
%   group                 - Struct: subjects, results (cell of
%                           computeSubjectCMF outputs), summary (table).
%
% Examples:
%{
    group = runCMFAllSubjects();
    plotCMFGroup(group);
%}

arguments
    options.dataset (1,1) string {mustBeMember(options.dataset, ["tome", "nyu", "tome32k"])} = "tome"
    options.subjects (:,1) string = strings(0, 1)
    options.dataRoot {mustBeTextScalar} = ""
end

subjects = options.subjects;
if isempty(subjects)
    if options.dataset == "nyu"
        subjects = listNYUSubjects();
    elseif options.dataset == "tome32k"
        subjects = listRetinoSubjects();
        has = arrayfun(@(s) isfile(fullfile(c2cxDataRoot, 'retinotopicMaps', ...
            s, s + "_maps_cifti.zip")), subjects);
        subjects = subjects(has);
    else
        subjects = listRetinoSubjects();
    end
end
n = numel(subjects);
results = cell(n, 1);
for i = 1:n
    fprintf('%s (%d/%d)\n', subjects(i), i, n);
    results{i} = computeSubjectCMF(subjects(i), dataset=options.dataset, ...
        dataRoot=options.dataRoot, save=true);
end

% One row per subject
names = results{1}.areaNames;
sources = results{1}.options.sources;
tags = struct('empirical', "emp", 'inferred', "inf", 'cleaned', "cln");
T = table(subjects, 'VariableNames', {'subject'});
for a = 1:numel(names)
    T.(names{a} + "_area7") = cellfun(@(r) r.surfaceArea7(a), results);
    for src = sources
        tag = tags.(src);
        T.(names{a} + "_A_" + tag) = cellfun(@(r) r.(src).fit.A(a), results);
        T.(names{a} + "_e2_" + tag) = cellfun(@(r) r.(src).fit.e2(a), results);
    end
end
widths = results{1}.options.wedgeWidths;
for src = sources
    tag = tags.(src);
    for iw = 1:numel(widths)
        T.("V1_HVA" + widths(iw) + "_" + tag) = ...
            cellfun(@(r) r.(src).wedges(iw).HVA, results);
        T.("V1_VMA" + widths(iw) + "_" + tag) = ...
            cellfun(@(r) r.(src).wedges(iw).VMA, results);
        T.("V1_HVA" + widths(iw) + "_" + tag + "_fs") = ...
            cellfun(@(r) r.(src).wedgesFS(iw).HVA, results);
        T.("V1_VMA" + widths(iw) + "_" + tag + "_fs") = ...
            cellfun(@(r) r.(src).wedgesFS(iw).VMA, results);
        if isfield(results{1}.(src), 'wedgesDrawn')
            T.("V1_HVA" + widths(iw) + "_" + tag + "_drawn") = ...
                cellfun(@(r) r.(src).wedgesDrawn(iw).HVA, results);
            T.("V1_VMA" + widths(iw) + "_" + tag + "_drawn") = ...
                cellfun(@(r) r.(src).wedgesDrawn(iw).VMA, results);
        end
    end
end

% V1/V2 border disagreement (field sign vs inferred), per hemisphere
for k = 1:2
    hn = ["lh", "rh"];
    T.("V1area_inf_" + hn(k)) = cellfun(@(r) r.borders(k).area.inferredV1, results);
    T.("V1area_fs_" + hn(k)) = cellfun(@(r) r.borders(k).area.empiricalV1, results);
    T.("V1dice_" + hn(k)) = cellfun(@(r) r.borders(k).area.dice, results);
    T.("borderShiftDorsal_" + hn(k)) = cellfun(@(r) r.borders(k).summary.signed(end,1), results);
    T.("borderShiftVentral_" + hn(k)) = cellfun(@(r) r.borders(k).summary.signed(end,2), results);
    if isfield(results{1}, 'bordersDrawn')
        T.("V1area_drawn_" + hn(k)) = cellfun(@(r) r.bordersDrawn(k).inferred.area.refV1, results);
        T.("V1dice_inf_drawn_" + hn(k)) = cellfun(@(r) r.bordersDrawn(k).inferred.area.dice, results);
        T.("V1dice_fs_drawn_" + hn(k)) = cellfun(@(r) r.bordersDrawn(k).fieldsign.area.dice, results);
    end
end

group.dataset = options.dataset;
group.subjects = subjects;
group.results = results;
group.summary = T;

folder = cmfResultsDir("group", options.dataset);
if ~isfolder(folder), mkdir(folder); end
save(fullfile(folder, 'cmfGroup.mat'), 'group');
writetable(T, fullfile(folder, 'cmfSummary.csv'));

end
