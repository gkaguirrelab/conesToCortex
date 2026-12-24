function group = runCMFAllSubjects(options)
% Compute cortical magnification for every subject and collect the results
%
% Syntax:
%   group = runCMFAllSubjects()
%   group = runCMFAllSubjects(subjects=["TOME_3001" "TOME_3002"])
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
%   signed border shifts (estimateV1Border).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   subjects              - String vector. Default listRetinoSubjects().
%   dataRoot              - TOME_c2cx folder. Default c2cxDataRoot().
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
    options.subjects (:,1) string = listRetinoSubjects()
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

subjects = options.subjects;
n = numel(subjects);
results = cell(n, 1);
for i = 1:n
    fprintf('%s (%d/%d)\n', subjects(i), i, n);
    results{i} = computeSubjectCMF(subjects(i), dataRoot=options.dataRoot, ...
        save=true);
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
end

group.subjects = subjects;
group.results = results;
group.summary = T;

folder = cmfResultsDir("group");
if ~isfolder(folder), mkdir(folder); end
save(fullfile(folder, 'cmfGroup.mat'), 'group');
writetable(T, fullfile(folder, 'cmfSummary.csv'));

end
