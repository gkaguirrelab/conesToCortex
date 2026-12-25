function C = runAsymmetryComparison(options)
% V1 polar-angle asymmetries of TOME, NYU and HCP with matched wedges
%
% Syntax:
%   C = runAsymmetryComparison()
%   C = runAsymmetryComparison(nyuSmoothing=[0 2 4 6])
%
% Description:
%   Puts three datasets through distance-based V1 meridian wedges with
%   the same widths and eccentricity bands, to find which features of
%   the TOME data make its asymmetries weaker than published:
%
%     TOME  this study (loadRetinoSubject), 3T, bars, 10.4 deg aperture;
%           wedges from the inferred and the field-sign V1/V2 borders.
%     TOME32k  the same subjects on the 32k fs_LR mesh where the pRFs
%           were fitted (loadTOME32kSubject), as Benson et al. 2021 did
%           for HCP; inferred and field-sign borders.
%     NYU   NYU Retinotopy Dataset (loadNYUSubject; Himmelberg et al.
%           2021), 3T, bars, 12.4 deg; wedges from the inferred,
%           field-sign, hand-drawn and (addCNNLabels) CNN-predicted
%           borders (Benson et al. 2025); and, with hand-drawn and
%           inferred borders, after smoothing the empirical pRF centres
%           along the surface (smoothEmpiricalMap) by each FWHM in
%           nyuSmoothing.
%     HCP   Benson et al. 2021 (eLife), 7T; their per-subject wedge
%           surface areas (DROI_table.csv from OSF 5gprz), hand-labelled
%           borders. Not recomputed: read from the table.
%
%   Wedges: cmfMeridianWedges with the empirical map, wedge half-widths
%   in widths (deg; Benson's angle_delta), 1-deg eccentricity bands from
%   1 to 7 deg as in Benson's table. HVA = 100*(HM - (UVM + LVM)) /
%   mean, VMA = 100*(LVM - UVM) / mean; both hemispheres summed. For HCP
%   the vertical-meridian areas are the V1 parts of Benson's dorsal and
%   ventral wedges (dorsal_v1, ventral_v1), and HM is "horizontal".
%
%   Also returns per-subject map features (retinoMapFeatures) for TOME
%   and NYU.
%
%   Polar angle convention: neuropythy's, folded (0 = UVM, 180 = LVM).
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   datasets              - Which to run, from "TOME", "TOME32k", "NYU",
%                           "HCP". Default all. With save, rows of the
%                           others are kept from the existing results.
%   widths                - Wedge half-widths (deg). Default [10 20 30].
%   nyuSmoothing          - FWHM values (mm) for the smoothing test.
%                           Default [2 4 6] (0, no smoothing, is always
%                           run).
%   hcpTable              - Path to Benson's DROI_table.csv. Default in
%                           results/external/benson2021_osf5gprz.
%   cnn                   - Logical. Default true: also use the CNN labels
%                           of addCNNLabels as borders where their files
%                           exist (NYU: "cnn_anat", "cnn_func",
%                           "cnn_funcYup", "cnn_fnyu"; TOME, both meshes:
%                           "cnn_anat", "cnn_func", "cnn_fnyu").
%   save                  - Logical. Default true: writes
%                           asymmetryComparison.mat and .csv in
%                           cmfResultsDir("comparison").
%
% Outputs:
%   C                     - Struct: wedges (table, one row per dataset x
%                           border x smoothing x width x subject, with
%                           areas HM, UVM, LVM in mm², HVA, VMA),
%                           features (table, retinoMapFeatures rows with
%                           a dataset column), options.
%
% Examples:
%{
    C = runAsymmetryComparison();
    plotAsymmetryComparison(C);
%}

arguments
    options.datasets (1,:) string {mustBeMember(options.datasets, ...
        ["TOME", "TOME32k", "NYU", "HCP"])} = ["TOME", "TOME32k", "NYU", "HCP"]
    options.widths (1,:) double = [10 20 30]
    options.nyuSmoothing (1,:) double {mustBePositive} = [2 4 6]
    options.hcpTable {mustBeTextScalar} = fullfile(fileparts(fileparts( ...
        mfilename('fullpath'))), 'results', 'external', ...
        'benson2021_osf5gprz', 'DROI_table.csv')
    options.save (1,1) logical = true
    options.cnn (1,1) logical = true
end

eccEdges = 1:7;
rows = {};
feats = {};

% TOME, on the native and the 32k meshes
for ds = intersect(["TOME", "TOME32k"], options.datasets, 'stable')
    for s = listRetinoSubjects()'
        fprintf('%s %s\n', ds, s);
        if ds == "TOME"
            subj = loadRetinoSubject(s);
        else
            subj = loadTOME32kSubject(s);
        end
        subj = addV1Borders(subj);
        f = retinoMapFeatures(subj);
        f.dataset = repmat(ds, height(f), 1);
        feats{end+1} = f; %#ok<AGROW>
        tomeBorders = ["inferred", "fieldsign"];
        if options.cnn
            subj = addCNNLabels(subj, models=["anat", "func", "fnyu"]);
            if isfield(subj.hemi, 'altLabels') && ~isempty(fieldnames(subj.hemi(1).altLabels))
                tomeBorders = [tomeBorders, string(fieldnames(subj.hemi(1).altLabels))']; %#ok<AGROW>
            end
        end
        for b = tomeBorders
            rows{end+1} = wedgeRows(subj, ds, b, 0, options.widths, eccEdges); %#ok<AGROW>
        end
    end
end

% NYU
nyuSubjects = strings(0, 1);
if ismember("NYU", options.datasets), nyuSubjects = listNYUSubjects(); end
for s = nyuSubjects'
    fprintf('NYU %s\n', s);
    subj = addV1Borders(loadNYUSubject(s));
    f = retinoMapFeatures(subj);
    f.dataset = repmat("NYU", height(f), 1);
    feats{end+1} = f; %#ok<AGROW>
    nyuBorders = ["inferred", "fieldsign", "drawn"];
    if options.cnn
        % CNN labels (Benson et al. 2025), where they have been made
        subj = addCNNLabels(subj);
        if isfield(subj.hemi, 'altLabels')
            nyuBorders = [nyuBorders, string(fieldnames(subj.hemi(1).altLabels))']; %#ok<AGROW>
        end
    end
    for b = nyuBorders
        rows{end+1} = wedgeRows(subj, "NYU", b, 0, options.widths, eccEdges); %#ok<AGROW>
    end
    for fw = options.nyuSmoothing
        sm = subj;
        for k = 1:2
            sm.hemi(k) = smoothEmpiricalMap(subj.hemi(k), fw);
        end
        f = retinoMapFeatures(sm);
        f.dataset = repmat("NYU smoothed " + fw + " mm", height(f), 1);
        feats{end+1} = f; %#ok<AGROW>
        for b = ["inferred", "drawn"]
            rows{end+1} = wedgeRows(sm, "NYU", b, fw, options.widths, eccEdges); %#ok<AGROW>
        end
    end
end

% HCP (Benson et al. 2021)
if ismember("HCP", options.datasets)
    rows{end+1} = hcpRows(options.hcpTable, options.widths, eccEdges);
end

C.wedges = vertcat(rows{:});
C.features = vertcat(feats{:});
C.options = options;
C.eccEdges = eccEdges;

if options.save
    folder = cmfResultsDir("comparison");
    if ~isfolder(folder), mkdir(folder); end
    old = fullfile(folder, 'asymmetryComparison.mat');
    if isfile(old)
        % Keep the datasets not rerun this time
        P = load(old, 'C');
        keepW = ~ismember(P.C.wedges.dataset, C.wedges.dataset);
        keepF = ~ismember(P.C.features.dataset, C.features.dataset) & ...
            ~(startsWith(P.C.features.dataset, "NYU") & ...
            ismember("NYU", options.datasets));
        C.wedges = [P.C.wedges(keepW, :); C.wedges];
        C.features = [P.C.features(keepF, :); C.features];
    end
    save(fullfile(folder, 'asymmetryComparison.mat'), 'C');
    writetable(C.wedges, fullfile(folder, 'asymmetryComparison.csv'));
    writetable(C.features, fullfile(folder, 'mapFeatures.csv'));
end

end

function T = wedgeRows(subj, dataset, borders, smoothing, widths, eccEdges)
n = numel(widths);
r = struct('dataset', repmat(string(dataset), n, 1), ...
    'borders', repmat(string(borders), n, 1), ...
    'smoothing', repmat(smoothing, n, 1), 'width', widths(:), ...
    'subject', repmat(string(subj.subject), n, 1), ...
    'HM', nan(n,1), 'UVM', nan(n,1), 'LVM', nan(n,1));
T = struct2table(r);
for i = 1:n
    w = cmfMeridianWedges(subj, mapSource="empirical", borders=borders, ...
        wedgeWidth=widths(i), eccEdges=eccEdges);
    T.HM(i) = sum(w.HM.surfaceArea);
    T.UVM(i) = sum(w.UVM.surfaceArea);
    T.LVM(i) = sum(w.LVM.surfaceArea);
end
T.HVA = 100 * (T.HM - (T.UVM + T.LVM)) ./ ((T.HM + T.UVM + T.LVM) / 2);
T.VMA = 100 * (T.LVM - T.UVM) ./ ((T.LVM + T.UVM) / 2);
end

function T = hcpRows(file, widths, eccEdges)
D = readtable(file, 'TextType', 'string');
D = D(D.min_eccentricity_deg >= eccEdges(1) & ...
    D.max_eccentricity_deg <= eccEdges(end), :);
sids = unique(D.sid);
rows = {};
for w = widths
    Dw = D(D.angle_delta_deg == w, :);
    if isempty(Dw), continue; end
    [g, sid] = findgroups(Dw.sid);
    area = @(b) splitapply(@(a, bb) sum(a(bb == b)), ...
        Dw.surface_area_mm2, Dw.boundary, g);
    n = numel(sid);
    T = table(repmat("HCP", n, 1), repmat("drawn", n, 1), zeros(n, 1), ...
        repmat(w, n, 1), string(sid), area("horizontal"), ...
        area("ventral_v1"), area("dorsal_v1"), 'VariableNames', ...
        {'dataset', 'borders', 'smoothing', 'width', 'subject', 'HM', ...
        'UVM', 'LVM'});
    rows{end+1} = T; %#ok<AGROW>
end
T = vertcat(rows{:});
T.HVA = 100 * (T.HM - (T.UVM + T.LVM)) ./ ((T.HM + T.UVM + T.LVM) / 2);
T.VMA = 100 * (T.LVM - T.UVM) ./ ((T.LVM + T.UVM) / 2);
assert(numel(sids) == numel(unique(T.subject)));
end
