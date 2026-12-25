function subj = addCNNLabels(subj, options)
% Add V1-V3 labels predicted by the Benson et al. (2025) CNNs to a subject
%
% Syntax:
%   subj = addCNNLabels(subj)
%   subj = addCNNLabels(subj, models=["anat" "fnyu"])
%
% Description:
%   Reads visual-area labels predicted by the U-Net CNNs of Benson, Song,
%   Chen, Miyata, Takemura & Winawer (2025, bioRxiv
%   10.1101/2025.05.16.654503; code github.com/noahbenson/visual-autolabel,
%   weights OSF c49dv) and stores each as h.altLabels.cnn_<model>, a varea
%   vector (0 outside, 1-3 = V1-V3) that cmfMeridianWedges can use as
%   borders="cnn_<model>". The CNNs only label cortex within 7 deg.
%
%   The labels are made outside MATLAB by the Python scripts in
%   code/python (run_visual_autolabel_nyu.py, run_visual_autolabel_tome.py;
%   see HANDOFF "CNN visual-area labels") and saved, on each subject's
%   native FreeSurfer surface, as <folder>/<subject>/{lh,rh}.<model>_varea.mgz.
%   Models:
%     anat     anatomy only (T1-derived features), trained on HCP
%     func     anatomy + pRF maps, trained on HCP. NYU: y fed as stored
%              (vistasoft, y down), as in the paper. TOME: y up, as HCP.
%     funcYup  (NYU only) the same model with NYU y flipped to point up
%     fnyu     func retrained on 34 NYU subjects (9 held out); TOME y
%              flipped to point down, as NYU's were in training
%
%   For the TOME 32k dataset (loadTOME32kSubject) the native labels are
%   carried to each 32k vertex from the nearest native midgray vertex.
%   The FreeSurfer (tkr) and HCP T1w surface coordinates differ by a
%   translation, estimated from the midgray-surface centroids and refined
%   by five rounds of median nearest-point offsets; the function
%   errors if the median 32k-to-native distance is over 2 mm.
%
% Inputs:
%   subj                  - Struct from loadNYUSubject, loadRetinoSubject
%                           or loadTOME32kSubject.
%
% Optional key/value pairs:
%   folder                - Folder of label files. Default
%                           cmfResultsDir("cnn", "nyu") for NYU, else
%                           cmfResultsDir("cnn") (TOME, both meshes).
%   models                - String array of models to read. Default
%                           anat, func, funcYup, fnyu; missing files are
%                           skipped silently.
%   keepMainV1            - Logical. Default true: keep only the largest
%                           connected piece of V1 (by surface area) and
%                           set other V1 pieces to 0. The CNNs sometimes
%                           label small detached patches as V1, which
%                           would add spurious V1/V2 borders. The area
%                           dropped is in h.altLabelsDropped.cnn_<model>
%                           (mm²).
%
% Outputs:
%   subj                  - The subject with hemi(k).altLabels added.
%
% Examples:
%{
    subj = addCNNLabels(loadNYUSubject("sub-wlsubj001"));
    w = cmfMeridianWedges(subj, borders="cnn_fnyu", wedgeWidth=20, ...
        eccEdges=1:7);
    s32 = addCNNLabels(loadTOME32kSubject("TOME_3001"));
%}

arguments
    subj (1,1) struct
    options.folder {mustBeTextScalar} = ""
    options.models (1,:) string = ["anat", "func", "funcYup", "fnyu"]
    options.keepMainV1 (1,1) logical = true
end

folder = string(options.folder);
if folder == ""
    if subj.dataset == "nyu"
        folder = cmfResultsDir("cnn", "nyu");
    else
        folder = cmfResultsDir("cnn");
    end
end
is32k = subj.dataset == "tome32k";
hemis = ["lh", "rh"];
for k = 1:numel(subj.hemi)
    h = subj.hemi(k);
    if ~isfield(h, 'altLabels') || isempty(h.altLabels)
        h.altLabels = struct();
        h.altLabelsDropped = struct();
    end
    idx = [];
    for m = options.models
        f = fullfile(folder, subj.subject, hemis(k) + "." + m + "_varea.mgz");
        if ~isfile(f), continue; end
        v = round(double(readMgz(f)));
        v = v(:);
        if is32k
            if isempty(idx), idx = nativeTo32k(subj, h, hemis(k)); end
            if numel(v) ~= numel(idx.nNative)
                error('addCNNLabels:length', '%s has %d values, native surface %d.', ...
                    f, numel(v), numel(idx.nNative));
            end
            v = v(idx.nearest);
        elseif numel(v) ~= size(h.midgray, 1)
            error('addCNNLabels:length', '%s has %d values, surface %d.', ...
                f, numel(v), size(h.midgray, 1));
        end
        if options.keepMainV1
            [v, dropped] = keepLargestV1(v, h.faces, h.vertexArea);
        else
            dropped = 0;
        end
        h.altLabels.("cnn_" + m) = v;
        h.altLabelsDropped.("cnn_" + m) = dropped;
    end
    hemi(k) = h; %#ok<AGROW>
end
subj.hemi = hemi;
end

function idx = nativeTo32k(subj, h, hn)
% Nearest native midgray vertex for each 32k midgray vertex
natDir = fullfile(fileparts(subj.surfDir), 'surf');
[w, f] = readFsSurface(fullfile(natDir, hn + ".white"));
p = readFsSurface(fullfile(natDir, hn + ".pial"));
mid = (w + p) / 2;
% Translation between FreeSurfer tkr and HCP T1w coordinates
shift = mean(h.midgray, 1) - mean(mid, 1);
tree = KDTreeSearcher(mid);
for it = 1:5
    % Refine the translation from nearest-point offsets
    nearest = knnsearch(tree, h.midgray - shift);
    shift = median(h.midgray - mid(nearest, :), 1);
end
[nearest, d] = knnsearch(tree, h.midgray - shift);
if median(d) > 2
    error('addCNNLabels:align', ...
        '%s %s: median 32k-to-native distance %.2f mm.', subj.subject, hn, median(d));
end
idx.nearest = nearest;
idx.nNative = zeros(size(mid, 1), 1);
idx.medianDistance = median(d);
idx.faces = f;
end

function [v, dropped] = keepLargestV1(v, faces, vertexArea)
% Keep the largest connected piece of V1 (label 1); others become 0
idx = find(v == 1);
dropped = 0;
if isempty(idx), return; end
E = [faces(:, [1 2]); faces(:, [2 3]); faces(:, [3 1])];
E = E(all(ismember(E, idx), 2), :);
map = zeros(numel(v), 1);
map(idx) = 1:numel(idx);
G = graph(map(E(:, 1)), map(E(:, 2)), [], numel(idx));
c = conncomp(G)';
a = accumarray(c, vertexArea(idx));
[~, best] = max(a);
drop = idx(c ~= best);
dropped = sum(vertexArea(drop));
v(drop) = 0;
end
