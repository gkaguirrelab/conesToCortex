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
%   The labels are made outside MATLAB, by a Python script that runs the
%   visual_autolabel package (see HANDOFF "CNN visual-area labels"), and
%   saved as <folder>/<subject>/{lh,rh}.<model>_varea.mgz. Models:
%     anat     anatomy only (T1-derived features), trained on HCP
%     func     anatomy + pRF maps, trained on HCP; NYU y fed as stored
%              (vistasoft, y down), as in the paper
%     funcYup  the same model with NYU y flipped to point up, as HCP's
%     fnyu     func retrained on 34 NYU subjects (9 held out:
%              cnnNYUValidationSubjects)
%
% Inputs:
%   subj                  - Struct from loadNYUSubject (or a loader with
%                           the same form).
%
% Optional key/value pairs:
%   folder                - Folder of label files. Default
%                           cmfResultsDir("cnn", subj.dataset).
%   models                - String array of models to read. Default all
%                           four; missing files are skipped with a warning.
%
% Outputs:
%   subj                  - The subject with hemi(k).altLabels added.
%
% Examples:
%{
    subj = addCNNLabels(loadNYUSubject("sub-wlsubj001"));
    w = cmfMeridianWedges(subj, borders="cnn_fnyu", wedgeWidth=20, ...
        eccEdges=1:7);
%}

arguments
    subj (1,1) struct
    options.folder {mustBeTextScalar} = ""
    options.models (1,:) string = ["anat", "func", "funcYup", "fnyu"]
end

folder = string(options.folder);
if folder == ""
    folder = cmfResultsDir("cnn", subj.dataset);
end
hemis = ["lh", "rh"];
for k = 1:numel(subj.hemi)
    h = subj.hemi(k);
    if ~isfield(h, 'altLabels') || isempty(h.altLabels)
        h.altLabels = struct();
    end
    for m = options.models
        f = fullfile(folder, subj.subject, hemis(k) + "." + m + "_varea.mgz");
        if ~isfile(f)
            warning('addCNNLabels:missing', 'No %s', f);
            continue
        end
        v = round(double(readMgz(f)));
        v = v(:);
        if numel(v) ~= size(h.midgray, 1)
            error('addCNNLabels:length', '%s has %d values, surface %d.', ...
                f, numel(v), size(h.midgray, 1));
        end
        h.altLabels.("cnn_" + m) = v;
    end
    hemi(k) = h; %#ok<AGROW>
end
subj.hemi = hemi;
end
