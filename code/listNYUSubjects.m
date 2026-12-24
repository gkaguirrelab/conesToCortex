function subjects = listNYUSubjects(options)
% Subjects of the NYU Retinotopy Dataset with everything loadNYUSubject needs
%
% Syntax:
%   subjects = listNYUSubjects()
%   subjects = listNYUSubjects(dataRoot=root)
%
% Description:
%   Lists the sub-* folders of the NYU Retinotopy Dataset (OpenNeuro
%   ds003787) that have pRF maps, Bayesian inferred maps, hand-drawn
%   ROIs and FreeSurfer surfaces. The group-average entries
%   (sub-wlsubj000, sub-wlsubj_average_parameter) are left out.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   dataRoot              - Dataset folder. Default nyuDataRoot().
%
% Outputs:
%   subjects              - String column vector, e.g. "sub-wlsubj001".
%
% Examples:
%{
    s = listNYUSubjects();
    fprintf('%d NYU subjects\n', numel(s));
%}

arguments
    options.dataRoot {mustBeTextScalar} = nyuDataRoot()
end

d = fullfile(options.dataRoot, 'derivatives');
c = dir(fullfile(d, 'prfanalyze-vista', 'sub-wlsubj*'));
subjects = strings(0, 1);
for i = 1:numel(c)
    s = string(c(i).name);
    if s == "sub-wlsubj000" || contains(s, "average")
        continue
    end
    ok = isfile(fullfile(d, 'prfanalyze-vista', s, 'ses-nyu3t01', 'rh.vexpl.mgz')) && ...
        isfile(fullfile(d, 'bayesian_inference_maps', s, 'rh.inferred_varea.mgz')) && ...
        isfile(fullfile(d, 'ROIs', s, 'rh.ROIs_V1-4.mgz')) && ...
        isfile(fullfile(d, 'freesurfer', s, 'surf', 'rh.pial')) && ...
        isfile(fullfile(d, 'freesurfer', s, 'surf', 'rh.white'));
    if ok
        subjects(end+1, 1) = s; %#ok<AGROW>
    end
end

end
