function subjects = listRetinoSubjects(options)
% List the TOME subjects that have downloaded retinotopic maps
%
% Syntax:
%   subjects = listRetinoSubjects()
%   subjects = listRetinoSubjects(dataRoot=root)
%
% Description:
%   Returns the TOME subject IDs that have a folder in
%   <dataRoot>/retinotopicMaps/ holding the inferred surface maps, the
%   empirical pRF maps and the white and pial surfaces.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   dataRoot              - TOME_c2cx folder. Default c2cxDataRoot().
%
% Outputs:
%   subjects              - String column vector of subject IDs.
%
% Examples:
%{
    s = listRetinoSubjects();
    fprintf('%d subjects\n', numel(s));
%}

arguments
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

d = dir(fullfile(options.dataRoot, 'retinotopicMaps', 'TOME_*'));
d = d([d.isdir]);
subjects = strings(0, 1);
for i = 1:numel(d)
    p = fullfile(d(i).folder, d(i).name);
    ok = isfile(fullfile(p, [d(i).name '_inferred_surface.zip'])) && ...
        isfile(fullfile(p, 'surf', 'lh.white')) && ...
        isfile(fullfile(p, 'surf', 'rh.pial')) && ...
        isfolder(fullfile(p, 'empiricalPRF'));
    if ok
        subjects(end+1, 1) = string(d(i).name); %#ok<AGROW>
    end
end

end
