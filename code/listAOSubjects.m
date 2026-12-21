function subjectTable = listAOSubjects(options)
% List the adaptive optics subjects and the paths to their density files
%
% Syntax:
%   subjectTable = listAOSubjects()
%   subjectTable = listAOSubjects(dataRoot = dataRoot)
%
% Description:
%   Finds every <subject>_<eye> folder in rawAdaptiveOpticsData and the
%   three Fouriest result files that may be present for it: the peripheral
%   confocal result, the peripheral split-detection result, and the foveal
%   confocal map. Missing files are returned as empty strings and flagged.
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   dataRoot              - Char or string. The TOME_c2cx folder. Defaults
%                           to c2cxDataRoot().
%
% Outputs:
%   subjectTable          - Table with one row per subject folder and the
%                           variables:
%                             subject   - e.g. "11028_OD"
%                             id        - e.g. "11028"
%                             eye       - "OD" or "OS"
%                             confocal  - path to confocal result, or ""
%                             split     - path to split result, or ""
%                             fovea     - path to fovea map, or ""
%                             hasConfocal, hasSplit, hasFovea - logical
%
% Examples:
%{
    T = listAOSubjects();
    disp(T(~(T.hasConfocal & T.hasSplit & T.hasFovea), ...
        {'subject','hasConfocal','hasSplit','hasFovea'}));
%}

arguments
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

aoDir = fullfile(options.dataRoot, 'rawAdaptiveOpticsData');
d = dir(aoDir);
d = d([d.isdir]);
names = string({d.name});
names = names(~startsWith(names, '.') & ...
    ~cellfun(@isempty, regexp(cellstr(names), '^\d+_O[DS]$', 'once')));
names = sort(names(:));

nSubs = numel(names);
confocal = strings(nSubs,1);
split = strings(nSubs,1);
fovea = strings(nSubs,1);
for ii = 1:nSubs
    subDir = fullfile(aoDir, names(ii));
    confocal(ii) = findOne(fullfile(subDir, 'confocal', 'Results_foveated'), ...
        '*_confocal_Fouriest_Result.mat');
    split(ii) = findOne(fullfile(subDir, 'split detection', 'Results_foveated'), ...
        '*_split_Fouriest_Result.mat');
    fovea(ii) = findOne(fullfile(subDir, 'confocal', 'Results_fovea_map'), ...
        '*_Fovea.mat');
end

parts = split_(names);
subjectTable = table(names, parts(:,1), parts(:,2), confocal, split, fovea, ...
    confocal ~= "", split ~= "", fovea ~= "", ...
    'VariableNames', {'subject','id','eye','confocal','split','fovea', ...
    'hasConfocal','hasSplit','hasFovea'});

end


%% Local functions

function filePath = findOne(folder, pattern)
% Return the single file matching pattern in folder, or "" if none
f = dir(fullfile(folder, pattern));
f = f(~startsWith({f.name}, '.'));
if isempty(f)
    filePath = "";
elseif numel(f) > 1
    error('listAOSubjects:multipleFiles', ...
        'More than one file matches %s in %s', pattern, folder);
else
    filePath = string(fullfile(f.folder, f.name));
end
end

function parts = split_(names)
% Split "11028_OD" into ["11028","OD"]
parts = strings(numel(names), 2);
for ii = 1:numel(names)
    parts(ii,:) = strsplit(names(ii), '_');
end
end
