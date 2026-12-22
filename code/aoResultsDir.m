function folder = aoResultsDir(part)
% Folder in results/ for one kind of AO output
%
% Syntax:
%   folder = aoResultsDir(part)
%
% Description:
%   Returns the folder, inside this repository's git-ignored results/
%   folder, where one kind of output is written, so that every function
%   uses the same layout:
%
%     results/aoMaps/subjects/     combined map per subject (<subject>.mat)
%                                  and its diagnostic figure (<subject>.png)
%     results/aoMaps/group/        batch summary, data-quality checks and
%                                  the group summary of the combined maps
%     results/polarModel/subjects/ model figure per subject
%     results/polarModel/group/    model fits for all subjects
%                                  (polarModelFits.*) and group figures
%
%   The folder is not created here; functions that write create it.
%
% Inputs:
%   part                  - String. One of "mapSubjects", "mapGroup",
%                           "modelSubjects" or "modelGroup".
%
% Outputs:
%   folder                - Char. Absolute path of the folder.
%
% Examples:
%{
    disp(aoResultsDir("modelGroup"))
%}

arguments
    part (1,1) string {mustBeMember(part, ...
        ["mapSubjects", "mapGroup", "modelSubjects", "modelGroup"])}
end

root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
switch part
    case "mapSubjects"
        folder = fullfile(root, 'aoMaps', 'subjects');
    case "mapGroup"
        folder = fullfile(root, 'aoMaps', 'group');
    case "modelSubjects"
        folder = fullfile(root, 'polarModel', 'subjects');
    case "modelGroup"
        folder = fullfile(root, 'polarModel', 'group');
end

end
