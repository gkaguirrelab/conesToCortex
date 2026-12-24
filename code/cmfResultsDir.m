function folder = cmfResultsDir(part)
% Folder in results/ for one kind of cortical magnification output
%
% Syntax:
%   folder = cmfResultsDir(part)
%
% Description:
%   Returns the folder, inside this repository's git-ignored results/
%   folder, where one kind of cortical magnification (aim 3) output is
%   written:
%
%     results/cmf/subjects/   per-subject CMF results (<subject>.mat)
%     results/cmf/group/      cmfGroup.mat, cmfSummary.csv and the
%                             comparison figures (cmf_*.png)
%     results/cmf/cleaned/    cleaned pRF maps (addCleanedRetinotopy)
%     results/cmf/borders/    flat maps of inferred vs field-sign V1/V2
%                             borders (plotV1Border), <subject>.png
%
%   The folder is not created here; functions that write create it.
%
% Inputs:
%   part                  - String. "subjects", "group", "cleaned" or "borders".
%
% Outputs:
%   folder                - Char. Absolute path of the folder.
%
% Examples:
%{
    disp(cmfResultsDir("group"))
%}

arguments
    part (1,1) string {mustBeMember(part, ["subjects", "group", "cleaned", "borders"])}
end

root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
folder = fullfile(root, 'cmf', char(part));

end
