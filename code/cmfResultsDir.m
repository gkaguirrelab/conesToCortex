function folder = cmfResultsDir(part, dataset)
% Folder in results/ for one kind of cortical magnification output
%
% Syntax:
%   folder = cmfResultsDir(part)
%   folder = cmfResultsDir(part, "nyu")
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
%     results/cmf/comparison/ TOME vs NYU vs HCP asymmetry comparison
%                             (runAsymmetryComparison)
%
%   Results for the NYU Retinotopy Dataset (loadNYUSubject) go in the
%   same parts under results/cmf/nyu/, and for the TOME maps on the 32k
%   mesh (loadTOME32kSubject) under results/cmf/tome32k/.
%
%   The folder is not created here; functions that write create it.
%
% Inputs:
%   part                  - String. "subjects", "group", "cleaned", "borders" or
%                           "comparison".
%   dataset               - String. "tome" (default), "nyu" or "tome32k".
%
% Outputs:
%   folder                - Char. Absolute path of the folder.
%
% Examples:
%{
    disp(cmfResultsDir("group"))
%}

arguments
    part (1,1) string {mustBeMember(part, ["subjects", "group", "cleaned", "borders", "comparison", "cnn"])}
    dataset (1,1) string {mustBeMember(dataset, ["tome", "nyu", "tome32k"])} = "tome"
end

root = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'cmf');
if dataset ~= "tome"
    root = fullfile(root, char(dataset));
end
folder = fullfile(root, char(part));

end
