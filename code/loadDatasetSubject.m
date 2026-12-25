function subj = loadDatasetSubject(dataset, subject)
% Load a TOME or NYU subject's retinotopy by dataset name
%
% Syntax:
%   subj = loadDatasetSubject(dataset, subject)
%
% Description:
%   Calls loadRetinoSubject for "tome" (native-mesh maps) and
%   loadNYUSubject for "nyu". Both give subj.surfDir, the FreeSurfer
%   surf folder with sphere.reg and curv.
%
% Inputs:
%   dataset               - String, "tome" or "nyu".
%   subject               - String, e.g. "TOME_3001" or "sub-wlsubj001".
%
% Outputs:
%   subj                  - Struct from loadRetinoSubject/loadNYUSubject.
%
% Examples:
%{
    subj = loadDatasetSubject("nyu", "sub-wlsubj001");
%}

arguments
    dataset (1,1) string {mustBeMember(dataset, ["tome", "nyu"])}
    subject (1,1) string
end

switch dataset
    case "tome"
        subj = loadRetinoSubject(subject);
    case "nyu"
        subj = loadNYUSubject(subject);
end

end
