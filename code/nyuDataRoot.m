function root = nyuDataRoot()
% Folder of the downloaded NYU Retinotopy Dataset (OpenNeuro ds003787)
%
% Syntax:
%   root = nyuDataRoot()
%
% Description:
%   Returns the folder holding the parts of the public NYU Retinotopy
%   Dataset (Himmelberg et al. 2021) that this project uses: pRF fits,
%   Bayesian inferred maps, hand-drawn V1-hV4 labels and FreeSurfer
%   surfaces. They were downloaded from the openneuro.org S3 bucket into
%   this repository's git-ignored results/external/nyu_ds003787. Set
%   the MATLAB preference conesToCortex/nyuDataRoot to use another
%   folder.
%
% Inputs:
%   none
%
% Outputs:
%   root                  - Char. Absolute path.
%
% Examples:
%{
    disp(nyuDataRoot())
%}

if ispref('conesToCortex', 'nyuDataRoot')
    root = getpref('conesToCortex', 'nyuDataRoot');
else
    root = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'results', 'external', 'nyu_ds003787');
end

end
