function dataRoot = c2cxDataRoot()
% Return the root folder of the TOME_c2cx data
%
% Syntax:
%   dataRoot = c2cxDataRoot()
%
% Description:
%   Returns the path to the read-only TOME_c2cx data folder. The value is
%   taken from the MATLAB preference 'conesToCortex','dataRoot' if it is
%   set; otherwise a default location in the Aguirre-Brainard Lab Dropbox
%   is returned. This is the single place where the data location is
%   defined; other functions take the data root as an option with this
%   function as the default.
%
%   To point the code at another location:
%       setpref('conesToCortex','dataRoot','/path/to/TOME_c2cx');
%
% Inputs:
%   none
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   dataRoot              - Char. Full path to the TOME_c2cx folder.
%
% Examples:
%{
    dataRoot = c2cxDataRoot();
    fprintf('Data root: %s\n', dataRoot);
%}

if ispref('conesToCortex','dataRoot')
    dataRoot = getpref('conesToCortex','dataRoot');
else
    dataRoot = fullfile(getenv('HOME'), 'Aguirre-Brainard Lab Dropbox', ...
        'Geoffrey Aguirre', 'TOME_c2cx');
end

if ~isfolder(dataRoot)
    warning('c2cxDataRoot:notFound', 'Data root not found: %s', dataRoot);
end

end
