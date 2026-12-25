function d = drawnBordersDir(rater, dataset)
% Folder of hand-drawn visual-area borders
%
% Syntax:
%   d = drawnBordersDir()
%   d = drawnBordersDir(rater)
%   d = drawnBordersDir(rater, dataset)
%
% Description:
%   Returns the folder where drawBorders saves drawings and
%   scoreDrawnBorders saves scores: <root>/<rater>/<dataset>. The root is
%   the MATLAB preference conesToCortex/drawnBordersDir when set,
%   otherwise this repository's git-ignored results/drawnBorders. The
%   folder is created if needed.
%
%   Hand-drawn borders take hours of work; consider pointing the
%   preference at a backed-up folder:
%       setpref('conesToCortex', 'drawnBordersDir', '<folder>')
%
% Inputs:
%   rater                 - String. Rater ID (letters, digits, _ or -).
%                           Default "" (root only).
%   dataset               - String, "nyu" or "tome". Default "" (rater
%                           folder only).
%
% Outputs:
%   d                     - Char. Absolute path.
%
% Examples:
%{
    disp(drawnBordersDir("GKA", "nyu"))
%}

arguments
    rater (1,1) string {mustBeValidRater} = ""
    dataset (1,1) string = ""
end

if ispref('conesToCortex', 'drawnBordersDir')
    d = getpref('conesToCortex', 'drawnBordersDir');
else
    d = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
        'results', 'drawnBorders');
end
if strlength(rater) > 0
    d = fullfile(d, rater);
    if strlength(dataset) > 0
        d = fullfile(d, dataset);
    end
end
if ~isfolder(d)
    mkdir(d);
end
d = char(d);

end

function mustBeValidRater(r)
if strlength(r) > 0 && isempty(regexp(r, '^[A-Za-z0-9_\-]+$', 'once'))
    error('drawnBordersDir:rater', ...
        'Rater IDs may use only letters, digits, _ and -.');
end
end
