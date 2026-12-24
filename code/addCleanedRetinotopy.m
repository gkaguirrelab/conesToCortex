function subj = addCleanedRetinotopy(subj, options)
% Add cleaned (smoothed) pRF maps to a subject, computing or loading a cache
%
% Syntax:
%   subj = addCleanedRetinotopy(subj)
%   subj = addCleanedRetinotopy(subj, recompute=true)
%
% Description:
%   Adds subj.hemi(k).cleaned for each hemisphere: the empirical pRF map
%   after cleanRetinotopy (a MATLAB port of neuropythy's
%   clean_retinotopy). Results are cached in
%   results/cmf/cleaned/<subject>.mat and reused unless recompute is true
%   or the cache was made with different cleaning options.
%
%   The cleaned fields are x, y, angle, eccen (NaN outside the cleaned
%   vertices) and mask. Polar angle uses neuropythy's convention: 0 =
%   upper vertical meridian, +90 = right horizontal, +/-180 = lower
%   vertical.
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject.
%
% Optional key/value pairs:
%   visualAreas           - benson17 labels to clean. Default [1 2 3 4].
%   eccMax                - Inferred eccentricity limit of the cleaned
%                           vertices. Default 12.
%   recompute             - Logical. Default false.
%
% Outputs:
%   subj                  - The input with hemi(k).cleaned added.
%
% Examples:
%{
    subj = addCleanedRetinotopy(loadRetinoSubject("TOME_3001"));
    h = subj.hemi(1);
    v1 = h.inferred.varea == 1;
    scatter(h.cleaned.x(v1), h.cleaned.y(v1), 2, '.'); axis equal
%}

arguments
    subj (1,1) struct
    options.visualAreas (1,:) double = [1 2 3 4]
    options.eccMax (1,1) double = 12
    options.recompute (1,1) logical = false
end

dataset = "tome";
if isfield(subj, 'dataset'), dataset = subj.dataset; end
folder = cmfResultsDir("cleaned", dataset);
file = fullfile(folder, subj.subject + ".mat");
settings = struct('visualAreas', options.visualAreas, ...
    'eccMax', options.eccMax);

cached = [];
if ~options.recompute && isfile(file)
    c = load(file, 'cleaned', 'settings');
    if isequal(c.settings, settings) && ...
            all(arrayfun(@(k) numel(c.cleaned(k).x) == ...
            size(subj.hemi(k).midgray, 1), 1:numel(subj.hemi)))
        cached = c.cleaned;
    end
end

if isempty(cached)
    cached = struct('x', {}, 'y', {}, 'mask', {}, 'report', {});
    for k = 1:numel(subj.hemi)
        o = cleanRetinotopy(subj.hemi(k), ...
            visualAreas=options.visualAreas, eccMax=options.eccMax);
        cached(k) = struct('x', o.x, 'y', o.y, 'mask', o.mask, ...
            'report', o.report);
    end
    if ~isfolder(folder), mkdir(folder); end
    cleaned = cached;
    save(file, 'cleaned', 'settings');
end

for k = 1:numel(subj.hemi)
    c = cached(k);
    subj.hemi(k).cleaned = struct('x', c.x, 'y', c.y, ...
        'eccen', hypot(c.x, c.y), 'angle', atan2d(c.x, c.y), ...
        'mask', c.mask);
end

end
