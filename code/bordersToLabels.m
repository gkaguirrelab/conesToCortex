function [varea, lines] = bordersToLabels(lines, X, Y, eccen)
% V1-V3 labels from hand-drawn border lines on a flat map
%
% Syntax:
%   varea = bordersToLabels(lines, X, Y, eccen)
%   [varea, lines] = bordersToLabels(lines, X, Y, eccen)
%
% Description:
%   A rater draws six border lines on the occipital flat map
%   (occipitalFlatMap), each from the foveal confluence outward, past the
%   eccentricity limit used later:
%       V1V2d   V1/V2 border, dorsal (lower vertical meridian)
%       V1V2v   V1/V2 border, ventral (upper vertical meridian)
%       V2V3d   V2/V3 border, dorsal (horizontal meridian)
%       V2V3v   V2/V3 border, ventral (horizontal meridian)
%       V3d     outer edge of dorsal V3 (lower vertical meridian)
%       V3v     outer edge of ventral V3 (upper vertical meridian)
%   Each area is the polygon between a pair of lines, closed by straight
%   segments joining their foveal ends and their peripheral ends, as
%   neuropythy builds labels from the HCP rater lines:
%       V1  = V1V2d + V1V2v
%       V2  = V2V3d + V1V2d, and V1V2v + V2V3v
%       V3  = V3d + V2V3d,  and V2V3v + V3v
%   Vertices inside more than one polygon take the lowest area. A line
%   whose first point is at higher eccentricity than its last (median of
%   the nearest vertices) is reversed first, so the direction of drawing
%   does not matter. An area whose lines are missing is left out.
%
%   Labels are not cut at an eccentricity; scoreDrawnBorders and the CNN
%   export cut them, so the lines should run past that limit.
%
% Inputs:
%   lines                 - Struct with fields V1V2d, V1V2v, V2V3d,
%                           V2V3v, V3d, V3v, each an n x 2 matrix of flat
%                           (X, Y) points, or empty.
%   X, Y                  - nVertices x 1 flat coordinates
%                           (occipitalFlatMap).
%   eccen                 - nVertices x 1 eccentricity (deg) used only to
%                           orient the lines; the inferred map is
%                           smooth enough.
%
% Outputs:
%   varea                 - nVertices x 1: 0 outside, 1-3 = V1-V3.
%   lines                 - The lines, each oriented fovea to periphery.
%
% Examples:
%{
    % A toy map: V1 a wedge about the +Y axis
    [X, Y] = meshgrid(-20:20, 0:30); X = X(:); Y = Y(:);
    L.V1V2d = [0 0; -10 30]; L.V1V2v = [0 0; 10 30];
    L.V2V3d = [0 0; -20 25]; L.V2V3v = [0 0; 20 25];
    L.V3d = []; L.V3v = [];
    v = bordersToLabels(L, X, Y, hypot(X, Y));
    scatter(X, Y, 20, v, 'filled'); axis equal
%}

arguments
    lines (1,1) struct
    X (:,1) double
    Y (:,1) double
    eccen (:,1) double
end

names = ["V1V2d", "V1V2v", "V2V3d", "V2V3v", "V3d", "V3v"];
for n = names
    if ~isfield(lines, n)
        lines.(n) = zeros(0, 2);
    end
    P = lines.(n);
    if size(P, 1) >= 2
        lines.(n) = orient(P, X, Y, eccen);
    end
end

% Pairs of lines bounding each area, lowest area first
pairs = {1, "V1V2d", "V1V2v";
         2, "V2V3d", "V1V2d";
         2, "V1V2v", "V2V3v";
         3, "V3d", "V2V3d";
         3, "V2V3v", "V3v"};
varea = zeros(numel(X), 1);
for k = size(pairs, 1):-1:1
    A = lines.(pairs{k, 2});
    B = lines.(pairs{k, 3});
    if size(A, 1) < 2 || size(B, 1) < 2
        continue
    end
    poly = [A; flipud(B)];
    in = inpolygon(X, Y, poly(:,1), poly(:,2));
    varea(in) = pairs{k, 1};
end

end

function P = orient(P, X, Y, eccen)
% Reverse P if it was drawn from the periphery inward
n = max(1, min(3, floor(size(P, 1) / 2)));
e1 = median(nearestEcc(P(1:n, :), X, Y, eccen), 'omitnan');
e2 = median(nearestEcc(P(end-n+1:end, :), X, Y, eccen), 'omitnan');
if e1 > e2
    P = flipud(P);
end
end

function e = nearestEcc(P, X, Y, eccen)
e = zeros(size(P, 1), 1);
for i = 1:size(P, 1)
    [~, j] = min((X - P(i,1)).^2 + (Y - P(i,2)).^2);
    e(i) = eccen(j);
end
end
