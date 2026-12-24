function fig = plotV1Border(subj, borders, options)
% Flat maps comparing inferred and data-driven V1/V2 borders
%
% Syntax:
%   fig = plotV1Border(subj, borders)
%   fig = plotV1Border(subj, borders, saveFile="b.png", visible=false)
%
% Description:
%   For each hemisphere draws two flat maps of the occipital pole: the
%   empirical polar angle (faded where R² < r2Min) and the smoothed
%   empirical field sign from estimateV1Border. On both, black dots mark
%   the inferred (Bayesian) V1/V2 border and white dots the data-driven
%   border; magenta dots the hand-drawn border where the subject has one
%   (NYU dataset); grey dots mark the inferred 1 and 8 deg
%   iso-eccentricity lines inside V1. The sphere is hemi.sphere when
%   present (32k data), else sphere.reg read from subj.surfDir.
%
%   The flat map is an azimuthal equidistant projection of the
%   FreeSurfer sphere.reg surface about the centre of inferred V1,
%   rotated so dorsal V1 (lower visual field) points up. Distances are on
%   the registered sphere, not the cortex.
%
%   Polar angle colours: folded angle from the upper vertical meridian
%   (0, blue) through the horizontal (90, green) to the lower vertical
%   meridian (180, red); neuropythy convention.
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject.
%   borders               - 1x2 struct array from estimateV1Border, one
%                           per hemisphere (lh, rh).
%
% Optional key/value pairs:
%   dataRoot              - TOME_c2cx folder. Default c2cxDataRoot().
%   r2Min                 - Default 0.1.
%   saveFile              - Char/string. If given, saves a PNG.
%   visible               - Logical. Default true.
%
% Outputs:
%   fig                   - Figure handle.
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    for k = 1:2, b(k) = estimateV1Border(subj.hemi(k)); end
    plotV1Border(subj, b);
%}

arguments
    subj (1,1) struct
    borders (1,2) struct
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
    options.r2Min (1,1) double = 0.1
    options.saveFile {mustBeTextScalar} = ""
    options.visible (1,1) logical = true
end

fig = figure('Position', [50 50 1100 1000], 'Color', 'w', ...
    'Visible', matlab.lang.OnOffSwitchState(options.visible));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ttl = '%s: inferred (black) vs field-sign (white) V1/V2 border';
if isfield(subj.hemi, 'drawn')
    ttl = [ttl ', hand-drawn (magenta)'];
end
title(tl, sprintf(ttl, subj.subject), 'Interpreter', 'none');

angCmap = [linspace(0.1, 0.1, 64)', linspace(0.3, 0.8, 64)', ...
    linspace(0.9, 0.2, 64)'; linspace(0.1, 0.9, 64)', ...
    linspace(0.8, 0.2, 64)', linspace(0.2, 0.1, 64)'];
fsCmap = [linspace(0.15, 1, 64)', linspace(0.35, 1, 64)', ones(64, 1); ...
    ones(64, 1), linspace(1, 0.3, 64)', linspace(1, 0.2, 64)'];

for k = 1:2
    h = subj.hemi(k);
    b = borders(k);
    inf = h.inferred;
    if isfield(subj, 'surfDir')
        surfDir = subj.surfDir;
    else
        surfDir = fullfile(options.dataRoot, 'retinotopicMaps', ...
            subj.subject, 'surf');
    end
    if isfield(h, 'sphere')
        sph = h.sphere;
    else
        sph = readFsSurface(fullfile(surfDir, [h.name '.sphere.reg']));
    end
    [X, Y] = flatten(sph, inf);

    show = ismember(inf.varea, [1 2 3]) & inf.eccen <= 13;
    F = h.faces(all(show(h.faces), 2), :);

    infB = borderVertices(h.faces, inf.varea, inf.eccen, 12);
    empB = borderVertices(h.faces, b.varea, inf.eccen, 12);
    if isfield(h, 'drawn')
        drawnB = borderVertices(h.faces, h.drawn.varea, inf.eccen, 12);
    else
        drawnB = [];
    end
    isoE = isoEcc(h.faces, inf, [1 8]);

    ang = abs(h.empirical.angle);
    ang(~(h.empirical.r2 >= options.r2Min)) = NaN;

    for p = 1:2
        ax = nexttile(tl);
        hold(ax, 'on');
        if p == 1
            c = ang;
            cl = [0 180];
            cm = angCmap;
            ttl = 'empirical polar angle';
        else
            c = b.fieldSign;
            cl = [-1 1];
            cm = fsCmap;
            ttl = sprintf('field sign (FWHM %g mm)', b.fwhm);
        end
        patch(ax, 'Faces', F, 'Vertices', [X Y], ...
            'FaceVertexCData', c, 'FaceColor', 'interp', ...
            'EdgeColor', 'none');
        colormap(ax, cm);
        clim(ax, cl);
        ax.Color = [0.6 0.6 0.6];
        plot(ax, X(isoE), Y(isoE), '.', 'Color', [0.35 0.35 0.35], ...
            'MarkerSize', 4);
        plot(ax, X(infB), Y(infB), 'k.', 'MarkerSize', 7);
        plot(ax, X(empB), Y(empB), '.', 'Color', 'w', 'MarkerSize', 5);
        plot(ax, X(drawnB), Y(drawnB), '.', 'Color', [1 0 1], ...
            'MarkerSize', 5);
        axis(ax, 'equal', 'off');
        sel = F(:);
        pad = 3;
        xlim(ax, [min(X(sel)) max(X(sel))] + [-pad pad]);
        ylim(ax, [min(Y(sel)) max(Y(sel))] + [-pad pad]);
        title(ax, sprintf('%s %s; V1 %.0f -> %.0f mm², Dice %.2f', ...
            h.name, ttl, b.area.inferredV1, b.area.empiricalV1, ...
            b.area.dice), 'FontWeight', 'normal');
        cb = colorbar(ax);
        if p == 1
            cb.Ticks = [0 90 180];
            cb.TickLabels = {'UVM', 'HM', 'LVM'};
        end
    end
end

if strlength(options.saveFile) > 0
    exportgraphics(fig, options.saveFile, 'Resolution', 110);
end

end

function [X, Y] = flatten(sph, inf)
% Azimuthal equidistant projection about the centre of inferred V1, with
% dorsal V1 up
p = sph ./ vecnorm(sph, 2, 2);
v1 = inf.varea == 1 & inf.eccen <= 8;
c = mean(p(v1, :), 1);
c = c / norm(c);
% Rotation taking c to +z
z = [0 0 1];
ax = cross(c, z);
s = norm(ax);
if s > 1e-12
    ax = ax / s;
    ang = atan2(s, dot(c, z));
    K = [0 -ax(3) ax(2); ax(3) 0 -ax(1); -ax(2) ax(1) 0];
    R = eye(3) + sin(ang) * K + (1 - cos(ang)) * K^2;
    p = p * R';
end
theta = acos(max(-1, min(1, p(:,3))));
phi = atan2(p(:,2), p(:,1));
r = 100 * theta;                      % ~mm on a 100 mm sphere
X = r .* cos(phi);
Y = r .* sin(phi);
% Dorsal V1 (lower field) up
d = v1 & abs(inf.angle) >= 135;
u = v1 & abs(inf.angle) <= 45;
dv = [mean(X(d)) - mean(X(u)), mean(Y(d)) - mean(Y(u))];
rot = pi/2 - atan2(dv(2), dv(1));
XY = [X Y] * [cos(rot) sin(rot); -sin(rot) cos(rot)];
X = XY(:,1);
Y = XY(:,2);
end

function v = borderVertices(faces, varea, eccen, eccMax)
% V1 vertices with a V2 neighbour
E = [faces(:,[1 2]); faces(:,[2 3]); faces(:,[3 1])];
b = (varea(E(:,1)) == 1 & varea(E(:,2)) == 2);
v = unique(E(b, 1));
v = v(eccen(v) <= eccMax);
end

function v = isoEcc(faces, inf, levels)
% V1 vertices on edges that cross the given inferred eccentricities
E = [faces(:,[1 2]); faces(:,[2 3]); faces(:,[3 1])];
in = inf.varea(E(:,1)) == 1 & inf.varea(E(:,2)) == 1;
v = [];
for L = levels
    cr = in & (inf.eccen(E(:,1)) - L) .* (inf.eccen(E(:,2)) - L) <= 0;
    v = [v; E(cr, 1)]; %#ok<AGROW>
end
v = unique(v);
end
