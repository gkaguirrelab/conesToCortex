function fig = drawBorders(dataset, subject, hemi, options)
% Interactive tool for hand-drawing V1-V3 borders on a flat map
%
% Syntax:
%   drawBorders(dataset, subject, hemi)
%   drawBorders("nyu", "sub-wlsubj001", "lh", rater="GKA")
%   fig = drawBorders(..., visible=false, saveFile="shot.png")
%
% Description:
%   Shows one hemisphere's occipital pole as a flat map
%   (occipitalFlatMap; right hemispheres are mirrored so the fovea is on
%   the same side as in left hemispheres; dorsal is up) with a choice of
%   empirical maps over the curvature (sulci dark): polar angle,
%   eccentricity, field sign (empiricalFieldSign) or variance explained.
%   Vertices with R² < the threshold are left transparent. Thin lines
%   are iso-eccentricity contours of the Bayesian inferred map at 1, 2
%   and 4 deg, and a thick line at eccMax (7 deg by default); no other
%   borders (inferred, CNN or hand-drawn) are shown while drawing.
%
%   The rater draws six lines, each from the foveal confluence outward
%   past the thick eccMax line (bordersToLabels):
%       V1/V2 dorsal and ventral (vertical meridians),
%       V2/V3 dorsal and ventral (horizontal meridians),
%       outer edge of V3 dorsal and ventral (vertical meridians).
%   Click a "Draw" button, then click points along the border and
%   double-click to finish. Points can be dragged afterwards; right-click
%   a line to add or delete points. Clicking "Draw" again replaces a line.
%
%   "Save" converts the lines to V1-V3 labels and writes
%       drawnBordersDir(rater, dataset)/<subject>_<hemi>.mat
%   holding a struct D (rater, dataset, subject, hemi, mode, lines in
%   flat coordinates, lineVertices (nearest vertex of each point),
%   varea, complete, eccMax, minutes spent, saved time). Reopening a
%   saved hemisphere restores its lines.
%
%   Modes (default from borderTrainingSets): "practice" (NYU practice
%   subjects): after saving, the NYU hand-drawn borders are shown in
%   white and the Dice overlap of V1-V3 within eccMax (inferred
%   eccentricity) is reported. "test" (the NYU test set) and "tome":
%   no feedback. Use scoreDrawnBorders to score the test set.
%
%   Polar angle colours: folded angle, upper vertical meridian blue,
%   horizontal green, lower vertical red (neuropythy convention).
%
% Inputs:
%   dataset               - String, "nyu" or "tome".
%   subject               - String, e.g. "sub-wlsubj001" or "TOME_3001".
%   hemi                  - String, "lh" or "rh".
%
% Optional key/value pairs:
%   rater                 - String. Rater ID. Default the preference
%                           conesToCortex/rater; required if unset.
%   mode                  - "auto" (default), "practice", "test", "tome".
%   eccMax                - Eccentricity limit (deg) for the thick
%                           contour and practice scores. Default 7.
%   r2Min                 - Initial R² threshold. Default 0.1.
%   radius                - Flat-map radius shown (sphere mm). Default 60.
%   fieldSignFwhm         - Field-sign smoothing (mm). Default 4.
%   lines                 - Struct of lines to start with (testing);
%                           default: the saved drawing, if any.
%   visible               - Logical. Default true. With false the
%                           figure is built but not shown (testing).
%   saveFile              - If given, exports a PNG of the figure.
%
% Outputs:
%   fig                   - Figure handle.
%
% Examples:
%{
    setpref('conesToCortex', 'rater', 'GKA');
    s = borderTrainingSets();
    drawBorders("nyu", s.practice(1), "lh");
%}

arguments
    dataset (1,1) string {mustBeMember(dataset, ["nyu", "tome"])}
    subject (1,1) string
    hemi (1,1) string {mustBeMember(hemi, ["lh", "rh"])}
    options.rater (1,1) string = ""
    options.mode (1,1) string {mustBeMember(options.mode, ...
        ["auto", "practice", "test", "tome"])} = "auto"
    options.eccMax (1,1) double {mustBePositive} = 7
    options.r2Min (1,1) double = 0.1
    options.radius (1,1) double {mustBePositive} = 60
    options.fieldSignFwhm (1,1) double {mustBeNonnegative} = 4
    options.lines struct = struct([])
    options.visible (1,1) logical = true
    options.saveFile {mustBeTextScalar} = ""
end

% --- Rater, mode, file ---------------------------------------------------
rater = options.rater;
if strlength(rater) == 0
    if ispref('conesToCortex', 'rater')
        rater = string(getpref('conesToCortex', 'rater'));
    else
        error('drawBorders:rater', ['Give rater="<ID>" or set ' ...
            'setpref(''conesToCortex'', ''rater'', ''<ID>'').']);
    end
end
sets = borderTrainingSets();
mode = options.mode;
if mode == "auto"
    if dataset == "tome"
        mode = "tome";
    elseif ismember(subject, sets.test)
        mode = "test";
    else
        mode = "practice";
    end
end
if dataset == "tome" && mode ~= "tome"
    error('drawBorders:mode', 'TOME subjects use mode "tome".');
end
outFile = fullfile(drawnBordersDir(rater, dataset), ...
    sprintf('%s_%s.mat', subject, hemi));

% --- Data ----------------------------------------------------------------
subj = loadDatasetSubject(dataset, subject);
k = find(strcmp({subj.hemi.name}, hemi), 1);
h = subj.hemi(k);
inf = h.inferred;
emp = h.empirical;
sph = readFsSurface(fullfile(subj.surfDir, hemi + ".sphere.reg"));
[X, Y] = occipitalFlatMap(sph, inf);
mirrored = hemi == "rh";
if mirrored
    X = -X;
end
keep = hypot(X, Y) <= options.radius;
F = h.faces(all(keep(h.faces), 2), :);
curv = readFsCurv(fullfile(subj.surfDir, hemi + ".curv"));
fs = empiricalFieldSign(h, keep, fwhm=options.fieldSignFwhm, ...
    r2Min=options.r2Min);
hasDrawn = isfield(h, 'drawn');
if hasDrawn
    refVarea = h.drawn.varea;
    refVarea(refVarea > 3) = 0;
end

% --- Figure --------------------------------------------------------------
lineDefs = {
    'V1V2d', 'V1/V2 dorsal',   [0 0 0];
    'V1V2v', 'V1/V2 ventral',  [0 0 0];
    'V2V3d', 'V2/V3 dorsal',   [1 0 1];
    'V2V3v', 'V2/V3 ventral',  [1 0 1];
    'V3d',   'V3 outer dorsal',  [0 0.9 1];
    'V3v',   'V3 outer ventral', [0 0.9 1]};
nL = size(lineDefs, 1);

fig = figure('Name', sprintf('drawBorders: %s %s %s (%s, rater %s)', ...
    dataset, subject, hemi, mode, rater), 'NumberTitle', 'off', ...
    'Position', [40 40 1500 950], 'Color', 'w', 'MenuBar', 'none', ...
    'ToolBar', 'figure', 'Visible', matlab.lang.OnOffSwitchState(options.visible), ...
    'CloseRequestFcn', @onClose);
ax = axes(fig, 'Units', 'pixels', 'Position', [30 30 1080 900]);
hold(ax, 'on');
axis(ax, 'equal', 'off');
ax.Color = 'w';
sel = F(:);
xlim(ax, [min(X(sel)) max(X(sel))] + [-2 2]);
ylim(ax, [min(Y(sel)) max(Y(sel))] + [-2 2]);

curvRGB = repmat(0.78, numel(X), 3);
curvRGB(curv > 0, :) = 0.5;
patch(ax, 'Faces', F, 'Vertices', [X Y], 'FaceVertexCData', curvRGB, ...
    'FaceColor', 'interp', 'EdgeColor', 'none');
dataPatch = patch(ax, 'Faces', F, 'Vertices', [X Y], ...
    'FaceVertexCData', curvRGB, 'FaceColor', 'interp', ...
    'EdgeColor', 'none', 'FaceVertexAlphaData', zeros(numel(X), 1), ...
    'FaceAlpha', 'interp', 'AlphaDataMapping', 'none');
[ix, iy] = isoLines(F, X, Y, inf.eccen, [1 2 4]);
isoThin = plot(ax, ix, iy, '-', 'Color', [1 1 1], 'LineWidth', 0.75);
[ix, iy] = isoLines(F, X, Y, inf.eccen, options.eccMax);
isoThick = plot(ax, ix, iy, '-', 'Color', [1 1 1], 'LineWidth', 2.5);
refLine = plot(ax, NaN, NaN, '--', 'Color', [1 1 1], 'LineWidth', 1.5, ...
    'Visible', 'off');
myLine = plot(ax, NaN, NaN, '-', 'Color', [1 0.85 0], 'LineWidth', 1, ...
    'Visible', 'off');
cb = colorbar(ax, 'Location', 'eastoutside');

% --- Controls ------------------------------------------------------------
px = 1180;
w = 300;
uicontrol(fig, 'Style', 'text', 'Position', [px 905 w 30], ...
    'String', sprintf('%s  %s  %s', subject, hemi, upper(mode)), ...
    'FontSize', 14, 'FontWeight', 'bold', 'BackgroundColor', 'w', ...
    'HorizontalAlignment', 'left');
uicontrol(fig, 'Style', 'text', 'Position', [px 878 w 20], ...
    'String', 'Map', 'BackgroundColor', 'w', 'HorizontalAlignment', 'left');
layerMenu = uicontrol(fig, 'Style', 'popupmenu', 'Position', [px 855 w 25], ...
    'String', {'Polar angle', 'Eccentricity', 'Field sign', ...
    'Variance explained', 'Curvature only'}, 'Callback', @(~,~) redraw());
uicontrol(fig, 'Style', 'text', 'Position', [px 822 120 20], ...
    'String', 'R² threshold', 'BackgroundColor', 'w', ...
    'HorizontalAlignment', 'left');
r2Edit = uicontrol(fig, 'Style', 'edit', 'Position', [px+125 822 60 24], ...
    'String', num2str(options.r2Min), 'Callback', @(~,~) redraw());
uicontrol(fig, 'Style', 'checkbox', 'Position', [px 795 w 22], ...
    'String', sprintf('Eccentricity lines (1, 2, 4; thick %g deg)', ...
    options.eccMax), 'Value', 1, 'BackgroundColor', 'w', ...
    'Callback', @(s,~) set([isoThin isoThick], 'Visible', ...
    matlab.lang.OnOffSwitchState(s.Value)));

btn = gobjects(nL, 1);
for ib = 1:nL
    y0 = 745 - (ib - 1) * 38;
    btn(ib) = uicontrol(fig, 'Style', 'pushbutton', ...
        'Position', [px y0 w 32], 'String', ['Draw ' lineDefs{ib, 2}], ...
        'FontSize', 12, 'ForegroundColor', lineDefs{ib, 3} * 0.8, ...
        'Callback', @(~,~) drawLine(ib));
end
uicontrol(fig, 'Style', 'checkbox', 'Position', [px 500 w 22], ...
    'String', 'Show my areas (yellow, after saving)', 'Value', 0, ...
    'BackgroundColor', 'w', 'Callback', @(s,~) set(myLine, 'Visible', ...
    matlab.lang.OnOffSwitchState(s.Value)));
refBox = uicontrol(fig, 'Style', 'checkbox', 'Position', [px 474 w 22], ...
    'String', 'Show NYU hand-drawn borders (white)', 'Value', 0, ...
    'BackgroundColor', 'w', 'Enable', 'off', 'Callback', ...
    @(s,~) set(refLine, 'Visible', matlab.lang.OnOffSwitchState(s.Value)));
if mode ~= "practice"
    refBox.Visible = 'off';
end
uicontrol(fig, 'Style', 'pushbutton', 'Position', [px 420 w 40], ...
    'String', 'Save', 'FontSize', 14, 'FontWeight', 'bold', ...
    'Callback', @(~,~) saveDrawing());
status = uicontrol(fig, 'Style', 'text', 'Position', [px 300 w 110], ...
    'String', '', 'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
    'FontSize', 12);
uicontrol(fig, 'Style', 'text', 'Position', [px 40 w 250], ...
    'BackgroundColor', 'w', 'HorizontalAlignment', 'left', ...
    'FontSize', 11, 'String', sprintf(['Draw each border from the ' ...
    'foveal confluence outward, past the thick %g deg line.\n\n' ...
    'Click to add points; double-click to finish. Drag points to ' ...
    'adjust; right-click a line to add or delete points. Clicking ' ...
    '"Draw" again replaces that line.\n\nDorsal is up. Lines that ' ...
    'bound the same area should meet at the fovea.\n\nUse the zoom ' ...
    'and pan tools in the toolbar; turn them off before editing.'], ...
    options.eccMax));

% --- State ---------------------------------------------------------------
rois = cell(nL, 1);
dirty = false;
priorMinutes = 0;
t0 = tic;
startLines = options.lines;
if isempty(startLines) && isfile(outFile)
    S = load(outFile, 'D');
    startLines = S.D.lines;
    priorMinutes = S.D.minutes;
    status.String = sprintf('Loaded drawing saved %s.', ...
        char(S.D.saved));
end
if ~isempty(startLines)
    for ir = 1:nL
        nr = lineDefs{ir, 1};
        if isfield(startLines, nr) && size(startLines.(nr), 1) >= 2
            rois{ir} = makeRoi(ir, startLines.(nr));
        end
    end
end
redraw();
if strlength(options.saveFile) > 0
    exportgraphics(fig, options.saveFile, 'Resolution', 90);
end

% --- Nested functions ----------------------------------------------------
    function redraw()
        thr = str2double(r2Edit.String);
        if ~isfinite(thr)
            thr = options.r2Min;
            r2Edit.String = num2str(thr);
        end
        ok = emp.r2 >= thr & isfinite(emp.angle) & isfinite(emp.eccen);
        switch layerMenu.Value
            case 1
                cm = angleCmap();
                v = abs(emp.angle);
                lim = [0 180];
                a = ok;
                ticks = {[0 90 180], {'UVM', 'HM', 'LVM'}};
            case 2
                cm = turbo(128);
                v = log2(max(emp.eccen, 0.5));
                lim = log2([0.5 16]);
                a = ok & emp.eccen <= 16;
                ticks = {log2([0.5 1 2 4 8 16]), ...
                    {'0.5', '1', '2', '4', '8', '16'}};
            case 3
                cm = fieldSignCmap();
                v = fs;
                lim = [-1 1];
                a = isfinite(fs);
                ticks = {[-1 0 1], {'-1 (V1, V3)', '0', '+1 (V2)'}};
            case 4
                cm = hot(128);
                v = emp.r2;
                lim = [0 1];
                a = isfinite(emp.r2);
                ticks = {[0 0.5 1], {'0', '0.5', '1'}};
            otherwise
                cm = gray(2);
                v = zeros(size(X));
                lim = [0 1];
                a = false(size(X));
                ticks = {[], {}};
        end
        idx = round(1 + (size(cm, 1) - 1) * (v - lim(1)) / diff(lim));
        idx(~isfinite(idx)) = 1;
        idx = min(max(idx, 1), size(cm, 1));
        dataPatch.FaceVertexCData = cm(idx, :);
        dataPatch.FaceVertexAlphaData = double(a);
        colormap(ax, cm);
        clim(ax, lim);
        cb.Ticks = ticks{1};
        cb.TickLabels = ticks{2};
        cb.Visible = matlab.lang.OnOffSwitchState(~isempty(ticks{1}));
    end

    function r = makeRoi(i, P)
        r = images.roi.Polyline(ax, 'Position', P, 'Color', ...
            lineDefs{i, 3}, 'Label', lineDefs{i, 2}, 'LabelVisible', ...
            'hover', 'LineWidth', 2, 'MarkerSize', 4);
        addlistener(r, 'ROIMoved', @(~,~) markDirty());
        btn(i).String = ['Redraw ' lineDefs{i, 2}];
    end

    function drawLine(i)
        if ~isempty(rois{i}) && isvalid(rois{i})
            delete(rois{i});
        end
        status.String = sprintf(['Drawing %s: click points from the ' ...
            'fovea outward; double-click to finish.'], lineDefs{i, 2});
        r = drawpolyline(ax, 'Color', lineDefs{i, 3}, 'Label', ...
            lineDefs{i, 2}, 'LabelVisible', 'hover', 'LineWidth', 2, ...
            'MarkerSize', 4);
        if ~isvalid(r) || size(r.Position, 1) < 2
            if isvalid(r)
                delete(r);
            end
            rois{i} = [];
            btn(i).String = ['Draw ' lineDefs{i, 2}];
            status.String = 'Line needs at least two points.';
            return
        end
        addlistener(r, 'ROIMoved', @(~,~) markDirty());
        rois{i} = r;
        btn(i).String = ['Redraw ' lineDefs{i, 2}];
        markDirty();
        status.String = sprintf('%s drawn (%d points).', ...
            lineDefs{i, 2}, size(r.Position, 1));
    end

    function markDirty()
        dirty = true;
    end

    function saveDrawing()
        L = struct();
        V = struct();
        for q = 1:nL
            nm = lineDefs{q, 1};
            if ~isempty(rois{q}) && isvalid(rois{q})
                P = rois{q}.Position;
            else
                P = zeros(0, 2);
            end
            L.(nm) = P;
            V.(nm) = nearestVertex(P);
        end
        [varea, L] = bordersToLabels(L, X, Y, inf.eccen);
        complete = all(structfun(@(p) size(p, 1) >= 2, L));
        D = struct('rater', rater, 'dataset', dataset, ...
            'subject', subject, 'hemi', hemi, 'mode', mode, ...
            'lines', L, 'lineVertices', V, 'mirrored', mirrored, ...
            'varea', varea, 'complete', complete, ...
            'eccMax', options.eccMax, ...
            'minutes', priorMinutes + toc(t0) / 60, ...
            'saved', datetime('now'));
        save(outFile, 'D');
        dirty = false;
        [mx, my] = areaOutlines(varea);
        set(myLine, 'XData', mx, 'YData', my);
        msg = sprintf('Saved (%s).', ternary(complete, 'all six lines', ...
            'INCOMPLETE: some lines missing'));
        if mode == "practice" && hasDrawn
            [rx, ry] = areaOutlines(refVarea);
            set(refLine, 'XData', rx, 'YData', ry, 'Visible', 'on');
            refBox.Enable = 'on';
            refBox.Value = 1;
            in = inf.eccen <= options.eccMax;
            d = arrayfun(@(a) dice(varea == a & in, refVarea == a & in), 1:3);
            msg = sprintf(['%s\nDice with NYU borders within %g deg:\n' ...
                'V1 %.2f   V2 %.2f   V3 %.2f'], msg, options.eccMax, d);
        end
        status.String = msg;
    end

    function d = dice(A, B)
        a = h.vertexArea;
        d = 2 * sum(a(A & B)) / (sum(a(A)) + sum(a(B)));
    end

    function v = nearestVertex(P)
        v = zeros(size(P, 1), 1);
        kk = find(keep);
        for j = 1:size(P, 1)
            [~, m] = min((X(kk) - P(j,1)).^2 + (Y(kk) - P(j,2)).^2);
            v(j) = kk(m);
        end
    end

    function [ox, oy] = areaOutlines(va)
        ox = [];
        oy = [];
        for lv = 1:3
            [lx, ly] = isoLines(F, X, Y, double(va >= 1 & va <= lv), 0.5);
            ox = [ox; lx]; %#ok<AGROW>
            oy = [oy; ly]; %#ok<AGROW>
        end
    end

    function onClose(src, ~)
        if dirty && options.visible
            c = questdlg('Close without saving the changes?', ...
                'drawBorders', 'Save and close', 'Close', 'Cancel', ...
                'Save and close');
            switch c
                case 'Save and close'
                    saveDrawing();
                case 'Cancel'
                    return
                case ''
                    return
            end
        end
        delete(src);
    end

end

function [x, y] = isoLines(F, X, Y, val, levels)
% Contour segments of a per-vertex value on a triangle mesh, NaN-separated
x = [];
y = [];
for L = levels
    v = val(F);
    s = v > L;
    n = sum(s, 2);
    c = all(isfinite(v), 2) & (n == 1 | n == 2);
    Fc = F(c, :);
    vc = v(c, :);
    sc = s(c, :);
    ed = [1 2; 2 3; 3 1];
    px = zeros(nnz(c), 3);
    py = zeros(nnz(c), 3);
    cr = false(nnz(c), 3);
    for e = 1:3
        a = ed(e, 1);
        b = ed(e, 2);
        cr(:, e) = sc(:, a) ~= sc(:, b);
        t = (L - vc(:, a)) ./ (vc(:, b) - vc(:, a));
        px(:, e) = X(Fc(:, a)) + t .* (X(Fc(:, b)) - X(Fc(:, a)));
        py(:, e) = Y(Fc(:, a)) + t .* (Y(Fc(:, b)) - Y(Fc(:, a)));
    end
    [~, ord] = sort(~cr, 2);
    r = (1:nnz(c))';
    i1 = sub2ind(size(px), r, ord(:, 1));
    i2 = sub2ind(size(px), r, ord(:, 2));
    xs = [px(i1) px(i2) nan(numel(r), 1)]';
    ys = [py(i1) py(i2) nan(numel(r), 1)]';
    x = [x; xs(:)]; %#ok<AGROW>
    y = [y; ys(:)]; %#ok<AGROW>
end
end

function cm = angleCmap()
cm = [linspace(0.1, 0.1, 64)', linspace(0.3, 0.8, 64)', ...
    linspace(0.9, 0.2, 64)'; linspace(0.1, 0.9, 64)', ...
    linspace(0.8, 0.2, 64)', linspace(0.2, 0.1, 64)'];
end

function cm = fieldSignCmap()
cm = [linspace(0.15, 1, 64)', linspace(0.35, 1, 64)', ones(64, 1); ...
    ones(64, 1), linspace(1, 0.3, 64)', linspace(1, 0.2, 64)'];
end

function s = ternary(c, a, b)
if c
    s = a;
else
    s = b;
end
end
