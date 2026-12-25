function out = cmfMeridianWedges(subj, options)
% Cortical magnification of wedges around the visual-field meridians
%
% Syntax:
%   out = cmfMeridianWedges(subj)
%   out = cmfMeridianWedges(subj, wedgeWidth=25, mapSource="inferred")
%
% Description:
%   Implements the distance-based wedge ROIs of Benson's cortical
%   magnification tutorial (section "Distance-based Wedge ROIs", from the
%   Performance Fields project; Benson et al. 2021 eLife). For V1 in each
%   hemisphere:
%
%   1. Reference lines on the midgray surface: the dorsal V1/V2 border
%      (lower vertical meridian, LVM), the ventral V1/V2 border (upper
%      vertical meridian, UVM), and the line inside V1 where the inferred
%      polar angle crosses the horizontal meridian (HM). The V1/V2
%      borders come from the Bayesian-inferred visual-area labels
%      (borders="inferred") or from the empirical field sign
%      (borders="fieldsign"; needs addV1Borders); the HM line, and the
%      split of the border into dorsal and ventral parts, always come
%      from the inferred polar angle.
%   2. The cortical distance of every V1 vertex from each line, by
%      shortest paths along mesh edges (Dijkstra on edge lengths).
%   3. For each eccentricity stripe, the edges of the mesh whose two
%      vertices straddle the polar angle wedgeWidth away from the
%      meridian; the mean distance of their vertices from the line is the
%      wedge's cortical half-width in that stripe.
%      A stripe with fewer than minEdges straddling edges (near the fovea
%      V1 can be narrower than one mesh edge per 15° of polar angle) takes
%      its half-width by interpolation from the other stripes; the number
%      filled is returned in nFilled.
%   4. The wedge ROI is the V1 vertices in the stripe closer to the line
%      than that distance. Its summed surface area divided by the wedge's
%      visual-field area is the cortical magnification.
%
%   Default stripes are 10 log-spaced bands from 1 to 8 deg, as in
%   Himmelberg et al. (2021, NeuroImage). Asymmetry indices in those
%   papers are 100*(a1 - a2)/mean(a1, a2): HVA with a1 = HM area and
%   a2 = UVM + LVM area; VMA with a1 = LVM, a2 = UVM.
%
%   Both hemispheres are pooled. A vertical-meridian wedge then spans
%   ±wedgeWidth about the meridian (wedgeWidth on each side, one side per
%   hemisphere); the horizontal-meridian wedges span ±wedgeWidth about the
%   HM in each hemifield. Visual-field areas (deg²) per stripe e1-e2:
%       UVM, LVM:  2*wedgeWidth/360 * pi*(e2^2 - e1^2)
%       HM:        4*wedgeWidth/360 * pi*(e2^2 - e1^2)
%
%   Polar angle convention: neuropythy's, folded over hemifields:
%   0 = UVM, 90 = HM, 180 = LVM.
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject.
%
% Optional key/value pairs:
%   wedgeWidth            - Scalar (deg). Polar-angle width of the wedge on
%                           each side of the meridian. Default 15, as in
%                           the tutorial.
%   eccEdges              - Vector of stripe edges (deg). Default
%                           logspace(0, log10(8), 11).
%   mapSource             - "empirical" (default), "inferred" or "cleaned"
%                           (needs addCleanedRetinotopy): the map whose
%                           eccentricity assigns vertices to stripes and
%                           whose polar angle sets the wedge width.
%   r2Min                 - Scalar. Minimum variance explained for
%                           empirical pRFs. Default 0.1.
%   minEdges              - Scalar. Fewest straddling edges for a stripe's
%                           own half-width. Default 3.
%   borders               - "inferred" (default), "fieldsign", "drawn"
%                           (hand-drawn labels, NYU dataset), or the name
%                           of a field of h.altLabels holding another
%                           varea vector (e.g. CNN labels): source of the
%                           V1 label and V1/V2 borders.
%   visualArea            - Scalar label of the area (default 1, V1). The
%                           vertical-meridian borders are those with the
%                           next area out (V1/V2); only V1 is supported.
%
% Outputs:
%   out                   - Struct with fields UVM, LVM, HM, each a struct
%                           with vectors over stripes: surfaceArea (mm²),
%                           fieldArea (deg²), cmf (mm²/deg²) and
%                           halfWidth (mm, mean over hemispheres), and
%                           nFilled (1x2, stripes filled per hemisphere);
%                           plus
%                           eccEdges, wedgeWidth, mapSource, borders.
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    w = cmfMeridianWedges(subj, mapSource="inferred");
    fprintf('V1 1-8 deg: HM %.0f, UVM %.0f, LVM %.0f mm²\n', ...
        sum(w.HM.surfaceArea), sum(w.UVM.surfaceArea), ...
        sum(w.LVM.surfaceArea));
%}

arguments
    subj (1,1) struct
    options.wedgeWidth (1,1) double {mustBePositive, mustBeLessThanOrEqual(options.wedgeWidth, 45)} = 15
    options.eccEdges (1,:) double = logspace(0, log10(8), 11)
    options.mapSource (1,1) string {mustBeMember(options.mapSource, ...
        ["empirical", "inferred", "cleaned"])} = "empirical"
    options.r2Min (1,1) double = 0.1
    options.minEdges (1,1) double {mustBePositive} = 3
    options.borders (1,1) string = "inferred"
    options.visualArea (1,1) double {mustBeMember(options.visualArea, 1)} = 1
end

w = options.wedgeWidth;
eccEdges = options.eccEdges;
nS = numel(eccEdges) - 1;
meridians = ["UVM", "LVM", "HM"];
% Folded polar angle at the edge of each wedge (UVM = 0, HM = 90, LVM = 180)
edgeAngles = struct('UVM', w, 'LVM', 180 - w, 'HM', [90 - w, 90 + w]);

for m = meridians
    acc.(m).surfaceArea = zeros(1, nS);
    acc.(m).halfWidth = nan(2, nS);
    acc.(m).nFilled = zeros(1, 2);
end

for k = 1:numel(subj.hemi)
    h = subj.hemi(k);
    inf = h.inferred;
    if options.borders == "fieldsign"
        va = h.border.varea;
    elseif options.borders == "drawn"
        va = h.drawn.varea;
    elseif options.borders ~= "inferred"
        if ~isfield(h, 'altLabels') || ~isfield(h.altLabels, options.borders)
            error('cmfMeridianWedges:borders', ...
                'No h.altLabels.%s for borders="%s".', ...
                options.borders, options.borders);
        end
        va = h.altLabels.(options.borders);
    else
        va = inf.varea;
    end
    infFold = abs(inf.angle);

    % Retinotopy used for stripes and wedge edges
    if options.mapSource == "empirical"
        r = h.empirical;
        valid = isfinite(r.eccen) & isfinite(r.angle) & r.r2 >= options.r2Min;
    elseif options.mapSource == "cleaned"
        r = h.cleaned;
        valid = isfinite(r.eccen) & isfinite(r.angle);
    else
        r = inf;
        valid = true(size(va));
    end
    eccMap = r.eccen;
    foldMap = abs(r.angle);

    % Work on the part of the mesh near V1 to keep the graph small
    near = ismember(va, [1 2 3]) & inf.eccen <= eccEdges(end) + 4;
    G = meshGraph(h.midgray, h.faces, near);
    sub = find(near);                          % graph node -> vertex
    vaS = va(sub);
    infFoldS = infFold(sub);

    E = G.Edges.EndNodes;
    v1 = vaS == 1;

    % Reference lines (graph node indices)
    isBorder = (vaS(E(:,1)) == 1 & vaS(E(:,2)) == 2) | ...
        (vaS(E(:,1)) == 2 & vaS(E(:,2)) == 1);
    v1End = E(:,1);
    v1End(vaS(E(:,1)) ~= 1) = E(vaS(E(:,1)) ~= 1, 2);
    lines.UVM = unique(v1End(isBorder & infFoldS(v1End) < 90));
    lines.LVM = unique(v1End(isBorder & infFoldS(v1End) >= 90));
    crossHM = v1(E(:,1)) & v1(E(:,2)) & ...
        (infFoldS(E(:,1)) - 90) .* (infFoldS(E(:,2)) - 90) <= 0;
    lines.HM = unique(E(crossHM, :));

    a1 = foldMap(sub(E(:,1)));
    a2 = foldMap(sub(E(:,2)));
    for m = meridians
        dist = distanceFromSet(G, lines.(m));
        distV = nan(size(va));
        distV(sub) = dist;
        straddle = false(size(a1));
        for ea = edgeAngles.(m)
            straddle = straddle | (a1 - ea) .* (a2 - ea) < 0;
        end
        % Cortical half-width of the wedge in each stripe
        d = nan(1, nS);
        inStripe = false(numel(va), nS);
        for s = 1:nS
            inStripe(:,s) = va == 1 & valid & eccMap >= eccEdges(s) & ...
                eccMap < eccEdges(s+1);
            sE = inStripe(sub(E(:,1)),s) & inStripe(sub(E(:,2)),s);
            ee = E(sE & straddle, :);
            if size(ee, 1) >= options.minEdges
                d(s) = mean(dist(ee(:)), 'omitnan');
            end
        end
        % Stripes too narrow or too sparse to hold enough straddling
        % edges take their half-width from the neighbouring stripes
        % (linear in eccentricity, nearest value beyond the ends).
        nFilled = nnz(isnan(d));
        good = isfinite(d);
        if nnz(good) >= 2 && nFilled > 0
            c = sqrt(eccEdges(1:end-1) .* eccEdges(2:end));
            cg = c(good);
            dg = d(good);
            d(~good) = interp1(cg, dg, c(~good), 'linear');
            d(~good & c < cg(1)) = dg(1);
            d(~good & c > cg(end)) = dg(end);
        elseif nnz(good) == 1
            d(~good) = d(good);
        end
        for s = 1:nS
            roi = inStripe(:,s) & distV < d(s);
            acc.(m).surfaceArea(s) = acc.(m).surfaceArea(s) + ...
                sum(h.vertexArea(roi));
        end
        acc.(m).halfWidth(k, :) = d;
        acc.(m).nFilled(k) = nFilled;
    end
    clear idx
end

ring = pi * diff(eccEdges.^2);
for m = meridians
    if m == "HM"
        fieldArea = 4 * w / 360 * ring;
    else
        fieldArea = 2 * w / 360 * ring;
    end
    out.(m).surfaceArea = acc.(m).surfaceArea;
    out.(m).fieldArea = fieldArea;
    out.(m).cmf = acc.(m).surfaceArea ./ fieldArea;
    out.(m).halfWidth = mean(acc.(m).halfWidth, 1, 'omitnan');
    out.(m).nFilled = acc.(m).nFilled;
end
out.eccEdges = eccEdges;
out.wedgeWidth = w;
out.mapSource = options.mapSource;
out.borders = options.borders;

end

function [G, idx] = meshGraph(vertices, faces, keep)
% Undirected graph of the mesh edges between kept vertices, weighted by
% edge length. idx maps vertex index -> graph node (0 if not kept).
idx = zeros(size(vertices,1), 1);
idx(keep) = 1:nnz(keep);
e = [faces(:,[1 2]); faces(:,[2 3]); faces(:,[3 1])];
e = unique(sort(e, 2), 'rows');
e = e(keep(e(:,1)) & keep(e(:,2)), :);
len = vecnorm(vertices(e(:,1),:) - vertices(e(:,2),:), 2, 2);
G = graph(idx(e(:,1)), idx(e(:,2)), len, nnz(keep));
end

function d = distanceFromSet(G, sources)
% Shortest-path distance from the nearest node of a set, via a virtual
% source node joined to the set by near-zero-length edges.
n = numnodes(G);
if isempty(sources)
    d = inf(n, 1);
    return
end
G2 = addedge(G, repmat(n+1, numel(sources), 1), sources(:), 1e-9);
d = distances(G2, n+1)';
d = d(1:n);
end
