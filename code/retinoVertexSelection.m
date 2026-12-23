function sel = retinoVertexSelection(subj, visualArea, options)
% Vertices of one visual area with their area and visual-field position
%
% Syntax:
%   sel = retinoVertexSelection(subj, visualArea)
%   sel = retinoVertexSelection(subj, visualArea, mapSource="inferred")
%
% Description:
%   Collects, across both hemispheres, the vertices that belong to one
%   visual area and returns their midgray surface area and visual-field
%   position, as neuropythy's mag_data does in Benson's cortical
%   magnification tutorial. Visual-area membership always comes from the
%   Bayesian-inferred label. The visual-field position comes from the
%   empirical pRF fit (default), from the inferred map, or from the
%   cleaned empirical map (addCleanedRetinotopy).
%
%   With mapSource "empirical" a vertex is kept only if its pRF fit has
%   variance explained >= r2Min (Benson's tutorial uses 0.1). Vertices
%   that fail are dropped together with their surface area, as in the
%   tutorial; the fraction of area dropped is returned so that it can be
%   reported. With "cleaned" every cleaned vertex is kept (cleaning fills
%   in vertices with poor fits).
%
%   Polar angle conventions: angle is neuropythy's (0 = upper vertical
%   meridian, +90 = right horizontal, ±180 = lower vertical meridian).
%   angleFromUVM = |angle| folds the two hemifields together: 0 = UVM,
%   90 = horizontal meridian, 180 = LVM.
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject.
%   visualArea            - Scalar or vector of visual-area labels
%                           (1 V1, 2 V2, 3 V3, 4 hV4, 11 V3b, 12 V3a, ...).
%
% Optional key/value pairs:
%   mapSource             - "empirical" (default), "inferred" or
%                           "cleaned".
%   r2Min                 - Scalar. Minimum variance explained for
%                           empirical pRFs. Default 0.1.
%   eccMax                - Scalar. Drop vertices whose eccentricity
%                           exceeds this (deg). Default Inf.
%
% Outputs:
%   sel                   - Struct with column vectors over the kept
%                           vertices: area (mm²), eccen, angle,
%                           angleFromUVM (deg), x, y (deg), hemi (1 lh,
%                           2 rh), vertex (index in that hemisphere);
%                           and scalars areaAll (mm² of the visual area
%                           within eccMax by the inferred map) and
%                           fractionDropped (area fraction failing r2Min).
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    sel = retinoVertexSelection(subj, 1, eccMax=8);
    fprintf('%d V1 vertices; %.0f%% of area dropped\n', ...
        numel(sel.area), 100*sel.fractionDropped);
%}

arguments
    subj (1,1) struct
    visualArea (1,:) double
    options.mapSource (1,1) string {mustBeMember(options.mapSource, ...
        ["empirical", "inferred", "cleaned"])} = "empirical"
    options.r2Min (1,1) double = 0.1
    options.eccMax (1,1) double = Inf
end

c = {};
areaAll = 0;
areaKept = 0;
for k = 1:numel(subj.hemi)
    h = subj.hemi(k);
    inArea = ismember(h.inferred.varea, visualArea);
    inRangeInf = inArea & h.inferred.eccen <= options.eccMax;
    areaAll = areaAll + sum(h.vertexArea(inRangeInf));

    if options.mapSource == "empirical"
        m = h.empirical;
        good = isfinite(m.eccen) & isfinite(m.angle) & m.r2 >= options.r2Min;
        % Area dropped: inferred-in-range vertices that fail the fit test
        areaKept = areaKept + sum(h.vertexArea(inRangeInf & good));
    elseif options.mapSource == "cleaned"
        m = h.cleaned;
        good = isfinite(m.eccen) & isfinite(m.angle);
        areaKept = areaKept + sum(h.vertexArea(inRangeInf & good));
    else
        m = h.inferred;
        good = true(size(inArea));
        areaKept = areaKept + sum(h.vertexArea(inRangeInf));
    end
    keep = find(inArea & good & m.eccen <= options.eccMax);
    c(end+1,:) = {h.vertexArea(keep), m.eccen(keep), m.angle(keep), ...
        m.x(keep), m.y(keep), k*ones(numel(keep),1), keep}; %#ok<AGROW>
end

sel.area = vertcat(c{:,1});
sel.eccen = vertcat(c{:,2});
sel.angle = vertcat(c{:,3});
sel.angleFromUVM = abs(sel.angle);
sel.x = vertcat(c{:,4});
sel.y = vertcat(c{:,5});
sel.hemi = vertcat(c{:,6});
sel.vertex = vertcat(c{:,7});
sel.areaAll = areaAll;
sel.fractionDropped = 1 - areaKept / max(areaAll, eps);

end
