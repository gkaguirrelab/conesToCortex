function out = compareV1Labels(h, refVarea, testVarea, options)
% How far one V1/V2 border lies from another, along the cortical surface
%
% Syntax:
%   out = compareV1Labels(h, refVarea, testVarea)
%   out = compareV1Labels(h, refVarea, testVarea, bandEdges=[1 2 4 8])
%
% Description:
%   Compares two visual-area labellings of one hemisphere (for example
%   the Bayesian-inferred labels and hand-drawn or field-sign ones),
%   for V1 and its border with V2.
%
%   Border displacement. The test border is the set of test-V1 vertices
%   with a test-V2 neighbour. Shortest-path distance along the midgray
%   mesh from it is computed for every vertex, signed positive inside
%   test V1. Each reference-V1 vertex on the reference V1/V2 border then
%   gets that signed distance: positive when the test border lies
%   further out (test V1 larger there), negative when it lies inside.
%   Border vertices are split into dorsal (lower field, inferred folded
%   angle >= 90) and ventral, and into bands of inferred eccentricity.
%
%   Area. V1 surface area of each labelling, and their Dice overlap,
%   over vertices whose inferred eccentricity is in
%   [bandEdges(1), bandEdges(end)).
%
%   Polar angle convention: neuropythy's (0 = UVM, ±180 = LVM).
%
% Inputs:
%   h                     - One element of subj.hemi (loadRetinoSubject or
%                           loadNYUSubject).
%   refVarea              - nVertices x 1 labels (1 = V1, 2 = V2).
%   testVarea             - nVertices x 1 labels.
%
% Optional key/value pairs:
%   bandEdges             - Eccentricity bands (deg). Default [1 2 4 8].
%
% Outputs:
%   out                   - Struct with fields:
%       displacement        dorsal, ventral (signed mm per reference
%                           border vertex) and dorsalEcc, ventralEcc
%       summary             signed (median), absolute (median |d|), mean
%                           (mean signed) and n: (bands + 1 "all") x
%                           [dorsal ventral]; rows, columns
%       area                refV1, testV1 (mm²), dice
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    h = subj.hemi(1);
    c = compareV1Labels(h, h.drawn.varea, h.inferred.varea);
    disp(c.area)
%}

arguments
    h (1,1) struct
    refVarea (:,1) double
    testVarea (:,1) double
    options.bandEdges (1,:) double = [1 2 4 8]
end

inf = h.inferred;
nV = numel(inf.varea);
F = h.faces;
keep = ismember(refVarea, [1 2]) | ismember(testVarea, [1 2]);
F = F(all(keep(F), 2), :);
E = unique(sort([F(:,[1 2]); F(:,[2 3]); F(:,[3 1])], 2), 'rows');
len = vecnorm(h.midgray(E(:,1),:) - h.midgray(E(:,2),:), 2, 2);
G = graph(E(:,1), E(:,2), len, nV);

tV1 = testVarea == 1;
tB = (tV1(E(:,1)) & testVarea(E(:,2)) == 2) | ...
    (tV1(E(:,2)) & testVarea(E(:,1)) == 2);
tBorder = unique(E(tB, :));
tBorder = tBorder(tV1(tBorder));
d = distanceFromSet(G, tBorder);
d(~tV1) = -d(~tV1);

rV1 = refVarea == 1;
rB = (rV1(E(:,1)) & refVarea(E(:,2)) == 2) | ...
    (rV1(E(:,2)) & refVarea(E(:,1)) == 2);
bV = unique(E(rB, :));
bV = bV(rV1(bV) & inf.eccen(bV) >= options.bandEdges(1) & ...
    inf.eccen(bV) < options.bandEdges(end));
dorsal = abs(inf.angle(bV)) >= 90;

parts = ["dorsal", "ventral"];
sel = {dorsal, ~dorsal};
nB = numel(options.bandEdges) - 1;
for p = 1:2
    v = bV(sel{p});
    out.displacement.(parts(p)) = d(v);
    out.displacement.(parts(p) + "Ecc") = inf.eccen(v);
    for b = 1:nB + 1
        if b <= nB
            in = inf.eccen(v) >= options.bandEdges(b) & ...
                inf.eccen(v) < options.bandEdges(b+1);
        else
            in = true(size(v));
        end
        x = d(v(in));
        x = x(isfinite(x));
        out.summary.signed(b, p) = median(x);
        out.summary.absolute(b, p) = median(abs(x));
        out.summary.mean(b, p) = mean(x);
        out.summary.n(b, p) = numel(x);
    end
end
out.summary.rows = [compose("%g-%g", options.bandEdges(1:end-1)', ...
    options.bandEdges(2:end)'); "all"];
out.summary.columns = parts;

band = inf.eccen >= options.bandEdges(1) & inf.eccen < options.bandEdges(end);
a = h.vertexArea;
out.area.refV1 = sum(a(band & rV1));
out.area.testV1 = sum(a(band & tV1));
out.area.dice = 2 * sum(a(band & rV1 & tV1)) / ...
    (out.area.refV1 + out.area.testV1);

end

function d = distanceFromSet(G, sources)
% Shortest-path distance from the nearest vertex of a set
n = numnodes(G);
if isempty(sources)
    d = inf(n, 1);
    return
end
G2 = addedge(G, repmat(n+1, numel(sources), 1), sources(:), 1e-9);
d = distances(G2, n+1)';
d = d(1:n);
end
