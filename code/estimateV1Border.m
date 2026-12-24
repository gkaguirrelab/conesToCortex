function out = estimateV1Border(h, options)
% Data-driven V1/V2 border from the sign of the empirical visual field map
%
% Syntax:
%   out = estimateV1Border(h)
%   out = estimateV1Border(h, fwhm=5, eccMax=10)
%
% Description:
%   Places the V1/V2 border of one hemisphere where the empirical pRF map
%   changes field sign, instead of where the Bayesian-inferred
%   (data + anatomical prior) map puts it. V1 is a mirror-image map of
%   the visual field and V2 a non-mirror map, so the border between them
%   is where the visual-field sign reverses (Sereno et al. 1995).
%
%   1. Field sign of each mesh face: the sign of the signed area of the
%      triangle that its three vertices' empirical pRF centres (x, y)
%      make in the visual field. FreeSurfer faces are wound the same way
%      in both hemispheres, so V1 faces are negative and V2 faces
%      positive (neuropythy's sign convention; cleanRetinotopy uses the
%      same signed area). A face counts only if all three vertices have
%      a fit with R² >= r2Min; its weight is the smallest of their R².
%   2. Vertex field sign: the weighted mean sign of its faces, smoothed
%      along the surface by normalised convolution (numerator and weights
%      are each averaged over each vertex and its neighbours, nSteps
%      times; nSteps is set from fwhm and the mean edge length, using a
%      variance of about 0.43 edge² per step).
%   3. Labels, within the domain of inferred V1 and V2 vertices with
%      inferred eccentricity <= eccMax: V1 where the smoothed field sign
%      is negative, for vertices within maxShift (mm, along the mesh) of
%      the inferred V1/V2 border; farther vertices keep their inferred
%      label, so that a noisy patch deep inside an area cannot split it.
%      V1 is then kept only in the connected piece that overlaps the
%      inferred V1 most, and holes in it (pieces of the rest that touch
%      no inferred V2 vertex) are filled. Everything else in the domain
%      is V2. Vertices with no data after smoothing keep their inferred
%      label. Outside the domain labels are the inferred ones.
%
%   Disagreement with the inferred border. Shortest-path distance along
%   the midgray mesh from each vertex to the empirical border. For each
%   V1 vertex on the inferred V1/V2 border, the signed displacement is
%   that distance, positive when the vertex is inside empirical V1 (the
%   empirical border lies further out: V1 is larger) and negative when it
%   is not. Displacements are summarised by dorsal (lower field, inferred
%   folded angle >= 90) and ventral (upper field) border and by inferred
%   eccentricity band.
%
%   Polar angle convention: neuropythy's, 0 = UVM, ±180 = LVM.
%
% Inputs:
%   h                     - One element of subj.hemi from
%                           loadRetinoSubject.
%
% Optional key/value pairs:
%   fwhm                  - Scalar (mm). Smoothing of the field sign along
%                           the surface. Default 5.
%   r2Min                 - Minimum empirical R² for a face. Default 0.1.
%   eccMax                - Domain limit (deg, inferred eccentricity).
%                           Default 10, inside the 10.4 deg aperture.
%   maxShift              - Scalar (mm). Farthest the border may move
%                           from the inferred one. Default 5; Inf lets
%                           the field sign label the whole domain.
%   bandEdges             - Eccentricity bands (deg) for the summary.
%                           Default [1 2 4 8].
%
% Outputs:
%   out                   - Struct with fields:
%       varea               nVertices x 1 labels: the inferred labels with
%                           V1 and V2 relabelled inside the domain
%       fieldSign           nVertices x 1 smoothed field sign (-1..1; NaN
%                           outside the smoothing region or without data)
%       domain              nVertices x 1 logical
%       displacement        struct: dorsal, ventral, each a vector over
%                           inferred border vertices in 1-8 deg (mm), with
%                           ecc (their inferred eccentricity)
%       summary             struct: median signed displacement (mm) and
%                           median absolute displacement, dorsal and
%                           ventral, for each band (rows) and overall
%       area                struct: inferredV1, empiricalV1 (mm², within
%                           inferred eccentricity bandEdges(1)-(end)),
%                           dice (overlap of the two V1s in that range)
%       fractionAtCap       fraction of inferred border vertices
%                           (1-8 deg) whose displacement is within one
%                           edge of maxShift
%       nSteps, fwhm, maxShift, edgeLength
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    b = estimateV1Border(subj.hemi(1));
    fprintf('V1 %0.f -> %0.f mm², Dice %.2f\n', b.area.inferredV1, ...
        b.area.empiricalV1, b.area.dice);
    disp(b.summary.signed)
%}

arguments
    h (1,1) struct
    options.fwhm (1,1) double {mustBeNonnegative} = 5
    options.r2Min (1,1) double = 0.1
    options.eccMax (1,1) double {mustBePositive} = 10
    options.maxShift (1,1) double {mustBePositive} = 5
    options.bandEdges (1,:) double = [1 2 4 8]
end

inf = h.inferred;
emp = h.empirical;
nV = numel(inf.varea);

% Smoothing region: V1-V3 out a little beyond the domain, so that
% smoothing near the domain's edge sees data on both sides
region = ismember(inf.varea, [1 2 3]) & inf.eccen <= options.eccMax + 3;
domain = ismember(inf.varea, [1 2]) & inf.eccen <= options.eccMax;

F = h.faces(all(region(h.faces), 2), :);

% 1. Face field sign and weight
x = emp.x;
y = emp.y;
r2 = emp.r2;
ok = isfinite(x) & isfinite(y) & isfinite(r2) & r2 >= options.r2Min;
fOK = all(ok(F), 2);         % faces without data keep weight 0
xa = x(F(:,1)); xb = x(F(:,2)); xc = x(F(:,3));
ya = y(F(:,1)); yb = y(F(:,2)); yc = y(F(:,3));
sArea = 0.5 * ((xb - xa) .* (yc - ya) - (xc - xa) .* (yb - ya));
fSign = sign(sArea);
fW = min(r2(F), [], 2);
fW(~fOK | ~isfinite(fSign)) = 0;
fSign(fW == 0) = 0;

% Vertex sums of weighted face sign
num = accumarray(F(:), repmat(fW .* fSign, 3, 1), [nV 1]);
den = accumarray(F(:), repmat(fW, 3, 1), [nV 1]);

% 2. Smoothing by repeated neighbour averaging (self included)
E = unique(sort([F(:,[1 2]); F(:,[2 3]); F(:,[3 1])], 2), 'rows');
edgeLength = mean(vecnorm(h.midgray(E(:,1),:) - h.midgray(E(:,2),:), 2, 2));
inR = false(nV, 1);
inR(F(:)) = true;
A = sparse([E(:,1); E(:,2); find(inR)], [E(:,2); E(:,1); find(inR)], 1, nV, nV);
deg = full(sum(A, 2));
deg(deg == 0) = 1;
S = spdiags(1 ./ deg, 0, nV, nV) * A;
sigma = options.fwhm / sqrt(8 * log(2));
nSteps = round(sigma^2 / (0.43 * edgeLength^2));
for k = 1:nSteps
    num = S * num;
    den = S * den;
end
fs = num ./ den;
fs(~inR | den <= 0) = NaN;

% 3. Labels inside the domain
G = graph(E(:,1), E(:,2), ...
    vecnorm(h.midgray(E(:,1),:) - h.midgray(E(:,2),:), 2, 2), nV);
infV1 = inf.varea == 1;
infBorderE = (infV1(E(:,1)) & inf.varea(E(:,2)) == 2) | ...
    (infV1(E(:,2)) & inf.varea(E(:,1)) == 2);
near = distanceFromSet(G, unique(E(infBorderE, :))) <= options.maxShift;
v1 = domain & ((near & fs < 0) | (~near & infV1));
v1 = keepMainPiece(G, v1, domain & inf.varea == 1);
rest = domain & ~v1;
holes = rest & ~touches(G, rest, domain & inf.varea == 2);
v1 = v1 | holes;

varea = inf.varea;
dataHere = domain & isfinite(fs);
varea(dataHere & v1) = 1;
varea(dataHere & ~v1) = 2;
v1 = varea == 1 & domain;

% Disagreement: signed distance from the empirical border
isB = (v1(E(:,1)) & domain(E(:,2)) & ~v1(E(:,2))) | ...
    (v1(E(:,2)) & domain(E(:,1)) & ~v1(E(:,1)));
empBorder = unique(E(isB, :));
dEmp = distanceFromSet(G, empBorder);
signedEmp = dEmp;
signedEmp(~v1) = -dEmp(~v1);

bV = unique(E(infBorderE, :));
bV = bV(infV1(bV) & inf.eccen(bV) >= options.bandEdges(1) & ...
    inf.eccen(bV) < options.bandEdges(end));
dorsal = abs(inf.angle(bV)) >= 90;

out.varea = varea;
out.fieldSign = fs;
out.domain = domain;
parts = ["dorsal", "ventral"];
sel = {dorsal, ~dorsal};
nB = numel(options.bandEdges) - 1;
for p = 1:2
    v = bV(sel{p});
    out.displacement.(parts(p)) = signedEmp(v);
    out.displacement.(parts(p) + "Ecc") = inf.eccen(v);
    for b = 1:nB + 1
        if b <= nB
            inBand = inf.eccen(v) >= options.bandEdges(b) & ...
                inf.eccen(v) < options.bandEdges(b+1);
        else
            inBand = true(size(v));
        end
        d = signedEmp(v(inBand));
        d = d(isfinite(d));
        out.summary.signed(b, p) = median(d);
        out.summary.absolute(b, p) = median(abs(d));
        out.summary.n(b, p) = numel(d);
    end
end
out.summary.rows = [compose("%g-%g", options.bandEdges(1:end-1)', ...
    options.bandEdges(2:end)'); "all"];
out.summary.columns = parts;

band = inf.eccen >= options.bandEdges(1) & inf.eccen < options.bandEdges(end);
a = h.vertexArea;
out.area.inferredV1 = sum(a(band & infV1));
out.area.empiricalV1 = sum(a(band & varea == 1));
both = sum(a(band & infV1 & varea == 1));
out.area.dice = 2 * both / (out.area.inferredV1 + out.area.empiricalV1);
allD = abs([out.displacement.dorsal; out.displacement.ventral]);
out.fractionAtCap = mean(allD >= options.maxShift - edgeLength);
out.nSteps = nSteps;
out.fwhm = options.fwhm;
out.maxShift = options.maxShift;
out.edgeLength = edgeLength;

end

function keep = keepMainPiece(G, mask, ref)
% The connected piece of mask that overlaps ref most
keep = false(size(mask));
idx = find(mask);
if isempty(idx)
    return
end
c = conncomp(subgraph(G, idx));
overlap = accumarray(c(:), double(ref(idx)));
[~, best] = max(overlap);
keep(idx(c == best)) = true;
end

function t = touches(G, mask, ref)
% Vertices of mask whose connected piece (within mask) contains a ref
% vertex or is adjacent to one
t = false(size(mask));
idx = find(mask);
if isempty(idx)
    return
end
c = conncomp(subgraph(G, idx));
nbrRef = ref;
E = G.Edges.EndNodes;
nbrRef(E(ref(E(:,2)), 1)) = true;
nbrRef(E(ref(E(:,1)), 2)) = true;
hit = accumarray(c(:), double(nbrRef(idx))) > 0;
t(idx) = hit(c);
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
