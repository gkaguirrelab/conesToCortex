function out = cleanRetinotopy(h, options)
% Smooth a hemisphere's empirical pRF map (port of neuropythy clean_retinotopy)
%
% Syntax:
%   out = cleanRetinotopy(h)
%   out = cleanRetinotopy(h, Name=Value)
%
% Description:
%   A MATLAB port of neuropythy.vision.clean_retinotopy (Benson,
%   github.com/noahbenson/neuropythy, commit 0c709ce), as it is called in
%   Benson's cortical-magnification tutorial:
%       clean_retinotopy(hemi, 'prf_', visual_area=lbls)
%   with the default options. The visual-field position (x,y) of every
%   vertex in the selected visual areas is moved to minimise a potential
%   with these terms (each normalised as in neuropythy):
%     - measurement: sum of w*(1 - exp(-d²/(2s²))), where d is the
%       distance from the measured position, s = 0.4 x measured
%       eccentricity, and w the vertex's R² normalised to sum to 1. Only
%       vertices with measured eccentricity > 0.5 deg and R² above the
%       5th percentile contribute.
%     - magnification: squared difference in signed areal visual
%       magnification (visual-field area / cortical area) between faces
%       that share an edge.
%     - field sign: for each face whose signed visual magnification has
%       the wrong sign for its area, its magnitude (see areaFieldSigns).
%     - radial/tangential smoothness: each vertex's mean radial and
%       tangential distance to its neighbours in the visual field should
%       match its neighbours' values. Neighbour lists replicate
%       neuropythy's, in which some boundary vertices have none.
%     - edge: squared visual-field length of each cortical edge, divided
%       by its squared eccentricity + 0.05, over all the areas together
%       (this term ties the areas together across their borders).
%   The first four terms are computed for each visual area separately and
%   combined with weights 2^(knob + base) (bases: measurement 1,
%   magnification 2, field sign 8, rt 1), divided by the sum of the
%   weights. The minimisation runs in 9 rounds of L-BFGS with neuropythy's
%   default schedule: steps [50 50 25 50 25 100 100 100 100], neighbour
%   averaging before rounds 1 and 3, and a measurement knob of
%   [0 -3 -2 -2 -2 -1 -1 0 0].
%
%   Differences from neuropythy:
%     - neuropythy alternates scipy's L-BFGS-B and TNC between rounds;
%       this uses fminunc's L-BFGS in every round.
%     - neuropythy's default mask is an occipital-pole flat map; this uses
%       the vertices labelled with the chosen visual areas whose inferred
%       (Bayesian) eccentricity is at most eccMax. Benson's tutorial drew
%       its V1-V3 labels out to about the edge of its stimulus.
%     - Visual-area labels come from the inferred (benson17) varea map.
%
%   Polar angle uses neuropythy's convention: 0 = upper vertical
%   meridian, +90 = right horizontal meridian, +/-180 = lower vertical
%   meridian; x = ecc*sin(angle), y = ecc*cos(angle).
%
% Inputs:
%   h                     - Struct. One element of subj.hemi from
%                           loadRetinoSubject: faces, midgray, inferred
%                           (varea, eccen) and empirical (x, y, r2).
%
% Optional key/value pairs:
%   visualAreas           - Numeric. benson17 labels to clean, each as its
%                           own area. Default [1 2 3] (V1-V3).
%   eccMax                - Scalar. Only vertices with inferred eccentricity
%                           <= eccMax are cleaned. Default 12 (the
%                           stimulus radius was 10.4 deg).
%   steps                 - Vector. L-BFGS iterations per round.
%   average               - Logical vector. Replace each vertex's position
%                           by the mean of its neighbours before the round.
%   measurementKnob       - Vector. Measurement knob for each round.
%   magnificationKnob     - Scalar, default 0.
%   fieldsignKnob         - Scalar, default 0.
%   rtKnob                - Scalar, default 0.
%   edgeKnob              - Scalar, default 0.
%   measurementUncertainty - Scalar, default 0.4.
%   minEccentricity       - Scalar, default 0.5 deg.
%   minWeightPercentile   - Scalar, default 5.
%   areaFieldSigns        - Logical, default true. Penalise faces whose
%                           field sign differs from the area's known sign
%                           (neuropythy's visual_area_field_signs: V1 -1,
%                           V2 +1, V3 -1, hV4 +1, ...), as neuropythy does
%                           when given integer labels. If false, penalise
%                           sign changes between neighbouring faces
%                           instead (neuropythy's behaviour for areas
%                           with no known sign).
%   verbose               - Logical, default false.
%
% Outputs:
%   out                   - Struct with full-length (one per vertex)
%                           vectors x, y, angle, eccen (NaN outside the
%                           mask), a logical mask, and report: the
%                           potential after each round. out.potential is
%                           a handle @(XY) returning [f, gradient] for an
%                           n x 2 matrix of positions of out.vertices,
%                           with the final measurement knob (for testing).
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    out = cleanRetinotopy(subj.hemi(1), verbose=true);
    figure; scatter(out.x, out.y, 2, '.'); axis equal
%}

arguments
    h (1,1) struct
    options.visualAreas (1,:) double = [1 2 3]
    options.eccMax (1,1) double {mustBePositive} = 12
    options.steps (1,:) double = [50 50 25 50 25 100 100 100 100]
    options.average (1,:) logical = [true false true false false false false false false]
    options.measurementKnob (1,:) double = [0 -3 -2 -2 -2 -1 -1 0 0]
    options.magnificationKnob (1,1) double = 0
    options.fieldsignKnob (1,1) double = 0
    options.rtKnob (1,1) double = 0
    options.edgeKnob (1,1) double = 0
    options.measurementUncertainty (1,1) double {mustBePositive} = 0.4
    options.minEccentricity (1,1) double {mustBePositive} = 0.5
    options.minWeightPercentile (1,1) double = 5
    options.areaFieldSigns (1,1) logical = true
    options.verbose (1,1) logical = false
end

nRounds = numel(options.steps);
pick = @(v, r) v(mod(r-1, numel(v)) + 1);

% Mask and the combined submesh (faces with all three vertices in the mask)
nAll = size(h.midgray, 1);
inMask = ismember(h.inferred.varea, options.visualAreas) & ...
    h.inferred.eccen <= options.eccMax;
F = h.faces(all(inMask(h.faces), 2), :);
verts = unique(F(:));
n = numel(verts);
loc = zeros(nAll, 1);
loc(verts) = 1:n;
F = loc(F);
coords = h.midgray(verts, :);
labels = h.inferred.varea(verts);

% Measured positions and weights
x0 = h.empirical.x(verts);
y0 = h.empirical.y(verts);
w = h.empirical.r2(verts);
w(~isfinite(w)) = 0;
X0 = [x0 y0];
X0(~isfinite(X0)) = 0;

% Edge term over the whole submesh
topo = meshTopology(F, coords);
edgeTerm = struct('u', topo.iu, 'v', topo.iv, 'm', numel(topo.iu));

% Per-area terms
% neuropythy's visual_area_field_signs for benson labels 1-12:
% V1 V2 V3 hV4 VO1 VO2 LO1 LO2 TO1 TO2 V3b V3a
fieldSignTable = [-1 1 -1 1 -1 1 1 -1 1 -1 1 -1];
areas = struct([]);
for a = options.visualAreas
    inA = labels == a;
    Fa = F(all(inA(F), 2), :);
    if isempty(Fa), continue; end
    va = unique(Fa(:));
    la = zeros(n, 1);
    la(va) = 1:numel(va);
    A = struct();
    A.vertices = va;
    A.faces = la(Fa);
    A.topo = meshTopology(A.faces, coords(va, :));
    A.meas = measurementSetup(X0(va, :), [x0(va) y0(va)], w(va), options);
    if options.areaFieldSigns && a <= numel(fieldSignTable)
        A.fieldSign = fieldSignTable(a);
    else
        A.fieldSign = 0;
    end
    A.rt = rtSetup(A.topo, A.faces, numel(va));
    areas = [areas A]; %#ok<AGROW>
end

knobs = struct('magn', 2^(options.magnificationKnob + 2), ...
    'sign', 2^(options.fieldsignKnob + 8), ...
    'rt', 2^(options.rtKnob + 1), 'edge', 2^(options.edgeKnob + 0));

% Rounds
X = X0;
neigh = sparse([topo.edges(:,1); topo.edges(:,2)], ...
    [topo.edges(:,2); topo.edges(:,1)], 1, n, n);
nNeigh = full(sum(neigh, 2));
report = zeros(nRounds, 1);
opt = optimoptions('fminunc', 'Algorithm', 'quasi-newton', ...
    'HessianApproximation', 'lbfgs', 'SpecifyObjectiveGradient', true, ...
    'Display', 'off', 'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, 'MaxFunctionEvaluations', Inf);
for r = 1:nRounds
    kMeas = 2^(pick(options.measurementKnob, r) + 1);
    if pick(options.average, r)
        Xa = (neigh * X) ./ max(nNeigh, 1);
        Xa(nNeigh == 0, :) = X(nNeigh == 0, :);
        X = Xa;
    end
    fun = @(v) potential(reshape(v, n, 2), areas, edgeTerm, knobs, kMeas);
    opt.MaxIterations = pick(options.steps, r);
    [v, fval] = fminunc(fun, X(:), opt);
    X = reshape(v, n, 2);
    report(r) = fval;
    if options.verbose
        fprintf('  %s round %d: potential %.5g\n', h.name, r, fval);
    end
end

out = struct();
out.x = nan(nAll, 1);
out.y = nan(nAll, 1);
out.x(verts) = X(:, 1);
out.y(verts) = X(:, 2);
out.eccen = hypot(out.x, out.y);
out.angle = atan2d(out.x, out.y);
out.mask = false(nAll, 1);
out.mask(verts) = true;
out.vertices = verts;
out.report = report;
out.potential = @(XY) potential(XY, areas, edgeTerm, knobs, ...
    2^(pick(options.measurementKnob, nRounds) + 1));
out.terms = @(XY) potentialTerms(XY, areas, edgeTerm);

end

% -------------------------------------------------------------------------
function T = potentialTerms(X, areas, E)
% Unweighted value of each term, for testing: one row per area
% (measurement, magnification, field sign, rt), then the edge term.
T = zeros(numel(areas) + 1, 4);
for i = 1:numel(areas)
    A = areas(i);
    Xa = X(A.vertices, :);
    T(i, 1) = measPotential(Xa, A.meas);
    [T(i, 2), T(i, 3)] = magnSignPotential(Xa, A.topo, A.fieldSign);
    T(i, 4) = rtPotential(Xa, A.rt);
end
T(end, 1) = edgePotential(X, E);
end

% -------------------------------------------------------------------------
function [f, g] = potential(X, areas, E, k, kMeas)
% Total potential and its gradient (n x 2 positions; gradient as a column)
% The edge term is its own potential (normalised by its own knob weight,
% so the knob cancels), added to the sum of the per-area potentials.
[f, G] = edgePotential(X, E);
kSum = kMeas + k.magn + k.sign + k.rt;
for i = 1:numel(areas)
    A = areas(i);
    Xa = X(A.vertices, :);
    [fm, gm] = measPotential(Xa, A.meas);
    [fg, fs, gg, gs] = magnSignPotential(Xa, A.topo, A.fieldSign);
    [fr, gr] = rtPotential(Xa, A.rt);
    f = f + (kMeas*fm + k.magn*fg + k.sign*fs + k.rt*fr) / kSum;
    Ga = (kMeas*gm + k.magn*gg + k.sign*gs + k.rt*gr) / kSum;
    G(A.vertices, :) = G(A.vertices, :) + Ga;
end
g = G(:);
end

function M = measurementSetup(X0, xyRaw, w, options)
% Measurement term set-up for one area (neuropythy min_weight=Ellipsis)
ecc0 = hypot(xyRaw(:, 1), xyRaw(:, 2));
ii = find(ecc0 > options.minEccentricity);     % NaN fails, as nangt
if isempty(ii) || std(w(ii)) < 1e-5
    minw = 0;
else
    minw = prctile(w(ii), options.minWeightPercentile, 'Method', 'inclusive');
end
ii = ii(w(ii) > minw);
ws = sum(w(ii));
if ws <= 0
    error('cleanRetinotopy:weights', 'All measurement weights are zero');
end
M.ii = ii;
M.X0 = X0(ii, :);
M.w = w(ii) / ws;
M.s2 = (options.measurementUncertainty * ecc0(ii)).^2;
end

function [f, G] = measPotential(X, M)
D = X(M.ii, :) - M.X0;
ex = exp(-0.5 * sum(D.^2, 2) ./ M.s2);
f = sum(M.w .* (1 - ex));
G = zeros(size(X));
G(M.ii, :) = (M.w .* ex ./ M.s2) .* D;
end

function T = meshTopology(F, coords)
% Edges, interior-edge face pairs, and face/edge sizes of a triangle mesh
nF = size(F, 1);
Eall = sort([F(:, [1 2]); F(:, [2 3]); F(:, [3 1])], 2);
[edges, ~, ic] = unique(Eall, 'rows');
faceOf = repmat((1:nF)', 3, 1);
[icS, ord] = sort(ic);
fo = faceOf(ord);
starts = [1; find(diff(icS)) + 1];
cnt = accumarray(ic, 1);
interior = find(cnt == 2);
s = fo(starts(interior));
t = fo(starts(interior) + 1);
elen = vecnorm(coords(edges(:, 1), :) - coords(edges(:, 2), :), 2, 2);
farea = 0.5 * vecnorm(cross(coords(F(:,2),:) - coords(F(:,1),:), ...
    coords(F(:,3),:) - coords(F(:,1),:), 2), 2, 2);
mnden = 1e-4;
keep = elen(interior) > mnden & farea(s) > mnden & farea(t) > mnden;
interior = interior(keep);
s = s(keep);
t = t(keep);
% faces used by the magnification and sign terms
[fis, ~, q] = unique([s; t]);
T.edges = edges;
T.iu = edges(interior, 1);
T.iv = edges(interior, 2);
T.m = numel(interior);
T.faces = F(fis, :);
T.sarea = farea(fis);
T.s = q(1:numel(s));
T.t = q(numel(s)+1:end);
end

function [f, G] = edgePotential(X, E)
dx = X(E.u, 1) - X(E.v, 1);
dy = X(E.u, 2) - X(E.v, 2);
ex = 0.5 * (X(E.u, 1) + X(E.v, 1));
ey = 0.5 * (X(E.u, 2) + X(E.v, 2));
D = ex.^2 + ey.^2 + 0.05;
d2 = dx.^2 + dy.^2;
f = sum(d2 ./ D) / E.m;
c = d2 ./ D.^2;
gux = 2*dx./D - c.*ex;   gvx = -2*dx./D - c.*ex;
guy = 2*dy./D - c.*ey;   gvy = -2*dy./D - c.*ey;
n = size(X, 1);
G = [accumarray([E.u; E.v], [gux; gvx], [n 1]), ...
     accumarray([E.u; E.v], [guy; gvy], [n 1])] / E.m;
end

function [fg, fs, Gg, Gs] = magnSignPotential(X, T, fieldSign)
F = T.faces;
xa = X(F(:,1),1); ya = X(F(:,1),2);
xb = X(F(:,2),1); yb = X(F(:,2),2);
xc = X(F(:,3),1); yc = X(F(:,3),2);
A = 0.5 * ((xb-xa).*(yc-ya) - (xc-xa).*(yb-ya));
vmf = A ./ T.sarea;
vs = vmf(T.s);
vt = vmf(T.t);
nf = numel(vmf);
% magnification smoothness
fg = sum((vs - vt).^2) / T.m;
dg = accumarray([T.s; T.t], [2*(vs-vt); -2*(vs-vt)], [nf 1]) / T.m;
% field sign
if fieldSign == 0
    p = vs .* vt;
    neg = p < 0;
    fs = sum(-p(neg)) / T.m;
    ds = accumarray([T.s; T.t], [-vt.*neg; -vs.*neg], [nf 1]) / T.m;
else
    q = vmf * fieldSign;
    neg = q < 0;
    fs = sum(-q(neg)) / T.m;
    ds = -fieldSign * neg / T.m;
end
Gg = areaGrad(dg ./ T.sarea);
Gs = areaGrad(ds ./ T.sarea);

    function G = areaGrad(dA)
        n = size(X, 1);
        gx = [dA.*0.5.*(yb-yc); dA.*0.5.*(yc-ya); dA.*0.5.*(ya-yb)];
        gy = [dA.*0.5.*(xc-xb); dA.*0.5.*(xa-xc); dA.*0.5.*(xb-xa)];
        G = [accumarray(F(:), gx, [n 1]), accumarray(F(:), gy, [n 1])];
    end
end

function R = rtSetup(T, F, n)
% Neighbour lists (k -> j) and all edges, for the rt term. The neighbour
% lists follow neuropythy's Tesselation.neighborhoods exactly, including
% its quirk of giving some boundary vertices no neighbours.
nF = size(F, 1);
vf = sortrows([F(:) repmat((1:nF)', 3, 1)]);    % (vertex, face), face order
starts = [1; find(diff(vf(:,1))) + 1];
stops = [starts(2:end) - 1; size(vf, 1)];
kk = cell(numel(starts), 1);
jj = kk;
for i = 1:numel(starts)
    u = vf(starts(i), 1);
    fs = F(vf(starts(i):stops(i), 2), :);
    E = zeros(size(fs, 1), 2);
    for q = 1:size(fs, 1)
        f = fs(q, :);
        if f(3) == u,     E(q, :) = f([1 2]);
        elseif f(1) == u, E(q, :) = f([2 3]);
        else,             E(q, :) = f([3 1]);
        end
    end
    nb = orderNeighborhood(E);
    kk{i} = repmat(u, numel(nb), 1);
    jj{i} = nb(:);
end
R.k = vertcat(kk{:});
R.j = vertcat(jj{:});
nn = accumarray(R.k, 1, [n 1]);
R.inv = zeros(n, 1);
R.inv(nn > 0) = 1 ./ nn(nn > 0);
R.u = T.edges(:,1);
R.v = T.edges(:,2);
R.m = size(T.edges, 1);
R.n = n;
end

function nb = orderNeighborhood(E)
% Port of neuropythy Tesselation._order_neighborhood. E holds, for each
% face around a vertex, the directed edge opposite the vertex.
L = size(E, 1);
fres = E(1, 2);
bres = E(1, 2);
fi = 0;
for it = 1:L
    hit = find(E(:, 1) == fres(end), 1);
    if ~isempty(hit)
        fres(end+1) = E(hit, 2); %#ok<AGROW>
        fi = fi + 1;
    end
end
if fres(end) == fres(1)
    fres(end) = [];
else
    for it = 1:(L - fi)
        for q = 1:L
            if E(q, 2) == bres(end)
                bres(end+1) = E(q, 1); %#ok<AGROW>
            end
        end
    end
end
nb = [flip(bres(2:end)), fres];
end

function [f, G] = rtPotential(X, R)
% neuropythy rtmag_potential: smoothness of radial/tangential spread
x = X(:,1); y = X(:,2);
rho = hypot(x, y);
small = rho < 1e-9;
rho(small) = 1;
c = x ./ rho;  s = y ./ rho;
r3 = rho.^3;
dcdx = y.^2 ./ r3;   dcdy = -x.*y ./ r3;
dsdx = -x.*y ./ r3;  dsdy = x.^2 ./ r3;
dcdx(small) = 1; dcdy(small) = 0; dsdx(small) = 0; dsdy(small) = 1;

k = R.k; j = R.j;
dx = x(j) - x(k);  dy = y(j) - y(k);
a = dx.*c(k) + dy.*s(k);
b = dy.*c(k) - dx.*s(k);
rr = accumarray(k, abs(a), [R.n 1]) .* R.inv;
tt = accumarray(k, abs(b), [R.n 1]) .* R.inv;

dr = rr(R.v) - rr(R.u);
dt = tt(R.v) - tt(R.u);
f = sum(dr.^2 + dt.^2) / R.m;
gR = accumarray([R.u; R.v], [-2*dr; 2*dr], [R.n 1]) / R.m;
gT = accumarray([R.u; R.v], [-2*dt; 2*dt], [R.n 1]) / R.m;

% back-propagate through r_k = inv_k * sum |a|, t_k = inv_k * sum |b|
wa = gR(k) .* R.inv(k) .* sign(a);
wb = gT(k) .* R.inv(k) .* sign(b);
% derivatives of a and b with respect to j and k coordinates
ajx = c(k);  ajy = s(k);
akx = -c(k) + dx.*dcdx(k) + dy.*dsdx(k);
aky = -s(k) + dx.*dcdy(k) + dy.*dsdy(k);
bjx = -s(k); bjy = c(k);
bkx = s(k) + dy.*dcdx(k) - dx.*dsdx(k);
bky = -c(k) + dy.*dcdy(k) - dx.*dsdy(k);
n = R.n;
gx = accumarray([j; k], [wa.*ajx + wb.*bjx; wa.*akx + wb.*bkx], [n 1]);
gy = accumarray([j; k], [wa.*ajy + wb.*bjy; wa.*aky + wb.*bky], [n 1]);
G = [gx gy];
end
