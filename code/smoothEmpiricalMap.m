function h = smoothEmpiricalMap(h, fwhm, options)
% Smooth a hemisphere's empirical pRF centres along the cortical surface
%
% Syntax:
%   h = smoothEmpiricalMap(h, fwhm)
%   h = smoothEmpiricalMap(h, 4, r2Min=0.1)
%
% Description:
%   Replaces the empirical pRF centre (x, y) of each vertex in the
%   region of inferred V1-V3 (inferred eccentricity <= eccMax) by an
%   R²-weighted average over its neighbourhood on the midgray mesh, then
%   recomputes eccentricity and polar angle. Used to test how much
%   spatial smoothing of a pRF map changes cortical magnification
%   measures. Averaging is by normalised convolution: numerator (R² x
%   value) and weights are each averaged over each vertex and its mesh
%   neighbours nSteps times, nSteps = round(sigma² / (0.43 edge²)) as in
%   estimateV1Border. Vertices with R² < r2Min contribute nothing but
%   receive the smoothed value; R² is unchanged. Averaging x and y (not
%   angle) is what smoothing an fMRI time series or pRF map on the
%   surface does to the pRF centre, to first order.
%
%   Polar angle convention: neuropythy's (0 = UVM, +90 = right HM).
%
% Inputs:
%   h                     - One element of subj.hemi.
%   fwhm                  - Scalar (mm). 0 returns h unchanged.
%
% Optional key/value pairs:
%   r2Min                 - Default 0.1.
%   eccMax                - Region limit (deg, inferred). Default 15.
%
% Outputs:
%   h                     - The input with empirical x, y, eccen and angle
%                           smoothed inside the region, and
%                           empirical.smoothingFwhm set.
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    h = smoothEmpiricalMap(subj.hemi(1), 4);
%}

arguments
    h (1,1) struct
    fwhm (1,1) double {mustBeNonnegative}
    options.r2Min (1,1) double = 0.1
    options.eccMax (1,1) double = 15
end

h.empirical.smoothingFwhm = fwhm;
if fwhm == 0
    return
end
inf = h.inferred;
emp = h.empirical;
nV = numel(inf.varea);
region = ismember(inf.varea, [1 2 3]) & inf.eccen <= options.eccMax;
F = h.faces(all(region(h.faces), 2), :);
E = unique(sort([F(:,[1 2]); F(:,[2 3]); F(:,[3 1])], 2), 'rows');
edgeLength = mean(vecnorm(h.midgray(E(:,1),:) - h.midgray(E(:,2),:), 2, 2));
inR = false(nV, 1);
inR(F(:)) = true;
A = sparse([E(:,1); E(:,2); find(inR)], [E(:,2); E(:,1); find(inR)], 1, nV, nV);
deg = full(sum(A, 2));
deg(deg == 0) = 1;
S = spdiags(1 ./ deg, 0, nV, nV) * A;
nSteps = round((fwhm / sqrt(8 * log(2)))^2 / (0.43 * edgeLength^2));

w = emp.r2;
w(~(w >= options.r2Min) | ~isfinite(emp.x) | ~isfinite(emp.y) | ~inR) = 0;
nx = w .* emp.x;
ny = w .* emp.y;
nx(w == 0) = 0;
ny(w == 0) = 0;
for k = 1:nSteps
    nx = S * nx;
    ny = S * ny;
    w = S * w;
end
ok = inR & w > 0;
emp.x(ok) = nx(ok) ./ w(ok);
emp.y(ok) = ny(ok) ./ w(ok);
emp.eccen(ok) = hypot(emp.x(ok), emp.y(ok));
emp.angle(ok) = atan2d(emp.x(ok), emp.y(ok));
emp.smoothingFwhm = fwhm;
h.empirical = emp;

end
