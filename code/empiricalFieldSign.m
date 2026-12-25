function [fs, info] = empiricalFieldSign(h, region, options)
% Smoothed visual field sign of the empirical pRF map on the cortical mesh
%
% Syntax:
%   fs = empiricalFieldSign(h, region)
%   [fs, info] = empiricalFieldSign(h, region, fwhm=5, r2Min=0.1)
%
% Description:
%   1. Each face of the region whose three vertices have pRF fits with
%      R² >= r2Min gets the sign of its signed area in the visual field
%      (pRF x, y), weighted by its smallest R².
%   2. Each vertex takes the weighted sum of its faces' signs and
%      weights; both are smoothed by repeated averaging over mesh
%      neighbours (self included) within the region, with the number of
%      steps that gives a Gaussian of FWHM fwhm mm; the field sign is
%      their ratio, -1 to 1.
%   With neuropythy's pRF x and y (y up), V1 and V3 have negative and V2
%   positive field sign in both hemispheres (mirror vs non-mirror
%   images; the sign depends on the face orientation of the mesh).
%
% Inputs:
%   h                     - Hemisphere struct from loadRetinoSubject or
%                           loadNYUSubject (faces, midgray, empirical with
%                           x, y, r2).
%   region                - nVertices x 1 logical. Faces with all three
%                           vertices in it are used.
%
% Optional key/value pairs:
%   fwhm                  - Smoothing FWHM (mm). Default 5.
%   r2Min                 - Minimum variance explained. Default 0.1.
%
% Outputs:
%   fs                    - nVertices x 1 field sign (NaN outside the
%                           region or without data after smoothing).
%   info                  - Struct: F (region faces), E (unique region
%                           edges), edgeLength (mean, mm), nSteps.
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    h = subj.hemi(1);
    fs = empiricalFieldSign(h, h.inferred.eccen <= 12);
    fprintf('median field sign in drawn V1 %.2f, V2 %.2f\n', ...
        median(fs(h.drawn.varea == 1), 'omitnan'), ...
        median(fs(h.drawn.varea == 2), 'omitnan'));
%}

arguments
    h (1,1) struct
    region (:,1) logical
    options.fwhm (1,1) double {mustBeNonnegative} = 5
    options.r2Min (1,1) double = 0.1
end

emp = h.empirical;
nV = numel(region);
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

info = struct('F', F, 'E', E, 'edgeLength', edgeLength, 'nSteps', nSteps);

end
