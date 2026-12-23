function cmf = cmfMovingRing(eccen, area, eccQuery, options)
% Areal cortical magnification by Benson's moving-ring method
%
% Syntax:
%   cmf = cmfMovingRing(eccen, area, eccQuery)
%   cmf = cmfMovingRing(eccen, area, eccQuery, fractionNear=0.1)
%
% Description:
%   Implements the "moving eccentricity ring" of Benson's cortical
%   magnification tutorial (noahbenson/cortical-magnification-tutorial).
%   For each query eccentricity r, the fraction fractionNear of all
%   vertices whose pRF eccentricity is closest to r is found. Their
%   eccentricities span a ring from eMin to eMax; the cortical
%   magnification is the summed surface area of those vertices divided by
%   the visual-field area of the ring:
%
%       cmf(r) = sum(area) / (fieldFraction * pi * (eMax^2 - eMin^2))
%
%   fieldFraction is the part of the full ring the vertices represent:
%   0.5 for one hemisphere (the tutorial's pi/2 factor), 1 when both
%   hemispheres are pooled. Units: mm² of cortex per deg² of visual field.
%
% Inputs:
%   eccen                 - Vector. pRF eccentricity of each vertex (deg).
%   area                  - Vector. Surface area of each vertex (mm²).
%   eccQuery              - Vector. Eccentricities at which to evaluate.
%
% Optional key/value pairs:
%   fractionNear          - Scalar in (0,1]. Fraction of the vertices
%                           pooled at each query. Default 0.1 (the value
%                           used in the tutorial's figure).
%   fieldFraction         - Scalar. 1 (both hemifields, default) or 0.5.
%
% Outputs:
%   cmf                   - Struct with vectors the size of eccQuery:
%                           value (mm²/deg²), eMin, eMax (ring limits),
%                           and eCentre (area-weighted mean eccentricity
%                           of the pooled vertices).
%
% Examples:
%{
    % A cortex built to follow Horton & Hoyt: recover their function
    rng(1); e = sort(rand(2e5,1)*10);
    a = (17.3./(0.75+e)).^2 .* (pi*2*e) * (10/numel(e));
    cmf = cmfMovingRing(e, a, [1 2 4 8]);
    disp([cmf.value; (17.3./(0.75+[1 2 4 8])).^2])
%}

arguments
    eccen (:,1) double
    area (:,1) double
    eccQuery (1,:) double
    options.fractionNear (1,1) double {mustBePositive, mustBeLessThanOrEqual(options.fractionNear, 1)} = 0.1
    options.fieldFraction (1,1) double {mustBePositive} = 1
end

ok = isfinite(eccen) & isfinite(area);
eccen = eccen(ok);
area = area(ok);
[eccen, order] = sort(eccen);
area = area(order);
n = numel(eccen);
nNear = max(2, ceil(n * options.fractionNear));

value = nan(size(eccQuery));
eMin = value;
eMax = value;
eCentre = value;
cumArea = [0; cumsum(area)];
cumAE = [0; cumsum(area .* eccen)];
for q = 1:numel(eccQuery)
    if n < 2, break; end
    % The nNear values closest to r in a sorted vector form a contiguous
    % window; slide the window start to minimise the largest distance.
    r = eccQuery(q);
    i0 = find(eccen >= r, 1);
    if isempty(i0), i0 = n + 1; end
    lo = max(1, i0 - nNear);
    hi = min(n - nNear + 1, i0);
    starts = lo:hi;
    worst = max(abs(eccen(starts) - r), abs(eccen(starts + nNear - 1) - r));
    [~, b] = min(worst);
    s = starts(b);
    e = s + nNear - 1;
    eMin(q) = eccen(s);
    eMax(q) = eccen(e);
    a = cumArea(e+1) - cumArea(s);
    value(q) = a / (options.fieldFraction * pi * (eMax(q)^2 - eMin(q)^2));
    eCentre(q) = (cumAE(e+1) - cumAE(s)) / a;
end

cmf = struct('value', value, 'eMin', eMin, 'eMax', eMax, 'eCentre', eCentre);

end
