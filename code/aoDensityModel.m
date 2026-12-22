function [density, components] = aoDensityModel(eccDeg, angleDeg, p, options)
% Parametric model of cone density over eccentricity and polar angle
%
% Syntax:
%   density = aoDensityModel(eccDeg, angleDeg, p)
%   [density, components] = aoDensityModel(..., obliqueTaperDeg = [2.2 3.2])
%   density = aoDensityModel(..., peripheryTaperDeg = [7 14])
%   density = aoDensityModel(..., centralTaperDeg = [0 0.2])
%
% Description:
%   Cone density is the product of an eccentricity function and a
%   polar-angle modulation:
%
%     D(e,θ) = [a1·exp(−e/τ1) + a2·(1 + e/e0)^(−k)] · (1 + m(e,θ))
%
%     m(e,θ) = A1(e)·cos θ + A2(e)·sin θ + A3(e)·cos 2θ
%              + A4(e)·[w(e)·cos 4θ + 1 − w(e)]
%
%     Ak(e)  = αk + βk·log10(e)
%
%   The eccentricity function is an exponential (the steep fall near
%   the fovea) plus a power-law term whose log-log slope levels off at
%   −k in the periphery. (Decided by the user 2026-12-22: it replaced a
%   double exponential, whose slope −e/τ2 steepens without limit and fell
%   to a third of Curcio et al. 1990 by 20°; the new form also fits the
%   data at 4–7° better.)
%
%   The four Fourier components have fixed phase on the anatomical axes:
%     cos θ   nasal (+) vs temporal (−)
%     sin θ   superior (+) vs inferior (−)
%     cos 2θ  horizontal meridian (+) vs vertical meridian (−)
%     cos 4θ  principal meridians (+) vs obliques (−)
%   Each amplitude varies linearly with log10 eccentricity, so αk is the
%   amplitude at 1°.
%
%   Polar angle follows the grid convention: 0° = nasal, 90° = superior,
%   180° = temporal, 270° = inferior (left eyes already mirrored to
%   pseudo right eyes).
%
%   Oblique taper w(e): beyond about 2.5° the montages cover only the
%   four principal meridians, so the dip between meridians that cos 4θ
%   describes has no data there. w(e) is 1 inside obliqueTaperDeg(1),
%   falls smoothly (raised cosine in eccentricity) to 0 at
%   obliqueTaperDeg(2), and is 0 beyond. Since cos 4θ = 1 on every
%   principal meridian, the term equals A4(e) there whatever w is: the
%   meridian values are unchanged, and between meridians the variation
%   is damped to what the lower harmonics give. (Decided by the user
%   2026-12-22: damp the variation between the cardinal meridians where
%   only meridian data exist.) The default range is where oblique data
%   end across subjects: oblique cells (≥22.5° from a meridian) fall
%   from 578 at 2.0° to 57 at 2.9°.
%
%   Periphery: beyond the data (7°) there is no information about polar
%   angle at all. Two rules apply there (decided by the user
%   2026-12-22: damp polar variation in the far periphery):
%     - The amplitudes stop changing: Ak is evaluated at
%       min(e, peripheryTaperDeg(1)), so their log-linear trends are not
%       extrapolated.
%     - The variation around the angular mean of m(e,θ) is multiplied by
%       a raised-cosine taper v(e), 1 at peripheryTaperDeg(1) and 0 at
%       peripheryTaperDeg(2), so density becomes independent of angle.
%       The angular mean itself (A4·(1 − w), the flattened cos 4θ term)
%       is kept, so the angle-averaged density is not changed.
%   Inside peripheryTaperDeg(1) the model is unchanged.
%
%   Centre: density at the fovea (e = 0) is one value, so every
%   direction must reach the same density there (stated by the user
%   2026-12-22). The whole modulation m(e,θ) is multiplied by a taper
%   u(e) that rises (raised cosine) from 0 at centralTaperDeg(1) to 1 at
%   centralTaperDeg(2), and the amplitudes are evaluated at
%   max(e, centralTaperDeg(2)) so log10(e) never diverges. At e = 0,
%   D = a1 + a2 in every direction. The default range ends at 0.2°, the
%   inner edge of the fitted data, so the model is unchanged where it is
%   fitted; inside 0.2° there are no usable data (the cone mosaic is not
%   resolved there) and the shape of the taper is an assumption.
%
% Inputs:
%   eccDeg                - Numeric array. Eccentricity (deg).
%   angleDeg              - Numeric array, same size as eccDeg. Polar
%                           angle (deg).
%   p                     - 1x13 vector of parameters:
%                             1  a1   amplitude of the exponential
%                                     (cones/deg²)
%                             2  τ1   space constant of the exponential
%                                     (deg)
%                             3  a2   amplitude of the power-law term
%                                     (cones/deg² at e = 0)
%                             4  e0   scale of the power-law term (deg)
%                             5  k    power-law exponent
%                             6  α1   cos θ amplitude at 1°
%                             7  α2   sin θ amplitude at 1°
%                             8  α3   cos 2θ amplitude at 1°
%                             9  α4   cos 4θ amplitude at 1°
%                            10  β1   cos θ change per log10 unit
%                            11  β2   sin θ change per log10 unit
%                            12  β3   cos 2θ change per log10 unit
%                            13  β4   cos 4θ change per log10 unit
%
% Optional key/value pairs:
%   obliqueTaperDeg       - 1x2 vector. Eccentricities (deg) where the
%                           oblique taper w(e) starts and reaches 0. Use
%                           [Inf Inf] for no taper.
%   peripheryTaperDeg     - 1x2 vector. Eccentricities (deg) where the
%                           periphery taper v(e) starts and reaches 0;
%                           the first also caps the amplitude trends.
%                           Use [Inf Inf] for neither.
%   centralTaperDeg       - 1x2 vector. Eccentricities (deg) where the
%                           central taper u(e) is 0 and where it reaches
%                           1; the second also floors the amplitudes'
%                           eccentricity. Use [Inf Inf] for neither.
%
% Outputs:
%   density               - Numeric array, same size as eccDeg. Cone
%                           density (cones/deg²).
%   components            - 1x4 cell of arrays, same size as eccDeg: the
%                           four terms of m(e,θ) (cos θ, sin θ, cos 2θ,
%                           tapered cos 4θ), each including u(e).
%
% Examples:
%{
    p = [8000 0.4 7000 0.5 0.8  0.02 0.01 0.07 0.04  0.04 0.01 -0.03 0.09];
    [e, t] = meshgrid(logspace(log10(0.2), log10(7), 50), 0:5:355);
    D = aoDensityModel(e, t, p);
    semilogx(e(1,:), D(1,:), e(19,:), D(19,:));
    legend('nasal', 'superior');
%}

arguments
    eccDeg double
    angleDeg double {mustBeEqualSize(eccDeg, angleDeg)}
    p (1,13) double
    options.obliqueTaperDeg (1,2) double = [2.2 3.2]
    options.peripheryTaperDeg (1,2) double = [7 14]
    options.centralTaperDeg (1,2) double = [0 0.2]
end

base = p(1) .* exp(-eccDeg ./ p(2)) + p(3) .* (1 + eccDeg ./ p(4)) .^ (-p(5));
alpha = p(6:9);
beta = p(10:13);
eAmp = min(eccDeg, options.peripheryTaperDeg(1));
if isinf(options.centralTaperDeg(1))
    u = ones(size(eccDeg));
else
    eAmp = max(eAmp, options.centralTaperDeg(2));
    u = 1 - raisedCosineTaper(eccDeg, options.centralTaperDeg);
end
L = log10(eAmp);
w = raisedCosineTaper(eccDeg, options.obliqueTaperDeg);
v = raisedCosineTaper(eccDeg, options.peripheryTaperDeg);
A4 = alpha(4) + beta(4) .* L;
components = { ...
    v .* (alpha(1) + beta(1) .* L) .* cosd(angleDeg), ...
    v .* (alpha(2) + beta(2) .* L) .* sind(angleDeg), ...
    v .* (alpha(3) + beta(3) .* L) .* cosd(2 .* angleDeg), ...
    A4 .* (v .* w .* cosd(4 .* angleDeg) + 1 - w)};
components = cellfun(@(c) u .* c, components, 'UniformOutput', false);
m = components{1} + components{2} + components{3} + components{4};
density = base .* (1 + m);

end

function w = raisedCosineTaper(e, range)
% Raised-cosine taper: 1 below range(1), 0 above range(2)
w = ones(size(e));
if isinf(range(1))
    return
end
x = (e - range(1)) ./ (range(2) - range(1));
w(x >= 1) = 0;
mid = x > 0 & x < 1;
w(mid) = 0.5 .* (1 + cos(pi .* x(mid)));
end

function mustBeEqualSize(a, b)
if ~isequal(size(a), size(b))
    error('aoDensityModel:sizeMismatch', ...
        'eccDeg and angleDeg must be the same size.');
end
end
