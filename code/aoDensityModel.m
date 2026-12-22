function density = aoDensityModel(eccDeg, angleDeg, p)
% Parametric model of cone density over eccentricity and polar angle
%
% Syntax:
%   density = aoDensityModel(eccDeg, angleDeg, p)
%
% Description:
%   Cone density is the product of an eccentricity function and a
%   polar-angle modulation:
%
%     D(e,θ) = [a1·exp(−e/τ1) + a2·exp(−e/τ2)] · (1 + m(e,θ))
%
%     m(e,θ) = A1(e)·cos θ + A2(e)·sin θ + A3(e)·cos 2θ + A4(e)·cos 4θ
%
%     Ak(e)  = αk + βk·log10(e)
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
%   Beyond about 2.5° the montages cover only the four principal
%   meridians, so there the cos 4θ term cannot be separated from the
%   overall level and oblique predictions are extrapolation.
%
% Inputs:
%   eccDeg                - Numeric array. Eccentricity (deg).
%   angleDeg              - Numeric array, same size as eccDeg. Polar
%                           angle (deg).
%   p                     - 1x12 vector of parameters:
%                             1  a1   amplitude of first exponential
%                                     (cones/deg²)
%                             2  τ1   space constant of first
%                                     exponential (deg)
%                             3  a2   amplitude of second exponential
%                             4  τ2   space constant of second
%                                     exponential (deg)
%                             5  α1   cos θ amplitude at 1°
%                             6  α2   sin θ amplitude at 1°
%                             7  α3   cos 2θ amplitude at 1°
%                             8  α4   cos 4θ amplitude at 1°
%                             9  β1   cos θ change per log10 unit
%                            10  β2   sin θ change per log10 unit
%                            11  β3   cos 2θ change per log10 unit
%                            12  β4   cos 4θ change per log10 unit
%
% Outputs:
%   density               - Numeric array, same size as eccDeg. Cone
%                           density (cones/deg²).
%
% Examples:
%{
    p = [10400 0.6 2200 6  0.02 0.01 0.07 0.04  0.04 0.03 -0.02 0.1];
    [e, t] = meshgrid(logspace(log10(0.2), log10(7), 50), 0:5:355);
    D = aoDensityModel(e, t, p);
    semilogx(e(1,:), D(1,:), e(19,:), D(19,:));
    legend('nasal', 'superior');
%}

arguments
    eccDeg double
    angleDeg double {mustBeEqualSize(eccDeg, angleDeg)}
    p (1,12) double
end

base = p(1) .* exp(-eccDeg ./ p(2)) + p(3) .* exp(-eccDeg ./ p(4));
L = log10(eccDeg);
m = (p(5) + p(9)  .* L) .* cosd(angleDeg) + ...
    (p(6) + p(10) .* L) .* sind(angleDeg) + ...
    (p(7) + p(11) .* L) .* cosd(2 .* angleDeg) + ...
    (p(8) + p(12) .* L) .* cosd(4 .* angleDeg);
density = base .* (1 + m);

end

function mustBeEqualSize(a, b)
if ~isequal(size(a), size(b))
    error('aoDensityModel:sizeMismatch', ...
        'eccDeg and angleDeg must be the same size.');
end
end
