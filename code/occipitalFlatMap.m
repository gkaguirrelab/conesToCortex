function [X, Y] = occipitalFlatMap(sphere, inferred)
% Flat map of the occipital pole from the registered sphere
%
% Syntax:
%   [X, Y] = occipitalFlatMap(sphere, inferred)
%
% Description:
%   An azimuthal equidistant projection of the FreeSurfer registered
%   sphere (sphere.reg, aligned to fsaverage) about the centre of inferred
%   V1 within 8 deg, rotated so that dorsal V1 (lower visual field) points
%   up. Coordinates are distances on a 100 mm sphere, so they are close
%   to, but not, distances on the cortex. Only the inferred map is used,
%   to place and orient the map; it does not draw any borders.
%
%   Polar angle convention of inferred.angle: neuropythy's (0 = upper
%   vertical meridian, ±90 = horizontal, ±180 = lower vertical).
%
% Inputs:
%   sphere                - nVertices x 3. Registered sphere coordinates.
%   inferred              - Struct with angle, eccen and varea vectors
%                           (nVertices x 1), as hemi.inferred from
%                           loadRetinoSubject or loadNYUSubject.
%
% Outputs:
%   X, Y                  - nVertices x 1 flat coordinates (sphere mm);
%                           V1's centre is at the origin, dorsal V1 up.
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    h = subj.hemi(1);
    sph = readFsSurface(fullfile(subj.surfDir, 'lh.sphere.reg'));
    [X, Y] = occipitalFlatMap(sph, h.inferred);
    v1 = h.drawn.varea == 1;
    plot(X(v1), Y(v1), '.'); axis equal
%}

arguments
    sphere (:,3) double
    inferred (1,1) struct
end

p = sphere ./ vecnorm(sphere, 2, 2);
v1 = inferred.varea == 1 & inferred.eccen <= 8;
c = mean(p(v1, :), 1);
c = c / norm(c);
% Rotation taking c to +z
z = [0 0 1];
ax = cross(c, z);
s = norm(ax);
if s > 1e-12
    ax = ax / s;
    ang = atan2(s, dot(c, z));
    K = [0 -ax(3) ax(2); ax(3) 0 -ax(1); -ax(2) ax(1) 0];
    R = eye(3) + sin(ang) * K + (1 - cos(ang)) * K^2;
    p = p * R';
end
theta = acos(max(-1, min(1, p(:,3))));
phi = atan2(p(:,2), p(:,1));
r = 100 * theta;
X = r .* cos(phi);
Y = r .* sin(phi);
% Dorsal V1 (lower field) up
d = v1 & abs(inferred.angle) >= 135;
u = v1 & abs(inferred.angle) <= 45;
dv = [mean(X(d)) - mean(X(u)), mean(Y(d)) - mean(Y(u))];
rot = pi/2 - atan2(dv(2), dv(1));
XY = [X Y] * [cos(rot) sin(rot); -sin(rot) cos(rot)];
X = XY(:,1);
Y = XY(:,2);

end
