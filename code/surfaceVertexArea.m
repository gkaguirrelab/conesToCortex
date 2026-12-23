function area = surfaceVertexArea(vertices, faces)
% Surface area assigned to each vertex of a triangle mesh
%
% Syntax:
%   area = surfaceVertexArea(vertices, faces)
%
% Description:
%   Each triangle's area is split equally among its three vertices, so
%   that sum(area) equals the area of the mesh. This is how neuropythy
%   computes vertex surface areas (e.g. 'midgray_surface_area'), which
%   Benson's cortical magnification methods sum over vertices.
%
% Inputs:
%   vertices              - nVertices x 3 double. Coordinates (mm).
%   faces                 - nFaces x 3 double. 1-based vertex indices.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   area                  - nVertices x 1 double. Area per vertex (mm²).
%
% Examples:
%{
    % A unit square made of two triangles: each corner gets its share
    v = [0 0 0; 1 0 0; 1 1 0; 0 1 0];
    f = [1 2 3; 1 3 4];
    a = surfaceVertexArea(v, f);
    assert(abs(sum(a) - 1) < 1e-12)
%}

arguments
    vertices (:,3) double
    faces (:,3) double {mustBeInteger, mustBePositive}
end

e1 = vertices(faces(:,2),:) - vertices(faces(:,1),:);
e2 = vertices(faces(:,3),:) - vertices(faces(:,1),:);
faceArea = 0.5 * vecnorm(cross(e1, e2, 2), 2, 2);
area = accumarray(faces(:), repmat(faceArea/3, 3, 1), [size(vertices,1) 1]);

end
