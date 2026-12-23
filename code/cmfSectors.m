function out = cmfSectors(sel, eccEdges, angleEdges)
% Areal cortical magnification in eccentricity x polar-angle sectors
%
% Syntax:
%   out = cmfSectors(sel, eccEdges, angleEdges)
%
% Description:
%   Divides the visual field into sectors bounded by eccentricity edges
%   and polar-angle edges, sums the surface area of the vertices whose
%   pRF centre falls in each sector, and divides by the sector's visual
%   field area. This is Benson's "spotlight" idea applied to fixed
%   regions rather than a moving disk.
%
%   Polar angle is measured from the upper vertical meridian, folded over
%   the two hemifields (angleFromUVM in retinoVertexSelection): 0 = UVM,
%   90 = horizontal meridian, 180 = LVM. A sector from a1 to a2 therefore
%   covers that angle range in both hemifields, and its visual-field
%   area is
%       2 * (a2 - a1)/360 * pi * (e2^2 - e1^2)   deg².
%   This assumes both hemispheres were pooled in sel.
%
% Inputs:
%   sel                   - Struct from retinoVertexSelection (both
%                           hemispheres).
%   eccEdges              - Vector of eccentricity edges (deg).
%   angleEdges            - Vector of polar-angle edges (deg, 0..180).
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   out                   - Struct with nEcc x nAngle matrices:
%                           cmf (mm²/deg²), surfaceArea (mm²),
%                           fieldArea (deg²), nVertices; and vectors
%                           eccCentre, angleCentre.
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    sel = retinoVertexSelection(subj, 1, mapSource="inferred", eccMax=8);
    out = cmfSectors(sel, [1 8], 0:45:180);
    disp(out.cmf)   % UVM-ish, upper oblique, lower oblique, LVM-ish
%}

arguments
    sel (1,1) struct
    eccEdges (1,:) double {mustBeNonnegative}
    angleEdges (1,:) double {mustBeNonnegative, mustBeLessThanOrEqual(angleEdges, 180)}
end

nE = numel(eccEdges) - 1;
nA = numel(angleEdges) - 1;
ie = discretize(sel.eccen, eccEdges);
ia = discretize(sel.angleFromUVM, angleEdges);
ok = ~isnan(ie) & ~isnan(ia);
surfaceArea = accumarray([ie(ok) ia(ok)], sel.area(ok), [nE nA]);
nVertices = accumarray([ie(ok) ia(ok)], 1, [nE nA]);
ringArea = pi * diff(eccEdges(:).^2);                 % nE x 1
fieldArea = ringArea * (2 * diff(angleEdges) / 360);  % nE x nA

out.cmf = surfaceArea ./ fieldArea;
out.surfaceArea = surfaceArea;
out.fieldArea = fieldArea;
out.nVertices = nVertices;
out.eccCentre = (eccEdges(1:end-1) + eccEdges(2:end)) / 2;
out.angleCentre = (angleEdges(1:end-1) + angleEdges(2:end)) / 2;

end
