function corr = aoOpticsCorrection(subject)
% Per-subject correction of the AO angular scale for imaging optics
%
% Syntax:
%   corr = aoOpticsCorrection(subject)
%
% Description:
%   The AO density maps are in the imaging system's degrees. For a subject
%   imaged with no extra lens these are the eye's own visual angle at its
%   entrance pupil. A subject imaged through a spectacle lens is not: the
%   lens scales the angle reaching the eye by its spectacle magnification
%   M, so one system degree covers M degrees of the eye's visual angle.
%   loadAOMaps applies the correction returned here: pixels per degree
%   becomes pixelsPerDeg / M (eccentricities shrink by M) and density
%   becomes density / M² (cones per degree² of the eye's visual angle).
%
%   Entries (decided by the user, 2026-12-22):
%     11051_OD - imaged through a -8.5 D spectacle lens (noted in the prior
%                retinaTOMEAnalysis code). M = 0.8813 from gkaModelEye:
%                  sg = createSceneGeometry('sphericalAmetropia', -8.5, ...
%                      'axialLength', 26.05, 'spectacleLens', -8.5);
%                  sg.refraction.cameraToRetina.magnification.spectacle
%                (26.05 mm is the subject's lut axial length; 25.925 mm,
%                used by the prior code, gives the same M to 4 places).
%                The prior code enlarged the map by 1/M and left density
%                unchanged; this correction instead shrinks eccentricity
%                by M and scales density by 1/M², which is consistent.
%
% Inputs:
%   subject               - Char or string. Subject folder name, e.g.
%                           '11051_OD'.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   corr                  - Struct with fields spectacleD (diopters, 0 if
%                           none), magnification (M, 1 if none) and note.
%
% Examples:
%{
    corr = aoOpticsCorrection('11051_OD')
    corr = aoOpticsCorrection('11028_OD')
%}

arguments
    subject {mustBeTextScalar}
end

corr = struct('spectacleD', 0, 'magnification', 1, 'note', "");

switch string(subject)
    case "11051_OD"
        corr.spectacleD = -8.5;
        corr.magnification = 0.8813;
        corr.note = "-8.5 D spectacle lens; M from gkaModelEye " + ...
            "createSceneGeometry (AL 26.05 mm)";
end

end
