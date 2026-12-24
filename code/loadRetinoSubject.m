function subj = loadRetinoSubject(subject, options)
% Load one subject's cortical surfaces and retinotopic maps
%
% Syntax:
%   subj = loadRetinoSubject(subject)
%   subj = loadRetinoSubject(subject, dataRoot=root)
%
% Description:
%   Reads, for both hemispheres of one TOME subject, everything needed to
%   compute cortical magnification with Benson's methods:
%
%     - the native FreeSurfer white and pial surfaces (from the subject's
%       hcp-struct analysis), averaged into a midgray surface, and the
%       surface area of each midgray vertex (mm²);
%     - the Bayesian-inferred retinotopic maps of the bayesprf gear
%       (Benson & Winawer 2018; "benson17" prior): polar angle,
%       eccentricity, pRF size and visual-area label;
%     - the empirical pRF fits that were the gear's input (forwardmodel
%       "prfTimeShift" analysis): polar angle, eccentricity, pRF size and
%       variance explained (R²).
%
%   Files are read from <dataRoot>/retinotopicMaps/<subject>/:
%     surf/{lh,rh}.{white,pial}
%     <subject>_inferred_surface.zip   ({lh,rh}.<subject>_inferred_*.mgz)
%     empiricalPRF/{L,R}_<subject>_{angle,eccen,sigma,R2}_map.mgz
%
%   Visual-field conventions. Both map types use neuropythy's polar angle:
%   0° = upper vertical meridian, +90° = right horizontal meridian, ±180°
%   = lower vertical meridian, -90° = left horizontal meridian (degrees
%   clockwise from upward). This function adds visual-field coordinates
%   x (deg, + = right) and y (deg, + = up):
%       x = eccen * sin(angle),  y = eccen * cos(angle).
%   The left hemisphere maps the right visual field and vice versa.
%
%   Visual-area labels (benson17 / neuropythy numbering): 1 V1, 2 V2,
%   3 V3, 4 hV4, 5 VO1, 6 VO2, 7 LO1, 8 LO2, 9 TO1, 10 TO2, 11 V3b,
%   12 V3a; 0 = outside the template.
%
% Inputs:
%   subject               - String. TOME subject ID, e.g. "TOME_3001".
%
% Optional key/value pairs:
%   dataRoot              - Char/string. TOME_c2cx folder. Default from
%                           c2cxDataRoot().
%
% Outputs:
%   subj                  - Struct with fields:
%       subject             subject ID
%       hemi(1:2)           struct array, (1) = lh, (2) = rh, each with:
%         name                'lh' or 'rh'
%         faces               nFaces x 3 (1-based)
%         midgray             nVertices x 3, midgray coordinates (mm)
%         vertexArea          nVertices x 1, midgray area per vertex (mm²)
%         inferred            struct: angle, eccen, sigma, varea, x, y
%         empirical           struct: angle, eccen, sigma, r2, x, y
%                             (NaN where no fit was made)
%       dataset             "tome"
%       surfDir             folder of the FreeSurfer surfaces
%
% Examples:
%{
    subj = loadRetinoSubject("TOME_3001");
    h = subj.hemi(1);
    v1 = h.inferred.varea == 1 & h.inferred.eccen <= 8;
    fprintf('lh V1 within 8 deg: %.0f mm²\n', sum(h.vertexArea(v1)));
%}

arguments
    subject (1,1) string
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

subjDir = fullfile(options.dataRoot, 'retinotopicMaps', subject);
if ~isfolder(subjDir)
    error('loadRetinoSubject:noSubject', 'No folder %s', subjDir);
end

% Unpack the inferred surface maps to a temporary folder
tmpDir = tempname;
mkdir(tmpDir);
cleanup = onCleanup(@() rmdir(tmpDir, 's'));
unzip(fullfile(subjDir, subject + "_inferred_surface.zip"), tmpDir);

hemiNames = {'lh', 'rh'};
empTags = {'L', 'R'};
for k = 1:2
    hn = hemiNames{k};
    [white, faces] = readFsSurface(fullfile(subjDir, 'surf', [hn '.white']));
    [pial, facesP] = readFsSurface(fullfile(subjDir, 'surf', [hn '.pial']));
    if ~isequal(faces, facesP)
        error('loadRetinoSubject:mesh', ...
            '%s %s white and pial meshes differ', subject, hn);
    end
    mid = (white + pial) / 2;
    nV = size(mid, 1);

    h = struct();
    h.name = hn;
    h.faces = faces;
    h.midgray = mid;
    h.vertexArea = surfaceVertexArea(mid, faces);

    % Inferred (Bayesian) maps
    inf = struct();
    for p = ["angle", "eccen", "sigma", "varea"]
        f = fullfile(tmpDir, hn + "." + subject + "_inferred_" + p + ".mgz");
        inf.(p) = readMgz(f);
        checkLength(inf.(p), nV, f);
    end
    inf.varea = round(inf.varea);
    [inf.x, inf.y] = angleToXY(inf.angle, inf.eccen);
    h.inferred = inf;

    % Empirical pRF fits
    emp = struct();
    names = struct('angle', 'angle', 'eccen', 'eccen', 'sigma', 'sigma', ...
        'r2', 'R2');
    for p = string(fieldnames(names))'
        f = fullfile(subjDir, 'empiricalPRF', ...
            sprintf('%s_%s_%s_map.mgz', empTags{k}, subject, names.(p)));
        emp.(p) = readMgz(f);
        checkLength(emp.(p), nV, f);
    end
    [emp.x, emp.y] = angleToXY(emp.angle, emp.eccen);
    h.empirical = emp;

    hemi(k) = h; %#ok<AGROW>
end

subj = struct('subject', subject, 'hemi', hemi, 'dataset', "tome", ...
    'surfDir', fullfile(subjDir, 'surf'));

end

function [x, y] = angleToXY(angle, eccen)
% Polar angle in degrees clockwise from upward (0 = UVM, 90 = RHM)
x = eccen .* sind(angle);
y = eccen .* cosd(angle);
end

function checkLength(v, n, f)
if numel(v) ~= n
    error('loadRetinoSubject:length', ...
        '%s has %d values; the surface has %d vertices', f, numel(v), n);
end
end
