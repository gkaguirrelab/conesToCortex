function subj = loadNYUSubject(subject, options)
% Load one NYU Retinotopy Dataset subject in the form of loadRetinoSubject
%
% Syntax:
%   subj = loadNYUSubject(subject)
%   subj = loadNYUSubject(subject, dataRoot=root)
%
% Description:
%   Reads one subject of the public NYU Retinotopy Dataset (Himmelberg et
%   al. 2021, NeuroImage; OpenNeuro ds003787; 3T, bar stimuli of 12.4 deg
%   radius) and returns the same struct as loadRetinoSubject, so that the
%   cortical magnification code runs on it unchanged. It also returns
%   the hand-drawn V1-hV4 labels.
%
%   Files under dataRoot/derivatives/:
%     freesurfer/<subject>/surf/{lh,rh}.{white,pial,sphere.reg}
%     prfanalyze-vista/<subject>/ses-nyu3t01/{lh,rh}.{x,y,eccen,sigma,
%         vexpl}.mgz        (vistasoft pRF fits on the native surface)
%     bayesian_inference_maps/<subject>/{lh,rh}.inferred_{angle,eccen,
%         sigma,varea}.mgz
%     ROIs/<subject>/{lh,rh}.ROIs_V1-4.mgz   (hand-drawn; 1-4 = V1-hV4)
%
%   Conventions, checked against the data (HANDOFF "NYU dataset"):
%     - vistasoft y is positive downward: neuropythy polar angle is
%       atan2d(x, -y), and the visual-field y used here is -y.
%     - the inferred polar angle is unsigned (0-180) in both hemispheres;
%       it is negated in the right hemisphere (left visual field).
%   Output angles then use neuropythy's convention as in
%   loadRetinoSubject: 0 = upper vertical meridian, +90 = right
%   horizontal, ±180 = lower vertical; x = eccen*sin(angle) (+ = right),
%   y = eccen*cos(angle) (+ = up).
%
% Inputs:
%   subject               - String. e.g. "sub-wlsubj001".
%
% Optional key/value pairs:
%   dataRoot              - Char/string. The dataset folder. Default
%                           nyuDataRoot().
%
% Outputs:
%   subj                  - Struct as from loadRetinoSubject (subject,
%                           hemi(1:2) with name, faces, midgray,
%                           vertexArea, inferred, empirical), plus
%                           dataset ("nyu"), surfDir, and in each hemi
%                           drawn.varea (hand-drawn labels, 0 elsewhere).
%                           empirical.r2 is vistasoft's variance
%                           explained (0-1).
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    h = subj.hemi(1);
    fprintf('lh hand-drawn V1: %.0f mm²\n', ...
        sum(h.vertexArea(h.drawn.varea == 1)));
%}

arguments
    subject (1,1) string
    options.dataRoot {mustBeTextScalar} = nyuDataRoot()
end

d = fullfile(options.dataRoot, 'derivatives');
surfDir = fullfile(d, 'freesurfer', subject, 'surf');
prfDir = fullfile(d, 'prfanalyze-vista', subject, 'ses-nyu3t01');
infDir = fullfile(d, 'bayesian_inference_maps', subject);
roiDir = fullfile(d, 'ROIs', subject);
if ~isfolder(surfDir) || ~isfolder(prfDir)
    error('loadNYUSubject:noSubject', 'No surfaces or pRF maps for %s', ...
        subject);
end

hemiNames = {'lh', 'rh'};
for k = 1:2
    hn = hemiNames{k};
    [white, faces] = readFsSurface(fullfile(surfDir, [hn '.white']));
    [pial, facesP] = readFsSurface(fullfile(surfDir, [hn '.pial']));
    if ~isequal(faces, facesP)
        error('loadNYUSubject:mesh', '%s %s white and pial meshes differ', ...
            subject, hn);
    end
    mid = (white + pial) / 2;
    nV = size(mid, 1);

    h = struct();
    h.name = hn;
    h.faces = faces;
    h.midgray = mid;
    h.vertexArea = surfaceVertexArea(mid, faces);

    inf = struct();
    for p = ["angle", "eccen", "sigma", "varea"]
        f = fullfile(infDir, hn + ".inferred_" + p + ".mgz");
        inf.(p) = readMgz(f);
        checkLength(inf.(p), nV, f);
    end
    inf.varea = round(inf.varea);
    if hn == "rh"
        inf.angle = -abs(inf.angle);
    else
        inf.angle = abs(inf.angle);
    end
    [inf.x, inf.y] = angleToXY(inf.angle, inf.eccen);
    h.inferred = inf;

    rd = @(p) readMgz(fullfile(prfDir, hn + "." + p + ".mgz"));
    x = rd("x");
    y = -rd("y");
    emp = struct();
    emp.eccen = hypot(x, y);
    emp.angle = atan2d(x, y);
    emp.sigma = rd("sigma");
    emp.r2 = rd("vexpl");
    emp.x = x;
    emp.y = y;
    for p = ["eccen", "angle", "sigma", "r2"]
        checkLength(emp.(p), nV, prfDir);
    end
    % No fit: zero variance explained and a pRF at the origin
    noFit = ~(emp.r2 > 0) & emp.eccen == 0;
    for p = ["eccen", "angle", "sigma", "r2", "x", "y"]
        emp.(p)(noFit) = NaN;
    end
    h.empirical = emp;

    f = fullfile(roiDir, hn + ".ROIs_V1-4.mgz");
    h.drawn.varea = round(readMgz(f));
    checkLength(h.drawn.varea, nV, f);

    hemi(k) = h; %#ok<AGROW>
end

subj = struct('subject', subject, 'hemi', hemi, 'dataset', "nyu", ...
    'surfDir', surfDir);

end

function [x, y] = angleToXY(angle, eccen)
x = eccen .* sind(angle);
y = eccen .* cosd(angle);
end

function checkLength(v, n, f)
if numel(v) ~= n
    error('loadNYUSubject:length', ...
        '%s has %d values; the surface has %d vertices', f, numel(v), n);
end
end
