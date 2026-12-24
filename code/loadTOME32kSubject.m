function subj = loadTOME32kSubject(subject, options)
% Load a TOME subject's pRF maps on the 32k fs_LR mesh they were fitted on
%
% Syntax:
%   subj = loadTOME32kSubject(subject)
%   subj = loadTOME32kSubject(subject, dataRoot=root)
%
% Description:
%   The TOME pRF maps were fitted by the forwardmodel gear on HCP CIFTI
%   grayordinates (32k fs_LR mesh, 2 mm FWHM surface smoothing) and only
%   then interpolated to the native FreeSurfer surface that
%   loadRetinoSubject reads (HANDOFF "Provenance of the TOME pRF maps").
%   This function reads the maps on the 32k mesh itself, with the
%   subject's own 32k surfaces in native (T1w) space, as Benson et al.
%   2021 did for the HCP data, and returns the same struct as
%   loadRetinoSubject.
%
%   Files under dataRoot/retinotopicMaps/<subject>/ (downloaded from
%   Flywheel, see flywheel_32k_manifest.json):
%     <subject>_maps_cifti.zip     forwardmodel fits: cartX, cartY,
%                                  eccen, sigma, R2 (*.dtseries.nii)
%     <subject>_cifti_maps.zip     bayesprf inferred angle, eccen,
%                                  sigma, varea
%     surf32k/<subject>.{L,R}.{white,pial}.32k_fs_LR.surf.gii  (T1w)
%     surf32k/MNI_<subject>.{L,R}.sphere.32k_fs_LR.surf.gii
%
%   Conventions (checked against the data): cartX is + right and cartY
%   + up; the CIFTI angle map uses another convention and is not used:
%   angle = atan2d(cartX, cartY), neuropythy's convention (0 = upper
%   vertical meridian, +90 = right horizontal). The inferred angle is
%   unsigned (0-180) in both hemispheres and is negated for the right
%   hemisphere. Vertices outside the forwardmodel's visual-area mask
%   have no empirical fit (NaN).
%
% Inputs:
%   subject               - String, e.g. "TOME_3001".
%
% Optional key/value pairs:
%   dataRoot              - TOME_c2cx folder. Default c2cxDataRoot().
%
% Outputs:
%   subj                  - Struct as from loadRetinoSubject (subject,
%                           hemi(1:2) with name, faces, midgray,
%                           vertexArea, inferred, empirical), plus
%                           dataset ("tome32k") and in each hemi sphere
%                           (fs_LR sphere coordinates, for flat maps).
%
% Examples:
%{
    subj = loadTOME32kSubject("TOME_3001");
    h = subj.hemi(1);
    v1 = h.inferred.varea == 1 & h.inferred.eccen <= 8;
    fprintf('lh V1 within 8 deg: %.0f mm² on %d vertices\n', ...
        sum(h.vertexArea(v1)), nnz(v1));
%}

arguments
    subject (1,1) string
    options.dataRoot {mustBeTextScalar} = c2cxDataRoot()
end

subjDir = fullfile(options.dataRoot, 'retinotopicMaps', subject);
surfDir = fullfile(subjDir, 'surf32k');
tmpDir = tempname;
mkdir(tmpDir);
cleanup = onCleanup(@() rmdir(tmpDir, 's'));
unzip(fullfile(subjDir, subject + "_maps_cifti.zip"), tmpDir);
unzip(fullfile(subjDir, subject + "_cifti_maps.zip"), tmpDir);

rd = @(name) readCifti(fullfile(tmpDir, name));
emp = struct();
for p = ["cartX", "cartY", "eccen", "sigma", "R2"]
    c = rd(subject + "_" + p + "_map.dtseries.nii");
    emp.(p) = {c.left(:, 1), c.right(:, 1)};
end
inf = struct();
for p = ["angle", "eccen", "sigma", "varea"]
    c = rd(subject + "_inferred_" + p + ".dtseries.nii");
    inf.(p) = {c.left(:, 1), c.right(:, 1)};
end

hemiNames = {'lh', 'rh'};
tags = {'L', 'R'};
for k = 1:2
    sw = readGifti(fullfile(surfDir, sprintf('%s.%s.white.32k_fs_LR.surf.gii', ...
        subject, tags{k})));
    sp = readGifti(fullfile(surfDir, sprintf('%s.%s.pial.32k_fs_LR.surf.gii', ...
        subject, tags{k})));
    ss = readGifti(fullfile(surfDir, sprintf('MNI_%s.%s.sphere.32k_fs_LR.surf.gii', ...
        subject, tags{k})));
    if ~isequal(sw.faces, sp.faces)
        error('loadTOME32kSubject:mesh', '%s %s white and pial differ', ...
            subject, hemiNames{k});
    end
    h = struct();
    h.name = hemiNames{k};
    h.faces = sw.faces;
    h.midgray = (sw.vertices + sp.vertices) / 2;
    h.vertexArea = surfaceVertexArea(h.midgray, h.faces);
    h.sphere = ss.vertices;
    nV = size(h.midgray, 1);

    in = struct();
    in.angle = abs(inf.angle{k});
    if k == 2, in.angle = -in.angle; end
    in.eccen = inf.eccen{k};
    in.sigma = inf.sigma{k};
    in.varea = round(inf.varea{k});
    in.varea(~isfinite(in.varea)) = 0;
    in.x = in.eccen .* sind(in.angle);
    in.y = in.eccen .* cosd(in.angle);
    h.inferred = in;

    e = struct();
    e.x = emp.cartX{k};
    e.y = emp.cartY{k};
    e.eccen = hypot(e.x, e.y);
    e.angle = atan2d(e.x, e.y);
    e.sigma = emp.sigma{k};
    e.r2 = emp.R2{k};
    noFit = ~(e.r2 > 0);
    for p = ["x", "y", "eccen", "angle", "sigma", "r2"]
        e.(p)(noFit) = NaN;
    end
    h.empirical = e;
    for p = ["angle", "eccen", "varea"]
        if numel(in.(p)) ~= nV
            error('loadTOME32kSubject:length', '%s %s inferred %s length', ...
                subject, h.name, p);
        end
    end
    hemi(k) = h; %#ok<AGROW>
end

subj = struct('subject', subject, 'hemi', hemi, 'dataset', "tome32k", ...
    'surfDir', surfDir);

end
