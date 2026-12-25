function v = readFsCurv(file)
% Read a FreeSurfer per-vertex curvature-format file (curv, sulc, thickness)
%
% Syntax:
%   v = readFsCurv(file)
%
% Description:
%   Reads FreeSurfer's binary per-vertex value files (?h.curv, ?h.sulc,
%   ?h.thickness, ?h.area...). Handles the current format (magic
%   0xFFFFFF, big-endian int32 counts, float32 values) and the old one
%   (3-byte counts, int16 values / 100).
%
% Inputs:
%   file                  - Char/string. Path to the file.
%
% Outputs:
%   v                     - nVertices x 1 double.
%
% Examples:
%{
    subj = loadNYUSubject("sub-wlsubj001");
    c = readFsCurv(fullfile(subj.surfDir, 'lh.curv'));
    histogram(c)
%}

arguments
    file {mustBeFile}
end

fid = fopen(file, 'r', 'ieee-be');
cleaner = onCleanup(@() fclose(fid));
magic = fread(fid, 3, 'uchar');
if all(magic == 255)
    nV = fread(fid, 1, 'int32');
    fread(fid, 1, 'int32');           % faces
    nPer = fread(fid, 1, 'int32');
    if nPer ~= 1
        error('readFsCurv:format', '%s has %d values per vertex', file, nPer);
    end
    v = fread(fid, nV, 'float32');
else
    nV = magic(1) * 65536 + magic(2) * 256 + magic(3);
    fread(fid, 3, 'uchar');           % faces
    v = fread(fid, nV, 'int16') / 100;
end
if numel(v) ~= nV
    error('readFsCurv:short', '%s: expected %d values, read %d', file, ...
        nV, numel(v));
end

end
