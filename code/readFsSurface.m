function [vertices, faces] = readFsSurface(fileName)
% Read a FreeSurfer triangle surface (lh.white, rh.pial, ...)
%
% Syntax:
%   [vertices, faces] = readFsSurface(fileName)
%
% Description:
%   Reads a FreeSurfer binary triangle surface file (magic number
%   16777214). The format is documented with FreeSurfer's read_surf.m:
%   a 3-byte magic number, two newline-terminated comment lines, the
%   vertex and face counts (int32), vertex coordinates (float32, x y z per
%   vertex) and faces (int32, three 0-based vertex indices per face), all
%   big-endian.
%
% Inputs:
%   fileName              - Char or string. Path to the surface file.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   vertices              - nVertices x 3 double. Coordinates in mm
%                           (FreeSurfer surface RAS).
%   faces                 - nFaces x 3 double. 1-based vertex indices.
%
% Examples:
%{
    f = fullfile(c2cxDataRoot, 'retinotopicMaps', 'TOME_3001', 'surf', ...
        'lh.white');
    [v, fc] = readFsSurface(f);
    fprintf('%d vertices, %d faces\n', size(v,1), size(fc,1));
%}

arguments
    fileName {mustBeTextScalar, mustBeFile}
end

fid = fopen(fileName, 'r', 'ieee-be');
cleanup = onCleanup(@() fclose(fid));

magic = fread(fid, 3, 'uint8')' * [65536; 256; 1];
if magic ~= 16777214
    error('readFsSurface:format', ...
        'Not a FreeSurfer triangle surface (magic %d): %s', magic, fileName);
end
fgetl(fid);   % "created by ..." line
fgetl(fid);   % blank line
nVertices = fread(fid, 1, 'int32');
nFaces = fread(fid, 1, 'int32');
vertices = reshape(fread(fid, 3*nVertices, 'float32'), 3, nVertices)';
faces = reshape(fread(fid, 3*nFaces, 'int32'), 3, nFaces)' + 1;

end
