function [vol, M] = readMgz(fileName)
% Read a FreeSurfer .mgz or .mgh file
%
% Syntax:
%   [vol, M] = readMgz(fileName)
%
% Description:
%   Reads a FreeSurfer MGH-format file, gzip-compressed (.mgz) or not
%   (.mgh). Surface overlays (one value per vertex) are stored as a volume
%   of size nVertices x 1 x 1 and are returned here as a column vector.
%   Only the header fields needed here are parsed: dimensions, data type
%   and the vox2ras matrix. Data are returned as double.
%
%   The format is documented with FreeSurfer's load_mgh.m: a 284-byte
%   big-endian header (version, width, height, depth, nframes, type, dof,
%   goodRASflag, spacing, direction cosines, centre) followed by the data.
%
% Inputs:
%   fileName              - Char or string. Path to the .mgz or .mgh file.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   vol                   - Double array. width x height x depth x frames,
%                           squeezed so that a surface overlay is a column
%                           vector (nVertices x 1).
%   M                     - 4x4 double. vox2ras matrix (0-based voxels);
%                           empty if the header has no RAS information.
%
% Examples:
%{
    f = fullfile(c2cxDataRoot, 'retinotopicMaps', 'TOME_3001', ...
        'empiricalPRF', 'L_TOME_3001_eccen_map.mgz');
    ecc = readMgz(f);
    fprintf('%d vertices, median eccentricity %.2f\n', ...
        numel(ecc), median(ecc, 'omitnan'));
%}

arguments
    fileName {mustBeTextScalar, mustBeFile}
end

fileName = char(fileName);
[~, ~, ext] = fileparts(fileName);
if strcmpi(ext, '.mgz')
    raw = gunzipToBytes(fileName);
else
    fid = fopen(fileName, 'r', 'ieee-be');
    raw = fread(fid, Inf, '*uint8');
    fclose(fid);
end

% Header (big-endian)
hdr = @(offset, n, type) swapFromBigEndian(raw(offset+1:offset+n*sizeOf(type)), type);
dims = double(hdr(4, 4, 'int32'))';        % width height depth nframes
type = hdr(20, 1, 'int32');
goodRAS = hdr(28, 1, 'int16');
M = [];
if goodRAS > 0
    spacing = double(hdr(30, 3, 'single'));
    dirCos = reshape(double(hdr(42, 9, 'single')), 3, 3);
    centre = double(hdr(78, 3, 'single'));
    Mdc = dirCos .* spacing(:)';
    Pcrs = dims(1:3)'/2;
    M = [Mdc, centre(:) - Mdc*Pcrs; 0 0 0 1];
end

switch type
    case 0, dataType = 'uint8';
    case 1, dataType = 'int32';
    case 3, dataType = 'single';
    case 4, dataType = 'int16';
    otherwise
        error('readMgz:type', 'Unsupported MGH data type %d in %s', ...
            type, fileName);
end
nVals = prod(dims);
vol = double(swapFromBigEndian(raw(284+1:284+nVals*sizeOf(dataType)), dataType));
vol = reshape(vol, dims);
vol = squeeze(vol);
if isrow(vol), vol = vol(:); end

end

function bytes = gunzipToBytes(fileName)
% Decompress a gzip file into a temporary folder, read it, delete it.
% MATLAB's gunzip only decompresses files ending in .gz, so the .mgz is
% first copied to a temporary .gz name.
tmpDir = tempname;
mkdir(tmpDir);
cleanup = onCleanup(@() rmdir(tmpDir, 's'));
gzName = fullfile(tmpDir, 'data.mgh.gz');
copyfile(fileName, gzName);
out = gunzip(gzName, tmpDir);
fid = fopen(out{1}, 'r');
bytes = fread(fid, Inf, '*uint8');
fclose(fid);
end

function n = sizeOf(type)
switch type
    case {'uint8', 'int8'}, n = 1;
    case 'int16', n = 2;
    case {'int32', 'single'}, n = 4;
end
end

function v = swapFromBigEndian(bytes, type)
v = typecast(bytes(:), type);
[~, ~, endian] = computer;
if endian == 'L'
    v = swapbytes(v);
end
end
