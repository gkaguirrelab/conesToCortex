function c = readCifti(fileName)
% Read a CIFTI-2 file and its cortical surface brain models
%
% Syntax:
%   c = readCifti(fileName)
%
% Description:
%   Minimal reader for CIFTI-2 files (NIfTI-2 container with the CIFTI
%   XML in a header extension of code 32), as written by the HCP
%   pipelines and the forwardmodel / bayesprf gears (*.dtseries.nii,
%   *.dscalar.nii). Reads the data matrix and, from the XML, the
%   brain-model mapping of the grayordinate dimension. Returns the
%   left and right cortical surface maps on the full surface mesh
%   (e.g. 32492 vertices of the 32k fs_LR mesh), NaN at vertices not in
%   the file (the medial wall). Subcortical voxels are ignored.
%
%   Data layout (CIFTI-2 standard): dim(6) is the grayordinate (brain
%   model) dimension and dim(5) the series/scalar dimension, stored with
%   the dim(5) index fastest; data are read as [nMaps x nGrayordinates].
%
% Inputs:
%   fileName              - Char or string. Path to the CIFTI file.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   c                     - Struct with fields:
%       data                nMaps x nGrayordinates double
%       left, right         nVerticesL x nMaps and nVerticesR x nMaps,
%                           NaN off the cortex models
%       models              struct array: structure, offset, count,
%                           nVertices, vertices (0-based)
%
% Examples:
%{
    z = fullfile(tempdir, 'cifti');
    unzip(fullfile(c2cxDataRoot, 'retinotopicMaps', 'TOME_3001', ...
        'TOME_3001_maps_cifti.zip'), z);
    c = readCifti(fullfile(z, 'TOME_3001_eccen_map.dtseries.nii'));
    size(c.left)
%}

arguments
    fileName {mustBeTextScalar}
end

fid = fopen(fileName, 'r', 'ieee-le');
if fid < 0
    error('readCifti:open', 'Cannot open %s', fileName);
end
closer = onCleanup(@() fclose(fid));
if fread(fid, 1, 'int32') ~= 540
    error('readCifti:format', '%s is not NIfTI-2 little-endian', fileName);
end
fseek(fid, 12, 'bof');
datatype = fread(fid, 1, 'int16');
fseek(fid, 16, 'bof');
dim = fread(fid, 8, 'int64');
fseek(fid, 168, 'bof');
voxOffset = fread(fid, 1, 'int64');

% Extensions start after the 540-byte header and the 4-byte flag
fseek(fid, 544, 'bof');
xml = '';
while ftell(fid) < voxOffset
    esize = fread(fid, 1, 'int32');
    ecode = fread(fid, 1, 'int32');
    if isempty(esize) || esize < 8, break; end
    bytes = fread(fid, esize - 8, '*uint8')';
    if ecode == 32
        xml = char(bytes);
    end
end
if isempty(xml)
    error('readCifti:xml', 'No CIFTI XML extension in %s', fileName);
end

nMaps = dim(6);
nGray = dim(7);
types = containers.Map({16, 64}, {'single', 'double'});
if ~isKey(types, datatype)
    error('readCifti:type', 'Unsupported datatype %d', datatype);
end
fseek(fid, voxOffset, 'bof');
c.data = double(reshape(fread(fid, nMaps * nGray, ['*' types(datatype)]), ...
    nMaps, nGray));

bm = regexp(xml, '<BrainModel([^>]*)>(.*?)</BrainModel>', 'tokens');
c.models = struct('structure', {}, 'offset', {}, 'count', {}, ...
    'nVertices', {}, 'vertices', {});
for i = 1:numel(bm)
    a = bm{i}{1};
    if ~contains(a, 'CIFTI_MODEL_TYPE_SURFACE'), continue; end
    m.structure = attr(a, 'BrainStructure');
    m.offset = str2double(attr(a, 'IndexOffset'));
    m.count = str2double(attr(a, 'IndexCount'));
    m.nVertices = str2double(attr(a, 'SurfaceNumberOfVertices'));
    vt = regexp(bm{i}{2}, '<VertexIndices>(.*?)</VertexIndices>', ...
        'tokens', 'once');
    m.vertices = sscanf(vt{1}, '%d');
    c.models(end+1) = m;
end
c.left = surfaceMap(c, 'CIFTI_STRUCTURE_CORTEX_LEFT');
c.right = surfaceMap(c, 'CIFTI_STRUCTURE_CORTEX_RIGHT');

end

function v = attr(a, name)
t = regexp(a, [name '="([^"]*)"'], 'tokens', 'once');
if isempty(t), v = ''; else, v = t{1}; end
end

function M = surfaceMap(c, structure)
k = find(strcmp({c.models.structure}, structure), 1);
if isempty(k)
    M = [];
    return
end
m = c.models(k);
M = nan(m.nVertices, size(c.data, 1));
M(m.vertices + 1, :) = c.data(:, m.offset + (1:m.count))';
end
