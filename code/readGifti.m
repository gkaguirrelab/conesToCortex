function g = readGifti(fileName)
% Read the data arrays of a GIFTI file (surface or per-vertex metric)
%
% Syntax:
%   g = readGifti(fileName)
%
% Description:
%   Minimal reader for GIFTI files as written by the HCP pipelines
%   (*.surf.gii, *.shape.gii, *.func.gii). Each DataArray is decoded from
%   its Encoding (ASCII, Base64Binary or GZipBase64Binary, the last being
%   zlib-compressed), DataType (NIFTI_TYPE_FLOAT32, INT32, UINT8,
%   FLOAT64) and ArrayIndexingOrder (RowMajorOrder or ColumnMajorOrder),
%   and returned with its Intent. For a surface, the POINTSET array is
%   the vertex coordinates (mm) and the TRIANGLE array the faces
%   (0-based in the file; returned 1-based in g.faces).
%   External-file encodings are not supported.
%
% Inputs:
%   fileName              - Char or string. Path to the GIFTI file.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   g                     - Struct with fields:
%       arrays              struct array: intent, dataType, data
%       vertices            nVertices x 3 (if a POINTSET array exists)
%       faces               nFaces x 3, 1-based (if a TRIANGLE array)
%       data                the first non-surface array as a column, if
%                           any (e.g. a shape or metric)
%
% Examples:
%{
    f = fullfile(c2cxDataRoot, 'retinotopicMaps', 'TOME_3001', ...
        'surf32k', 'TOME_3001.L.midthickness.32k_fs_LR.surf.gii');
    g = readGifti(f);
    size(g.vertices), size(g.faces)
%}

arguments
    fileName {mustBeTextScalar}
end

txt = fileread(fileName);
blocks = regexp(txt, '<DataArray(.*?)>(.*?)</DataArray>', 'tokens');
g = struct('arrays', struct('intent', {}, 'dataType', {}, 'data', {}));
for b = 1:numel(blocks)
    attr = blocks{b}{1};
    body = blocks{b}{2};
    a.intent = attrValue(attr, 'Intent');
    a.dataType = attrValue(attr, 'DataType');
    enc = attrValue(attr, 'Encoding');
    order = attrValue(attr, 'ArrayIndexingOrder');
    nd = str2double(attrValue(attr, 'Dimensionality'));
    dims = arrayfun(@(k) str2double(attrValue(attr, sprintf('Dim%d', k))), ...
        0:nd-1);
    endian = attrValue(attr, 'Endian');
    dataTxt = regexp(body, '<Data>(.*?)</Data>', 'tokens', 'once');
    dataTxt = strtrim(dataTxt{1});
    cls = struct('NIFTI_TYPE_FLOAT32', 'single', 'NIFTI_TYPE_FLOAT64', ...
        'double', 'NIFTI_TYPE_INT32', 'int32', 'NIFTI_TYPE_UINT8', 'uint8');
    c = cls.(a.dataType);
    switch enc
        case 'ASCII'
            v = cast(sscanf(dataTxt, '%f'), c);
        case {'Base64Binary', 'GZipBase64Binary'}
            bytes = matlab.net.base64decode(dataTxt);
            if strcmp(enc, 'GZipBase64Binary')
                bytes = inflate(bytes);
            end
            v = typecast(uint8(bytes(:)), c);
            if strcmp(endian, 'BigEndian')
                v = swapbytes(v);
            end
        otherwise
            error('readGifti:encoding', 'Unsupported encoding %s in %s', ...
                enc, fileName);
    end
    v = double(v);
    if nd == 1
        v = v(:);
    elseif strcmp(order, 'RowMajorOrder')
        v = reshape(v, fliplr(dims))';
    else
        v = reshape(v, dims);
    end
    a.data = v;
    g.arrays(end+1) = a;
end

intents = {g.arrays.intent};
k = find(strcmp(intents, 'NIFTI_INTENT_POINTSET'), 1);
if ~isempty(k), g.vertices = g.arrays(k).data; end
k = find(strcmp(intents, 'NIFTI_INTENT_TRIANGLE'), 1);
if ~isempty(k), g.faces = g.arrays(k).data + 1; end
k = find(~ismember(intents, {'NIFTI_INTENT_POINTSET', ...
    'NIFTI_INTENT_TRIANGLE'}), 1);
if ~isempty(k), g.data = g.arrays(k).data(:); end

end

function v = attrValue(attr, name)
t = regexp(attr, [name '\s*=\s*"([^"]*)"'], 'tokens', 'once');
if isempty(t), v = ''; else, v = t{1}; end
end

function out = inflate(bytes)
% Decompress zlib data with Java
is = java.util.zip.InflaterInputStream(java.io.ByteArrayInputStream( ...
    typecast(uint8(bytes(:)), 'int8')));
os = java.io.ByteArrayOutputStream();
org.apache.commons.io.IOUtils.copy(is, os);
is.close();
out = typecast(os.toByteArray(), 'uint8');
end
