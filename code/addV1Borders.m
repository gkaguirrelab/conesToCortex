function subj = addV1Borders(subj, options)
% Add data-driven (field-sign) V1/V2 borders to a loaded subject
%
% Syntax:
%   subj = addV1Borders(subj)
%   subj = addV1Borders(subj, fwhm=5)
%
% Description:
%   Runs estimateV1Border on each hemisphere and stores the result in
%   subj.hemi(k).border. Its field varea holds the inferred visual-area
%   labels with V1 and V2 relabelled by the sign of the empirical
%   visual field map; cmfMeridianWedges uses it with borders="fieldsign".
%
% Inputs:
%   subj                  - Struct from loadRetinoSubject.
%
% Optional key/value pairs:
%   fwhm                  - Field-sign smoothing (mm). Default 5.
%   r2Min                 - Minimum empirical R². Default 0.1.
%   eccMax                - Domain limit (deg). Default 10.
%   maxShift              - Farthest the border may move (mm). Default 5.
%
% Outputs:
%   subj                  - The input with hemi(k).border added.
%
% Examples:
%{
    subj = addV1Borders(loadRetinoSubject("TOME_3001"));
    w = cmfMeridianWedges(subj, borders="fieldsign");
%}

arguments
    subj (1,1) struct
    options.fwhm (1,1) double {mustBeNonnegative} = 5
    options.r2Min (1,1) double = 0.1
    options.eccMax (1,1) double {mustBePositive} = 10
    options.maxShift (1,1) double {mustBePositive} = 5
end

for k = 1:numel(subj.hemi)
    b(k) = estimateV1Border(subj.hemi(k), fwhm=options.fwhm, ...
        r2Min=options.r2Min, eccMax=options.eccMax, ...
        maxShift=options.maxShift); %#ok<AGROW>
end
for k = 1:numel(subj.hemi)
    subj.hemi(k).border = b(k);
end

end
