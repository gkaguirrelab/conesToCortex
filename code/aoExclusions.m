function excl = aoExclusions(subject)
% Hand-tuned, per-subject exclusions of AO density data
%
% Syntax:
%   excl = aoExclusions(subject)
%   allExcl = aoExclusions()
%
% Description:
%   The one place where per-subject exclusions are kept. General cleaning
%   rules (cleanDensityMap) come first; a subject is listed here only when
%   those rules miss an obviously poor section of measurement, and every
%   entry gives its reason. processAOSubject applies these unless called
%   with applyExclusions = false.
%
%   Each entry names a whole source map to drop ("confocal", "split" or
%   "fovea"). A dropped map is treated as if the subject had no such map.
%
% Inputs:
%   subject               - Char or string, e.g. '11088_OD'. Omit to get
%                           every entry.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   excl                  - Table with variables subject, source, reason
%                           and decided (date), for this subject (possibly
%                           empty) or for all subjects.
%
% Examples:
%{
    aoExclusions('11088_OD')
    aoExclusions()
%}

arguments
    subject {mustBeTextScalar} = ""
end

entries = {
    "11088_OD", "fovea", ...
        "Fovea patch does not contain the fovea (centre 0.08 deg outside " + ...
        "its edge). It has its own low pit at ~0.65 deg superior where " + ...
        "confocal shows none, reads 1.5-1.6x confocal elsewhere, and its " + ...
        "ring cannot be fit: wrong region or misregistered.", ...
        "2026-12-21"
    };

excl = cell2table(entries, 'VariableNames', {'subject','source','reason','decided'});
excl = convertvars(excl, 1:4, 'string');
if strlength(string(subject)) > 0
    excl = excl(excl.subject == string(subject), :);
end

end
