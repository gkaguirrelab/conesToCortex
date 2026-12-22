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
%   Each entry names a source map ("confocal", "split" or "fovea") and a
%   region of it to drop, given as an eccentricity range and a polar-angle
%   range on the fovea-centred grid, after left eyes are mirrored to
%   pseudo right eyes. Polar angle: 0° nasal, 90° superior, 180° temporal,
%   270° inferior. An angle range with angleMinDeg > angleMaxDeg wraps
%   through 0° (e.g. 330 to 30 is nasal ±30°). An entry covering all
%   eccentricities and angles drops the whole map, which is then treated
%   as if the subject had no such map.
%
%   fill = true lets combineAOMaps take another source's values in the
%   excluded region (outward first: fovea -> confocal -> split, then
%   inward); fill = false leaves it empty.
%
% Inputs:
%   subject               - Char or string, e.g. '11088_OD'. Omit to get
%                           every entry.
%
% Optional key/value pairs:
%   none
%
% Outputs:
%   excl                  - Table with variables subject, source,
%                           eccMinDeg, eccMaxDeg, angleMinDeg, angleMaxDeg,
%                           fill, reason and decided (date), for this subject
%                           (possibly empty) or for all subjects.
%
% Examples:
%{
    aoExclusions('11101_OD')
    aoExclusions()
%}

arguments
    subject {mustBeTextScalar} = ""
end

% subject, source, eccMinDeg, eccMaxDeg, angleMinDeg, angleMaxDeg, fill, reason, decided
entries = {
    "11088_OD", "fovea", 0, Inf, 0, 360, false, ...
        "Fovea patch does not contain the fovea (centre 0.08 deg outside " + ...
        "its edge). It has its own low pit at ~0.65 deg superior where " + ...
        "confocal shows none, reads 1.5-1.6x confocal elsewhere, and its " + ...
        "ring cannot be fit: wrong region or misregistered.", "2026-12-21"
    "11101_OD", "split", 3.5, Inf, 240, 300, false, ...
        "Inferior split arm beyond 3.5 deg is detached strips whose " + ...
        "values swing +/-0.2-0.3 log10 around the subject's power law " + ...
        "(1,100-3,000 cones/deg2 within 1 deg).", "2026-12-21"
    "11101_OD", "split", 6, Inf, 330, 30, false, ...
        "Nasal split tip beyond 6 deg reads +0.20 log10 above the " + ...
        "subject's power law after a dip, a spike at the arm end.", ...
        "2026-12-21"
    "11099_OD", "confocal", 2.1, 3, 45, 135, true, ...
        "Superior confocal bump at the edge of the central square of the " + ...
        "montage: confocal/split rises +0.10 log10 at 2.1-3 deg while " + ...
        "split stays smooth. Split is used there instead.", "2026-12-21"
    "11099_OD", "confocal", 2.1, 3, 225, 315, true, ...
        "Inferior confocal bump at the edge of the central square of the " + ...
        "montage: confocal/split rises +0.22 log10 at 2.1-3 deg (largest " + ...
        "of all subjects) while split stays smooth. Split is used there " + ...
        "instead.", "2026-12-21"
    "11060_OS", "confocal", 2.1, 3, 45, 135, true, ...
        "Superior confocal bump at the edge of the central square: " + ...
        "confocal/split jumps from 1.18 to 1.53 at 2.1 deg while split " + ...
        "stays smooth. Split fill cuts the arm's misfit from 0.083 to " + ...
        "0.057 log10.", "2026-12-21"
    "11067_OD", "confocal", 2.4, 3, 45, 135, true, ...
        "Superior confocal step at the edge of the central square: " + ...
        "confocal/split jumps from 1.08 to 1.27-1.37 at 2.4 deg while " + ...
        "split stays smooth. Split fill cuts the arm's misfit from " + ...
        "0.057 to 0.037 log10.", "2026-12-21"
    };

excl = cell2table(entries, 'VariableNames', {'subject','source', ...
    'eccMinDeg','eccMaxDeg','angleMinDeg','angleMaxDeg','fill','reason','decided'});
excl = convertvars(excl, {'subject','source','reason','decided'}, 'string');
if strlength(string(subject)) > 0
    excl = excl(excl.subject == string(subject), :);
end

end
