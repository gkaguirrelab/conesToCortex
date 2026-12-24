function res = computeSubjectCMF(subject, options)
% Cortical magnification for one subject, several visual areas and methods
%
% Syntax:
%   res = computeSubjectCMF(subject)
%   res = computeSubjectCMF(subject, dataRoot=root, save=true)
%   res = computeSubjectCMF("sub-wlsubj001", dataset="nyu")
%
% Description:
%   Computes areal cortical magnification (mm² of midgray cortex per deg²
%   of visual field) for one TOME subject following Benson's methods
%   (cortical-magnification-tutorial; Benson et al. 2021 eLife, 2022
%   J Neurosci) with each of three sources of each vertex's
%   visual-field position: the empirical pRF maps, the Bayesian-inferred
%   maps, and the empirical maps cleaned with cleanRetinotopy (a port of
%   neuropythy's clean_retinotopy, as in Benson's tutorial; cached by
%   addCleanedRetinotopy). Visual-area labels always come from the
%   inferred maps.
%
%   For each visual area (default V1, V2, V3, hV4), both hemispheres
%   pooled:
%     ring      moving-ring CMF (cmfMovingRing) at log-spaced
%               eccentricities, pooled and per hemisphere;
%     fit       areal CMF = (A/(e + e2))^2 (Horton & Hoyt form) fitted to
%               the ring CMF between fitRange(1) and fitRange(2) deg,
%               least squares on log CMF;
%     sectors   CMF in eccentricity x polar-angle sectors (cmfSectors);
%     surfaceArea  mm² of the area within 7 and 8 deg by the inferred
%               eccentricity (complete coverage), for comparison with
%               Benson et al. 2022 and Himmelberg et al. 2023 (0-7 deg).
%   For V1 also:
%     wedges    distance-based meridian wedges (cmfMeridianWedges) at the
%               widths in wedgeWidths, with the inferred V1/V2 borders;
%     wedgesFS  the same with data-driven (field-sign) V1/V2 borders
%               (estimateV1Border, via addV1Borders);
%     wedgesDrawn  the same with hand-drawn borders (NYU dataset only);
%               both with HVA and VMA:
%                 HVA = 100*(HM - (UVM+LVM)) / mean(HM, UVM+LVM)
%                 VMA = 100*(LVM - UVM) / mean(LVM, UVM)
%               (HM wedges, ±w about the left and right horizontal
%               meridians, cover the same field area as UVM + LVM.)
%
%   Polar angle (sectors): degrees from the upper vertical meridian,
%   folded over hemifields: 0 = UVM, 90 = HM, 180 = LVM.
%
% Inputs:
%   subject               - String. TOME subject ID, e.g. "TOME_3001".
%
% Optional key/value pairs:
%   dataset               - "tome" (default; loadRetinoSubject), "nyu"
%                           (the public NYU Retinotopy Dataset;
%                           loadNYUSubject) or "tome32k" (TOME maps on
%                           the 32k mesh they were fitted on;
%                           loadTOME32kSubject). Results go in
%                           cmfResultsDir(..., dataset).
%   dataRoot              - Data folder. Default c2cxDataRoot() for
%                           "tome", nyuDataRoot() for "nyu".
%   visualAreas           - Vector of labels. Default [1 2 3 4].
%   r2Min                 - Minimum empirical variance explained. 0.1.
%   eccMaxSelect          - Vertices beyond this eccentricity (deg) are
%                           not used by the ring method. Default 10
%                           (the bar aperture's radius was 10.4 deg;
%                           see HANDOFF "Aim 3").
%   fractionNear          - Ring method fraction. Default 0.1.
%   ringEcc               - Query eccentricities. Default 25 log-spaced
%                           values, 0.5-10 deg.
%   fitRange              - [min max] eccentricity of the fit. [1 6]
%                           (chosen by the user): above ~6 deg the maps
%                           themselves hold too much V1 area (likely pRF
%                           centres pulled inward near the 10.4 deg
%                           stimulus edge; see HANDOFF "Aim 3").
%   sectorEccEdges        - Default [1 2 4 8].
%   sectorAngleEdges      - Default 0:15:180.
%   wedgeWidths           - Default [15 25].
%   borderFwhm            - Field-sign smoothing for the data-driven
%                           borders (mm). Default 5.
%   sources               - Map sources. Default ["empirical" "inferred"
%                           "cleaned"].
%   save                  - Logical. Save <subject>.mat in
%                           cmfResultsDir("subjects"), and the border
%                           flat maps (plotV1Border) as <subject>.png in
%                           cmfResultsDir("borders"). Default false.
%
% Outputs:
%   res                   - Struct: subject, options, areaNames, and
%                           res.(source) for each source, each with
%                           ring, fit, sectors,
%                           fractionDropped (per area), wedges and
%                           wedgesFS (V1); surfaceArea7, surfaceArea8
%                           (1 x nAreas, both hemispheres, mm²); and
%                           borders (1x2, per hemisphere: the summary,
%                           area and displacement of estimateV1Border);
%                           for "nyu" also bordersDrawn (1x2 struct with
%                           inferred and fieldsign: compareV1Labels of
%                           each against the hand-drawn labels).
%
% Examples:
%{
    res = computeSubjectCMF("TOME_3001");
    disp(res.empirical.fit)
%}

arguments
    subject (1,1) string
    options.dataset (1,1) string {mustBeMember(options.dataset, ["tome", "nyu", "tome32k"])} = "tome"
    options.dataRoot {mustBeTextScalar} = ""
    options.visualAreas (1,:) double = [1 2 3 4]
    options.r2Min (1,1) double = 0.1
    options.eccMaxSelect (1,1) double = 10
    options.fractionNear (1,1) double = 0.1
    options.ringEcc (1,:) double = logspace(log10(0.5), 1, 25)
    options.fitRange (1,2) double = [1 6]
    options.sectorEccEdges (1,:) double = [1 2 4 8]
    options.sectorAngleEdges (1,:) double = 0:15:180
    options.wedgeWidths (1,:) double = [15 25]
    options.borderFwhm (1,1) double = 5
    options.sources (1,:) string {mustBeMember(options.sources, ...
        ["empirical", "inferred", "cleaned"])} = ["empirical", "inferred", "cleaned"]
    options.save (1,1) logical = false
end

areaLabels = struct('n', {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12}, ...
    'name', {'V1','V2','V3','hV4','VO1','VO2','LO1','LO2','TO1','TO2','V3b','V3a'});
names = {areaLabels(options.visualAreas).name};

if strlength(options.dataRoot) == 0
    if options.dataset == "nyu"
        options.dataRoot = nyuDataRoot();
    else
        options.dataRoot = c2cxDataRoot();
    end
end
if options.dataset == "nyu"
    subj = loadNYUSubject(subject, dataRoot=options.dataRoot);
elseif options.dataset == "tome32k"
    subj = loadTOME32kSubject(subject, dataRoot=options.dataRoot);
else
    subj = loadRetinoSubject(subject, dataRoot=options.dataRoot);
end
hasDrawn = isfield(subj.hemi, 'drawn');
if any(options.sources == "cleaned")
    subj = addCleanedRetinotopy(subj);
end
subj = addV1Borders(subj, fwhm=options.borderFwhm, r2Min=options.r2Min);
res.subject = subject;
res.options = options;
res.areaNames = names;
nA = numel(options.visualAreas);

% Surface area by the inferred map (complete coverage of each area)
for a = 1:nA
    for k = 1:2
        h = subj.hemi(k);
        inA = h.inferred.varea == options.visualAreas(a);
        sa7(k, a) = sum(h.vertexArea(inA & h.inferred.eccen <= 7)); %#ok<AGROW>
        sa8(k, a) = sum(h.vertexArea(inA & h.inferred.eccen <= 8)); %#ok<AGROW>
    end
end
res.surfaceArea7 = sum(sa7, 1);
res.surfaceArea8 = sum(sa8, 1);
res.surfaceArea7ByHemi = sa7;
for k = 1:2
    b = subj.hemi(k).border;
    res.borders(k) = struct('summary', b.summary, 'area', b.area, ...
        'displacement', b.displacement, 'fwhm', b.fwhm, ...
        'maxShift', b.maxShift, 'fractionAtCap', b.fractionAtCap);
    if hasDrawn
        hk = subj.hemi(k);
        res.bordersDrawn(k).inferred = compareV1Labels(hk, ...
            hk.drawn.varea, hk.inferred.varea);
        res.bordersDrawn(k).fieldsign = compareV1Labels(hk, ...
            hk.drawn.varea, b.varea);
    end
end

for source = options.sources
    r = struct();
    r.ring.ecc = options.ringEcc;
    r.ring.cmf = nan(nA, numel(options.ringEcc));
    r.ring.cmfHemi = nan(nA, numel(options.ringEcc), 2);
    r.fit = table('Size', [nA 4], ...
        'VariableTypes', {'double','double','double','double'}, ...
        'VariableNames', {'A','e2','rmsLog','nPoints'}, 'RowNames', names);
    r.fractionDropped = nan(1, nA);
    for a = 1:nA
        sel = retinoVertexSelection(subj, options.visualAreas(a), ...
            mapSource=source, r2Min=options.r2Min, ...
            eccMax=options.eccMaxSelect);
        r.fractionDropped(a) = sel.fractionDropped;
        c = cmfMovingRing(sel.eccen, sel.area, options.ringEcc, ...
            fractionNear=options.fractionNear);
        r.ring.cmf(a,:) = c.value;
        for k = 1:2
            hk = sel.hemi == k;
            ch = cmfMovingRing(sel.eccen(hk), sel.area(hk), ...
                options.ringEcc, fractionNear=options.fractionNear, ...
                fieldFraction=0.5);
            r.ring.cmfHemi(a,:,k) = ch.value;
        end
        r.fit(a,:) = struct2table(fitHortonHoyt(options.ringEcc, c.value, ...
            options.fitRange));
        r.sectors(a) = cmfSectors(sel, options.sectorEccEdges, ...
            options.sectorAngleEdges);
    end

    if any(options.visualAreas == 1)
        borderSources = ["inferred", "fieldsign"];
        if hasDrawn, borderSources(end+1) = "drawn"; end
        for bs = borderSources
            for iw = 1:numel(options.wedgeWidths)
                w = cmfMeridianWedges(subj, mapSource=source, ...
                    r2Min=options.r2Min, wedgeWidth=options.wedgeWidths(iw), ...
                    borders=bs);
                HM = sum(w.HM.surfaceArea);
                UVM = sum(w.UVM.surfaceArea);
                LVM = sum(w.LVM.surfaceArea);
                w.HVA = 100 * (HM - (UVM + LVM)) / mean([HM, UVM + LVM]);
                w.VMA = 100 * (LVM - UVM) / mean([LVM, UVM]);
                if bs == "inferred"
                    r.wedges(iw) = w;
                elseif bs == "fieldsign"
                    r.wedgesFS(iw) = w;
                else
                    r.wedgesDrawn(iw) = w;
                end
            end
        end
    end
    res.(source) = r;
end

if options.save
    folder = cmfResultsDir("subjects", options.dataset);
    if ~isfolder(folder), mkdir(folder); end
    save(fullfile(folder, subject + ".mat"), 'res');
    folder = cmfResultsDir("borders", options.dataset);
    if ~isfolder(folder), mkdir(folder); end
    fig = plotV1Border(subj, [subj.hemi.border], dataRoot=options.dataRoot, ...
        saveFile=fullfile(folder, subject + ".png"), visible=false);
    close(fig);
end

end

function f = fitHortonHoyt(ecc, cmf, range)
% Fit areal CMF = (A/(e + e2))^2 by least squares on log CMF
use = ecc >= range(1) & ecc <= range(2) & isfinite(cmf) & cmf > 0;
f = struct('A', NaN, 'e2', NaN, 'rmsLog', NaN, 'nPoints', nnz(use));
if nnz(use) < 3, return; end
e = ecc(use);
y = log(cmf(use));
% log cmf = 2*log(A) - 2*log(e + e2). For a fixed e2 the best log(A)
% is closed form, so only e2 is searched.
logA = @(e2) mean(y/2 + log(e + e2));
resid = @(e2) y - (2*logA(e2) - 2*log(e + e2));
e2 = fminbnd(@(e2) sum(resid(e2).^2), 0, 20);
f.A = exp(logA(e2));
f.e2 = e2;
f.rmsLog = sqrt(mean(resid(e2).^2));
end
