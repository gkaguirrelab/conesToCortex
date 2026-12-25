# Handoff

Last updated: 2026-12-22

## State

Results layout (git-ignored; folders from `aoResultsDir`):
- `results/aoMaps/subjects/`: combined map `<subject>.mat` and diagnostic
  figure `<subject>.png` per subject.
- `results/aoMaps/group/`: `summary.csv/.mat`, `foveaQuality.csv`,
  `modalityOverlap.csv`, and `groupSummary.png`, `groupProfile.csv`,
  `groupFits.csv`.
- `results/polarModel/group/`: `polarModelFits.csv/.mat/.png` and group
  figures `01`–`10`.
- `results/polarModel/subjects/`: model figure per subject.

Deprecated outputs were moved to `~/.Trash/conesToCortex_deprecatedResults_2026-12-22`
on 2026-12-22: the pooled power-law profile fits (`overview.png`,
`profileFits.csv`) and the fovea-junction check built on them
(`foveaJunction.csv`), the band-choice plots (`bandFit.png`,
`bandSurvey.png`) and the 2.5° split-edge test (`aoMaps_split2p5`).
`plotAOProfileOverview` and `summarizeFoveaJunction` still exist but are
legacy: they are no longer part of a rerun.

Aim 1 (combined cone density maps) is working for all 50 subjects.

- `runAOAllSubjects()` processes everyone (~10 s each, ~9 min total) into
  `results/aoMaps/subjects/`, with `summary.csv` in `results/aoMaps/group/`.
- `summarizeFoveaQuality()` → `foveaQuality.csv`;
  `summarizeModalityOverlap()` → `modalityOverlap.csv`.
- Last full run: 2026-12-22, after commit 1a83768 (11051_OD spectacle
  correction), with all current exclusions (8 entries in `aoExclusions`)
  and the no-ridge fallback. 50/50 subjects OK; every output in
  `results/aoMaps/` is current, including `summarizeAOGroup()` →
  `groupSummary.png`, `groupProfile.csv`, `groupFits.csv`. Combined
  profiles follow a power law closely: slope median −0.77 (IQR −0.82 to
  −0.72), RMS residual median 0.024 log10 (pooled fit 0.35–7°; that
  overview is now deprecated in favour of the aim 2 model).
- Aim 1 clean-up is essentially complete: exclusions, units, scale,
  spectacle correction and orientation are settled. Remaining items are
  under Next steps.

Aim 2 (polar density model) is fitted for all 50 subjects (see "Aim 2"
below): `fitAOPolarModelAll()` → `results/polarModel/group/
polarModelFits.csv/.mat/.png`; `plotAOModelGroup()` → 10 group figures in
`results/polarModel/group/`; `plotAOSubjectModel("all")` →
`results/polarModel/subjects/`. All current as of
commit bfcdb88. Model: exponential + power law in eccentricity (e0 fixed
0.5°) × fixed-phase Fourier polar modulation with log-linear amplitudes,
oblique taper 2.2–3.2°, periphery taper 7–14°, central taper 0–0.2°
(one density at e = 0 in every direction); fovea and split data put
on the confocal scale with fixed ratios ×1.046 / ×0.945. Median RMS
0.0274 log10.

Aim 3 (cortical magnification) runs for all 42 subjects with retinotopic
maps (see "Aim 3" below), with empirical, inferred and cleaned maps, and V1 wedges with both
inferred and field-sign V1/V2 borders:
`runCMFAllSubjects()` (~85 s; ~6 min more the first time, to clean) →
`results/cmf/subjects/`, `results/cmf/group/cmfGroup.mat`,
`cmfSummary.csv`; `plotCMFGroup(group)` → `results/cmf/group/cmf_*.png`.
Aim 4 not started. README describes the pipeline for people.

## Pipeline (`processAOSubject`)

| Step | Function | What it does |
|---|---|---|
| Load | `loadAOMaps` | Reads only needed variables. Confocal and split share a canvas. A fovea canvas that is a uniformly enlarged copy of the montage (11002_OS ×1.169, 11015_OD ×1.2455, 11018_OS ×1.229; top-left aligned) is resampled onto it; cones/µm² (all three of those) × the subject's own µm/deg² → cones/deg². Canvas scale 1/`scaling` (647.0 px/deg); axial length from the subject's `lut` row (see Scale fields). Spectacle magnification (`aoOpticsCorrection`, only 11051_OD, M = 0.8813): px/deg ÷ M, density ÷ M², so everything is in the eye's own degrees. |
| Center | `findFoveaCenter` | Circle fit to the per-ray maxima of the ring of peak density in the confocal map (split if none), from the stored `fovea_coords`. One center for all three maps. |
| Check | (in `processAOSubject`) | `foveaOffsetDeg`: the fovea map's own ring center minus the center used. Reported only. |
| Grid | `resampleMapToDegrees` | Block-average + interpolate to a 0.025° grid, ±12°, fovea-centred; OS mirrored. Rows superior→inferior, columns temporal→nasal; polar angle 0° nasal, 90° superior. |
| Clean | `cleanDensityMap` | Edge trim 0.1°; ring-median outliers (2.5×, beyond 1°); local median of the detrended map (1.25×, 0.5° radius, beyond 1°); islands < 1 deg² (confocal, split only); mask inside the ridge of peak density (confocal, fovea), or inside 0.2° if no ray has a ridge; fovea only: drop values < 0.8× the fovea or cleaned confocal value farther out in the same 10° sector, and fragments < 0.01 deg². |
| Combine | `combineAOMaps` | Fovea < 0.55° (and out to the confocal ridge where that is farther); confocal 0.55–3°; split 3–7° (from 1.5° when there is no confocal map); nothing beyond 7°; no rescaling; hard switches. |

## Decisions (all by the user, 2026-12-21)

- **Use the new code, not either prior version.** Prior `retinaTOMEAnalysis`
  (pre-Dec 0ce8ec6: stored `fovea_coords` + 3 hand overrides, fovea map at
  < 0.5°; Dec 2026 4417547/7e7c995: intensity-weighted ring centroid, fovea
  map dropped). A weighted centroid was pulled ~0.2° toward the denser side
  of the ring, hence the circle fit.
- **Combination principles:** discontinuities at band edges are fine;
  density falls smoothly with eccentricity; fovea map authoritative nearest
  the fovea, then confocal, then split; scaling allowed if needed.
- **Bands chosen by straightness, no scaling.** Edge search on 46 subjects
  (fit 0.35–6°): power law (log-log) RMS 0.025 vs exponential (semi-log)
  0.081, so log-log is the criterion. Without scaling the best edges are
  0.55° / 3.1° (flat for 2.2–3.6°). Scaling fit better (group: fovea ×0.88,
  split ×1.25, RMS 0.019; per subject 0.016) only by using split from 1.2°
  where it undercounts; per-subject factors could absorb real individual
  differences. Chosen: 0.55° / 3°, same for everyone, no scaling. (An
  earlier blended 0.6°/2° choice was superseded.)
- Fovea band extends out to the confocal ridge where that is beyond 0.55°.
- 11018_OS (no confocal): split from 1.5°, 0.55–1.5° left empty.
- Peripheral spikes: local median filter (user's choice), then a 7° cap.
- Fovea leaks: general rule (above); it handles 11028_OD temporal, so no
  hand-tuned step is used there.
- **Standing permission:** general rules come first, but where they miss an
  obviously poor section of measurement, a hand-tuned per-subject exclusion
  is acceptable. Keep any such rules in one documented place, each with its
  reason. These live in `aoExclusions.m`: source + eccentricity range +
  polar-angle range (pseudo-OD grid, 0° nasal, 90° superior; wraps if
  min > max). Whole-map entries drop the map; region entries are applied
  on the grid before cleaning; `fill = true` lets combineAOMaps use the
  next source there (outward first). `processAOSubject` applies them
  (`applyExclusions = false` to skip). Current: 11088_OD fovea map;
  11101_OD split inferior (240–300°) beyond 3.5°; 11101_OD split nasal
  (330–30°) beyond 6°; 11099_OD confocal superior (45–135°) and inferior
  (225–315°) at 2.1–3°, filled from split; 11060_OS confocal superior at
  2.1–3° and 11067_OD confocal superior at 2.4–3°, both filled from
  split; 11065_OS fovea map (whole map, not filled).
- **Vertical-arm confocal bump (2026-12-21):** at 2.1–3° in the superior
  and inferior arms (edge of the central square of the montage),
  confocal/split rises in many subjects: median +0.014 (superior) and
  +0.029 (inferior) log10; nasal/temporal ~0. Large in 11099_OD (0.22),
  11101_OD (0.20), 11060_OS (0.18), 11064_OS (0.15), 11077_OS (0.14),
  11067_OD (0.13). A general switch to split at 2.1° in the vertical arms
  makes 34 of 49 profiles less straight (split reads ~5–8% lower), so it
  is handled per subject. Checked arm by arm (confocal/split in 0.1°
  steps, split smoothness, pointwise misfit of the combined map against
  the subject's power law with and without a split fill):
  - Filled: 11099_OD both arms; 11060_OS superior (jump 1.18 → 1.53 at
    2.1°; arm misfit 0.083 → 0.057, whole map 0.054 → 0.049);
    11067_OD superior (jump 1.08 → 1.27–1.37 at 2.4°; arm 0.057 →
    0.037, whole map 0.049 → 0.047).
  - Not filled: 11060_OS inferior (no bump); 11064_OS (inferior dips to
    0.79 then rises, and split itself is irregular there; fill worsens
    the fit); 11077_OS (confocal rises gradually past 2.4° rather than a
    bump; superior fill helps 1.5%, inferior fill hurts); 11101_OD
    (hands over to split at 3° and fits near the group median).
  - The ring-median RMS in `overview.png` rises slightly for 11060_OS
    (0.027 → 0.032) because it pools directions; the pointwise misfit
    falls.

## Findings

- **Center:** ring-fit vs stored `fovea_coords` median 0.05°, max 0.28°
  (11065_OS irregular ring; 11098_OS 0.22°; 11064_OS 0.18°).
- **Fovea maps are aligned correctly:** their own ring center lies a median
  0.066° from the confocal center, no systematic direction. (A
  correlation-based shift check used earlier was misleading and removed.)
- **Fovea coverage is the limit, not alignment:** patches are ~±0.5° and
  placed a median 0.18° (max 0.64°: 11081_OS, 11088_OD) off the fovea. A
  median 43% of 5° sectors have no fovea value in the combined map.
- **Fovea vs confocal at the junction** (959 sectors): fovea sits a median
  8% above the confocal value carried inward along the power law (IQR
  3–14%). Confocal vs split: 1.05–1.08× at 1.5–3°, 1.12–1.20× at 4–6°
  (probably rods in confocal), split low inside ~1°.
- The fovea-end misfits in `overview.png` (11064_OS, 11081_OS, 11057_OD,
  11078_OS) are largely an artefact of pooling all directions into one ring
  median near the fovea; per direction their junctions are typical.
- **Montage orientation (2026-12-22):** fundus view, superior up, nasal
  right for OD (confirmed by the user). The data agree: arm acquisition
  order matches between OD and mirrored OS (superior > inferior > nasal >
  temporal in 32/50; nasal before temporal in 32/50), so OS mirroring is
  right; density is 12–20% higher along the horizontal axis (no 90°
  rotation); superior > inferior beyond 2°, as one AO study reports
  (PMC5770065). The files hold no location metadata (`fNames` carry only
  video numbers).
- **Scale and axial length (2026-12-21):** see "Scale fields" below.
- Fovea-leak rule removed 491 of ~21,200 fovea points (2.3%): mostly
  11028_OD (91, temporal values inside the ridge, correctly removed) and
  11088_OD (see below).

## Fovea-map quality screen (2026-12-21)

`summarizeFoveaQuality()` → `foveaQuality.csv` (patch placement from
`imbox`, fovea ring offset and ridge, slope, agreement with confocal).
Raw-map figures were checked for the flagged subjects. Typical values:
patch ~1.03° square, centred 0.18° off the fovea, fovea centre 0.31° from
the nearest patch edge; fovea/confocal where both exist 1.05 (IQR
1.03–1.11).

1. **Fovea map inconsistent with the montage, probably wrong region or
   misregistered (excluded 2026-12-21 via `aoExclusions`):** 11088_OD. The fovea centre lies outside
   the patch (0.08° below its edge). The patch has its own low "pit"
   (~3,000–4,000) at ~0.65° superior, where confocal shows no hole, and
   reads 1.5–1.6× confocal elsewhere; its ring cannot be fit. The leak
   rule removed the pit (147 of 639 grid points) and kept the high
   values, so neither part is trustworthy. Confocal covers this subject
   well from 0.51°.
2. **Excluded (2026-12-21):** 11065_OS. Small patch (0.71°) placed 0.40°
   off the fovea. Against the subject's confocal+split power law
   (0.75–7°) carried inward, its 99 cleaned points (superior-nasal,
   0.38–0.72°) read +0.18 log10 (1.5×; group median +0.04, IQR 0.00 to
   +0.08) where confocal sits on the line, and fall with slope −0.53
   against −0.84. Matching its shape needs a 0.16° shift that agrees with
   neither centre estimate. Dropping it: ring-median RMS 0.046 → 0.027,
   slope −0.85 → −0.75; pointwise RMS unchanged (0.061); data now start
   at 0.55°. This subject's confocal is also low at 0.5–0.8° superior and
   inferior (−0.09 to −0.12 log10, lowest of all subjects; irregular
   hole), left as is.
3. **Patch placed off the fovea, but registered and consistent
   (keep; coverage only):** 11081_OS (centre at the patch corner),
   11094_OD, 11060_OS (centre ≤ 0.09° from an edge).
4. **No central pit (measured 2026-12-22):** density within 0.1° of the
   centre ≥ 0.82 of the map's maximum in 11064_OS, 11069_OS, 11067_OD,
   11095_OD, 11097_OD, 11084_OD, 11102_OD, 11093_OS, 11081_OS, 11094_OD
   (and 11065_OS, excluded); the other 38 are at 0.22–0.61 (11075_OS 0.37
   and 11086_OD 0.42 do have pits, despite the earlier visual list). They
   do not resolve the centre: density levels off at 7,400–11,600
   cones/deg², rising only 2–36% from 0.3° inward, and they read like the
   pit maps at 0.2–0.3° against each subject's outer power law. Same file
   variables as the pit maps. Most have a ridge at 0.21–0.29° in some
   directions and are masked as usual; in 11067_OD and 11084_OD no ray has
   a ridge, so nothing was masked (≈400 grid points inside 0.3°, down to
   the centre). Fix (user, 2026-12-22): if no ray has a ridge, mask inside
   0.2° (`cleanDensityMap`, `info.ridgeFallback`). It fires for those two
   fovea maps and 11093_OS's confocal map (which has no data inside 0.2°
   anyway). Profile fits (0.35–7°) are unchanged.
5. **Saved on a scaled canvas in cones/µm² (corrected in loadAOMaps):**
   11002_OS, 11015_OD, 11018_OS. 11015_OD read lowest of all relative to
   confocal (0.83–0.89×) until the own-axial-length fix; now 0.95–1.00×.
6. **Registered, but well above confocal where both exist (weaker
   evidence; confocal may underestimate near its own ridge):** 11087_OD
   1.65×, 11028_OD 1.41× (also a large low region, 28% removed),
   11043_OD 1.29×, 11062_OS 1.27×.
7. Missing: 11052_OD.

## Scale fields: what the Fouriest results really contain (2026-12-21)

- `density_map` is computed directly in degrees (`unit` = 'degrees'), not
  converted from cones/mm². Axial length never enters it.
- Each workspace holds `lut`: {session id, axial length (mm), pixels per
  degree} for all ~103 sessions. Every subject matches a row (11065_OS and
  11084_OD under a truncated date). Measured AL 22.11–27.52 mm (median
  24.2). LUT ppd 626–647 is unrelated to AL (r = −0.02): a per-session
  system calibration, not derived from AL.
- `rel_scale` = (1/own LUT ppd)/`global_scale` exactly, for every subject:
  each subject's images were rescaled by their own ppd to a common
  `global_scale` = `scaling` = 1/647.0 deg/px (the largest LUT ppd,
  11083_OD). So a per-subject *angular* calibration was applied.
- The stored `axiallength`, `micronsperdegree` and `pixelsperdegree` are
  the LUT's **last row** (11002_OS: 25.83/313.19/642.7, or 11102_OD:
  26.26/318.40/642.3, depending on LUT length): a loop leftover, not the
  subject's values. `micronsperdegree` = 291 × AL / 24.
- Consequences for this code (fixed 2026-12-21 in `loadAOMaps`: canvas
  scale = 1/`scaling`; axial length from the subject's own `lut` row;
  micronsPerDeg = 291 × AL / 24; outputs also carry sessionPixelsPerDeg
  and lutId). Before the fix:
  - `processAOSubject` used the stored `pixelsperdegree` (642.7/642.3)
    where the canvas is at 1/`scaling` = 647.0 px/deg: eccentricities were
    0.6–0.7% too large for everyone.
  - Fovea maps in cones/µm² (11015_OD, 11018_OS) were converted with the
    last-row micronsperdegree (313.19). With their own AL (27.52, 27.16
    mm → 333.7, 329.3 µm/deg) the factor rises ×1.135 and ×1.105, which
    would move 11015_OD's fovea from 0.83–0.89× to ~0.95–1.0× confocal
    (supporting own-AL). 11002_OS's own row is the last row: unchanged.
  - Anything in mm (later aims) should use the LUT AL.
- Rerun after the fix (50/50 OK): median slope −0.774, RMS 0.0247, both
  unchanged; ring radii 0.7% smaller. 11015_OD fovea now 0.95× the
  confocal power law (was 0.83×) and 1.00× confocal where both exist (was
  0.89×); 11018_OS 1.09× split (was 0.98×). 11101_OD RMS 0.065 → 0.083:
  more of its noisy periphery now falls inside the 7° cap (worst point
  6.2°); those regions are now excluded (RMS 0.023).

## Known issues by subject

- 11101_OD: noisy split periphery; two regions excluded (see Decisions).
  RMS 0.083 → 0.023, slope −0.69 → −0.76. Its confocal arms beyond 3° are
  also noisy but are not used (split is used there).
- 11099_OD: confocal bump at 2.1–3° in the vertical arms, replaced by
  split (see Decisions). RMS 0.043 → 0.032. The prior code hand-picked
  this subject's center.
- 11060_OS, 11067_OD: superior confocal bump replaced by split (see
  Findings).
- 11002_OS: fovea map registers but contributes almost nothing.
- 11052_OD: no fovea map; 11088_OD: fovea map excluded (combined map
  starts at 0.55°, profile RMS 0.015). 11018_OS: no confocal map.
- 11051_OD: imaged through a −8.5 D spectacle lens. Corrected
  (user, 2026-12-22) with M = 0.8813 (gkaModelEye `createSceneGeometry`,
  AL 26.05 mm): eccentricity × M, density ÷ M² (× 1.29). Before: density
  at 1° 3,100 (5th lowest of 50), ring radius 0.35°; after: 3,645 (27th
  of 50; group median 3,640), ring radius 0.31° (group range 0.17–0.73),
  slope −0.81 → −0.82, fit RMS 0.020 → 0.018. The prior code
  enlarged the map by 1/M and left density unchanged (opposite direction,
  inconsistent). Reasoning: without an extra lens the system's degrees
  are the eye's visual angle at its entrance pupil, so no other subject
  needs an optics correction for angular measures; axial length matters
  only for mm.

## Group summary (2026-12-21, `summarizeAOGroup`)

Outputs `groupSummary.png`, `groupProfile.csv`, `groupFits.csv` in
`results/aoMaps/`. Median density over all angles: 7,900 cones/deg² at
0.37°, 3,590 at 1°, 1,970 at 2°, 1,490 at 3°, 1,010 at 5°, 860 at 6.6°.
Across-subject CV 9–13% at every eccentricity. Per-subject power law
(0.35–7°): slope median −0.79 (IQR −0.84 to −0.76, range −0.90 to −0.69);
density at 1° median 3,640 (range 2,920–4,330); slope and level
uncorrelated (r = −0.19, p = 0.2); RMS median 0.023. OD and OS alike.
Anisotropy: horizontal/vertical 1.12–1.20 at 0.7–2°, 94% of subjects
> 1 over 1–4°; nasal ≈ temporal (1.01); superior/inferior rises from 1.0
inside 1.5° to 1.10–1.13 at 4–7°. Ring profiles at 0.75° and 1.5°: peaks on the horizontal
meridian (+10–16%), troughs at the obliques (−8 to −15%, deepest
superior-temporal ~120°). Beyond ~2.5° only the four arms have data.
The band switches show in the group median: a step down at 0.55°
(fovea ~8% above confocal) and a flattening then drop around 2–3°
(vertical-arm confocal bump, then confocal → split).

## Next steps

Aim 1 loose ends, roughly in order:

1. After any further change: rerun `runAOAllSubjects()`, then
   `summarizeFoveaQuality()`, `summarizeModalityOverlap()` and
   `summarizeAOGroup()`, then aim 2: `fitAOPolarModelAll()`,
   `plotAOModelGroup()`, `plotAOSubjectModel("all")` (all current now;
   the Curcio reference needs rgcDisplacementMap/code on the path).
2. Optional: a per-direction fit as an aim 1 quality metric (the
   deprecated pooled overview mixed directions near the fovea). A straight log-log
   line per 30° direction gives median RMS 0.030 log10 (IQR 0.028–0.033),
   against 0.046 for one pooled line over all points.

Aim 2, roughly in order:

3. Choose the summary measures to carry into aim 4 (e.g. mean density
   at 1°, k, polar amplitudes, meridian asymmetries, cone count within a
   range), and check their reliability (e.g. split-half by angle or by
   modality). Use own-LUT axial length for anything in mm.
4. Look at the worst fits in `results/polarModel/subjects/` (11065_OS 0.041,
   11087_OD, 11076_OD, 11101_OD ~0.036–0.038).
5. Group residual structure the model misses (figure 04): superior ~1–2°
   ~0.03 log10 below the fit, nasal-inferior 1.5–2.5° above. Decide
   whether it matters for aim 4.
6. Beyond 7° the model is extrapolation (power-law tail agrees with
   Curcio et al. 1990; polar variation tapered off by 14°). Decide what
   eccentricity range aim 4 may use.

Done 2026-12-22:
- Split edge at 2.5° tested (`results/aoMaps_split2p5`, now in the
  Trash): no meaningful change (RMS 0.0279 → 0.0278; subject densities
  r ≥ 0.996); edge kept at 3°. With the current model the residuals by
  eccentricity are within ±0.007 log10 everywhere from 1.6° to 6.6°; a
  small dip remains at 3.2–4.6° (−0.005 to −0.007).

## Aim 2: polar density model (2026-12-22)

Code: `aoDensityModel` (model), `aoPolarCells` (polar binning),
`fitAOPolarModel` (one subject), `fitAOPolarModelAll` (all subjects →
`results/polarModel/group/polarModelFits.csv/.mat/.png`),
`summarizeModalityOverlap` (modality ratios → `modalityOverlap.csv`).

**Model (decided by the user):**
D(e,θ) = [a1·exp(−e/τ1) + a2·(1 + e/e0)^(−k)] · (1 + Σ Ak(e)·Fk(θ)), with
F = cos θ (N−T), sin θ (S−I), cos 2θ (H−V), cos 4θ (meridian−oblique),
fixed phase, and Ak(e) = αk + βk·log10(e): 13 parameters, 12 fitted
(e0 fixed at 0.5°; see "Eccentricity tail" below). Fitted in
log10 to the median of polar cells (30 log-ecc bins 0.2–7° × 24 angle
bins of 15°, ≥5 grid points; ~380 cells per subject), each cell weighted
equally, lsqnonlin with 5 starts.

Why: across subjects, BIC favoured the double exponential over a pure,
curved or shifted power law in 76% of subjects (power law overshoots
+0.05 log10 near 0.27°), and eccentricity-dependent polar amplitudes
over constant ones in ~80%. Cells are spatially correlated, so BIC
overstates the evidence. Beyond ~2.5° only the arms have data, so cos 4θ
is not separable from the level there and oblique predictions are
extrapolation.

**Modality offsets (decided by the user, fixed across subjects).** With
the double exponential, residuals stepped at the band edges (+0.018 at
0.55°, +0.034 log10 at 3°). An earlier test with a straight log-log line
had shown no offsets, but the line's curvature misfit cancelled them.
Options compared:
- Fitted per-subject offsets (fovea ×1.07, split ×0.90) removed the
  steps but absorb real differences: they reshuffled subjects' density
  at 5° (r = 0.82 vs fixed) and the split offset correlated −0.38 with
  the subject's own 5° density.
- **Chosen:** fixed ratios measured where the modalities overlap on the
  same cones (`summarizeModalityOverlap`): fovea/confocal ×1.046 (35
  subjects with ≥50 overlapping points), split/confocal ×0.945 (1.5–3°,
  49 subjects). Fovea and split data are divided by these before
  fitting, so the fit is on the confocal scale (11018_OS included).
  Steps: 0.55° 0.018 → 0.004; 3° 0.034 → 0.016. The leftover 3° step is
  confocal reading high as it nears 3°. A subject's own split/confocal
  ratio is reliable (horizontal vs vertical arms r = 0.73) but varies
  little (SD 0.012 log10, ~3%), against a between-subject SD of ~11% in
  density beyond 3°.

**Oblique taper (decided by the user 2026-12-22):** damp the variation
between the cardinal meridians where only meridian data exist. The cos 4θ
term becomes A4(e)·[w(e)·cos 4θ + 1 − w(e)], with w a raised-cosine
taper from 1 at 2.2° to 0 at 3.2° (`obliqueTaperDeg` in
`aoDensityModel`). Since cos 4θ = 1 on the meridians, meridian values are
unchanged. Range chosen from coverage: oblique cells (≥22.5° from a
meridian) fall from 578 at 2.0° to 57 at 2.9°, across subjects. Effect:
median RMS unchanged (0.0279); meridian densities at 4° r ≥ 0.998 with
the untapered fit; angle-mean density at 4° rises 1,197 → 1,284 because
the obliques no longer dip below the meridians. `meanDensity_*` in
polarModelFits.csv is now the model averaged over 0–359°.
**Periphery taper (decided by the user 2026-12-22):** damp polar
variation beyond the data. In `aoDensityModel` (`peripheryTaperDeg`,
default [7 14]): the amplitudes are evaluated at min(e, 7°), so their
log-linear trends stop at the edge of the data, and the variation around
the angular mean is multiplied by a raised-cosine taper from 1 at 7° to 0
at 14°, so density is independent of angle beyond 14°. The angular mean
is kept. Fits and every derived value within 7° are identical to before.
Figure `10_extrapolation` shows the model to 20°.

**Central taper (stated by the user 2026-12-22):** all density functions
must reach the same value at e = 0. Before, the amplitudes were
α + β·log10(e), which diverge as e → 0. In `aoDensityModel`
(`centralTaperDeg`, default [0 0.2]) the whole polar modulation is
multiplied by a raised-cosine taper from 0 at e = 0 to 1 at 0.2°, and the
amplitudes are evaluated at max(e, 0.2°). At e = 0 density is a1 + a2 in
every direction (checked: zero spread across angle in all 50 subjects).
The innermost fitted cell is at 0.27°, so fitted values and parameters
are identical to before. The taper's shape inside 0.2° is an assumption:
for the median subject the spread across angle falls from 18.7% at 0.2°
to 9.4% at 0.1° and 0 at the centre (median a1 + a2 ≈ 12,400
cones/deg²).

**Eccentricity tail (decided by the user 2026-12-22).** The double
exponential's outer term has log-log slope −e/τ2 (τ2 ≈ 7°), so beyond the
data it steepened without limit: ~130 cones/deg² at 20° against ~460 for
Curcio et al. (1990, nasal). Inside the data it agreed with Curcio (3–7°
slopes −0.6 to −1.0 vs −0.6 to −0.8). Compared on all subjects:
- exp + power law a1·exp(−e/τ1) + a2·(1 + e/e0)^(−k): RMS 0.0272, best
  fit at 4–7°, tail near Curcio (nasal 699/518/395 at 10/14/20° vs
  718/558/476);
- double exp + floor: RMS 0.0272, overshoots (~700 at 20°), floor 0 in
  7 subjects;
- double exponential: RMS 0.0279.
Chosen: exp + power law. Fitted freely, e0 and k trade off (e0 at its
bound in 14 subjects, k in 8), so e0 is fixed at 0.5° (median of the free
fits; `e0Deg` in `fitAOPolarModel`). Cost: per-subject RMS +0.0002
median. Then k is well determined: median 0.71 (IQR 0.67–0.81, range
0.43–1.04), so each subject's peripheral slope is −k. Group density at
20° ≈ 384 (IQR 300–474) vs Curcio 367–476 across meridians.

**Results (50/50 fitted, all converged; exp + power law, e0 = 0.5°):**
median RMS 0.0274 log10. Medians: a1 6,767, τ1 0.55°, a2 5,589, k 0.71;
mean density at 1° 3,772 cones/deg². Polar amplitudes at 1°: cos 2θ
+0.070 (horizontal > vertical, shrinking outward), cos 4θ +0.040 (rising
outward), cos θ +0.023 (nasal > temporal, rising outward), sin θ +0.009.

## Figures (2026-12-22)

`plotAOModelGroup` (group, 10 figures → `results/polarModel/group/`) and
`plotAOSubjectModel` (one per subject → `results/polarModel/subjects/`), following
the prior code's figure set. Group "data" is the mean over subjects of
each polar cell (cells with ≥5 subjects); group "fit" is the mean of the
subjects' fitted log density, so both are averaged the same way. For the
Curcio et al. (1990) reference, add rgcDisplacementMap/code to the path;
its loader uses a path relative to that project's root (and ignores a
passed file name in one call), so plotAOModelGroup calls it from there.

Observations from the figures:
- The group residual image shows structure the model does not capture:
  superior ~1–2° reads ~0.03 log10 below the fit, nasal-inferior
  1.5–2.5° above it.
- Curcio et al. (1990) lies near the upper edge of the subject fits
  inside 1° and has a steeper drop at 2–4° on the temporal and inferior
  meridians than any subject's fit. Beyond 7° the group model (figure
  10) follows Curcio to 20°.
- Cones within 0.3–6°: about 145–220 thousand across subjects.

## Aim 3: cortical magnification (2026-12-22)

The user does not trust the bayesprf gear's own CMF output
(`*_cmfResults.mat`, whole-area surface areas only); it is not used.
Method follows Benson's tutorial (README "Aim 3"). Data per subject:
midgray from native white + pial (hcp-struct analysis), inferred maps
(labels; benson17 prior, gear given vertices ≤ 8° only:
`max-input-eccen` 8), empirical forwardmodel pRF maps (R² ≥ 0.1).
Stimulus extent (from github.com/gkaguirrelab/tomeSpatialStimuli, commit
3811a7d, pointed to by the user): `playStimulus` → `play_pRF(saveInfo)`
with default display (UPenn SC3T: screen 69.7347 × 39.2257 cm, 1920 ×
1080 px, square 0.0363 cm pixels, viewing distance 106.5 cm); bar images
from `make_bars` defaults (`propScreen` 1: circular aperture of radius
540 px = half the screen height = 19.61 cm), drawn at native size.
Aperture radius = atan(19.61/106.5) = **10.4°**. Bars are 1/4 of the
radius wide (2.6°), 8 directions, 16 s sweeps, TR 0.8 s. A grey
fixation mask 0.75° in diameter (central 0.375°) was drawn on every
frame. Assumes the stored `pRFimages.mat` was made with the `make_bars`
defaults (not checked). Empirical eccentricities run out at 11–12°
because pRF centres can be fitted beyond the aperture edge. The CMF
analyses use vertices ≤ 10° (inside the aperture), fit 1–6° and plot
1–8°.

Group results (n = 42, last run 2026-12-22):
- Moving-ring CMF, empirical maps, V1 median follows Horton & Hoyt from
  2–5°, lies between Dougherty 2003 and Duncan & Boynton 2003, matches
  Harvey & Dumoulin at 4°; lower than H&H at 1° (usual for fMRI). Fit
  (A/(e+e2))² over 1–6° (the user's choice, 2026-12-22; was 1–7°, which
  gave V1 A 19.4, e2 1.6): V1 A 18.1 mm [IQR 16.6–20.0], e2 1.30°
  [0.91–2.01] (H&H 17.3/0.75; Schira 2007 19.2/0.77). V2 A 11.6, e2
  0.26; V3 A 13.2, e2 0.47; hV4 A 11.7, e2 0.69. e2 hits 0 for 8 V2, 4 V3
  and 4 hV4 subjects (more than with 1–7°: a shorter range constrains e2
  less). Median V1 rms log residual 0.10.
- **Why V1 CMF turns up at ~6° (checked 2026-12-22).** Not a
  moving-ring artefact: at a 7° query the ring spans 6.5–7.5° (group
  median), far from the 10° selection limit. Fixed 0.5° annuli with no
  eccentricity limit show the same thing: empirical V1 CMF flattens at
  ~6°, rises to 8.2 mm²/deg² at 7.75° (about twice H&H, 4.1), then falls
  below H&H beyond ~10.5°. Against each subject's own (A/(e+e2))² fit
  to 1–5°, V1 has a median +387 mm² (+32%) too much area at 5.5–9°
  (41/42 subjects). It is in all three map sources (inferred: a sharp
  peak at 6.5–7.5°). Alongside: R² falls from 0.47 at 8.25° to 0.06 at
  9.25°, and fitted pRF size falls from 1.3° at 7° to 0.85° at 8–10°
  where it should keep rising. Most likely cause: the stimulus-edge
  effect. The aperture radius is 10.4° and bars are 2.6° wide; a pRF
  near the edge sees only its inner part stimulated, so its fitted
  centre is pulled inward and its size shrinks. Cortex that represents
  ~8–11° is then assigned 6–9°, piling extra area there. The inferred
  maps cannot correct this (gear input limited to 8°, and its data near
  8° are the biased ones). Not proven: the 9–12° range is not clearly
  depleted relative to the 1–5° extrapolation, and a decisive test
  would simulate pRF fits to the real aperture. Practical consequence:
  trust CMF to ~5.5–6°, so the fit range is now 1–6°.
- Inferred maps agree with empirical for V1–V3; hV4 inferred CMF falls
  steeply beyond 2° (template-driven; e2 = 0 for 39/42).
- Surface area within 7° (inferred labels, both hemis): V1 2409 ± 382,
  V2 2269 ± 299, V3 2313 ± 388, hV4 ~1470 mm². V1/V2 within the
  published range (Benson 2022 2580/2470; Himmelberg 2023 2129/2067);
  V3 larger than published (2100/1680), likely because the template V3
  label extends further than hand-drawn boundaries.
- Polar angle. Sector CMF (empirical) peaks at the HM and dips at both
  VMs in V1, but this mostly reflects measured angles being pulled away
  from the meridians (noise), which is what the wedge method avoids.
  Distance-based V1 wedges (empirical): HVA median +28% (±15°) / +25%
  (±25°; positive in 40/42 subjects); VMA ≈ 0 (median +3 / −10, IQR
  ±40–50). Published: HVA ~65–80%, VMA ~30–80%. Inferred maps give HVA
  and VMA ≈ 0, as expected if the template is symmetric about the
  meridians. With ±15° wedges, about half the stripes near the vertical
  meridians have too few straddling edges and take their wedge width
  from other stripes. (Numbers from the rerun after the wedge-fill fix
  below; the first run gave +30 / +27.)
- **Cleaned maps (`cleanRetinotopy`, 2026-12-22).** MATLAB port of
  neuropythy `clean_retinotopy` (neuropythy commit 0c709ce), called as
  in the tutorial. Checked on TOME_3001 lh (7727 vertices, V1–V3 ≤ 12°)
  against neuropythy itself (installed in a scratch venv): every term,
  the total potential and its gradient agree to machine precision. Two
  neuropythy details found while matching, both replicated: its
  `visual_area_field_signs` table has integer keys (1 V1 −1, 2 V2 +1,
  3 V3 −1, 4 hV4 +1, …), so the tutorial's integer labels do get
  per-area field signs; and `Tesselation._order_neighborhood` gives some
  boundary vertices an empty neighbourhood (138 of 273 in the test),
  which changes the rt term. Field signs after cleaning are right in
  both hemispheres (V1 ~95% negative faces, V2 ~93% positive). Cleaning
  42 subjects (V1–hV4, inferred eccentricity ≤ 12°) takes ~6 min;
  cached in `results/cmf/cleaned/`.
  Results with cleaned maps: CMF vs eccentricity close to empirical
  (1–6° fits: V1 A 19.8, e2 1.44; V2 12.2/0.19; V3 13.4/0.39; hV4
  11.2/0.43; inferred V1 19.6/1.64),
  slightly higher near 1° (no vertices dropped for low R²). Wedge
  asymmetries become strongly negative (HVA −38%, VMA −84% at ±15°).
  This is an artefact: only ~2% of V1 vertices have |angle| < 15° in
  either the empirical or the cleaned map, so the wedge-edge isoline
  barely exists, and the few crossings can lie far from the border (one
  cleaned TOME_3001 lh stripe: 29.7 mm against 1–2 mm); the mean
  distance follows them. Cleaning does not pull V1 angles toward the
  vertical meridians. The wedge asymmetries (all sources) are not
  trustworthy in these data as implemented.
- Wedge fill fix (2026-12-22): stripes without enough straddling edges
  were filled by linear extrapolation (the comment said nearest value),
  which could run away; now linear interpolation inside the measured
  stripes and the nearest measured value outside.
- Possible reasons the asymmetries are weak: (1) wedges are measured
  from template-derived V1/V2 borders, not hand-drawn ones (Benson 2021
  drew them by hand); (2) V1 pRF angles rarely come within 15–20° of
  the vertical meridians (5th percentile of |angle| ~20°), and cleaning
  does not change that; (3) the mean-distance wedge width is sensitive
  to stray isoline crossings.
- **Cleaning: MATLAB port vs neuropythy end to end (2026-12-24).** The
  full neuropythy `clean_retinotopy` run on TOME_3001 lh finished. Same
  potential, but scipy's optimiser goes further: final potential 0.0413
  (Python) vs 0.0440 (MATLAB). Python moves points more (median change
  in angle from the measured map 3.5° vs 2.3°). MATLAB vs Python cleaned
  maps differ by median 1.45° in angle (90th pct 6.7°) and 0.16° in
  eccentricity; V1 area 4–8° is 710 vs 829 mm² (1–2°: 126 vs 112; 2–4°:
  320 vs 341). So the port's potential is exact but its optimisation
  stops short of neuropythy's; matching it needs more or different
  iterations (not done). Scripts: scratchpad `clean/np_full.py`,
  `clean/cmp.m` (scratchpad may be cleared).
- **Data-driven V1/V2 borders (2026-12-23, `estimateV1Border`).** The
  user chose data-driven borders over a drawing tool, and asked how much
  the Bayesian-inferred borders (data + anatomical prior) disagree with
  empirical ones. Method: sign of each face's signed visual-field area
  (empirical x, y; R² ≥ 0.1, weighted by the face's smallest R²),
  smoothed along the mesh by normalised neighbour averaging (FWHM 5 mm);
  within inferred V1 ∪ V2 at ≤ 10°, V1 = negative field sign, only
  within 5 mm (mesh distance) of the inferred border; largest piece
  overlapping inferred V1 kept, holes filled. Flat maps (sphere.reg,
  azimuthal projection) in `results/cmf/borders/`. Results, 84
  hemispheres, 1–8° by inferred eccentricity:
  - V1 area per hemisphere 1261 (inferred) vs 1260 mm² (field sign),
    median change −1.6%, median |change| 4.0%, range −12.6 to +14.8%.
    Dice median 0.95 (IQR 0.93–0.96, min 0.84). Subject V1 area (both
    hemispheres) r = 0.97 between the two; SD across subjects 381 vs
    392 mm², SD of the difference 98 mm².
  - Border displacement (inferred border vertex → field-sign border):
    no systematic shift (median 0 in every band, except ventral 1–2°
    +0.6 mm, V1 larger). Median |shift| 0–0.9 mm (edge length
    0.88 mm, so mostly within one edge); 90th percentile 2–3.4 mm;
    12–24% of border vertices move > 2 mm, most in the dorsal border.
    Per-hemisphere mean shifts mostly within ±2 mm, a tail to +6 mm
    dorsally (TOME_3023 lh dorsal +11.6 mm: field-sign V1 grew to the
    cap and beyond).
  - Without the 5 mm cap: median |area change| 4.8%, range −37.5 to
    +12.5%, Dice min 0.72. The big losses (TOME_3040 lh −37.5%,
    TOME_3036 lh −25%, TOME_3039 rh −14%) come from noisy patches of
    positive field sign deep inside V1, where the polar angle is flat;
    they cut V1 in two and are not real borders. Hence the cap.
    Smoothing FWHM 3/5/8 mm changes little (median |area change|
    4.2/4.8/4.6%, Dice 0.93/0.94/0.94, uncapped).
  - The field-sign border carries its own noise (no split-half data to
    measure it), so these numbers bound the disagreement rather than
    measure the inferred border's error.
  - Wedge asymmetries with field-sign borders barely change (median,
    positive of 42): empirical ±15° HVA +31% (35), VMA −0.5%; ±25° HVA
    +32% (42), VMA +5.5%; inferred ±25° HVA +18%, VMA +1.6%; cleaned
    still strongly negative. The border is not why the asymmetries are
    weak; the compression of V1 polar angles away from the vertical
    meridians is the likelier cause.
- Not implemented from the tutorial: the triangle and ellipse methods
  (they use the cleaned maps, which now exist; the tutorial calls them
  noisy).

## Asymmetry comparison with NYU and HCP (2026-12-24)

The user asked what features of our data make the polar-angle
asymmetries weak, using published datasets. Downloaded (user approved,
into git-ignored `results/external/`, moved on 2026-12-25 to
`TOME_c2cx/externalData/`): parts of the NYU Retinotopy
Dataset (OpenNeuro ds003787, from the openneuro.org S3 bucket; 2.5 GB:
`derivatives/prfanalyze-vista` mgz, `ROIs`, per-hemisphere
`bayesian_inference_maps`, FreeSurfer white/pial/sphere.reg, top-level
files) and Benson 2021's `DROI_table.csv` and `v1_summary_table.csv`
(OSF 5gprz, md5 checked). HCP pRF results (OSF bw9ec, 1 GB) not
downloaded. Script: scratchpad `ext_dl/fetch.py` (may be cleared).

NYU conventions, checked against the data: vistasoft y is positive
downward (neuropythy angle = atan2d(x, -y); with y up the V1 field sign
comes out positive); the inferred angle is unsigned 0–180 in both
hemispheres (negated for rh in `loadNYUSubject`). 43 subjects
(wlsubj000 and the average are group entries). NYU mesh edges 0.69 mm
(TOME 0.88). The NYU inferred maps look odd in V1: 19% of vertices
within 15° of the UVM against 10% of the LVM, and inferred-map wedges
give HVA about −100%; the inferred-map results for NYU are not usable.
The wedge HM line and the dorsal/ventral split always come from the
inferred angle, which may also distort NYU wedges.

Results (median over subjects; wedges on empirical maps, 1–7°, both
hemispheres; `results/cmf/comparison/asym_byWidth.png`):

| | ±10° HVA / VMA | ±20° | ±30° |
|---|---|---|---|
| HCP 7T, hand-drawn (Benson 2021 table, n=163) | 73 / 104 | 57 / 47 | 47 / 22 |
| NYU 3T, hand-drawn (our code, n=43) | 85 / −4 | 60 / 1 | 48 / 7 |
| NYU, inferred borders | 51 / 4 | 33 / 6 | 33 / 23 |
| NYU, field-sign borders | 40 / −32 | 29 / −16 | 22 / −12 |
| TOME, inferred borders (n=42) | 22 / −12 | 23 / −18 | 21 / −16 |
| TOME, field-sign borders | 27 / −11 | 30 / −3 | 22 / −9 |

- Our code with hand-drawn borders on NYU reproduces HCP's HVA at every
  width. Automatic borders (inferred or field-sign) on the same NYU maps
  give about half (±20°: 60 → 29–33). Inferred V1 is 25% larger than
  hand-drawn V1 in NYU (1–8°; Dice 0.84): about 110 mm²/hemisphere is
  cortex the raters called V2 (inferred dorsal border ~3.3 mm further
  out), ~200 mm² lies outside the drawn ROI. Field-sign borders sit
  closer to the drawn ones (~0.5 mm) but still give low HVA.
- With the same (automatic) borders TOME's HVA is about 2/3 of NYU's
  (±10°: 22 vs 51; ±20°: 23 vs 33; ±30°: 21 vs 33).
- Wedge areas (`asym_wedgeAreas.png`): TOME's HM wedges match HCP's
  (±10°: 365 vs 307 mm²; ±30°: 808 vs 863); TOME's vertical-meridian
  wedges are larger (±10°: UVM 147, LVM 136 vs HCP 37, 114; ±30°: 339,
  303 vs 248, 293). The weak TOME HVA comes from too much area counted
  near the vertical meridians, especially the UVM. NYU's ±10° HM wedge
  (768 mm²) is inflated, larger than its ±20° wedge, probably stray
  isoline crossings in the noisier raw NYU maps (and/or the odd NYU
  inferred HM line).
- VMA: only HCP shows the published positive VMA. NYU with hand-drawn
  borders through our code gives ~0 (Himmelberg 2021 reported ~+30 with
  their pipeline), so VMA failure is at least partly our wedge method,
  not TOME's data.
- Map features (`asym_mapFeatures.png`, `mapFeatures.csv`): coverage near
  the meridians is the same in TOME and NYU (within 15° of UVM 3.9% vs
  3.4%, of LVM 7.2% vs 8.6%; 2nd/98th percentile 11°/174° vs 11°/176°),
  so meridian compression is not specific to TOME. TOME maps are
  smoother than NYU's (median |Δangle| 2.65 vs 3.44 deg/mm, smoother
  than the inferred template's 2.83), agree with their inferred maps
  far more closely (median 3° vs 34°), and have higher R² (0.72 vs
  0.61). Cause found on Flywheel (2026-12-24; see "Provenance of the
  TOME pRF maps" below): the pRFs were fitted on 32k CIFTI
  grayordinates with 2 mm FWHM surface smoothing and linearly
  interpolated to the native mesh, and bayesprf ran with scale 100.
- Smoothing NYU maps (2/4/6 mm FWHM) moves angles away from the
  meridians (UVM fraction 3.4 → 0.2%) but *raises* HVA (hand-drawn ±20°:
  60 → 82 → 96 → 119), so smoothing does not explain TOME's low HVA.

Interpretation: two factors. (1) Border placement: automatic V1/V2
borders roughly halve HVA in the same data; TOME has only automatic
borders. (2) TOME's data/maps give ~2/3 of NYU's HVA with the same
borders, via larger vertical-meridian wedges; smoothing is ruled out as
the cause, so the remaining candidates are TOME's pRF fitting/resampling
pipeline, data quality per run, and the smaller stimulus (10.4° vs
12.4°). VMA is not reproduced by our wedge code even on NYU.

## Provenance of the TOME pRF maps (Flywheel, 2026-12-24)

Traced for TOME_3001 through the Flywheel job records (the chain is the
same gears for every subject; configs of other subjects not checked):

- `bayesprf` 0.2.5 (analysis 5dc8786f…): inputs `TOME_3001_maps_nativeMGZ.zip`
  from the forwardmodel analysis below and the hcp-struct zip. Config:
  prior benson17, `scale` **100** (strength of the functional forces
  relative to the anatomical prior; neuropythy's default is 20, so the
  template is warped hard toward the data), weight-min 0.1,
  max-input-eccen 8, field-sign-weight 1, radius-weight 0.25,
  max-steps 2500, max-step-size 0.02, clean false.
- `forwardmodel` 0.4.8 (5dbf12ea…, "prfTimeShift", 2019-11-03):
  `dataFileType` cifti, `dataSourceType` icafix, modelClass
  prfTimeShift (outputs include a compressive exponent `expt`, gain,
  HRF shift), `averageAcquisitions` 1 (the 4 runs averaged before
  fitting), modelOpts pixelsPerDegree 5.1751, screenMagnification 0.98,
  polyDeg 5, hrfParams [0.8562 0.1350 −0.2175]; stimulus
  `pRFStimulus_108x108x420.mat` (108 px / 5.1751 = 20.9° wide: radius
  10.4°, consistent with the stimulus code); mask
  `all_visual_areas_mask.nii`; TR 0.8 s.
  The gear converts the CIFTI fits to native-surface MGZ with
  neuropythy `hemi.interpolate(hemis['lh_LR32k'], [x, y])`
  (`code/utilities/interpolate_cifti.py` in gkaguirrelab/forwardModelWrapper,
  current master; 0.4.8 not checked): x and y are interpolated
  (linear by default) from the 32k fs_LR mesh to each native vertex.
- `hcp-icafix` 0.1.5: 4 runs (RETINO PA run1, run2, AP run3, run4),
  FIX classifier HCP_hp2000, high-pass 2000, RegName FS.
- `hcp-func` 0.1.4 per run: HCP minimal preprocessing v4.0-alpha
  fMRIVolume + fMRISurface. In the gear's `run` script at tag 0.1.4
  (github.com/flywheel-apps/hcp-func): FinalfMRIResolution 2,
  GrayordinatesResolution 2, LowResMesh 32 (32k fs_LR, ~2 mm vertex
  spacing), SmoothingFWHM = 2 mm; not configurable in the gear.

Consequences:
- The native-surface "empirical" maps carry no detail finer than the
  32k mesh plus 2 mm smoothing; native vertices (0.88 mm edges) inside a
  32k triangle are linear blends. This is why TOME maps are smoother
  than NYU's (fitted per native vertex) and smoother than the inferred
  template. Neighbouring native vertices are not independent samples.
- `scale` 100 explains why the TOME inferred maps sit within ~3° of the
  empirical maps (NYU: ~34°) and why field-sign and inferred borders
  agree so well in TOME (Dice 0.95): TOME's "inferred" borders are
  close to data-driven ones, not an anatomical prior. They should
  behave like NYU's automatic (inferred/field-sign) borders, not like
  hand-drawn ones — consistent with the comparison above.
- Benson 2021's HCP analysis was also on 32k meshes (their inferred
  maps are `native32k`), with strong asymmetries, so the 32k sampling by
  itself does not prevent them. Smoothing NYU maps raised HVA. So
  neither explains the weak TOME HVA alone; the automatic borders are
  the main identified cause, with a residual data difference.
- The wedge analysis was rerun on the 32k maps themselves; see next
  section.

## TOME wedges on the 32k fs_LR mesh (2026-12-24)

- Data (downloaded from Flywheel at the user's request into each
  `retinotopicMaps/<s>/`): `<s>_maps_cifti.zip` (forwardmodel pRF maps:
  cartX, cartY, eccen, sigma, R2 as dscalar CIFTI) and `surf32k/` (the
  hcp-struct T1w 32k_fs_LR white, pial, midthickness, inflated,
  very_inflated, atlasroi and the MNI sphere, both hemispheres). IDs in
  `retinotopicMaps/flywheel_32k_manifest.json`.
- Code: `readCifti`, `readGifti` (no toolbox needed),
  `loadTOME32kSubject` (dataset "tome32k"; midgray = mean of white and
  pial; inferred maps from bayesprf's `*_cifti_maps.zip`),
  `computeSubjectCMF(..., dataset="tome32k")`, and a TOME32k block in
  `runAsymmetryComparison(datasets=...)` (other datasets' rows are kept
  from the saved results).
- Conventions: cartX + right, cartY + up, so angle = atan2d(cartX,
  cartY) (neuropythy). The CIFTI empirical `angle` map uses another
  convention and is not used. The inferred CIFTI angle is unsigned;
  negated for rh. Empirical values exist only inside the forwardmodel
  mask (about 4,000 of 32,492 vertices per hemisphere).
- 32k mesh: 2.4 mm mean edge (native 0.88); V1 has about 220 vertices
  per hemisphere at 1–8° with R² ≥ 0.1 (native about 1,680). V1 area at
  1–7° is 4.6% smaller than native (median ratio 0.954).
- Map features are otherwise unchanged (fraction within 15° of UVM
  0.040, LVM 0.067; angle gradient 2.61 deg/mm; median R² 0.74).
- Matched wedges, median HVA / VMA (% , 1–7°):

  | | ±10° | ±20° | ±30° |
  |---|---|---|---|
  | HCP 7T, drawn | 73 / 104 | 57 / 47 | 47 / 22 |
  | TOME native, inferred | 22 / −12 | 23 / −18 | 21 / −16 |
  | TOME 32k, inferred | 37 / −22 | 43 / −28 | 40 / −14 |
  | TOME 32k, field-sign | 36 / −51 | 37 / −37 | 34 / −23 |

- So the 32k mesh raises TOME HVA from about 22% to about 40% (39/42
  positive at ±20°), most of the way to NYU with automatic borders
  (33–51%) but still below hand-drawn HCP/NYU (57–85%). The rise comes
  mostly from smaller vertical-meridian wedges (±20°: UVM 197, LVM 135
  mm², native 228, 215); HM falls less (530 vs 615).
- VMA gets more negative on 32k (LVM wedges shrink most). With ~2.4 mm
  edges a ±10° wedge is about one vertex wide, so these are coarse;
  the VMA failure of the wedge method on NYU (above) applies here too.
- Interpretation: interpolating the 32k fits onto the native mesh
  widened the vertical-meridian wedges (native vertices near the
  border are blends that rarely reach the meridian), which explains
  part of the weak native HVA. The rest is the automatic borders.

## CNN visual-area labels tested on NYU (2026-12-24)

- Tool: Benson, Song, Chen, Miyata, Takemura & Winawer (2025, bioRxiv
  10.1101/2025.05.16.654503), U-Net CNNs trained on HCP 7T hand-drawn
  V1–V3 labels (4 raters), bounded at 7°. The user first attributed
  such tools to Mark Schira; no Schira CNN paper was found.
- Code: `github.com/noahbenson/visual-autolabel` (commit d89fa8e),
  cloned to the scratchpad; weights from OSF c49dv in
  `TOME_c2cx/externalData/benson2025_osf_c49dv/models/{anat,func,fnyu}_area`
  (md5 checked). Runner: `code/python/run_visual_autolabel_nyu.py`
  (the project's only Python; environment in its header). It writes
  `results/cmf/nyu/cnn/<s>/{lh,rh}.<model>_varea.mgz`; `addCNNLabels`
  reads them as `h.altLabels.cnn_<model>`; `cmfMeridianWedges` takes
  `borders="cnn_<model>"`; `runAsymmetryComparison` adds them for NYU.
- Extra NYU files downloaded for it (same approval; now in
  externalData/nyu_ds003787):
  `freesurfer/<s>/surf/{lh,rh}.{curv,sulc,thickness,sphere,area.mid}`,
  `mri/ribbon.mgz`.
- Runner workarounds: feature images built in-process (macOS spawn
  pickled the subject and tried to load absent label files);
  neuropythy's subject-folder check skipped (no label/ dir).
- Models: `anat` (anatomy only), `func` (anatomy + pRF, HCP-trained),
  `funcYup` (`func` with NYU's y flipped to point up), `fnyu` (`func`
  retrained on 34 NYU subjects; held out: wlsubj116, 007, 104, 091,
  094, 120, 046, 109, 019).
- **The paper fed NYU's y as stored (vistasoft, y down) to the
  HCP-trained pRF model** (`NYUImageCache.load_subject` uses x.mgz,
  y.mgz directly). That model then finds almost no V1 (Dice 0.20, V1
  area 0.25× drawn). With y flipped it works (Dice 0.86). This likely
  explains the paper's "relatively poor" transfer to NYU. The same
  loader's `prf_scaled_x/y` are set to scaled eccentricity, not x/y
  (unused). Worth telling the authors.
- V1 agreement with hand-drawn, median Dice (all 43 / 9 held out):
  inferred 0.84/0.86, field-sign 0.84/0.85, anat 0.88/0.90, funcYup
  0.86/0.86, fnyu 0.95/0.94. V1 area relative to drawn: inferred 1.25,
  field-sign 1.18, anat 1.10, funcYup 0.89, fnyu 1.00.
- NYU V1 HVA / VMA (%), median, 1–7°:

  | Borders | ±10° | ±20° | ±30° |
  |---|---|---|---|
  | hand-drawn | 85 / −4 | 61 / 1 | 48 / 7 |
  | inferred | 51 / 4 | 33 / 6 | 33 / 24 |
  | CNN anat | 51 / −20 | 40 / −33 | 37 / −17 |
  | CNN funcYup | 61 / −6 | 46 / 6 | 34 / 11 |
  | CNN fnyu | 80 / −16 | 66 / −9 | 54 / 8 |

- Per-subject HVA at ±20° against hand-drawn: fnyu r 0.92 (all), 0.91
  on the 9 held out (median difference +7); funcYup r 0.79 (all), 0.31
  held out, median −13; anat r 0.78, median −22; inferred r 0.71,
  median −24.
- Conclusions:
  - A CNN trained on a dataset's own hand-drawn labels reproduces the
    hand-drawn asymmetries, held-out subjects included. That supports
    the theory that the TOME/automatic-border gap is about borders.
  - The HCP-trained pRF model (usable on TOME without retraining)
    recovers only about a third of the gap on NYU (46% vs 33% inferred
    and 61% drawn at ±20°), with weak per-subject agreement on held-out
    subjects. Applied to TOME it would probably raise HVA somewhat but
    not to hand-drawn levels.
  - The TOME equivalent of `fnyu` would need hand-drawn TOME labels
    for fine-tuning (NYU used 34; fewer may do).
  - VMA is not fixed by any border source (see the NYU wedge VMA
    failure above).

## CNN visual-area labels on TOME (2026-12-25)

- Inputs downloaded from Flywheel at the user's request ("Run both CNNs
  on TOME") into each `retinotopicMaps/<s>/`: `surf/{lh,rh}.{thickness,
  area.mid,sphere}` and `mri/ribbon.mgz`, from the subject's own folder
  `T1w/<s>/` of the hcp-struct zip (the zip also holds fsaverage and
  EC_average copies with the same names: match the subject folder).
  IDs and sizes in `retinotopicMaps/flywheel_freesurfer_extra_manifest.json`.
- Runner: `code/python/run_visual_autolabel_tome.py` (NYU classes with a
  TOME loader). pRF inputs from `empiricalPRF/` native maps: x = ecc
  sin(angle), y = ecc cos(angle). Models: `anat`; `func` (HCP-trained, y
  up as HCP); `fnyu` (NYU-retrained, y down as in its training).
  Labels in `results/cmf/cnn/<s>/`. Reading the inputs from the Dropbox
  folder ran at 8% CPU (51 min for one subject); copied to scratch, 6
  workers took 35 min for 41 subjects.
- `addCNNLabels` maps native labels to the 32k mesh (nearest native
  midgray vertex after a translation fitted by nearest-point offsets;
  median distance 0.48 mm, worst 1.01) and keeps only the largest V1
  piece (`keepMainV1`, default true).
- Detached V1 patches: `fnyu` on TOME in 53/84 hemispheres (29 over 50
  mm², largest 824 mm²); on NYU in 12/86 (none over 50 mm²). `func` on
  TOME 14/84, `anat` 3/84. The NYU model fragments on TOME: a sign of
  imperfect transfer. Removing the patches barely changes the medians.
- Flat maps (TOME_3002, 3007, 3020, 3028): the `fnyu` border follows the
  polar-angle reversal smoothly, as a rater would; TOME_3020 lh had a
  detached patch (now removed).
- V1 Dice (native): inferred vs fnyu 0.93, vs func 0.82, vs anat 0.86;
  func vs fnyu 0.84. CNN V1 is 4–6% smaller than inferred.
- TOME V1 HVA / VMA (%), median, 1–7°:

  | Mesh, borders | ±10° | ±20° | ±30° |
  |---|---|---|---|
  | native, inferred | 22 / −12 | 23 / −18 | 21 / −16 |
  | native, CNN func | 35 / 19 | 43 / 17 | 38 / 2 |
  | native, CNN fnyu | 60 / 19 | 53 / 17 | 48 / 9 |
  | 32k, inferred | 37 / −22 | 43 / −28 | 40 / −14 |
  | 32k, CNN func | 47 / 13 | 49 / −23 | 40 / −7 |
  | 32k, CNN fnyu | 73 / −2 | 76 / −18 | 58 / −6 |
  | HCP, hand-drawn | 73 / 104 | 57 / 47 | 47 / 22 |
  | NYU, hand-drawn | 85 / −4 | 61 / 1 | 48 / 7 |

- Per-subject HVA at ±20°: func vs fnyu r 0.59 (native), 0.56 (32k),
  fnyu higher by 9–20 points; inferred vs fnyu r 0.22 (native), 0.49
  (32k).
- Reading:
  - With CNN borders, TOME's group HVA reaches the published range
    (32k fnyu 58–76%, HCP 47–73%). On NYU, fnyu ran about 7 points
    above hand-drawn on held-out subjects, so some overshoot is
    possible.
  - The two CNNs agree only moderately subject by subject (r ≈ 0.6) and
    differ by 10–20 points in level. Individual HVA from either is
    uncertain without hand-drawn TOME labels to check against;
    group-level conclusions are firmer than individual values.
  - VMA stays near zero or negative on the 32k mesh; mildly positive
    (~17%) on native with CNN borders. Not trustworthy either way.

## Open questions for the user

- 2026-12-25: the user chose to hand-draw TOME borders and fine-tune the
  CNN on them, after a rater is trained to NYU-level accuracy. Built
  (README "Hand-drawn borders"): drawBorders, drawNextBorders,
  bordersToLabels, scoreDrawnBorders, borderTrainingSets,
  drawnBordersDir; shared pieces occipitalFlatMap (from plotV1Border),
  empiricalFieldSign (from estimateV1Border; output checked identical),
  readFsCurv, loadDatasetSubject. Tested headless (build, save, reopen,
  score); the interactive drawing itself has not been tried yet.
  - Sets: practice = 34 NYU subjects (feedback after saving), test = the
    9 subjects held out of fnyu training (no feedback), tome = 42.
  - Scoring within 7 deg inferred eccentricity. Fake-rater check (NYU
    labels scored against themselves) gives 1.00 / 0 mm / r 1. On the
    test set fnyu scores V1 Dice 0.92, V2 0.82, V3 0.75, border
    1.55 mm, HVA r 0.91, bias +7.3; inferred 0.83, 2.93 mm, r 0.71,
    bias -24.5.
  - Pass marks are provisional (V1 Dice >= 0.90, border <= 2 mm, HVA
    r >= 0.8, |bias| <= 10 at ±20 deg), about fnyu's level. NYU has one
    label set per subject, so there are no NYU inter-rater figures;
    HCP multi-annotator labels (neuropythy hcp_lines) would give them
    but are not downloaded (needs the user's OK). Fix the marks before
    the test set is drawn.
  - Drawings save to results/drawnBorders/<rater>/ (git-ignored, not
    backed up) unless the preference conesToCortex/drawnBordersDir is
    set; the user may want a backed-up folder.
  - Still to build: export of drawn TOME labels to the CNN's training
    format, and the fine-tuning run.

- Aim 3 (pending the user's choice, asked 2026-12-25): both CNNs now
  run on TOME (section above) and bring group HVA into the published
  range, but they agree only moderately per subject. Options: (a)
  hand-draw V1/V2 borders on 5–10 TOME subjects to check the CNNs and
  fine-tune `fnyu` on TOME; (b) accept group-level asymmetry results
  and use eccentricity CMF (not polar-angle asymmetry) for aim 4's
  individual differences. The user also raised fitting borders to
  Benson's asymmetries; agreed only as a sensitivity test (it would
  build the answer into the measurement).
- Re-fitting TOME pRFs without smoothing: recommended against for now
  (smoothing raised HVA on NYU; HCP results were also smoothed); a 3–5
  subject pilot from the unsmoothed hcp-func volume data is the option
  if wanted.
- Scratch state that may be gone after a restart: the Python env
  (`valenv`; recreate per `code/python/run_visual_autolabel_nyu.py`
  header), the visual-autolabel clone (commit d89fa8e), and the local
  TOME input copy used for speed (`tome_stage`; any copy of
  `retinotopicMaps/<s>/{surf,mri,empiricalPRF}` works). CNN outputs
  are in `results/cmf/cnn` and `results/cmf/nyu/cnn`.

- Who are AO subjects 11002_OS, 11101_OD and 11102_OD? They are not in
  `TOME-AOSO_SubjectInfo.xlsx`, so they have no TOME ID (see below).

## Subject IDs: AO ↔ fMRI (2026-12-22)

The user added two spreadsheets to the `TOME_c2cx/` root:
`TOME-AOSO_SubjectInfo.xlsx` (50 rows: AOSO_ID, TOME_ID, demographics,
refraction, acuity, axial length per eye) and `TOME_Sessions.xlsx` (the
MRI session log; sheets Data, Withdrawal, Data (2)).

- Of the 50 AO folders, 47 are in the sheet. **11002_OS, 11101_OD and
  11102_OD are not.** The sheet's other three IDs (11031/TOME_3043,
  11055/TOME_3013, 11061/TOME_3012) have no AO folder, though 11055 and
  11061 appear in the Fouriest `lut` with axial lengths that match the
  sheet. Axial length does not identify the three unlisted subjects with
  any sheet row (single-eye matches only, to different people).
- 39 subjects have both an AO folder and retinotopic maps. Maps also exist
  for TOME_3043, 3013 and 3012, whose AO data are not in
  `rawAdaptiveOpticsData`.
- Eight sheet subjects with AO data have no maps, and why:

  | AO | TOME | Reason (session log) |
  |---|---|---|
  | 11056 | 3006 | Withdrew at Session 1: claustrophobia |
  | 11018 | 3010 | Withdrew at Session 1: head too big for the coil |
  | 11077 | 3027 | Session 2 on 17 Nov 2017 (retino runs collected, repeated for movement; stopped during movie run 2) then withdrawn for movement. That session is not on Flywheel; only Session 1 is. |
  | 11097 | 3041 | No MRI session in the log or on Flywheel |
  | 11058 | 3047 | No MRI session in the log or on Flywheel |
  | 11060 | 3048 | No MRI session in the log or on Flywheel |
  | 11069 | 3049 | No MRI session in the log or on Flywheel |
  | 11084 | 3050 | No MRI session in the log or on Flywheel |

  The log's last entry is TOME_3046 (31 May 2019), but the log is
  incomplete after that (see TOME_3046 below); TOME_3047–3050 have no
  sessions on Flywheel either, so were probably enrolled for AO only.
- TOME_3045 and 3046 (checked 2026-12-22 across all Flywheel projects the
  key can see; only the tome project has them):
  - 3045: Session 1 (23 Apr 2019) and Session 2 (26 Apr 2019, 4 RETINO
    runs, bayesprf done). Matches the log.
  - 3046: Session 1 (10 Apr 2019); "Anatomical Scans" (31 May 2019: the
    log's Session 2 attempt, structurals only, per the log's note); and
    "Session 2" (14 Sep 2019, 4 RETINO runs, bayesprf done), which is not
    in the log. Our downloaded maps for 3046 come from the 14 Sep session.
- Session 1 count: the log has Session 1 rows for 45 TOME subjects. 3006
  and 3010 were cancelled, leaving 43 (the same 43 subjects as on
  Flywheel). 3027 was withdrawn for movement, which gives the 42 subjects
  with usable Session 1 data reported elsewhere; they are exactly the 42
  with retinotopic maps.
  3012 and 3040 each had one cancelled Session 1 attempt that was later
  repeated.
- TOME_3027's Session 2 retinotopy could exist on the scanner or an older
  archive if it is wanted; it was never analysed.
- The sheet's `Axial_Length_OD/OS` agree with the `lut` values checked
  (11055, 11061); `loadAOMaps` keeps using `lut`.

## Cortical retinotopic maps (downloaded 2026-12-22)

- Source: Flywheel flywheel.upenn.io, group `tome` (label "Connectome"),
  project `tome` (id 5a15f72fe108ff001bc0d2ca). Every analysis made by gear
  `bayesprf` v0.2.5 (Nov 2019, all complete): one per subject, in
  "Session 2" (TOME_3004 and TOME_3031: "Session 2b").
- 42 subjects, 15 files each, in `TOME_c2cx/retinotopicMaps/<subject>/`;
  `flywheel_bayesprf_manifest.json` there lists session/analysis IDs and
  file sizes.
- Not available: TOME_3027 has only a Session 1; TOME_3006, 3010 and 3041
  are not in the project at all (reasons in "Subject IDs" above). A wider
  search of all project analyses
  found no other pRF results apart from `analyzeprf` (3021, 3042),
  `forwardmodel` prfTimeShift runs and `retinotopy-templates` v0.1.0
  (40 sessions).
- Downloaded with the Flywheel Python SDK (`flywheel-sdk`, key in
  `~/.config/flywheel/user.json`, saved by the user Dec 2026); the
  `fw-beta` CLI has no download command. The SDK was installed in a
  session scratch venv that may be gone; recreate with
  `python3.12 -m venv <dir> && <dir>/bin/pip install flywheel-sdk`, then
  `flywheel.Client()` reads the key itself. Never ask the user to paste
  the key in chat. Useful calls: `fw.get_project('5a15f72fe108ff001bc0d2ca')`,
  `fw.get_analysis(id)`, `analysis.get_file_zip_info(name)` and
  `download_file_zip_member(name, member, dest)` (used to pull only
  `T1w/<subject>/surf/*` from the 2.9 GB hcp-struct zip). The bayesprf
  job's inputs (`fw.get_job(a.job.id).config['inputs']`) name the
  structZip and nativeMgzMaps analyses; IDs per subject are in
  `retinotopicMaps/flywheel_inputs_manifest.json`. Group IDs, not labels, work in paths: use `tome`, not
  `Connectome`.
- Not yet inspected: the contents of `*_cmfResults.mat`.
- Added 2026-12-24 (user's request): `<s>_maps_cifti.zip` and
  `surf32k/` for all 42 subjects (see "TOME wedges on the 32k fs_LR
  mesh").

## Upstream data problems

`UPSTREAM_DATA_FIXES.md` lists every problem found in the source files
(wrong fields, units, fovea-patch placement, montage artefacts, missing
files) as a to-do list for a separate correction effort, with the
workaround used here for each. Add to it when new problems turn up. The
code here keeps working with the files as they are.

## Data access notes

- The prior code's subject table is now at
  `TOME_c2cx/TOME-AOSO_SubjectInfo.xlsx` (added 2026-12-22).
- `Connectome_AOmontages_images/` holds lookup-table CSVs, but they are
  Dropbox online-only placeholders (0 bytes) here.
