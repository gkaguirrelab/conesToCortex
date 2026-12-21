# Handoff

Last updated: 2026-12-21

## State

- Aim 1 procedure written and working on one representative subject
  (11028_OD: all three sources, matching canvases, cones/deg²).
  `processAOSubject('11028_OD', outputDir = fullfile(pwd,'results','aoMaps'))`
  runs in ~10 s and writes `results/aoMaps/11028_OD.mat` and `.png`.
- Not yet run on other subjects. `loadAOMaps` deliberately errors on the
  edge cases (fovea canvas mismatch, cones/µm² units).

## Code (`code/`)

| Function | Role |
|---|---|
| `c2cxDataRoot` | Data root; pref `conesToCortex/dataRoot` overrides the default |
| `listAOSubjects` | Table of 50 subjects, paths to the three sources, flags |
| `loadAOMaps` | Loads only needed variables; checks canvas, ppd, units |
| `findFoveaCenter` | Center of the ring of peak density by circle fit to per-ray maxima |
| `resampleMapToDegrees` | Block-average + interpolate onto a fovea-centred degree grid; mirrors OS |
| `cleanDensityMap` | Trim edges, ring-median outlier filter, mask inside density ridge |
| `combineAOMaps` | Eccentricity bands: fovea < 0.75°, confocal 0.75–1.5°, split ≥ 1.5° |
| `processAOSubject` | Runs all of the above for one subject; diagnostic figure |

Grid: 0.025° spacing, ±12°, rows superior→inferior, columns temporal→nasal,
pseudo right eye; polar angle 0° nasal, 90° superior.

## Prior code: which version

`retinaTOMEAnalysis` had two commits on 2026-12-07 (4417547, 7e7c995) after
a gap since 2022. They (a) replaced the stored Fouriest `fovea_coords`
(plus three hand-picked overrides: 11061_OD, 11083_OD, 11099_OD) with an
automatic `findRingCenter` (intensity-weighted centroid of the bright ring),
and (b) dropped the fovea map from processing and combination. The
pre-December version (0ce8ec6) used the confocal `fovea_coords` for all
three maps and included the fovea map at < 0.5°.

The new code follows neither exactly: it fits a circle to the ridge of
peak density (an intensity-weighted centroid was tried and was pulled
~0.2° toward the denser side of an asymmetric ring), uses one center for
all three maps, and includes the fovea map.

## Findings on 11028_OD

- Ring-fit center is 0.05° from the stored confocal `fovea_coords`; stored
  confocal and split coords differ by 0.035°. Ring radius 0.72°, RMS
  residual 0.06°.
- Fovea map is registered to the confocal canvas: best-correlating shift
  0.02°, 0.03° (about one grid step).
- All three maps show a central hole (Fouriest can't resolve foveal cones).
  Confocal peaks at ~0.7°; the fovea map peaks at ~0.4–0.5° and is higher
  there (7–9k vs ~6k cones/deg² at the confocal ridge). The fovea patch is
  only ~±0.5°, so after ridge masking and edge trimming it adds a thin,
  noisy annulus (331 grid points); its ridge is poorly defined on the
  temporal side.
- Confocal and split agree beyond ~1.5° (confocal ~5–10% higher); split
  underestimates inside ~1°.

## Next steps

1. User decisions (below), then tune the fovea-map handling (perhaps no edge
   trimming for the fovea patch, whose edge is a crop, not a montage edge).
2. Run on all subjects with complete, matching data; review the figures,
   especially center estimates (compare with stored coords and the three
   prior hand-picked overrides).
3. Edge cases: 11018_OS (no confocal: center from split), 11052_OD (no
   fovea), fovea canvas mismatch (11002_OS, 11015_OD, 11018_OS), cones/µm²
   units (11002_OS), 11051 spectacle magnification.
4. Confirm fundus-view orientation (superior up, nasal right for OD) from an
   independent source; currently assumed.
5. Aim 2: polar transform of the combined map and model fit.

## Open questions for the user

- Combination bands (currently fovea < 0.75°, confocal 0.75–1.5°, split
  ≥ 1.5°), and whether to keep the fovea map given how little it adds.
- Whether 11051's spectacle-magnification correction still applies.
- Form and location of the cortical data when it arrives.
