# Handoff

Last updated: 2026-12-21

## State

- Aim 1 procedure runs on all 50 subjects without error
  (`processAOSubject`, ~10 s each; last full run 2026-12-21 with commit
  13e8f4c). Outputs in `results/aoMaps/`: `<subject>.mat`, `<subject>.png`,
  `summary.csv` (per-subject metrics), `overview.png` (all combined
  profiles, log-log, with power-law fits), `profileFits.csv`.

## Code (`code/`)

| Function | Role |
|---|---|
| `c2cxDataRoot` | Data root; pref `conesToCortex/dataRoot` overrides the default |
| `listAOSubjects` | Table of 50 subjects, paths to the three sources, flags |
| `loadAOMaps` | Loads only needed variables; checks canvas, ppd, units |
| `findFoveaCenter` | Center of the ring of peak density by circle fit to per-ray maxima |
| `resampleMapToDegrees` | Block-average + interpolate onto a fovea-centred degree grid; mirrors OS |
| `cleanDensityMap` | Trim edges, ring-median outlier filter, local median filter (detrended), remove small islands, mask inside density ridge |
| `combineAOMaps` | Hard eccentricity bands: fovea < 0.55° (extended out to the confocal ridge where that is farther), confocal 0.55–3°, split 3–7° (from 1.5° if no confocal); no rescaling; nothing beyond 7° |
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

## Band decision (2026-12-21, user)

Survey of 47 subjects (all with matching canvases; `results/bandSurvey.png`):

- Density ridge: fovea map median 0.31° (IQR 0.28–0.36), confocal 0.53°
  (0.45–0.59). Fovea patch reaches a median 0.85° (0.64–1.31).
- Fovea/confocal: 1.5× at 0.4°, 1.14× at 0.6°, ~1.1× beyond.
- Confocal/split: 1.2× at 0.5°, 1.05–1.08× from 1.5° to 3°, 1.12–1.20× at
  4–6° (probably rods in confocal).
- Ring-fit center vs stored `fovea_coords`: median 0.05°, 90th pct 0.12°;
  largest 11065_OS 0.28°, 11098_OS 0.22°, 11064_OS 0.18°; check these.

### Decision (user, 2026-12-21; supersedes an earlier 0.6°/2° blended choice)

Principles from the user: discontinuities at band edges are acceptable;
true density is assumed to fall smoothly with eccentricity; the fovea map is
authoritative nearest the fovea, then confocal, then split; scaling between
modalities is allowed if needed.

Edge search (46 subjects, line fit to each combined ring-median profile,
0.35–6°; script logic in the session, results in `results/bandFit.png`):

| Model | Best edges (fovea→conf / conf→split) | Mean RMS (log10) |
|---|---|---|
| semi-log (exponential), no scaling | 0.50 / 4.2 | 0.081 |
| log-log (power law), no scaling | 0.55 / 3.1 (flat 2.2–3.6) | 0.025 |
| log-log, one scale per modality for all subjects (F ×0.88, S ×1.25) | 0.60 / 1.2 | 0.019 |
| log-log, per-subject scaling | 0.65 / 1.2 | 0.016 |

The data are much closer to a power law than an exponential. Scaling
improves the fit only by using split from 1.2°, where it undercounts, and
raising it 25%; per-subject scaling could absorb real individual
differences. **Chosen: log-log criterion, no scaling, hard edges 0.55° and
3°, the same for every subject.** The fovea band also extends out to the
subject's confocal ridge where that lies beyond 0.55° (user, same day), via
`extendFoveaMask` = the confocal `centerMask`.

## All-subject run (2026-12-21)

- Ring-fit center vs stored `fovea_coords`: median 0.05°, max 0.28°
  (11065_OS: irregular ring, ridge points scattered; 11098_OS 0.22°;
  11064_OS 0.18°).
- **Fovea maps are correctly aligned.** The fovea map's own ring center
  lies a median 0.065° (IQR 0.044–0.090) from the confocal center, with no
  systematic direction (median dx, dy ≈ 0). The correlation-based shift
  check used before was misleading (a third of subjects hit its ±0.2°
  limit) and has been replaced by this ring-center check
  (`foveaOffsetDeg`).
- **Gaps between fovea and confocal data are a coverage problem, not
  alignment.** The fovea patch is centered a median 0.18° (max 0.64°:
  11081_OS, 11088_OD) away from the fovea and is only ~±0.5° across;
  after edge trimming (0.1°) and masking inside the fovea ridge (~0.31°),
  a median 72% of 5° sectors have a gap > 0.05° before the confocal ridge
  (~0.53°); 35% of sectors have no fovea data at all.
- `micronsperdegree`/`axiallength` take only two values across all 50
  subjects (313.2/25.83 and 318.4/26.26): defaults, not measured axial
  lengths. Irrelevant for cones/deg² maps; real axial lengths would be
  needed for anything in mm.

### The three mismatched fovea canvases

Each fovea canvas is the montage canvas enlarged by one factor k (11002_OS
1.169, 11015_OD 1.2455, 11018_OS 1.229; rows and columns agree to 0.02%),
top-left corners coinciding, and all three are in cones/µm² (peaks
0.088–0.107). `loadAOMaps` now resamples the patch onto the montage canvas
and multiplies by micronsperdegree². Checks: fovea/reference density at
0.6–0.8° is 1.12 (11002), 0.90 (11015), 1.04 vs split (11018), in line with
the group (~1.1); a wrong pixel scale would be off by k² ≈ 1.4–1.5.

- 11015_OD: fully usable; fovea ring center 0.03° from the montage center.
- 11002_OS: usable; the fovea map registers and converts, but after
  cleaning it contributes almost nothing (its ridge lies near the patch
  edge). Its ring-center offset (0.23°) is unreliable for the same reason.
- 11018_OS: no confocal. Center from the split ring (looks good). User
  decision: when a subject has no confocal map, split is used from 1.5°
  (`splitMinNoConfocalDeg`), leaving 0.55–1.5° empty apart from fovea
  scraps. Its split arms show spikes at 5–8° that the outlier filter
  (2.5× ring median) does not catch.

## Full rerun (50 subjects, current code)

- Combined profiles follow a power law closely: slope median −0.76 (IQR
  −0.81 to −0.72), RMS residual median 0.025 log10 (fit 0.35–8°).
- Problems seen in `overview.png` and the per-subject figures:
  - **Peripheral spikes at arm ends** (beyond ~5–6°): 11101_OD (worst; both
    confocal and split are noisy and spiky beyond ~3°, RMS 0.136),
    11092_OS, 11087_OD, 11097_OD, 11018_OS, 11100_OS. The ring-median
    outlier filter (2.5×) and 0.1° edge trim do not catch them.
  - **Confocal bump at the edge of the central square** (~2.5°) where the
    arms begin, e.g. 11099_OD superior and inferior; inside the confocal
    band (< 3°) so it enters the combined map.
  - **Low fovea values inside the fovea ridge** at ~0.3°: 11028_OD,
    11070_OS (and a flat fovea segment in 11065_OS).
- Fovea ring offset (fovea map's own ring center vs center used): fitted in
  44 subjects, median 0.066°; largest 11065_OS 0.33°, 11002_OS 0.23°.

## Peripheral spike filtering (user chose a local median filter)

`cleanDensityMap` step 2: divide the map by its ring medians, then drop
values more than 1.25× above or below the median of their neighbors within
0.5° (beyond 1°, where ≥25% of the neighborhood has data). Step 2b (added
because isolated arm-end patches are their own neighborhood): drop
connected regions of data < 1 deg² — confocal and split only; applying it
to the fovea map deleted the whole fovea patch in 49 subjects (caught and
fixed).

Effect across 50 subjects (power-law fit to combined profile, 0.35–8°):
median RMS 0.0248 → 0.0246; improved 11101_OD 0.136 → 0.093, 11092_OS
0.051 → 0.043, 11065_OS, 11018_OS; slightly worse 11091_OS 0.025 → 0.032
(arm-end spike survives while neighbors were removed), 11071_OD, 11070_OS.
The filters remove 5–10% of points in noisy arms. They do not touch:
remaining split spikes at arm ends beyond ~7° (11091_OS, 11092_OS,
11101_OD), the broad confocal bump at the central-square edge (~2.5°,
11099_OD), or 11101_OD's generally noisy periphery.

## 7° cap (user, 2026-12-21)

The combined map stops at 7° (`maxEccDeg` in `combineAOMaps`, applied
last). Rerun of all 50: arm-end spikes gone; median RMS of the power-law
fit (now 0.35–7°) 0.0247, slope median −0.77 (IQR −0.82 to −0.72).
Largest misfits are now at the fovea end (max residual at 0.38–0.53°):
11070_OS 0.057, 11064_OS, 11081_OS, 11057_OD, 11078_OS; plus 11101_OD
(0.065, max residual at 4.4°) and 11099_OD (2.7° confocal bump).

## Fovea-end misfits investigated (2026-12-21)

The five subjects whose worst power-law residual lay at 0.38–0.53°
(11070_OS, 11064_OS, 11081_OS, 11057_OD, 11078_OS) do not have a problem
at the fovea/confocal junction. Their misfit comes mostly from the
overview metric: a single ring median per eccentricity, where near the
fovea only some directions have fovea data and density differs by
direction. 11070_OS also has a few tiny fovea scraps off the meridians
where the ridge mask is ragged.

Per 10° sector across all subjects (987 sectors; script logic: compare
the outermost 0.05° of fovea data with the innermost 0.05° of confocal,
correcting for the subject's power-law slope; `results/aoMaps/
foveaJunction.csv`): fovea sits a median 8% above confocal's power-law
expectation (IQR 2–14%). The flagged subjects are 2–13%, i.e. typical.
This is the known fovea/confocal offset; no scaling, per the user.

Leaks of pre-ridge (too low) fovea values, counted as fovea values < 0.8×
the fovea value farther out in the same sector: only 11028_OD (12% of its
fovea points; temporal side). The cause is the 20° angular smoothing of
the ridge in `cleanDensityMap`, which lets a ray with a farther-out ridge
inherit its neighbors' nearer one.

## Next steps

1. Fovea-map ridge leaks (only 11028_OD matters; see above). Candidate
   fix: within the fovea band, drop values below 0.8× the fovea value
   farther out in the same direction, and drop fovea scraps smaller than
   ~0.01 deg². Awaiting the user's go-ahead. When a
   subject's confocal ridge lies beyond 0.55° (e.g. 11028_OD, 0.73°) the
   fovea band now extends to the ridge, but on 11028_OD a 0.1–0.4° gap
   remains at most angles because the fovea patch (~±0.5°, then trimmed
   0.1° at its edges and masked inside its own ridge) has no data out to
   the confocal ridge (~0.73°). Not trimming the fovea patch edges would
   recover ~0.1°; check how many subjects have such gaps.
2. Run on all subjects with complete, matching data; review the figures,
   especially center estimates (compare with stored coords and the three
   prior hand-picked overrides).
3. Edge cases: 11052_OD (no fovea; runs, check figure), 11051 spectacle
   magnification. Canvas mismatch, units and missing confocal are handled.
4. Remaining: 11101_OD periphery, 11099_OD 2.5° bump. A per-direction
   fit would be a better quality metric than the single ring median in
   `overview.png`.
5. Confirm fundus-view orientation (superior up, nasal right for OD) from an
   independent source; currently assumed.
6. Aim 2: polar transform of the combined map and model fit.

## Open questions for the user

- Whether 11051's spectacle-magnification correction still applies.
- Form and location of the cortical data when it arrives.
