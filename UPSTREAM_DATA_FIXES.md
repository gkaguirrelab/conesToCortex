# Upstream data fixes

A to-do list of problems found in the Fouriest cone-density results in
`TOME_c2cx/rawAdaptiveOpticsData/`, for a separate effort to correct them at
the source. Until that happens, this repository works with the files as
they are; each item says how the code here currently copes.

Compiled 2026-12-21, updated 2026-12-22, from the aim 1 work in this
repository (see `HANDOFF.md` for the full analysis). Numbers come from
`results/aoMaps/group/` (`summary.csv`, `foveaQuality.csv`, and the now
deprecated `foveaJunction.csv` and `profileFits.csv`). Eccentricities
and polar angles are on the fovea-centred grid, with left eyes mirrored to
pseudo right eyes: 0° nasal, 90° superior, 180° temporal, 270° inferior.

Files:
- peripheral: `<subject>/confocal/Results_foveated/*_confocal_Fouriest_Result.mat`
  and `<subject>/split detection/Results_foveated/*_split_Fouriest_Result.mat`
- fovea: `<subject>/confocal/Results_fovea_map/<subject>_Fovea.mat`

---

## A. Wrong or misleading fields (all subjects)

### A1. Stored axial length, µm/deg and px/deg belong to another subject

- [ ] **Affected:** all 50 subjects, confocal and split result files.
- **Problem:** `axiallength`, `micronsperdegree` and `pixelsperdegree` are
  copied from the **last row** of the lookup table `lut`, not the subject's
  own row: a loop leftover. Which row depends on the table's length:
  - 102-row `lut` → 11002_OS's row: 25.83 mm, 313.19 µm/deg, 642.7 px/deg
    (45 subjects).
  - 103-row `lut` → 11102_OD's row: 26.26 mm, 318.40 µm/deg, 642.3 px/deg
    (11051_OD, 11092_OS, 11096_OD, 11101_OD, 11102_OD).
- **Evidence:** only two values occur across 50 subjects; each matches the
  last row of `lut` exactly. The subject's own `lut` row gives measured
  axial lengths of 22.11–27.52 mm (median 24.2).
- **Fix upstream:** write the subject's own `lut` row (axial length,
  session px/deg) and µm/deg = 291 × AL / 24 into each result file.
- **Workaround here:** `loadAOMaps` ignores these fields. It reads the
  axial length from the subject's own `lut` row (matched on the session id
  in `prefix`) and computes µm/deg = 291 × AL / 24.

### A2. `pixelsperdegree` does not describe the saved canvas

- [ ] **Affected:** all subjects.
- **Problem:** each subject's images were rescaled by their own session
  px/deg (`rel_scale` = (1/own px/deg)/`global_scale`, exact for every
  subject) to a common scale, `scaling` = `global_scale` = 1/647.0 deg/px
  (647.0 = the largest px/deg in `lut`, 11083_OD). `density_map` is on
  that 647.0 px/deg canvas, but `pixelsperdegree` says 642.7 or 642.3
  (see A1). Using it overstates eccentricity by 0.6–0.7%.
- **Fix upstream:** store the canvas scale explicitly (647.0 px/deg, or
  `scaling`) and label the session px/deg separately.
- **Workaround here:** `loadAOMaps` uses 1/`scaling` as px/deg.

### A3. Truncated session ids in the lookup table

- [ ] **Affected:** 11065_OS (`11065_2017022_OS`), 11084_OD
  (`11084_2018030_OD`); also their fellow-eye rows `11065_2017022_OD`,
  `11084_2018030_OD`.
- **Problem:** the date has 7 digits instead of 8, in both `lut` and
  `prefix`.
- **Fix upstream:** correct the ids to the full session date.
- **Workaround here:** matching uses the id exactly as written in
  `prefix`, so these still match.

### A4. Two versions of the lookup table

- [ ] **Affected:** all subjects (102 rows in 45 files, 103 rows in 5).
- **Problem:** the files were made with different versions of `lut`. This
  is what changes the "last row" in A1, and it is unclear which version is
  authoritative.
- **Fix upstream:** regenerate all results with one lookup table, and keep
  that table with the data. The lookup-table CSVs in
  `Connectome_AOmontages_images/` are Dropbox online-only placeholders on
  the analysis machine.

---

## B. Fovea maps: units and canvas

### B1. Fovea maps in cones/µm² on an enlarged canvas

- [ ] **Affected:** 11002_OS (canvas ×1.169), 11015_OD (×1.2455),
  11018_OS (×1.229).
- **Problem:** `densim` is on a canvas uniformly larger than the montage
  canvas (rows and columns agree to <0.1%; top-left corners coincide), and
  its values are in cones/µm² (e.g. 11002_OS peaks at 0.088), not
  cones/deg² like every other fovea map. It is not recorded which µm/deg,
  if any, was used to compute them.
- **Evidence that each subject's own axial length is right:** converting
  with the A1 value (313.19 µm/deg) left 11015_OD's fovea map at
  0.83–0.89× confocal, the lowest of all subjects; with its own AL
  (27.52 mm → 333.7 µm/deg) it is 0.95–1.00×. 11018_OS (27.16 mm →
  329.3 µm/deg) reads 1.09× split.
- **Fix upstream:** regenerate these three fovea maps on the montage
  canvas, in cones/deg².
- **Workaround here:** `loadAOMaps` resamples the patch onto the montage
  canvas (a fovea-canvas pixel at [c r] lies at [(c−0.5)/k+0.5,
  (r−0.5)/k+0.5]) and multiplies by the subject's own µm/deg². The fovea
  map's ring of peak density then lands within 0.03–0.2° of the montage
  centre.

### B2. `densim` plane count varies

- [ ] **Affected:** fovea files generally.
- **Problem:** `densim` has 1, 2 or 4 planes; only plane 1 was non-zero in
  the files checked. The meaning of the other planes is undocumented.
- **Fix upstream:** save a single plane, or document the planes.
- **Workaround here:** only plane 1 is read.

---

## C. Fovea maps: placement and content

The fovea pass covers a patch (`imbox`) of median 1.03° on a side, placed a
median 0.18° from the fovea centre (IQR 0.13–0.26°; centre fit to the
confocal ring of peak density). With so small a patch, a median 43% of
directions have no usable fovea value after cleaning. The ring centres of
the fovea maps agree with the confocal centre to a median 0.066°, so the
maps that exist are registered correctly; the problems below are about
where the patch was placed and, in a few cases, what it contains.

### C1. Fovea map covers the wrong region or is misregistered

- [ ] **11088_OD.** The fovea centre lies **outside** the patch (0.08°
  beyond its lower edge; patch centre 0.56° away). The patch has its own
  low-density "pit" (~3,000–4,000 cones/deg²) about 0.65° superior, where
  the confocal map shows no hole, and reads 1.5–1.6× confocal elsewhere.
  Its ring of peak density cannot be fit.
- **Fix upstream:** rerun the fovea pass centred on the fovea, and check
  the registration of the result to the montage.
- **Workaround here:** the whole fovea map is excluded (`aoExclusions`);
  confocal is used from 0.55°.

### C2. Patch placed so the fovea is at or near its edge

- [ ] **11081_OS:** patch centre 0.64° from the fovea; fovea centre 0.01°
  from the patch edge (at its corner).
- [ ] **11065_OS:** patch only 0.71° across (smallest); centre 0.40°
  away, 0.06° from the edge. Its own pit lies ~0.3° from the centre used
  and it reads ~1.5× the subject's outer power law where confocal sits on
  it, with the wrong slope (−0.53 vs −0.84). This subject's confocal ring
  is also irregular (fitted centre 0.28° from the stored `fovea_coords`).
- [ ] **11094_OD:** centre 0.39° away, 0.09° from the edge.
- [ ] **11060_OS:** centre 0.37° away, 0.09° from the edge.
- [ ] (milder) **11053_OD:** centre 0.36° away, 0.18° from the edge.
- **Fix upstream:** rerun the fovea pass with the patch centred on the
  fovea (the ring of peak density, not only `fovea_coords`), and larger:
  about ±1° would reach past the confocal ring of peak density in every
  subject (median ring radius ~0.53°, up to ~0.75°).
- **Workaround here:** the data are used where they exist, except
  11065_OS, whose fovea map is excluded (`aoExclusions`).

### C3. Fovea maps with no central pit

- [ ] **Affected** (density within 0.1° of the centre at least 0.82 of the
  map's highest value; the other 38 maps are at 0.22–0.61): 11064_OS,
  11069_OS, 11067_OD, 11095_OD, 11097_OD, 11084_OD, 11102_OD, 11093_OS,
  11081_OS, 11094_OD, and 11065_OS (excluded, C2). 11075_OS and 11086_OD,
  listed here earlier by eye, do have a pit (0.37 and 0.42).
- **Problem:** instead of a pit inside a ring of peak density, density
  levels off towards the centre at 7,400–11,600 cones/deg², rising only
  2–36% between 0.3° and the centre. A resolved fovea would rise several
  fold over that range, and these values are at or below published peak
  foveal densities, so these maps do not resolve the centre either; they
  only fail differently. The files have the same variables and layout as
  the pit maps, so the cause is not visible from them. In 11067_OD and
  11084_OD density rises all the way in, so no ring of peak density can be
  found at all.
- **Fix upstream:** check whether the fovea pass for these subjects used
  different settings (ROI size, smoothing) or different image quality at
  the centre, and document or harmonize.
- **Workaround here:** treated like the others; where no ring of peak
  density is found in any direction (11067_OD, 11084_OD), fovea values
  inside 0.2° are dropped (`cleanDensityMap`), which is where the other
  subjects' fovea data begin.

### C4. Fovea map ring fit fails

- [ ] **Affected:** 11018_OS, 11065_OS, 11067_OD, 11081_OS, 11095_OD (and
  11088_OD before its exclusion).
- **Problem:** the fovea map's own ring of peak density cannot be fit,
  usually because the patch is off-centre (C2) or has no pit (C3), so its
  registration to the montage cannot be checked this way.
- **Fix upstream:** follows from C2 and C3.

### C5. Fovea maps reading well above confocal (weaker evidence)

- [ ] **Affected:** 11087_OD 1.65×, 11028_OD 1.41×, 11043_OD 1.29×,
  11062_OS 1.27× (fovea/confocal where both cleaned maps have values;
  typical 1.05×, IQR 1.03–1.11). Measured instead against each subject's
  confocal + split power law (0.75–7°) carried inward, the highest are
  11065_OS +0.18 log10 (excluded), 11064_OS +0.16, 11062_OS +0.15,
  11018_OS +0.15, 11068_OD +0.14, 11043_OD +0.13 (median +0.04, IQR 0.00
  to +0.08).
- **Problem:** possibly an overestimate in the fovea pass, but the
  confocal map may also underestimate near its own ring of peak density.
  11028_OD also has a large region of low values on its temporal side.
- **Fix upstream:** review these fovea maps when C2 is rerun.

### C6. Missing fovea map

- [ ] **11052_OD** has no `Results_fovea_map` file.
- **Fix upstream:** run the fovea pass.

---

## D. Peripheral montages

### D1. Missing confocal result

- [ ] **11018_OS** has no peripheral confocal result.
- **Fix upstream:** run the confocal pass.
- **Workaround here:** split-detection is used from 1.5° (instead of 3°);
  0.55–1.5° is left empty.

### D2. Confocal bump at the edge of the central square (vertical arms)

- [ ] **Affected:** 11099_OD (+0.22 log10 inferior, +0.10 superior),
  11101_OD (0.20), 11060_OS (0.18), 11064_OS (0.15), 11077_OS (0.14),
  11067_OD (0.13); smaller in many others (median +0.029 inferior, +0.014
  superior; nasal and temporal ≈ 0).
- **Problem:** at 2.1–3° in the superior and inferior arms, where the arms
  of the montage leave the central square, confocal density rises to a
  peak near 2.6° and falls again; split-detection over the same range is
  smooth. Values are relative to split (log10 confocal/split, peak at
  2.1–3° minus the 1.5–2.1° level).
- **Fix upstream:** inspect the montage seams and the confocal Fouriest
  estimate there (image quality, overlap blending, ROI size at the
  boundary).
- **Workaround here:** confocal replaced by split (`aoExclusions`, fill)
  in 11099_OD (both vertical arms, 2.1–3°), 11060_OS (superior, 2.1–3°)
  and 11067_OD (superior, 2.4–3°). Left as is where a fill did not help:
  11064_OS (split is irregular there too) and 11077_OS (confocal rises
  gradually from 2.4°, a step rather than a bump). 11101_OD hands over to
  split at 3° and fits well.

### D3. Noisy split-detection periphery

- [ ] **11101_OD:** inferior split arm beyond 3.5° is detached strips
  swinging ±0.2–0.3 log10 (1,100–3,000 cones/deg² within 1°); nasal split
  tip beyond 6° reads +0.20 log10 high. Its confocal arms beyond 3° are
  noisy too.
- [ ] **General:** spikes at the ends of the arms beyond ~7° (worst
  11091_OS, 11092_OS, 11101_OD) and small detached islands of data.
- **Fix upstream:** review montage coverage and image quality at the arm
  ends; trim or flag unreliable regions.
- **Workaround here:** local-median and small-island filters
  (`cleanDensityMap`), a 7° cap on the combined map, and two region
  exclusions for 11101_OD.

### D4. Confocal low around the fovea

- [ ] **11065_OS:** between 0.5° and 0.8°, confocal reads 0.09–0.12
  log10 below the subject's outer power law in the superior, inferior and
  inferior-temporal directions (the lowest of all subjects; median
  +0.02). Its central hole is irregular (ring-fit residual 0.14°, the
  largest). Next lowest, much smaller: 11099_OD, 11095_OD, 11075_OS
  (−0.04 to −0.05).
- **Fix upstream:** review the confocal montage and Fouriest estimate
  around this subject's fovea.
- **Workaround here:** none; values inside the confocal ring of peak
  density are already dropped, and the rest is used.

### D5. Stored fovea centre differs from the ring of peak density

- [ ] **Affected (largest):** 11065_OS 0.28°, 11098_OS 0.22°, 11064_OS
  0.18° (median 0.05° across subjects).
- **Problem:** `fovea_coords` is not always at the centre of the ring of
  peak density.
- **Fix upstream:** optional; refit `fovea_coords` to the ring.
- **Workaround here:** the centre is refit (`findFoveaCenter`).

---

## E. Optics

### E1. Spectacle magnification

- [ ] **11051_OD** imaged through a −8.5 D spectacle lens (`lut` AL
  26.05 mm).
- **Problem:** the degree calibration is in the imaging system's degrees
  and does not account for the lens, whose spectacle magnification is
  M = 0.8813 (gkaModelEye `createSceneGeometry`): one system degree covers
  0.88° of the eye's visual angle. Uncorrected, this subject's density at
  1° is 5th lowest of 50. The prior analysis (`retinaTOMEAnalysis`)
  enlarged the map by 1/M and left density unchanged, which is the
  opposite direction and does not rescale density.
- **Fix upstream:** record the lens in the session metadata and either
  correct the scale at the source or flag the session.
- **Workaround here:** `aoOpticsCorrection` / `loadAOMaps` divide px/deg
  by M and density by M² (eccentricity × 0.88, density × 1.29).
- **Not needed for other subjects:** without an extra lens the system's
  degrees are the eye's visual angle at its entrance pupil; axial length
  matters only for distances in mm.

---

## F. File hygiene (low priority)

- [ ] Peripheral result files store the whole Fouriest workspace (up to
  320 MB each), including figure and `imrect` handles, a parallel pool
  object and `roi_size_fcn`, a function handle to a Windows path that
  warns on loading. Saving only the needed variables (`density_map`,
  `foveamask`, `fovea_coords`, `scaling`, the subject's `lut` row, units)
  would make the files small and portable.

---

## G. Subject identity

### G1. AO subjects missing from the subject table

- [ ] **Problem:** `TOME-AOSO_SubjectInfo.xlsx` has no row for AO folders
  11002_OS, 11101_OD and 11102_OD, so they have no TOME ID. Instead it
  lists 11031 (TOME_3043), 11055 (TOME_3013) and 11061 (TOME_3012), which
  have no folder in `rawAdaptiveOpticsData` (11055 and 11061 are in the
  Fouriest `lut`).
- **Fix upstream:** add the three subjects to the table, or supply AO
  results for 11031, 11055 and 11061 (all three have retinotopic maps).
- **Workaround here:** the three unlisted subjects are used for aims 1–2
  only; they cannot enter aim 4.

### G2. TOME_3027 Session 2 not on Flywheel

- [ ] **Problem:** the session log records a Session 2 (retinotopy) for
  TOME_3027 on 17 Nov 2017, but Flywheel holds only Session 1, so there is
  no bayesprf result. The subject was withdrawn for movement.
- **Workaround here:** 11077 / TOME_3027 has no cortical data.

---

## Not data errors (known limits of the method)

Recorded so the correction effort does not chase them:

- Fouriest underestimates density inside the ring of peak density in all
  three modalities (the central "pit").
- Split-detection reads low inside ~1° (it cannot resolve the smallest
  cones).
- Confocal reads 12–20% above split at 4–6°, probably because rods enter
  the confocal estimate.
