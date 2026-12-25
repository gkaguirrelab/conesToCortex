# conesToCortex

Relate individual variation in retinal cone density to individual variation
in cortical magnification.

## Overview

Fifty healthy participants in the Human Connectome Project (TOME) had
adaptive optics scanning light ophthalmoscope imaging of one eye. Confocal
and split-detection montages were built and analyzed with an automated cone
density algorithm ([Cooper et al. 2019, TVST](https://tvst.arvojournals.org/view/journals/tvst/8/5/article-p26.xml)).
Some measurements from this cohort have been reported
([Sci Rep 2024](https://www.nature.com/articles/s41598-024-74274-y)).
The confocal images were analyzed with two parameter sets, one tuned for
density near the fovea and one for the peripheral field. The same people had
fMRI retinotopic mapping, from which cortical retinotopic maps were made.

## Aims

1. **Combine retinal maps.** Align the confocal, foveal confocal and
   split-detection density maps of each subject and combine them into one map
   that uses each source where it is reliable.
2. **Model cone density.** Fit a parametric model to the polar form of the
   combined map that captures change in density with eccentricity and polar
   angle.
3. **Cortical magnification.** Process the retinotopic maps to estimate
   cortical magnification within and across visual areas.
4. **Relate retina to cortex.** Relate individual variation in cone density
   to individual variation in cortical magnification.

## Data

Data live in the lab Dropbox at `TOME_c2cx/` and are read-only.

```
TOME_c2cx/rawAdaptiveOpticsData/<subject>_<OD|OS>/
    confocal/Results_foveated/*_confocal_Fouriest_Result.mat   peripheral confocal
    confocal/Results_fovea_map/<subject>_<eye>_Fovea.mat        foveal confocal
    split detection/Results_foveated/*_split_Fouriest_Result.mat
```

- 50 subjects; 11018_OS lacks the peripheral confocal result and 11052_OD
  lacks the fovea map.
- Peripheral results contain `density_map` (cones/deg²) on the montage
  canvas, with `foveamask`, `fovea_coords` and `scaling` (deg/px; the
  canvas is at 1/`scaling` = 647 px/deg). `lut` holds each session's
  measured axial length and pixels per degree. The stored
  `pixelsperdegree`, `micronsperdegree` and `axiallength` come from the
  last row of `lut`, not the subject, and are not used.
- Fovea results contain `densim`, a density map on the full canvas that is
  non-zero only in the foveal patch. Units and canvas size differ for at
  least one subject (see `HANDOFF.md`). Problems found in the source data
  are listed in `UPSTREAM_DATA_FIXES.md`.
- Cortical retinotopic maps are in `TOME_c2cx/retinotopicMaps/TOME_30xx/`:
  the outputs of the Flywheel gear `bayesprf` v0.2.5 (project
  tome/tome, Session 2), 42 subjects. Each folder holds
  `*_cmfResults.mat`, `*_cmfPlots.pdf`, `*_cifti_maps.zip`,
  `*_inferred_surface.zip`, `*_inferred_volume.zip` and lh/rh PNGs of
  angle, eccentricity, sigma, visual area and CMF.
  `flywheel_bayesprf_manifest.json` records the session and analysis IDs.
- Public comparison data are in `TOME_c2cx/externalData/`:
  `nyu_ds003787/` (parts of the NYU Retinotopy Dataset, OpenNeuro
  ds003787: pRF fits, hand-drawn V1–hV4 labels, Bayesian inferred maps,
  FreeSurfer files; `nyuDataRoot()`), `benson2021_osf5gprz/` (Benson et
  al. 2021 wedge tables) and `benson2025_osf_c49dv/` (Benson et al. 2025
  CNN weights).
  Each folder also has the 32k fs_LR pRF fits (`*_maps_cifti.zip`) and
  32k surfaces (`surf32k/`), read by `loadTOME32kSubject`.
  Each subject folder also holds the gear's two inputs, downloaded
  separately: `surf/` ({lh,rh}.{white,pial,inflated,sphere.reg,curv,
  sulc} from the subject's hcp-struct analysis) and `empiricalPRF/`
  (`{L,R}_<subject>_{angle,eccen,sigma,R2,...}_map.mgz`, the forwardmodel
  pRF fits on the native surface). `flywheel_inputs_manifest.json`
  records where they came from.
  The fMRI subject IDs (TOME_30xx) differ from the AO IDs (110xx);
  `TOME_c2cx/TOME-AOSO_SubjectInfo.xlsx` maps one to the other and
  `TOME_Sessions.xlsx` is the MRI session log. 39 subjects have both AO
  and retinotopic data (see `HANDOFF.md`, "Subject IDs").

## Repository layout

```
code/       MATLAB functions
results/    analysis outputs (git-ignored; layout from aoResultsDir)
  aoMaps/subjects/      combined map and diagnostic figure per subject
  aoMaps/group/         batch summary, data checks, group data summary
  polarModel/subjects/  model figure per subject
  polarModel/group/     model fits for all subjects and group figures
  cmf/subjects/         cortical magnification per subject
  cmf/group/            group CMF tables and comparison figures
  cmf/cleaned/          cleaned pRF maps per subject (cache)
  cmf/borders/          flat maps of inferred vs field-sign V1/V2 borders
  cmf/nyu/              the same analyses run on the NYU Retinotopy Dataset
  cmf/comparison/       TOME vs NYU vs HCP asymmetry comparison
  drawnBorders/<rater>/ hand-drawn borders and scores (drawnBordersDir;
                        the preference conesToCortex/drawnBordersDir
                        can move it to a backed-up folder)
CLAUDE.md   working notes for Claude Code
HANDOFF.md  current state, decisions and next steps
UPSTREAM_DATA_FIXES.md  problems found in the source data, as a to-do list
```

## Aim 1: combined cone density maps

```matlab
addpath(genpath('code'));
out = processAOSubject('11028_OD');   % one subject
summary = runAOAllSubjects();         % all subjects -> results/aoMaps/
quality = summarizeFoveaQuality();    % fovea-map checks
group = summarizeAOGroup();           % group summary of the combined maps
```

For each subject `processAOSubject`:

1. loads the three density maps (`loadAOMaps`), rescaling fovea maps whose
   canvas is an enlarged copy of the montage, converting cones/µm² to
   cones/deg², and correcting 11051_OD for its −8.5 D spectacle lens
   (`aoOpticsCorrection`);
2. finds the foveal centre once, as the centre of a circle fit to the ring
   of peak density in the confocal map (`findFoveaCenter`), and uses it for
   all three maps;
3. resamples each map onto a fovea-centred grid in degrees (0.025°, ±12°),
   mirroring left eyes to pseudo right eyes (`resampleMapToDegrees`;
   polar angle 0° nasal, 90° superior). The montages are in fundus view:
   superior retina up and, for right eyes, nasal retina to the right;
4. cleans each map (`cleanDensityMap`): edge trim, outlier and local-median
   filters, small-island removal, masking inside the ridge of peak density,
   and for the fovea map removal of values well below those farther out;
5. combines them (`combineAOMaps`): fovea map below 0.55° (or out to the
   confocal ridge), confocal 0.55–3°, split detection 3–7°, no rescaling.

Each subject's result (`<subject>.mat`) and diagnostic figure
(`<subject>.png`) go to `results/aoMaps/subjects/`. `HANDOFF.md` records the
reasoning behind each choice.

## Aim 2: polar density model

`fitAOPolarModelAll` fits `aoDensityModel` to every combined map:

    D(e,θ) = [a1·exp(−e/τ1) + a2·(1 + e/e0)^(−k)] · (1 + Σ Ak(e)·Fk(θ))

an exponential plus a power-law term in eccentricity (e0 fixed at 0.5°,
so the peripheral log-log slope is −k) times a polar-angle modulation with
four fixed-phase components (cos θ nasal−temporal, sin θ
superior−inferior, cos 2θ horizontal−vertical, cos 4θ meridian−oblique),
each with an amplitude linear in log eccentricity (12 fitted parameters).
Beyond about 2.5° the data cover only the principal meridians, so the
meridian−oblique term is tapered off over 2.2–3.2° in a way that keeps
the meridian values: between meridians the model then varies only with
the lower harmonics. Beyond the data (7°) the amplitudes stop changing and
all polar-angle variation is tapered off by 14°. Inside 0.2° (no usable
data) the polar variation is tapered to zero, so every direction reaches
the same density at e = 0. The
fit is in log10 to median density in polar cells (`aoPolarCells`).
Fovea-map and split data are first put on the confocal scale with fixed
ratios measured where the maps overlap (`summarizeModalityOverlap`:
×1.046 and ×0.945). Results go to `results/polarModel/group/polarModelFits.*`.

## Aim 3: cortical magnification

Follows Noah Benson's cortical magnification methods
([tutorial](https://github.com/noahbenson/cortical-magnification-tutorial);
Benson et al. 2021 eLife, 2022 J Neurosci). For each of the 42 subjects
with retinotopic maps (`loadRetinoSubject`):

- **Cortex:** native FreeSurfer white and pial surfaces averaged into a
  midgray surface; each vertex is given a third of the area of every
  triangle it belongs to (`surfaceVertexArea`).
- **Visual areas:** labels from the Bayesian-inferred maps (bayesprf
  gear, benson17 prior): V1, V2, V3, hV4.
- **Visual-field position of each vertex:** the empirical pRF fit
  (variance explained ≥ 0.1; vertices that fail are dropped with their
  area, as in the tutorial, a median 6% of V1), the inferred map, or the
  empirical map **cleaned** with `cleanRetinotopy`. All three are
  computed.
- **Cleaning** (`cleanRetinotopy`, cached by `addCleanedRetinotopy` in
  `results/cmf/cleaned/`): a MATLAB port of neuropythy's
  `clean_retinotopy`, called as in the tutorial. Each vertex's
  visual-field position is moved to minimise a potential that keeps it
  near its measurement (weighted by R²) while smoothing the map within
  each of V1, V2, V3 and hV4 (areal magnification, the area's field sign,
  radial/tangential spread, and visual-field edge lengths across all
  areas), in neuropythy's 9-round L-BFGS schedule. Vertices within 12°
  (inferred eccentricity) are cleaned. The potential and its gradient
  match neuropythy's to machine precision on a test hemisphere; the
  optimiser is MATLAB's L-BFGS (`fminunc`) rather than scipy's.

Methods (`computeSubjectCMF`):

- **Moving ring** (`cmfMovingRing`): at each eccentricity, the 10% of an
  area's vertices nearest in eccentricity; their summed area divided by
  the visual-field area of the ring they span. Both hemispheres are
  pooled. A fit of areal CMF = (A/(e + e2))², the Horton & Hoyt form,
  over 1–6° gives two numbers per area and subject (above ~6° the maps
  hold too much area, probably a stimulus-edge effect; see HANDOFF).
- **Sectors** (`cmfSectors`): CMF in eccentricity × 15° polar-angle
  sectors.
- **Meridian wedges** (`cmfMeridianWedges`): V1 wedges of ±15° and ±25°
  about the upper and lower vertical and the horizontal meridians, using
  cortical distance from the V1/V2 border or the horizontal-meridian line
  (tutorial section "Distance-based wedge ROIs"). These give the
  horizontal–vertical (HVA) and vertical-meridian (VMA) asymmetries.
  They are computed twice: with the inferred V1/V2 borders and with
  data-driven ones.
- **Data-driven V1/V2 borders** (`estimateV1Border`, via
  `addV1Borders`): the border is put where the empirical map's
  visual-field sign reverses (V1 is a mirror-image map, V2 is not),
  smoothed along the surface (FWHM 5 mm) and allowed to move at most
  5 mm from the inferred border. `plotV1Border` draws flat maps of both
  borders for each subject (`results/cmf/borders/<subject>.png`).
- **Surface area** of each area within 7°.

**Comparison with public datasets.** To find out why the TOME V1
asymmetries are weaker than published ones, the same code runs on the
NYU Retinotopy Dataset (Himmelberg et al. 2021; 43 subjects, 3T, with
hand-drawn V1–hV4; `loadNYUSubject`, `runCMFAllSubjects(dataset="nyu")`),
and `runAsymmetryComparison` / `plotAsymmetryComparison` compare TOME,
NYU and Benson et al. 2021's HCP 7T wedge areas with matched wedge
widths (±10/20/30°, 1–7°), border sources (inferred, field-sign,
hand-drawn) and NYU maps smoothed on the surface
(`smoothEmpiricalMap`); `retinoMapFeatures` summarises map properties.
TOME is also run on the 32k fs_LR mesh where its pRFs were fitted
(`loadTOME32kSubject`, dataset "tome32k"), which raises its HVA from
about 22% to about 40%. On NYU, V1–V3 labels from the Benson et al.
(2025) CNNs (`code/python/run_visual_autolabel_nyu.py`, `addCNNLabels`)
are compared with the hand-drawn ones: a CNN retrained on NYU labels
reproduces the hand-drawn asymmetries; the HCP-trained one recovers
about a third of the gap. Run on TOME
(`code/python/run_visual_autolabel_tome.py`), the CNN borders raise the
group HVA into the published range (32k mesh, NYU-retrained CNN: about
58–76%), but the two CNNs agree only moderately subject by subject.
Results in `results/cmf/comparison/`; findings in HANDOFF.

`runCMFAllSubjects` writes `results/cmf/subjects/<subject>.mat`
(cleaning all 42 subjects takes about 6 min the first time),
`results/cmf/group/cmfGroup.mat` and `cmfSummary.csv`. `plotCMFGroup`
compares the group with published values (`publishedCMF`: Horton & Hoyt
1991, Dougherty 2003, Duncan & Boynton 2003, Qiu 2006, Harvey & Dumoulin
2011, Benson 2021/2022, Himmelberg 2021/2023) in
`results/cmf/group/cmf_*.png`.

Polar angle: the maps use neuropythy's convention (0° = upper vertical
meridian, +90° = right horizontal, ±180° = lower vertical). Analyses fold
the two hemifields: 0 = UVM, 90 = HM, 180 = LVM.

### Hand-drawn borders

To fine-tune the CNN on TOME, a rater draws V1–V3 borders by hand, after
training on NYU subjects until they score as well as the NYU-retrained
CNN on a blind test set.

```matlab
setpref('conesToCortex', 'rater', 'GKA');   % once
drawNextBorders("practice")   % NYU, feedback after each save
S = scoreDrawnBorders("GKA", set="practice");
drawNextBorders("test")       % 9 NYU subjects, no feedback
S = scoreDrawnBorders("GKA");  % pass marks in S.pass
drawNextBorders("tome")       % TOME subjects
```

- `drawBorders` shows one hemisphere's occipital flat map
  (`occipitalFlatMap`; right hemispheres mirrored so the fovea is on the
  left in both; dorsal up), with empirical polar angle, eccentricity,
  field sign (`empiricalFieldSign`) or R² over the curvature, and
  inferred iso-eccentricity lines (thick at 7°). No other borders are
  shown while drawing.
- The rater draws six lines from the fovea outward: V1/V2, V2/V3 and
  the outer edge of V3, each dorsal and ventral. `bordersToLabels`
  turns them into V1–V3 labels (the polygon between each pair of
  lines).
- Each hemisphere is saved as `drawnBordersDir(rater, dataset)/
  <subject>_<hemi>.mat`. In practice mode the NYU borders and the Dice
  overlap are shown after saving.
- `scoreDrawnBorders` compares the rater's labels with the NYU drawn
  labels within 7° (inferred eccentricity): V1–V3 Dice, V1/V2 border
  distance (mm), and per-subject V1 wedge HVA (correlation and bias). It
  scores the NYU-retrained CNN and the inferred labels the same way.
  On the test set the CNN scores V1 Dice 0.92, border 1.55 mm, HVA r
  0.91 and bias +7 (±20° wedges); the provisional pass marks are about
  that level.

## Figures

Modelled on the prior analysis's figure set (`groupModelFitFigures`,
`polarModelFigures` in retinaTOMEAnalysis), adapted to the current data
and model:

- `plotAOModelGroup` writes `results/polarModel/group/01–10`: model
  components, group data and fit as polar and retinal surfaces, polar
  images of data/fit/residual, density across polar angle, data and fit
  by meridian, every subject's fit by meridian (with Curcio et al. 1990
  if the rgcDisplacementMap code is on the path), the number of subjects
  per polar cell, distributions across subjects, and the model
  extrapolated beyond the data.
- `plotAOSubjectModel("all")` writes one figure per subject to
  `results/polarModel/subjects/`: data and fit surface, data and
  residual images, density across polar angle, meridian profiles, and a
  parameter summary with the subject's rank.

## Requirements

MATLAB R2026b with the Image Processing, Optimization, Statistics and
Signal Processing toolboxes. The spectacle magnification for subject
11051 (`aoOpticsCorrection`) was computed once with `createSceneGeometry`
from gkaModelEye and is stored as a number, so gkaModelEye is not needed to
run the code.

## Prior code

`retinaTOMEAnalysis/code/coneDensity` performed aims 1 and 2. It is the
reference for this project, not a dependency. In brief:

- `processDensityMaps.m`: for each subject and source, loads the map,
  corrects 11051 for its −8.5 D spectacle lens, finds the foveal centre from
  the density ring (`findRingCenter`), pads to an 18000-pixel square
  centred on the fovea, removes values above a multiple of a reference
  density curve, down-samples by 0.05, mirrors OS eyes, converts to polar
  form (`convertImageMapToPolarMap` → `ImToPolar`), removes the
  falling-density region inside the parafoveal peak (confocal and split),
  and keeps the central blob of the fovea map.
- `fitModelToAllData.m`: builds a composite polar map per subject from
  confocal data at 0.75–1.5° and split-detection data beyond 1.75°
  (the fovea map was prepared but not yet used), fits the group mean, then
  fits each subject with a reduced model.
- `coneDensityModel.m` / `fitDensitySurface.m`: density is a sum of two
  exponentials in eccentricity, multiplied by (1 + polar modulation). The
  modulation is a sum of cos/sin at 1 cycle, cos at 2 and cos at 4 cycles
  around the circle, each scaled by a gamma function of eccentricity and
  phase-shifted (20 parameters). The reduced per-subject model keeps the
  group polar shape and fits the exponentials, an overall polar gain and a
  rotation.
- `polarModelFigures.m`, `groupModelFitFigures.m`: figures.
