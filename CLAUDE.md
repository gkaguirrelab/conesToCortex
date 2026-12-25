# conesToCortex: notes for Claude

Read `HANDOFF.md` at the start of a session for the current state and next
steps. `README.md` describes the project for people.

## Project

Fifty healthy Human Connectome Project (TOME) participants had adaptive
optics (AO) imaging of one eye. Confocal and split-detection montages were
run through the automated "Fouriest" cone density algorithm (Cooper et al.
2019, TVST). Confocal images were analyzed twice: a peripheral pass
(`Results_foveated`) and a foveal pass (`Results_fovea_map`). The same
people had fMRI retinotopic mapping.

Aims:
1. Align and combine the confocal, foveal confocal and split-detection
   density maps for each subject.
2. Fit a parametric model to the polar form of each combined map
   (eccentricity × polar angle).
3. Process the cortical retinotopic maps into estimates of cortical
   magnification within and across visual areas.
4. Relate individual variation in cone density to individual variation in
   cortical magnification.

## Data (read-only)

- Root: `/Users/aguirre/Aguirre-Brainard Lab Dropbox/Geoffrey Aguirre/TOME_c2cx/`
- **Never write, move or delete anything in TOME_c2cx** (two exceptions,
  only when the user asks: Flywheel downloads into `retinotopicMaps/`,
  and public datasets into `externalData/`; see below). Results go in
  `results/` in this repo (git-ignored).
- `rawAdaptiveOpticsData/<subject>_<OD|OS>/` (50 subjects, 22 GB):
  - `confocal/Results_foveated/*_confocal_Fouriest_Result.mat`
  - `split detection/Results_foveated/*_split_Fouriest_Result.mat`
    (note the space in the folder name)
  - `confocal/Results_fovea_map/<subject>_<eye>_Fovea.mat`
- Missing files: 11018_OS has no peripheral confocal result; 11052_OD has no
  fovea map. All others have all three.
- Peripheral result files (MATLAB v7.3, up to 320 MB) hold the whole
  Fouriest workspace. Useful variables: `density_map` (cones/deg², NaN
  outside the montage), `foveamask`, `fovea_coords` ([col row]),
  `pixelsperdegree`, `micronsperdegree`, `axiallength`, `scaling`, `unit`,
  `lut`, `global_scale`, `rel_scale`. **Caveat:** the stored
  `axiallength`, `micronsperdegree` and `pixelsperdegree` are the last row
  of `lut`, not the subject's. The canvas scale is 1/`scaling` px/deg;
  each subject's measured axial length is their row of `lut` (see
  HANDOFF "Scale fields").
  Confocal and split maps of a subject share one canvas size.
- Fovea files hold `densim` (full canvas; zero outside the fovea patch;
  1, 2 or 4 planes, only plane 1 is non-zero in those checked), a cropped
  `density_map`, `imbox`, `confmap`, `spacmap`, `summap`, `weightedmap`.
- **Fovea-map caveat:** for 11002_OS the fovea `densim` is 16775×15827
  (confocal canvas 14349×13539) and peaks at 0.088, apparently cones/µm²
  rather than cones/deg². 11015_OD and 11018_OS also have fovea canvases
  that differ in size from their confocal canvas. Check units and canvas
  registration for every subject before combining.
- Load only the variables needed, by name: `load(f,'density_map')`. Loading
  warns that `roi_size_fcn` refers to a function on a Windows path; ignore.
- `retinotopicMaps/<TOME_30xx>/` (42 subjects) holds data the user had
  Claude download from Flywheel (group `tome`, project `tome`) at their
  request: bayesprf v0.2.5 outputs, plus `surf/` and `empiricalPRF/`
  (the gear's inputs), `<s>_maps_cifti.zip` (32k forwardmodel fits),
  `surf32k/` (32k fs_LR surfaces), and extra FreeSurfer files for the
  CNNs (`surf/{lh,rh}.{thickness,area.mid,sphere}`, `mri/ribbon.mgz`). Downloading further Flywheel data into this folder
  is the one allowed write in TOME_c2cx, and only when the user asks.
  Flywheel access: Python SDK in a scratch venv, key in
  `~/.config/flywheel/user.json` (see HANDOFF "Cortical retinotopic
  maps").
- The TOME "empirical" pRF maps were fitted on 32k fs_LR CIFTI data
  (HCP pipeline, 2 mm FWHM surface smoothing) and interpolated to the
  native surface; bayesprf used `scale` 100, so inferred maps hug the
  data (HANDOFF "Provenance of the TOME pRF maps").
- Retinotopic polar angle (inferred and empirical maps) uses
  neuropythy's convention: 0° = upper vertical meridian, +90° = right
  horizontal, ±180° = lower vertical. This differs from the retinal
  convention above; state which one a function uses.

- Public comparison data (NYU Retinotopy Dataset parts, Benson 2021 OSF
  tables) were downloaded at the user's request and, also at their
  request, moved on 2026-12-25 from `results/external/` to
  `TOME_c2cx/externalData/`; `nyuDataRoot()` points there. NYU conventions:
  vistasoft y points down; inferred angle unsigned (see HANDOFF).
  Also there: Benson et al. 2025 CNN weights (`benson2025_osf_c49dv/`)
  and the extra NYU FreeSurfer files the CNNs need.

- Hand-drawn borders (drawBorders) save to `drawnBordersDir()`:
  `results/drawnBorders/<rater>/` unless the preference
  `conesToCortex/drawnBordersDir` points elsewhere. They are hours of a
  person's work: never move or delete them without asking.

## Prior code (reference only)

`/Users/aguirre/Documents/MATLAB/projects/retinaTOMEAnalysis/code/coneDensity`
did aims 1–2. Read it for reference; never edit it, and don't copy it
wholesale. New code is written here. See README "Prior code" for a summary.

## Code conventions

- All code is MATLAB, in `code/`, except `code/python/`, which runs
  the Benson et al. 2025 CNNs (PyTorch); see HANDOFF "CNN visual-area
  labels". Functions follow the header style of
  `/Users/aguirre/Documents/MATLAB/exampleHeader.m`: H1 line, Syntax,
  Description, Inputs, Optional key/value pairs, Outputs, Examples in a
  `%{ ... %}` block.
- Use `arguments` blocks for validation, with name=value options. Never
  `inputParser`.
- No hard-coded paths to data inside functions: pass a data root, with a
  default from a single helper or preference.
- Use per-subject scale values from the data files rather than
  constants: 1/`scaling` for px/deg, and the subject's own `lut` row for
  axial length (µm/deg = 291 × AL / 24).
- Montages are in fundus view: superior retina up; for right eyes nasal
  retina to the right (confirmed by the user). Left eyes (OS) are mirrored
  to pseudo right eyes before polar analysis.
  State the polar-angle convention (0° = nasal, 90° = superior) in any
  function that uses it.

## Running MATLAB

- Headless: `/Applications/MATLAB_R2026b.app/bin/matlab -batch "..."`,
  piping through `grep -v "^Resetting\|^Adding"` to drop toolbox noise.
- Put temporary scripts in the session scratchpad, never in the data folder.
  Batch several steps into one script; run anything longer than about
  2 minutes in the background.
- Path: `addpath(genpath('code'))` from the repo root.

## Git

- Repo: `github.com/gkaguirrelab/conesToCortex`, branch `main`.
- The user has authorized commit, push, pull and merge. Commit at sensible
  checkpoints with clear messages; never commit `results/` or data.
- Remove old results by moving them to `~/.Trash`, not by permanent delete.

## Working with the user

- Proceed without asking when the request already covers the step; ask only
  for decisions that are genuinely the user's (model choices, exclusions,
  how to combine data sources).
- Keep `HANDOFF.md` current at the end of each working session.
- Record any new problem found in the source data in
  `UPSTREAM_DATA_FIXES.md`, with its workaround here.
