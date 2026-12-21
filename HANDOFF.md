# Handoff

Last updated: 2026-12-21

## State

- Repository set up: `code/` (empty), `results/` (git-ignored), `CLAUDE.md`,
  `README.md`, this file.
- Confirmed read access to all 50 subjects in
  `TOME_c2cx/rawAdaptiveOpticsData` and to the prior code in
  `retinaTOMEAnalysis/code/coneDensity`. No analysis code written yet.

## Findings from the first look at the data

- File inventory: 148 `.mat` files. 11018_OS has no peripheral confocal
  result; 11052_OD has no fovea map.
- Peripheral confocal and split results for a subject share a canvas
  (e.g. 11002_OS: 14349×13539). `density_map` is in cones/deg²
  (11002_OS confocal 775–6606; split 682–24774, so split has high outliers).
- Fovea files: `densim` has 1, 2 or 4 planes; only plane 1 is non-zero in
  11028_OD and 11088_OD. For 11028_OD and 11088_OD the fovea canvas equals
  the confocal canvas and values peak near 9400–9800 cones/deg².
- **11002_OS fovea map differs:** canvas 16775×15827 and values up to 0.088,
  consistent with cones/µm² (0.088 × 313.2² µm²/deg² ≈ 8600 cones/deg²).
  11015_OD and 11018_OS also have fovea canvases that differ in size from
  their confocal canvas. These need units checked and the fovea map
  registered to the confocal canvas (e.g. by the scale ratio or by image
  registration) before combining.
- Each file stores its own `pixelsperdegree` (642.7 for 11002_OS) and
  `micronsperdegree` (313.2, from axial length 25.83 mm). The prior code
  hard-coded 642.7.

## Next steps (aim 1)

1. Write a data-access layer: list subjects and file paths, load only the
   needed variables, report missing sources.
2. Audit all fovea files: plane count, units (max value), canvas size
   relative to the confocal canvas, and `imbox`. Decide how to register the
   mismatched ones.
3. Check whether `pixelsperdegree` varies across subjects.
4. Re-implement centring, filtering, mirroring and polar conversion with
   per-subject scale values. Consider a faster polar transform than the
   looped `ImToPolar`.
5. Decide the rule for combining sources (eccentricity bands as in the prior
   code, or weighting by reliability) — a decision for the user.

## Open questions for the user

- Eccentricity ranges or weighting for combining fovea, confocal and split
  maps.
- Whether 11051's spectacle-magnification correction still applies to these
  files.
- Form and location of the cortical data when it arrives.
