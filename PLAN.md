# XES analysis of JUNGFRAU von Hamos data — plan

## What the data is (established from run 156, Fe foil)

* Files: `raw_data_jf/NNNNNNN/NNNNNNN_JFhM05_JF0.5M05_c0.h5`
  * `R{run:04}/scan_dat/JF0.5M05_c0/data` — `(frames, 512, 1024)` float32, **already
    pedestal/gain corrected, units of keV** (verified: `(raw&0x3fff - G0_pedestal)/G0_gainmap`).
  * Masked/bad pixels are written as `-200000` (identical to `calib_info/G0_mask == 0`).
  * `calib_info/*` holds pedestals, gain maps and masks; per-frame `pulse_id`, `framenum`, ...
  * Despite being described as a "4M", these files contain **one 0.5M module (512 × 1024)**
    — the code treats the module as a single 512×1024 image (75 µm pixels, ASIC gaps not
    expanded; the double-size gap pixels show as faint lines at x=256,512,768 / y=256).
* Dispersion is along **fast (x)**; each analyser crystal produces a horizontal streak at its
  own y (and x offset, since crystals are not perfectly aligned).
* Run 156 shows six streaks. Pixel-energy histograms (the JF resolves ~6.4 vs ~7.1 keV)
  identify them:
  | y (approx) | x range | pixel energy | identification |
  |---|---|---|---|
  | ~60  | 200–600 | 6.2 keV | Fe Kα doublet (Kα2 @x≈320, Kα1 @x≈390) |
  | ~95  | 550–730 | 6.7 keV | Fe Kβ (weak)  |
  | ~115 | 750–920 | 6.7 keV | Fe Kβ |
  | ~190 | 600–1024 | 6.7 keV | Fe Kβ (strong) |
  | ~220 | 150–600 | 6.2 keV | Fe Kα doublet (Kα2 @x≈290, Kα1 @x≈370) |
  | ~420 | 500–620 | 6.2 keV | Fe Kα (weak) |
* Energy increases with x (Kα1, the stronger line, is to the right of Kα2; Kβ' shoulder
  extends left of Kβ1,3).
* Peak pixels see many photons per frame (pile-up), so **single-photon counting fails in
  the peaks**: the spectrum must be built by *integrating deposited energy* and dividing by
  the nominal line energy. A low threshold (default 1.5 keV) removes pedestal noise.
* A diffuse, uniform fluorescence background (plus ~9 keV scatter) covers the whole sensor
  → subtract per-column background from side bands above/below each ROI.

## Processing model

For each ROI (one analyser crystal image):

1. `I(x) = Σ_y∈ROI Σ_frames v(x,y)·[v > thr] / E_line` (photons per column)
2. `B(x)` = same from the background bands, scaled by row count → `S(x) = I(x) − B(x)`
3. Energy axis from a per-ROI von Hamos calibration (below).
4. Spectra from ROIs of the same line are rebinned on a common energy grid and summed.

### Energy calibration (von Hamos geometry)

Source and detector lie on the cylinder axis. A ray of energy `E` reflects at Bragg angle
`θ(E) = asin(hc / (2 d E))` and hits the detector at axial position

    x(E) = x0 + s · (2R / tan θ(E)) / p          (p = pixel size, s = ±1)

* `R` — crystal radius of curvature / distance from axis to crystal (default: 500 mm
  ÷ … see below), `d` — analyser d-spacing, `x0` — per-crystal offset.
* If the given "distance to the array = 500 mm" is the sample→crystal distance `L`, then
  `R = L sin θ`. Because R, d and the precise geometry are not well known, **the calibration
  fits an effective dispersion** using known emission lines:
  * Kα crystals: Kα1 (6403.84 eV) and Kα2 (6390.84 eV) are both resolved → fit `x0` and
    `R` (two lines, two unknowns).
  * Kβ crystals: only Kβ1,3 (7058.0 eV) is sharp → fit `x0`, take `R` from the mean of
    the Kα crystals (same array geometry) — or a user-supplied value.
* Default analyser reflections (overridable per ROI): Fe Kα — Ge(440); Fe Kβ — Ge(620).
  Over the few-tens-of-eV windows involved, the result is insensitive to the exact
  choice as long as the effective R is fitted.

### Calibration procedure (whenever the crystals move — a "special run")

1. Collect a short run (≥ 500 frames) on a reference foil (Fe, run 156 here).
2. `xes sum <run>` → summed image + PNG, to eyeball.
3. `xes find-rois <run> -o config.toml` — automatic streak detection (row projection after
   background removal), x-extent per streak, line identification from the mean
   deposited-pixel energy (Kα vs Kβ). Edit the TOML if needed.
4. `xes calibrate <run> -c config.toml` — fits peaks per ROI (pseudo-Voigt/Gaussians via
   Levenberg–Marquardt), solves the geometry and writes calibration back into the TOML.
   Produces diagnostic plots.
5. Use that `config.toml` for all subsequent runs until the next movement/calibration run.

### Processing

`xes process -c config.toml <runs...>` → per run:
* `spectra/run_NNNNNNN_<roi>.csv` (pixel, energy, signal, bg, error)
* `spectra/run_NNNNNNN_<line>.csv` (merged per line)
* `spectra/run_NNNNNNN.png` — annotated plots (reference line energies + wavelengths
  marked), one panel per line.

## Implementation (Rust, `xes/`)

* `hdf5-metno` (HDF5 I/O), `ndarray`, `rayon` (parallel over frames/chunks),
  `clap` (CLI), `serde` + `toml` (config), `plotters` (plots), `levenberg-marquardt` +
  `nalgebra` (fits), `find_peaks` (peak search), `csv`, `anyhow`.

## Steps

1. [x] Explore data, identify geometry and lines.
2. [x] Rust skeleton, HDF5 reading of a run, summed image (`sum`).
3. [x] ROI finder (`find-rois`) + config format.
4. [x] Spectrum extraction + background subtraction.
5. [x] Calibration fit (`calibrate`).
6. [x] `process` with merged spectra, CSV + annotated plots.
7. [x] Run on 156; sanity checks; document usage in README.

## Findings during implementation

* Calibration chose Si(333) for Fe Kα (θ=67.85°, implied distance ≈520 mm vs nominal
  500 mm) and Ge(531) for Kβ (nearest Bragg angle). Kα1 FWHM 3.4–4.1 eV, Kβ1,3 4.1 eV.
* Crystal images are sheared/segmented → per-row alignment (`row_shifts`).
* Crystal FeKb_y186 is intrinsically broad (6.9 eV): kept but excluded from merging.
  FeKa_y419 and FeKb_y96 are unusable (unresolved/smeared) and get disabled.
* Crystals moved between run 150 and 156 (run 150 pattern differs entirely).
* Sample runs after 156 have all images ~27 rows lower (source position differs) →
  automatic y registration in `process`.
* See README.md for usage.
