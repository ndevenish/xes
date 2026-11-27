# xes — XES spectra from the JUNGFRAU behind the von Hamos analyser array

`xes/` is a Rust tool that turns JUNGFRAU runs (`raw_data_jf/NNNNNNN/*.h5`) into
energy-calibrated, background-subtracted Kα / Kβ emission spectra, handling several
analyser crystals imaged at different places on the detector.

## Build

```sh
cd xes
cargo build --release          # binary: xes/target/release/xes
```

`.cargo/config.toml` points the build at the HDF5 2.x shipped with the beamtime DIALS
install and embeds its library path, so the binary runs without `LD_LIBRARY_PATH`.

## Quick start

```sh
X=../xes/target/release/xes
# 1. calibration run (reference foil, e.g. Fe foil run 156)
$X find-rois 156 -o xes.toml --element Fe        # detect crystal images → config
$X calibrate 156 -c xes.toml                     # fit lines, store energy calibration
# 2. data
$X process 157 158 160-170 -c xes.toml -o spectra          # one spectrum set per run
$X process 157-200 --combine -c xes.toml -o spectra        # sum runs first
$X process spectra/run_*_sum.h5 --combine -c xes.toml -o combined   # same, from saved sums
```

Every command takes `--max-frames N` (only use the first N frames) and `--data-dir`
(default `/pal/data/dls/ue_261126_SFX/raw_data_jf`). A run can also be given as a path
to an `.h5` file.

## What the data look like

* One 0.5M module, 512 × 1024 pixels at 75 µm. `data` is already pedestal- and
  gain-corrected **in keV**. Masked pixels are −200000.
* Dispersion runs along **x (fast)**. Each analyser crystal makes its own band at its own
  y (and x offset, since the crystals are not perfectly aligned).
* In run 156 (Fe foil) there are 3 Kα crystals (doublets near y = 61, 218, 419) and
  4 Kβ crystals (y = 96, 111, 152, 186). Energy increases with x. Not all of them
  contribute: see [crystals that contribute little or
  nothing](#footnote-crystals-that-contribute-little-or-nothing).
* Peak pixels pile up many photons per frame, so photons are **not** counted
  individually. Deposited energy above a noise threshold (1.5 keV) is summed and
  divided by the line energy.
* Chip-edge pixels are double width (1024 columns span 1030 pitches). Spectra are built
  on the physical pixel grid, with large pixels split in two, so the energy axis has
  no kinks.

![The crystal is a strip cut from a cylinder around the source-detector axis](https://github.com/ndevenish/xes/blob/readme_images/images/cylinder.svg?raw=true)

![Von Hamos layout: source, crystals and detector on one cylinder axis](https://github.com/ndevenish/xes/blob/readme_images/images/setup.svg?raw=true)

![Higher energy reflects at a smaller angle and lands further along x](https://github.com/ndevenish/xes/blob/readme_images/images/dispersion.svg?raw=true)

![Each crystal lights its own band of rows; energy runs along x](https://github.com/ndevenish/xes/blob/readme_images/images/detector_rois.svg?raw=true)

Each crystal is straight along the axis, which spreads the energies along x, and curved
around it, which focuses them back onto the axis. A cut that contains the axis (the side
views) therefore shows the crystal as a straight line; the curvature appears only in the
end view. The diagrams are based on the "XES von Hamos geometry and energy mapping" note,
redrawn with the run 156 ROIs and calibration from `xes156.toml`.

## Calibration procedure (repeat whenever the crystals move)

1. **Take a reference-foil run** of the same element as your sample (a few hundred
   frames is plenty: 500 frames of run 156 gives over 10⁷ photons).
2. **`xes find-rois <run> -o xes.toml --element <El> [--distance 500]`**
   * Sums the run (noise threshold 1.5 keV) and applies a y high-pass filter (running
     median over 41 rows). This suppresses the uniform background and the broad
     out-of-focus vertical streaks.
   * Finds rows that contain long (≥ 40 px) horizontal runs of significant signal and
     groups them into bands. Each band's x extent is grown from its brightest column,
     and background bands are placed above and below it, avoiding other crystals.
   * Labels each band Kα or Kβ from the energy histogram of *isolated single-pixel
     events* in its core (full charge collection, so the detector resolves 6.4 vs
     7.06 keV).
   * Writes `xes.toml` and `out/rois_<run>.png` (log image with ROIs and background
     bands). **Look at the PNG.** The TOML is meant to be edited: change ranges, set
     `enabled = false`, or add ROIs by hand.

     ![find-rois on run 156: detected ROIs with background bands](https://github.com/ndevenish/xes/blob/readme_images/images/rois_0000156.png?raw=true)
3. **`xes calibrate <run> -c xes.toml`**
   * **Row alignment.** Crystal images are tilted or segmented: run 156 crystal y61
     shears by about 1 px/row. Each row is cross-correlated against the ROI sum and the
     shifts are stored as `row_shifts`. This improved y61 Kα1 from 4.0 to 3.4 eV FWHM.
     Turn it off with `--no-align`.

     ![Per-row alignment of two run 156 ROIs](https://github.com/ndevenish/xes/blob/readme_images/images/row_alignment_0000156.png?raw=true)

     Top: each ROI row as recorded (normalised per row), where the lines are sheared.
     Middle: the rows after `row_shifts`. Bottom: the summed spectrum without (grey)
     and with (red) the alignment.
   * **Line shape.** The Fe lines are asymmetric: Kα1/Kα2 have low-energy satellites,
     Kβ1,3 has the Kβ′ tail, and the crystal images add asymmetry of their own. Lines are
     therefore fitted with *split* pseudo-Voigts (Levenberg–Marquardt), which have separate
     half-widths below and above the maximum. The tabulated energies are assigned to the
     **maxima of the fitted profile**. A symmetric fit put its centre on the tail side,
     which left measured peaks reading 0.3–0.5 eV high. In the run 156 fits, χ²ᵣ dropped
     from 98→10 (y61), 568→90 (y218) and 10→0.7 (y111). `--symmetric-peaks` restores
     the old model.
   * **Kα crystals.** The Kα1/Kα2 doublet is fitted with two such peaks. The two known
     energies fix both the offset and the dispersion. One analyser reflection is chosen for all Kα crystals: the one whose
     implied sample→crystal distance (R/sin θ) best matches `geometry.distance_mm`
     (500 mm). For run 156 that is **Si(333)**, θ = 67.85°, distance ≈ 520 mm,
     0.174 eV/pixel.
   * **Kβ crystals.** Only Kβ1,3 is sharp, so it fixes the offset. The dispersion uses
     the Kα-derived distance, with the reflection whose Kβ Bragg angle is closest to
     the Kα angle (a von Hamos array works near a single angle). For Fe that is
     **Ge(531)**, θ = 66.7°, 0.20 eV/pixel. Override with `--kb-reflection "Si(531)"`
     etc. if you know the real crystals; `--ka-reflection` works the same way.
   * **Quality gates.**
     * Kα: doublet area ratio within 1.3–3.2 and resolved; implied distance within 15%
       of the median.
     * Any line: FWHM at most 2× the best crystal of that line.
     * Failing ROIs are set `enabled = false`, with the reason in `note`. Keep them
       with `--keep-all`.
     * ROIs with FWHM more than 1.5× the best are kept but get `merge = false`, so
       they don't blur the merged spectrum.
   * **Inter-crystal offsets.** Each crystal's spectrum is cross-correlated against
     the strongest crystal of the same line, and the offset is stored as `xcorr_ev`. The
     offsets are not zero, because crystals with different line shapes correlate slightly
     off their maxima. `process` uses them as the target when it registers crystals (below).
   * After calibration each ROI's x range is widened to the full line window
     (Kα2 − 30 … Kα1 + 30 eV; Kβ1,3 − 70 … Kβ2,5 + 20 eV, clipped to the detector).
   * Outputs: `out/calibration_<run>.png` (per-ROI fits against pixel) and
     `out/calibration_<run>_spectra.png` (calibrated foil spectra against the
     reference lines). The calibration is written back into `xes.toml`.


     ![calibrate on run 156: per-ROI line fits against physical pixel](https://github.com/ndevenish/xes/blob/readme_images/images/calibration_0000156.png?raw=true)

     `calibration_<run>.png`: each ROI's row-aligned spectrum (black), its background
     (grey) and the fitted profile (red), with the reference lines at their fitted
     positions. FeKb_y186 is fitted but excluded from the merge for its width.

     ![Calibrated run 156 foil spectra against the reference lines](https://github.com/ndevenish/xes/blob/readme_images/images/calibration_0000156_spectra.png?raw=true)

     ![Energy and wavelength against physical pixel for each calibrated crystal](https://github.com/ndevenish/xes/blob/readme_images/images/energy_map.svg?raw=true)
4. Use that `xes.toml` for every run until the next movement and calibration run.

### Sample position: automatic y registration

The emitting volume of a sample (jet) need not sit where the foil did. That moves every
crystal image along **y**, the non-dispersive direction: in runs 157/200 the images are
26–28 rows lower than in foil run 156. `process` therefore searches a common y offset
(default ±80 rows) that maximises the background-subtracted ROI signal, and applies it
before extraction. Use `--y-offset N` to fix it, or `--y-offset 0` to disable it.

![Runs 157-180 combined, with the ROIs at the found y offset](https://github.com/ndevenish/xes/blob/readme_images/images/process_0000157-0000180_image.png?raw=true)

Runs 157–180 combined: the ROIs drawn at the common y offset of −27 rows. The Kβ ROIs
are then refined individually by a few rows (see "Known limitations / ideas").

### Sample position: inter-crystal energy registration

A displaced source also moves each crystal's image along **x**, and by a *different*
amount for each crystal. Without correction, the crystals disagree on the energy scale
(by about 1 eV for Kα and up to 1.8 eV for Kβ in runs 157–180) and the merged spectrum
is blurred. `process` therefore registers the crystals of each line **to each other**.
Each crystal is cross-correlated (0.05 eV grid, ±8 eV) against the reference crystal of
that line: the merged crystal whose main-line signal is most significant. Its calibration
is then shifted in x until it reproduces the `xcorr_ev` offsets measured on the
calibration run. The foil run therefore reprocesses with zero shift.

* Only *relative* shifts are removed. A chemical shift common to all crystals is kept,
  and the absolute scale follows the reference crystal.
* A crystal is registered only if both it and the reference have a main-line
  significance S/σ ≥ 15 (`--x-align-min-snr`). Otherwise it is left as calibrated and
  the reason is printed. In practice Kα is registered in single runs, but Kβ is
  registered only in combined runs.
* `--no-x-align` turns it off. `--x-align-max` sets the search range.

The absolute energy of the reference crystal is still only as good as the assumption that
the jet and the foil sit at the same point along the spectrometer axis. If that matters,
measure the foil at the sample position, or keep a known line in the sample as an
internal reference.

## Outputs of `process`

For each run (or each `--combine` group), in `-o DIR`:

![Merged Kα and Kβ spectra of runs 157-180](https://github.com/ndevenish/xes/blob/readme_images/images/process_0000157-0000180_spectra.png?raw=true)


| file | content |
|---|---|
| `run_<label>.png` | Annotated spectra, one panel per line (Kα, Kβ). The merged sum is in black; individual crystals are scaled and coloured. Red dashed lines mark the reference lines, labelled with energy (eV) and wavelength (Å). The bottom axis is energy, the top axis wavelength. |
| `run_<label>_image.png` | Detector sum with the (y-registered) ROIs drawn on it |
| `run_<label>_<El><Ka/Kb>.csv` | Merged spectrum: `energy_ev, wavelength_a, signal_photons, error, n_rois` (0.25 eV bins, flux-conserving rebinning) |
| `run_<label>_<roi>.csv` | Per-crystal spectrum on physical pixels: `x_physical, energy_ev, wavelength_a, signal_photons, error, background_photons` |

`signal_photons` = (Σ deposited keV above threshold) / (line energy in keV), minus the
background from the side bands (per column, scaled to the ROI height).

### Saved per-run sums

A per-run `process` (without `--combine`) also writes `run_<label>_sum.h5`: the run's
thresholded detector sum as it was accumulated, before any y or energy registration.
It holds `energy` (f64), `hits` (u32), `mask` (u8, 1 = good) and the per-frame totals
`frame_total`, plus the attributes `xes_sum`, `label`, `source` (the raw file),
`threshold_kev`, `n_frames`, `run_frames` and `max_frames` (only when one was given).
It is about 3 MB with gzip.

`process` accepts these files wherever it accepts a run, so `--combine` can add saved
sums, or a mix of sums and raw runs, without reading the raw frames again. The result
is identical to combining the raw runs, because each sum already has its masked pixels
zeroed and the sums are added the same way. The y offset and the energy registration are
still found on the combined total. A sum is refused if its `threshold_kev` differs from
the config's, or if it does not hold the frames that `--max-frames` asks for. A run that
is given twice in one `--combine` is also refused.

## Config reference (`xes.toml`)

```toml
merge_step_ev = 0.25            # bin width of merged spectra
[detector]
pixel_size_mm = 0.075
threshold_kev = 1.5             # per-pixel noise cut
[geometry]
distance_mm = 500.0             # nominal sample → crystal distance
energy_increases_with_x = true  # set by calibrate

[[roi]]
name = "FeKa_y61"
element = "Fe"                  # Mn Fe Co Ni Cu Zn known
emission = "Ka"                 # or "Kb"
y = [52, 70]                    # rows [start, end)
x = [139, 556]                  # columns [start, end)
background = [[42, 50], [72, 80]]
enabled = true
merge = true
row_shifts = [...]              # one per row, from calibrate
fwhm_ev = 3.36                  # measured resolution
xcorr_ev = -0.035               # offset vs the line's strongest crystal on the calibration run
note = "..."                    # reason if disabled / not merged
[roi.calibration]               # x(E) = x_ref + sign·(2R/p)(cot θ(E) − cot θ(E_ref))
reflection = "Si(333)"
d_spacing_a = 1.0452
radius_mm = 480.9
e_ref_ev = 6403.84
x_ref = 390.32                  # physical pixel of E_ref
sign = 1.0
```

## Known limitations / ideas

* Kβ dispersion depends on the assumed Kβ reflection (cos θ enters directly). Ge(531)
  vs Si(531) changes the Kβ eV/pixel by about 35%, but not the Kβ1,3 position. If the
  real analysers are known, pass `--kb-reflection`. The Kβ2,5 / valence-to-core region
  falls off the detector for the current alignment.
* After the common y offset, each crystal's offset is refined within ±6 rows. The
  refinement is accepted only if that crystal's signal rises by more than 3σ: for run
  157, FeKb_y111 needs −33 rows against a common −28, and gains 44× in signal.
* The broad vertical (out-of-focus) components of the Kα crystals are not used as
  signal. They are cancelled by the adjacent background bands.
* Multi-module (`_c0`, `_c1` …) runs are not yet supported. Only one module is present
  in this beamtime's data.

## Footnote: crystals that contribute little or nothing

Of the seven crystal images in run 156, only four go into the merged spectra (two Kα,
two Kβ). In the sample runs the merged Kβ spectrum rests mostly on one crystal. Signal
figures below are background-subtracted photons summed over each ROI, for runs 157–180
combined.

* **FeKa_y419 (Kα): disabled.** `calibrate` found a Kα1/Kα2 area ratio of 20 (about 2
  expected): the image is faint and the doublet is not resolved. Its photons are lost.
  It may be partly off the detector or badly aligned.
* **FeKb_y96 (Kβ): disabled.** Its FWHM is 13.4 eV against 4.1 eV for the best Kβ
  crystal, and one of its rows is offset by about 16 px from its neighbours, which
  suggests a segmented or poorly bent image.
* **FeKb_y186 (Kβ): the brightest Kβ crystal, but not merged.** Its resolution is 6.7 eV
  against 3.6 eV, so `calibrate` sets `merge = false`. Its row shifts span −9.7…+14.1 px,
  and row alignment only partly corrects the shear. In runs 157–180 it collects 229,000
  photons, against 41,000 for FeKb_y111 and 11,000 for FeKb_y152. **The merged Kβ spectrum
  therefore uses less than a fifth of the Kβ photons recorded.** If counts matter more
  than resolution (for example, for the Kβ1,3 position or the Kβ′ intensity), set
  `merge = true` for it, or use its own `run_<label>_FeKb_y186.csv`.
* **FeKb_y152 (Kβ): merged, but nearly empty in the sample runs.** It is fine on the foil
  (FWHM 3.6 eV). In runs 157–180, though, it holds 11,000 photons on a background of
  4.3 million (main-line S/σ 5.4, against 45.9 for FeKb_y111), so it is too weak to be
  energy-registered. It adds a little signal and a lot of background variance to the
  merged Kβ spectrum, so check whether the merge is better without it (`merge = false`).
  It also needed its own y offset (−33 rows against the common −27). This suggests that
  moving from the foil to the jet moves its image differently from the others.
* **FeKa_y61 (Kα): merged, but weak in the sample runs.** It collects 158,000 photons,
  against 1.08 million for FeKa_y218, so the merged Kα spectrum is about 87% FeKa_y218.

All of these come from one calibration (run 156) and one block of sample runs. Recheck
them after any realignment of the spectrometer.
