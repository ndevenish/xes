//! Registration of a run's crystal images to the calibration ROIs.
//!
//! In von Hamos geometry a displacement of the emitting volume (e.g. a sample jet at a
//! slightly different position from the calibration foil) moves every crystal image
//! along the non-dispersive direction (y): a common offset, refined per crystal.
//! It also moves the images along x by a different amount for each crystal; that is
//! handled by [`xalign`], which registers crystals relative to each other only, so
//! that genuine chemical shifts (common to all crystals) survive.

use crate::config::{Config, Roi};
use crate::io::Accumulated;
use crate::spectrum;

/// Copy of `roi` moved by `dy` rows, or None if it would leave the detector.
pub fn shifted(roi: &Roi, dy: isize, ny: usize) -> Option<Roi> {
    let mv = |r: [usize; 2]| -> Option<[usize; 2]> {
        let a = r[0] as isize + dy;
        let b = r[1] as isize + dy;
        (a >= 0 && b as usize <= ny).then_some([a as usize, b as usize])
    };
    let mut out = roi.clone();
    out.y = mv(roi.y)?;
    out.background = roi.background.iter().filter_map(|b| mv(*b)).collect();
    if out.background.is_empty() {
        return None;
    }
    Some(out)
}

/// Background-subtracted photons inside the enabled ROIs shifted by `dy`.
fn score(acc: &Accumulated, cfg: &Config, dy: isize) -> Option<f64> {
    let ny = acc.energy.nrows();
    let mut total = 0.0;
    for roi in cfg.rois.iter().filter(|r| r.enabled) {
        let r = shifted(roi, dy, ny)?;
        let rp = spectrum::row_profiles(acc, &r).ok()?;
        total += rp.signal.iter().flatten().sum::<f64>();
    }
    Some(total)
}

pub struct Registration {
    pub dy: isize,
    pub signal: f64,
    pub signal_at_zero: f64,
}

/// Find the y offset in `[-max, max]` maximising ROI signal.
pub fn find_y_offset(acc: &Accumulated, cfg: &Config, max: isize) -> Registration {
    let mut best = (0isize, f64::NEG_INFINITY);
    for dy in -max..=max {
        if let Some(s) = score(acc, cfg, dy) {
            if s > best.1 {
                best = (dy, s);
            }
        }
    }
    Registration { dy: best.0, signal: best.1, signal_at_zero: score(acc, cfg, 0).unwrap_or(0.0) }
}

/// Config with all ROIs moved by `dy`. ROIs that would leave the detector are disabled.
pub fn apply(cfg: &Config, dy: isize, ny: usize) -> Config {
    let mut out = cfg.clone();
    for roi in out.rois.iter_mut() {
        match shifted(roi, dy, ny) {
            Some(r) => *roi = r,
            None => {
                if roi.enabled {
                    eprintln!("warning: ROI {} leaves the detector at y offset {dy}; skipped", roi.name);
                }
                roi.enabled = false;
            }
        }
    }
    out
}

/// Signal and its 1σ error inside one ROI.
fn roi_signal(acc: &Accumulated, roi: &Roi) -> Option<(f64, f64)> {
    let rp = spectrum::row_profiles(acc, roi).ok()?;
    let s: f64 = rp.signal.iter().flatten().sum();
    let v: f64 = rp.variance.iter().flatten().sum();
    Some((s, v.max(0.0).sqrt()))
}

/// Per-ROI refinement of the y offset within `±window` rows of `dy`. A refined offset
/// is accepted only if it raises that ROI's signal by more than `n_sigma` standard
/// errors (otherwise noise would pull weak ROIs around). Returns (name, extra dy).
pub fn refine_per_roi(acc: &Accumulated, cfg: &mut Config, window: isize, n_sigma: f64) -> Vec<(String, isize, f64)> {
    let ny = acc.energy.nrows();
    let mut out = Vec::new();
    for roi in cfg.rois.iter_mut().filter(|r| r.enabled) {
        let Some((s0, e0)) = roi_signal(acc, roi) else { continue };
        let mut best = (0isize, s0);
        for d in -window..=window {
            if let Some(r) = shifted(roi, d, ny) {
                if let Some((s, _)) = roi_signal(acc, &r) {
                    if s > best.1 {
                        best = (d, s);
                    }
                }
            }
        }
        if best.0 != 0 && best.1 - s0 > n_sigma * e0 {
            *roi = shifted(roi, best.0, ny).unwrap();
            out.push((roi.name.clone(), best.0, best.1 / s0.max(1e-9)));
        }
    }
    out
}

/// Inter-crystal registration along the dispersion direction (x).
///
/// A source displaced from the calibration position also moves each crystal's image
/// along x, by a different amount for each crystal of the array. The crystals then
/// disagree on the energy scale and the merged spectrum is blurred. Registering the
/// crystals *to each other* removes this, while a genuine chemical shift (common to
/// all crystals) is kept: the absolute scale follows the group's reference crystal.
pub mod xalign {
    use crate::config::Config;
    use crate::lines;
    use crate::spectrum::{self, RoiSpectrum};

    /// Grid step (eV) for the cross-correlation.
    const STEP: f64 = 0.05;

    pub struct Offset {
        /// Index into `cfg.rois`
        pub roi: usize,
        /// Index of the group's reference ROI in `cfg.rois`
        pub reference: usize,
        /// Energy offset of this ROI's spectrum relative to the reference (eV):
        /// roi(E) ≈ ref(E − de)
        pub de: f64,
        /// False if the correlation maximum was at the edge of the search range
        pub ok: bool,
        /// Significance (signal / σ) of this ROI's main-line signal
        pub snr: f64,
        /// Significance of the reference's main-line signal
        pub ref_snr: f64,
    }

    /// Energy range of the main line(s) used for the significance estimate.
    fn core(el: &str, em: lines::Emission) -> Option<(f64, f64)> {
        let l = lines::lines(el, em)?;
        Some(match em {
            lines::Emission::Ka => (l[1].energy_ev - 5.0, l[0].energy_ev + 5.0),
            lines::Emission::Kb => (l[0].energy_ev - 8.0, l[0].energy_ev + 8.0),
        })
    }

    /// Signal and variance of a spectrum on the common grid.
    fn grid(sp: &RoiSpectrum, e0: f64, n: usize) -> (Vec<f64>, Vec<f64>) {
        let (s, v, _) = spectrum::rebin(sp, e0, STEP, n);
        (s, v)
    }

    /// Cross-correlation offsets (eV) of every calibrated enabled ROI against its
    /// group's reference: the merged ROI whose main-line signal is most significant.
    /// `spectra` correspond to the enabled ROIs of `cfg`, in order.
    pub fn measure(cfg: &Config, spectra: &[RoiSpectrum], max_ev: f64) -> Vec<Offset> {
        let enabled: Vec<usize> = (0..cfg.rois.len()).filter(|&i| cfg.rois[i].enabled).collect();
        let mut groups: Vec<((String, lines::Emission), Vec<usize>)> = Vec::new();
        for (k, &i) in enabled.iter().enumerate() {
            let r = &cfg.rois[i];
            if r.calibration.is_none() || spectra[k].energy.is_none() {
                continue;
            }
            let key = (r.element.clone(), r.emission);
            match groups.iter_mut().find(|g| g.0 == key) {
                Some(g) => g.1.push(k),
                None => groups.push((key, vec![k])),
            }
        }
        let mut out = Vec::new();
        for ((el, em), ks) in groups {
            let Some((lo, hi)) = lines::energy_window(&el, em) else { continue };
            let n = ((hi - lo) / STEP).ceil() as usize;
            let gv: Vec<(Vec<f64>, Vec<f64>)> = ks.iter().map(|&k| grid(&spectra[k], lo, n)).collect();
            let (c0, c1) = core(&el, em).unwrap_or((lo, hi));
            let (b0, b1) = (((c0 - lo) / STEP).max(0.0) as usize, (((c1 - lo) / STEP) as usize).min(n));
            let snr: Vec<f64> = gv
                .iter()
                .map(|(s, v)| {
                    let var: f64 = v[b0..b1].iter().sum();
                    if var > 0.0 { s[b0..b1].iter().sum::<f64>() / var.sqrt() } else { 0.0 }
                })
                .collect();
            let grids: Vec<&Vec<f64>> = gv.iter().map(|g| &g.0).collect();
            let Some(r) = (0..ks.len())
                .filter(|&j| cfg.rois[enabled[ks[j]]].merge)
                .max_by(|&a, &b| snr[a].total_cmp(&snr[b]))
            else {
                continue;
            };
            let reference = grids[r];
            let lag = (max_ev / STEP).round() as isize;
            for (j, &k) in ks.iter().enumerate() {
                let g = grids[j];
                let cc: Vec<f64> = (-lag..=lag)
                    .map(|l| {
                        (0..n as isize)
                            .filter_map(|i| {
                                let q = i + l;
                                (q >= 0 && (q as usize) < n).then(|| reference[i as usize] * g[q as usize])
                            })
                            .sum()
                    })
                    .collect();
                let m = (0..cc.len()).max_by(|&a, &b| cc[a].total_cmp(&cc[b])).unwrap();
                let ok = m > 0 && m + 1 < cc.len();
                let mut d = m as f64 - lag as f64;
                if ok {
                    let (a, c, b) = (cc[m - 1], cc[m], cc[m + 1]);
                    let den = a - 2.0 * c + b;
                    if den.abs() > 0.0 {
                        d += 0.5 * (a - b) / den;
                    }
                }
                out.push(Offset { roi: enabled[k], reference: enabled[ks[r]], de: d * STEP, ok, snr: snr[j], ref_snr: snr[r] });
            }
        }
        out
    }

    /// Move ROI `i`'s calibration so that its spectrum shifts by −`de` eV.
    pub fn apply(cfg: &mut Config, i: usize, de: f64) {
        let px = cfg.detector.pixel_size_mm;
        if let Some(c) = cfg.rois[i].calibration.as_mut() {
            // New x_ref is where the old calibration put energy e_ref + de.
            c.x_ref = c.x_of_energy(c.e_ref_ev + de, px);
        }
    }
}
