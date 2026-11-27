//! Energy calibration of ROI spectra from known emission lines.
//!
//! Kα ROIs: the Kα1/Kα2 doublet gives two known energies → dispersion (radius R)
//! and offset. The analyser reflection is chosen as the one whose implied
//! sample→crystal distance (R / sin θ) is closest to the nominal distance.
//! Kβ ROIs: only Kβ1,3 is sharp → offset from it; the dispersion is taken from the
//! Kα crystals' effective distance, with the reflection whose Kβ Bragg angle is
//! closest to the Kα Bragg angle (analyser arrays are built near one angle), unless
//! one is given explicitly.

use crate::config::{Calibration, Config, Roi};
use crate::fit::{self, FitResult, Peak};
use crate::lines::{self, Emission, Reflection};
use crate::spectrum::RoiSpectrum;
use anyhow::{anyhow, bail, Result};

#[derive(Debug, Clone)]
pub struct PeakFit {
    pub fit: FitResult,
    /// FWHM of the main peak measured directly from the (smoothed) data, pixels
    pub measured_fwhm: f64,
    /// Fitted window
    pub window: (usize, usize),
    /// x position for each reference line used (label, energy, x)
    pub assigned: Vec<(String, f64, f64)>,
}

fn smooth(y: &[f64], half: usize) -> Vec<f64> {
    (0..y.len())
        .map(|i| {
            let a = i.saturating_sub(half);
            let b = (i + half + 1).min(y.len());
            y[a..b].iter().sum::<f64>() / (b - a) as f64
        })
        .collect()
}

/// Indices of the most prominent local maxima, strongest first.
fn prominent_peaks(y: &[f64], n: usize, min_distance: usize) -> Vec<usize> {
    let ys = smooth(y, 2);
    let max = ys.iter().cloned().fold(0.0, f64::max);
    let mut fp = find_peaks::PeakFinder::new(&ys);
    fp.with_min_prominence(0.03 * max);
    fp.with_min_distance(min_distance);
    let mut peaks = fp.find_peaks();
    peaks.sort_by(|a, b| {
        b.prominence.unwrap_or(0.0).total_cmp(&a.prominence.unwrap_or(0.0))
    });
    peaks.iter().take(n).map(|p| p.middle_position()).collect()
}

/// FWHM (in x units) of the peak nearest index `i`, from half-maximum crossings of the
/// lightly smoothed signal, with linear interpolation.
fn measured_fwhm(x: &[f64], y: &[f64], i: usize) -> f64 {
    let ys = smooth(y, 1);
    let half = ys[i] / 2.0;
    let mut l = i;
    while l > 0 && ys[l] > half {
        l -= 1;
    }
    let mut r = i;
    while r + 1 < ys.len() && ys[r] > half {
        r += 1;
    }
    let interp = |a: usize, b: usize| {
        let (ya, yb) = (ys[a], ys[b]);
        if (yb - ya).abs() < 1e-12 { x[a] } else { x[a] + (half - ya) / (yb - ya) * (x[b] - x[a]) }
    };
    let xl = if l < i { interp(l, l + 1) } else { x[l] };
    let xr = if r > i { interp(r - 1, r) } else { x[r] };
    xr - xl
}

/// Fit the calibrant peak(s) of one ROI spectrum (in physical pixel coordinates).
/// With `split`, asymmetric (split pseudo-Voigt) profiles are used. Reference
/// energies are assigned to the *maxima* of the fitted profile, which is where
/// tabulated (Bearden-type) peak energies are defined.
pub fn fit_roi_peaks(sp: &RoiSpectrum, roi: &Roi, split: bool) -> Result<PeakFit> {
    let r = fit_roi_peaks_inner(sp, roi, split)?;
    if !r.fit.converged {
        eprintln!("warning: ROI {}: peak fit did not report convergence", roi.name);
    }
    Ok(r)
}

fn fit_roi_peaks_inner(sp: &RoiSpectrum, roi: &Roi, split: bool) -> Result<PeakFit> {
    let refs = lines::lines(&roi.element, roi.emission)
        .ok_or_else(|| anyhow!("unknown element {}", roi.element))?;
    let n = sp.signal.len();
    if n < 20 {
        bail!("ROI {} too narrow", roi.name);
    }
    match roi.emission {
        Emission::Ka => {
            let pk = prominent_peaks(&sp.signal, 2, 8);
            if pk.len() < 2 {
                bail!("ROI {}: could not find Kα1/Kα2 doublet", roi.name);
            }
            let (a, b) = (pk[0].min(pk[1]), pk[0].max(pk[1]));
            let sep = b - a;
            let lo = a.saturating_sub(sep);
            let hi = (b + sep + 1).min(n);
            let x = &sp.x[lo..hi];
            let init: Vec<Peak> = [a, b]
                .iter()
                .map(|&i| Peak::new(sp.signal[i], sp.x[i], (sep as f64 / 2.5).max(3.0)))
                .collect();
            let f = fit::fit_peaks(x, &sp.signal[lo..hi], &sp.error[lo..hi], &init, split);
            // Kα1 is the stronger component (≈2:1); use integrated area amp·fwhm.
            let area = |p: &Peak| p.amp * p.fwhm;
            let (i1, i2) = if area(&f.peaks[0]) >= area(&f.peaks[1]) { (0, 1) } else { (1, 0) };
            let half = 0.3 * sep as f64;
            let assigned = vec![
                (refs[0].label.to_string(), refs[0].energy_ev, fit::model_max_near(&f, f.peaks[i1].center, half)),
                (refs[1].label.to_string(), refs[1].energy_ev, fit::model_max_near(&f, f.peaks[i2].center, half)),
            ];
            let main = if sp.signal[a] >= sp.signal[b] { a } else { b };
            let measured_fwhm = measured_fwhm(&sp.x, &sp.signal, main);
            Ok(PeakFit { fit: f, measured_fwhm, window: (lo, hi), assigned })
        }
        Emission::Kb => {
            let pk = prominent_peaks(&sp.signal, 1, 8);
            let c = *pk.first().ok_or_else(|| anyhow!("ROI {}: no Kβ peak", roi.name))?;
            // Fit the core of the Kβ1,3 line only (Kβ' shoulder sits on the low side).
            let fw = measured_fwhm(&sp.x, &sp.signal, c);
            let half = (fw * 0.8).clamp(8.0, 40.0) as usize;
            let lo = c.saturating_sub(half);
            let hi = (c + half + 1).min(n);
            let init = [Peak::new(sp.signal[c], sp.x[c], 8.0)];
            let f = fit::fit_peaks(&sp.x[lo..hi], &sp.signal[lo..hi], &sp.error[lo..hi], &init, split);
            let xm = fit::model_max_near(&f, f.peaks[0].center, 0.5 * f.peaks[0].fwhm.max(2.0));
            let assigned = vec![(refs[0].label.to_string(), refs[0].energy_ev, xm)];
            Ok(PeakFit { fit: f, measured_fwhm: fw, window: (lo, hi), assigned })
        }
    }
}

/// ", asym +0.21/+0.18" for split fits (empty for symmetric ones).
fn asym_note(pf: &PeakFit) -> String {
    if pf.fit.peaks.iter().all(|p| p.asym == 0.0) {
        return String::new();
    }
    let a: Vec<String> = pf.fit.peaks.iter().map(|p| format!("{:+.2}", p.asym)).collect();
    format!(", asym {}", a.join("/"))
}

fn cot(t: f64) -> f64 {
    1.0 / t.tan()
}

/// Candidate reflections for an energy with Bragg angles in a usable range.
fn candidates(e_ev: f64) -> Vec<(Reflection, f64)> {
    lines::all_reflections()
        .into_iter()
        .filter_map(|r| {
            let th = lines::bragg(e_ev, r.d_a)?;
            (th.to_degrees() > 55.0 && th.to_degrees() < 88.0).then_some((r, th))
        })
        .collect()
}

/// Calibrate a doublet with a given reflection; returns calibration and implied
/// sample→crystal distance R / sin θ.
fn calibrate_doublet(pf: &PeakFit, r: &Reflection, pixel_mm: f64) -> Option<(Calibration, f64)> {
    let (_, e1, x1) = pf.assigned[0].clone();
    let (_, e2, x2) = pf.assigned[1].clone();
    let sign = if (x1 - x2) * (e1 - e2) > 0.0 { 1.0 } else { -1.0 };
    let t1 = lines::bragg(e1, r.d_a)?;
    let t2 = lines::bragg(e2, r.d_a)?;
    let radius = (x1 - x2).abs() * pixel_mm / (2.0 * (cot(t1) - cot(t2)).abs());
    let dist = radius / t1.sin();
    Some((
        Calibration {
            reflection: r.name.clone(),
            d_spacing_a: r.d_a,
            radius_mm: radius,
            e_ref_ev: e1,
            x_ref: x1,
            sign,
            method: format!("Kα1/Kα2 doublet fit, θ={:.2}°", t1.to_degrees()),
        },
        dist,
    ))
}

/// Shape sanity check of a Kα doublet fit: Kα1:Kα2 area ratio ≈ 2 and resolved peaks.
fn doublet_ok(pf: &PeakFit) -> Result<(), String> {
    let p = &pf.fit.peaks;
    let (x1, x2) = (pf.assigned[0].2, pf.assigned[1].2);
    let (k1, k2) = if (p[0].center - x1).abs() < (p[1].center - x1).abs() { (&p[0], &p[1]) } else { (&p[1], &p[0]) };
    let ratio = (k1.amp * k1.fwhm) / (k2.amp * k2.fwhm).max(1e-9);
    let sep = (x1 - x2).abs();
    if !(1.3..=3.2).contains(&ratio) {
        return Err(format!("Kα1/Kα2 area ratio {ratio:.2} (expected ~2)"));
    }
    if k1.fwhm > 0.8 * sep || k2.fwhm > 0.8 * sep {
        return Err(format!("doublet not resolved (FWHM {:.1}/{:.1} px vs separation {sep:.1} px)", k1.fwhm, k2.fwhm));
    }
    Ok(())
}

/// Calibrate from a single line given an effective distance and target Bragg angle.
fn calibrate_single(
    pf: &PeakFit,
    reflection: Option<&Reflection>,
    distance: f64,
    target_theta: f64,
    sign: f64,
) -> Result<Calibration> {
    let (_, e, x) = pf.assigned[0].clone();
    let (r, th) = match reflection {
        Some(r) => (r.clone(), lines::bragg(e, r.d_a).ok_or_else(|| anyhow!("{} cannot reach {e} eV", r.name))?),
        None => candidates(e)
            .into_iter()
            .min_by(|a, b| (a.1 - target_theta).abs().total_cmp(&(b.1 - target_theta).abs()))
            .ok_or_else(|| anyhow!("no reflection for {e} eV"))?,
    };
    Ok(Calibration {
        reflection: r.name.clone(),
        d_spacing_a: r.d_a,
        radius_mm: distance * th.sin(),
        e_ref_ev: e,
        x_ref: x,
        sign,
        method: format!(
            "single-line ({}) offset; dispersion from Kα-derived distance {:.1} mm, θ={:.2}°",
            pf.assigned[0].0,
            distance,
            th.to_degrees()
        ),
    })
}

pub struct RoiCalibOutcome {
    pub name: String,
    pub fit: Option<PeakFit>,
    pub calibration: Option<Calibration>,
    pub message: String,
    /// ROI judged unusable (disabled in the config)
    pub rejected: bool,
    /// Measured FWHM of the main line (eV)
    pub fwhm_ev: Option<f64>,
    /// Reason, if the ROI should be kept out of merged spectra
    pub exclude_from_merge: Option<String>,
}

/// Crystals with FWHM above this multiple of the best are not merged.
const MERGE_FWHM_RATIO: f64 = 1.5;

pub struct CalibOptions {
    pub ka_reflection: Option<Reflection>,
    pub kb_reflection: Option<Reflection>,
    /// Do not disable ROIs that fail quality checks
    pub keep_all: bool,
    /// Fit symmetric pseudo-Voigts instead of split (asymmetric) ones
    pub symmetric: bool,
}

fn median(mut v: Vec<f64>) -> Option<f64> {
    v.sort_by(|a, b| a.total_cmp(b));
    v.get(v.len() / 2).cloned()
}

/// Calibrate all enabled ROIs, updating `cfg` in place. `spectra` must correspond to
/// the enabled ROIs in order. ROIs failing quality checks are disabled (with a note)
/// unless `opts.keep_all`.
pub fn calibrate(cfg: &mut Config, spectra: &[RoiSpectrum], opts: &CalibOptions) -> Vec<RoiCalibOutcome> {
    let px = cfg.detector.pixel_size_mm;
    let idx: Vec<usize> = (0..cfg.rois.len()).filter(|&i| cfg.rois[i].enabled).collect();
    // Pass 1: peak fits.
    let mut outcomes: Vec<RoiCalibOutcome> = idx
        .iter()
        .zip(spectra)
        .map(|(&i, sp)| {
            let roi = &cfg.rois[i];
            let mut oc = RoiCalibOutcome {
                name: roi.name.clone(),
                fit: None,
                calibration: None,
                message: String::new(),
                rejected: false,
                fwhm_ev: None,
                exclude_from_merge: None,
            };
            match fit_roi_peaks(sp, roi, !opts.symmetric) {
                Ok(pf) => {
                    if roi.emission == Emission::Ka {
                        if let Err(e) = doublet_ok(&pf) {
                            oc.message = e;
                            oc.rejected = true;
                        }
                    }
                    oc.fit = Some(pf);
                }
                Err(e) => {
                    oc.message = format!("peak fit failed: {e}");
                    oc.rejected = true;
                }
            }
            oc
        })
        .collect();

    // Pass 2: common Kα reflection = the one whose implied distances best match nominal.
    let good_ka: Vec<usize> = (0..idx.len())
        .filter(|&k| cfg.rois[idx[k]].emission == Emission::Ka && !outcomes[k].rejected)
        .collect();
    let ka_e = good_ka.first().map(|&k| outcomes[k].fit.as_ref().unwrap().assigned[0].1);
    let ka_refl = opts.ka_reflection.clone().or_else(|| {
        let e = ka_e?;
        candidates(e)
            .into_iter()
            .filter_map(|(r, _)| {
                let cost: Option<f64> = good_ka
                    .iter()
                    .map(|&k| calibrate_doublet(outcomes[k].fit.as_ref().unwrap(), &r, px).map(|(_, d)| (d - cfg.geometry.distance_mm).abs()))
                    .sum();
                cost.map(|c| (r, c))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(r, _)| r)
    });
    let mut dists = Vec::new();
    let mut thetas = Vec::new();
    let mut signs = Vec::new();
    if let Some(r) = &ka_refl {
        for &k in &good_ka {
            let pf = outcomes[k].fit.as_ref().unwrap();
            if let Some((c, d)) = calibrate_doublet(pf, r, px) {
                dists.push(d);
                thetas.push(lines::bragg(c.e_ref_ev, c.d_spacing_a).unwrap());
                signs.push(c.sign);
                let disp = c.dispersion_ev_per_px(c.x_ref, px);
                outcomes[k].message = format!(
                    "{}: R={:.1} mm (sample→crystal {:.1} mm), Kα1 x={:.2}, Kα2 x={:.2}, {:.3} eV/px, Kα1 FWHM {:.1} eV{}",
                    c.reflection, c.radius_mm, d, pf.assigned[0].2, pf.assigned[1].2, disp, pf.measured_fwhm * disp, asym_note(pf)
                );
                outcomes[k].calibration = Some(c);
            }
        }
    }
    // Distance outliers among Kα crystals (>15% from the median) are rejected.
    if let Some(md) = median(dists.clone()) {
        for &k in &good_ka {
            if let Some(c) = &outcomes[k].calibration {
                let d = c.radius_mm / lines::bragg(c.e_ref_ev, c.d_spacing_a).unwrap().sin();
                if (d - md).abs() > 0.15 * md {
                    outcomes[k].message = format!("distance {d:.1} mm inconsistent with median {md:.1} mm");
                    outcomes[k].rejected = true;
                }
            }
        }
    }
    let dist = median(dists).unwrap_or(cfg.geometry.distance_mm);
    let theta = median(thetas).unwrap_or(75f64.to_radians());
    if !signs.is_empty() {
        cfg.geometry.energy_increases_with_x = signs.iter().sum::<f64>() >= 0.0;
    }
    let sign = if cfg.geometry.energy_increases_with_x { 1.0 } else { -1.0 };

    // Pass 3: Kβ single lines.
    for (k, &i) in idx.iter().enumerate() {
        if cfg.rois[i].emission != Emission::Kb || outcomes[k].rejected {
            continue;
        }
        let pf = outcomes[k].fit.as_ref().unwrap();
        match calibrate_single(pf, opts.kb_reflection.as_ref(), dist, theta, sign) {
            Ok(c) => {
                let disp = c.dispersion_ev_per_px(c.x_ref, px);
                outcomes[k].message = format!(
                    "{}: R={:.1} mm, {} x={:.2}, {:.3} eV/px, FWHM {:.1} eV{}",
                    c.reflection, c.radius_mm, pf.assigned[0].0, pf.assigned[0].2, disp, pf.measured_fwhm * disp, asym_note(pf)
                );
                outcomes[k].calibration = Some(c);
            }
            Err(e) => {
                outcomes[k].message = format!("calibration failed: {e}");
                outcomes[k].rejected = true;
            }
        }
    }
    // Resolution check per emission: fitted FWHM in eV must be ≤ 2× the best ROI's.
    for em in [Emission::Ka, Emission::Kb] {
        let fw: Vec<(usize, f64)> = (0..idx.len())
            .filter(|&k| cfg.rois[idx[k]].emission == em && !outcomes[k].rejected)
            .filter_map(|k| {
                let c = outcomes[k].calibration.as_ref()?;
                let pf = outcomes[k].fit.as_ref()?;
                Some((k, pf.measured_fwhm * c.dispersion_ev_per_px(c.x_ref, px)))
            })
            .collect();
        let best = fw.iter().map(|f| f.1).fold(f64::INFINITY, f64::min);
        for (k, f) in fw {
            outcomes[k].fwhm_ev = Some(f);
            if f > 2.0 * best {
                outcomes[k].message = format!("poor resolution: FWHM {f:.1} eV vs best {best:.1} eV");
                outcomes[k].rejected = true;
            } else if f > MERGE_FWHM_RATIO * best {
                outcomes[k].exclude_from_merge = Some(format!(
                    "resolution {f:.1} eV vs best {best:.1} eV: excluded from merged spectrum"
                ));
            }
        }
    }
    // Write back.
    for (k, &i) in idx.iter().enumerate() {
        let roi = &mut cfg.rois[i];
        let oc = &mut outcomes[k];
        if oc.rejected {
            roi.calibration = None;
            oc.calibration = None;
            roi.note = Some(oc.message.clone());
            if !opts.keep_all {
                roi.enabled = false;
                oc.message = format!("DISABLED: {}", oc.message);
            }
        } else {
            roi.calibration = oc.calibration.clone();
            roi.fwhm_ev = oc.fwhm_ev.map(|f| (f * 100.0).round() / 100.0);
            roi.merge = oc.exclude_from_merge.is_none();
            roi.note = oc.exclude_from_merge.clone();
            if let Some(m) = &oc.exclude_from_merge {
                oc.message = format!("{} [{m}]", oc.message);
            }
        }
    }
    outcomes
}
