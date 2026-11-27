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

/// Fit the calibrant peak(s) of one ROI spectrum (in physical pixel coordinates).
pub fn fit_roi_peaks(sp: &RoiSpectrum, roi: &Roi) -> Result<PeakFit> {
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
                .map(|&i| Peak { amp: sp.signal[i], center: sp.x[i], fwhm: (sep as f64 / 2.5).max(3.0) })
                .collect();
            let f = fit::fit_peaks(x, &sp.signal[lo..hi], &sp.error[lo..hi], &init);
            // Kα1 is the stronger component (≈2:1); use integrated area amp·fwhm.
            let area = |p: &Peak| p.amp * p.fwhm;
            let (i1, i2) = if area(&f.peaks[0]) >= area(&f.peaks[1]) { (0, 1) } else { (1, 0) };
            let assigned = vec![
                (refs[0].label.to_string(), refs[0].energy_ev, f.peaks[i1].center),
                (refs[1].label.to_string(), refs[1].energy_ev, f.peaks[i2].center),
            ];
            Ok(PeakFit { fit: f, window: (lo, hi), assigned })
        }
        Emission::Kb => {
            let pk = prominent_peaks(&sp.signal, 1, 8);
            let c = *pk.first().ok_or_else(|| anyhow!("ROI {}: no Kβ peak", roi.name))?;
            // Fit the core of the Kβ1,3 line only (Kβ' shoulder sits on the low side).
            let half = 12;
            let lo = c.saturating_sub(half);
            let hi = (c + half + 1).min(n);
            let init = [Peak { amp: sp.signal[c], center: sp.x[c], fwhm: 8.0 }];
            let f = fit::fit_peaks(&sp.x[lo..hi], &sp.signal[lo..hi], &sp.error[lo..hi], &init);
            let assigned = vec![(refs[0].label.to_string(), refs[0].energy_ev, f.peaks[0].center)];
            Ok(PeakFit { fit: f, window: (lo, hi), assigned })
        }
    }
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

/// Calibrate from a doublet: returns calibration and implied sample→crystal distance.
fn calibrate_doublet(
    pf: &PeakFit,
    reflection: Option<&Reflection>,
    nominal_distance: f64,
    pixel_mm: f64,
) -> Result<(Calibration, f64)> {
    let (_, e1, x1) = pf.assigned[0].clone();
    let (_, e2, x2) = pf.assigned[1].clone();
    let sign = if (x1 - x2) * (e1 - e2) > 0.0 { 1.0 } else { -1.0 };
    let solve = |r: &Reflection| -> Option<(Calibration, f64)> {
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
    };
    if let Some(r) = reflection {
        return solve(r).ok_or_else(|| anyhow!("reflection {} cannot reach {e1} eV", r.name));
    }
    candidates(e1)
        .iter()
        .filter_map(|(r, _)| solve(r))
        .min_by(|a, b| (a.1 - nominal_distance).abs().total_cmp(&(b.1 - nominal_distance).abs()))
        .ok_or_else(|| anyhow!("no analyser reflection fits"))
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
            "single-line ({}) offset; dispersion from distance {:.1} mm, θ={:.2}°",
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
    pub distance_mm: Option<f64>,
    pub message: String,
}

pub struct CalibOptions {
    pub ka_reflection: Option<Reflection>,
    pub kb_reflection: Option<Reflection>,
}

/// Calibrate all enabled ROIs, updating `cfg` in place.
pub fn calibrate(cfg: &mut Config, spectra: &[RoiSpectrum], opts: &CalibOptions) -> Vec<RoiCalibOutcome> {
    let px = cfg.detector.pixel_size_mm;
    let mut outcomes: Vec<RoiCalibOutcome> = Vec::new();
    let mut ka_dist = Vec::new();
    let mut ka_theta = Vec::new();
    let mut signs = Vec::new();
    // Pass 1: Kα doublets.
    for (roi, sp) in cfg.rois.iter_mut().filter(|r| r.enabled).zip(spectra) {
        let mut oc = RoiCalibOutcome { name: roi.name.clone(), fit: None, calibration: None, distance_mm: None, message: String::new() };
        match fit_roi_peaks(sp, roi) {
            Ok(pf) => {
                if roi.emission == Emission::Ka {
                    match calibrate_doublet(&pf, opts.ka_reflection.as_ref(), cfg.geometry.distance_mm, px) {
                        Ok((c, d)) => {
                            ka_dist.push(d);
                            ka_theta.push(lines::bragg(c.e_ref_ev, c.d_spacing_a).unwrap());
                            signs.push(c.sign);
                            oc.message = format!(
                                "{}: R={:.1} mm, sample→crystal {:.1} mm, Kα1 at x={:.2}, Kα2 at x={:.2}",
                                c.reflection, c.radius_mm, d, pf.assigned[0].2, pf.assigned[1].2
                            );
                            oc.distance_mm = Some(d);
                            oc.calibration = Some(c.clone());
                            roi.calibration = Some(c);
                        }
                        Err(e) => oc.message = format!("calibration failed: {e}"),
                    }
                }
                oc.fit = Some(pf);
            }
            Err(e) => oc.message = format!("peak fit failed: {e}"),
        }
        outcomes.push(oc);
    }
    let median = |v: &mut Vec<f64>| {
        v.sort_by(|a, b| a.total_cmp(b));
        v.get(v.len() / 2).cloned()
    };
    let dist = median(&mut ka_dist).unwrap_or(cfg.geometry.distance_mm);
    let theta = median(&mut ka_theta).unwrap_or(75f64.to_radians());
    if !signs.is_empty() {
        cfg.geometry.energy_increases_with_x = signs.iter().sum::<f64>() >= 0.0;
    }
    let sign = if cfg.geometry.energy_increases_with_x { 1.0 } else { -1.0 };
    // Pass 2: Kβ single lines.
    for (roi, oc) in cfg.rois.iter_mut().filter(|r| r.enabled).zip(outcomes.iter_mut()) {
        if roi.emission != Emission::Kb {
            continue;
        }
        let Some(pf) = &oc.fit else { continue };
        match calibrate_single(pf, opts.kb_reflection.as_ref(), dist, theta, sign) {
            Ok(c) => {
                oc.message = format!("{}: R={:.1} mm, {} at x={:.2}", c.reflection, c.radius_mm, pf.assigned[0].0, pf.assigned[0].2);
                oc.calibration = Some(c.clone());
                roi.calibration = Some(c);
            }
            Err(e) => oc.message = format!("calibration failed: {e}"),
        }
    }
    outcomes
}
