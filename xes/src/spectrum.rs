//! Spectrum extraction from accumulated images.

use crate::config::{Config, Roi};
use crate::io::Accumulated;
use crate::{geometry, lines};
use anyhow::{bail, Result};

/// A per-pixel spectrum for one ROI, in units of photons, on the *physical* pixel
/// grid along x (double-width chip-edge columns are split into two halves).
#[derive(Debug, Clone)]
pub struct RoiSpectrum {
    pub name: String,
    /// Physical pixel positions (pixel pitches from the module edge, pixel centres)
    pub x: Vec<f64>,
    /// Background-subtracted signal (photons)
    pub signal: Vec<f64>,
    /// Background estimate that was subtracted (photons)
    pub background: Vec<f64>,
    /// Approximate 1σ uncertainty of `signal` (photons)
    pub error: Vec<f64>,
    /// Energy axis (eV) if calibrated
    pub energy: Option<Vec<f64>>,
    /// Nominal photon energy used to convert keV → photons
    pub photon_kev: f64,
}

/// Sum of `acc.energy` over good pixels in rows `[y0,y1)` at column `x`, and pixel count.
fn column_sum(acc: &Accumulated, y: [usize; 2], x: usize) -> (f64, usize) {
    let mut s = 0.0;
    let mut n = 0;
    for yy in y[0]..y[1].min(acc.energy.nrows()) {
        if acc.mask[[yy, x]] {
            s += acc.energy[[yy, x]];
            n += 1;
        }
    }
    (s, n)
}

/// Nominal photon energy (keV) for an ROI: its main reference line.
pub fn photon_kev(roi: &Roi) -> f64 {
    lines::lines(&roi.element, roi.emission)
        .map(|l| l[0].energy_ev / 1000.0)
        .unwrap_or(7.0)
}

pub fn extract(acc: &Accumulated, roi: &Roi, cfg: &Config) -> Result<RoiSpectrum> {
    let nx = acc.energy.ncols();
    if roi.x[1] > nx || roi.x[0] >= roi.x[1] || roi.y[0] >= roi.y[1] {
        bail!("ROI {} has invalid ranges", roi.name);
    }
    let ph = photon_kev(roi);
    let starts = geometry::column_starts(nx);
    let rows = (roi.y[1] - roi.y[0]) as f64;
    let mut xs = Vec::new();
    let mut sig = Vec::new();
    let mut bgs = Vec::new();
    let mut err = Vec::new();
    for x in roi.x[0]..roi.x[1] {
        let (s, n) = column_sum(acc, roi.y, x);
        if n == 0 {
            continue;
        }
        // Scale up for masked pixels in the column.
        let s = s * rows / n as f64;
        let (mut bs, mut bn) = (0.0, 0usize);
        for band in &roi.background {
            let (a, b) = column_sum(acc, *band, x);
            bs += a;
            bn += b;
        }
        let bg = if bn > 0 { bs / bn as f64 * rows } else { 0.0 };
        let s_ph = s / ph;
        let bg_ph = bg / ph;
        // Poisson variance of the ROI sum plus that of the scaled background estimate.
        let var_bg = if bn > 0 { bg_ph * rows / bn as f64 } else { 0.0 };
        let w = geometry::column_width(x);
        for k in 0..w {
            let f = 1.0 / w as f64;
            xs.push((starts[x] + k) as f64);
            sig.push((s_ph - bg_ph) * f);
            bgs.push(bg_ph * f);
            err.push(((s_ph.max(0.0) + var_bg.max(0.0)) * f).sqrt());
        }
    }
    let energy = roi.calibration.as_ref().map(|c| {
        xs.iter().map(|&x| c.energy_of_x(x, cfg.detector.pixel_size_mm)).collect()
    });
    Ok(RoiSpectrum {
        name: roi.name.clone(),
        x: xs,
        signal: sig,
        background: bgs,
        error: err,
        energy,
        photon_kev: ph,
    })
}

/// Spectrum on a regular energy grid (merged over ROIs of the same line).
#[derive(Debug, Clone)]
pub struct EnergySpectrum {
    pub label: String,
    pub element: String,
    pub emission: lines::Emission,
    pub energy: Vec<f64>,
    pub signal: Vec<f64>,
    pub error: Vec<f64>,
    /// Number of ROIs contributing to each bin
    pub n_contrib: Vec<u32>,
    pub components: Vec<String>,
}

/// Rebin a calibrated ROI spectrum onto a grid by splitting each pixel's content
/// proportionally over the energy bins it overlaps (flux conserving).
fn rebin(sp: &RoiSpectrum, e0: f64, step: f64, nbins: usize) -> (Vec<f64>, Vec<f64>, Vec<bool>) {
    let mut out = vec![0.0; nbins];
    let mut var = vec![0.0; nbins];
    let mut hit = vec![false; nbins];
    let e = sp.energy.as_ref().expect("calibrated");
    let n = e.len();
    for i in 0..n {
        // Pixel edges: midpoints to neighbours.
        let lo_n = if i > 0 { e[i - 1] } else { 2.0 * e[i] - e[(i + 1).min(n - 1)] };
        let hi_n = if i + 1 < n { e[i + 1] } else { 2.0 * e[i] - e[i.saturating_sub(1)] };
        let (a, b) = ((e[i] + lo_n) / 2.0, (e[i] + hi_n) / 2.0);
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let w = hi - lo;
        if w <= 0.0 {
            continue;
        }
        let b0 = ((lo - e0) / step).floor().max(0.0) as usize;
        let b1 = (((hi - e0) / step).ceil().max(0.0) as usize).min(nbins);
        for b in b0..b1 {
            let bl = e0 + b as f64 * step;
            let ov = (hi.min(bl + step) - lo.max(bl)).max(0.0);
            if ov > 0.0 {
                let f = ov / w;
                out[b] += f * sp.signal[i];
                var[b] += f * sp.error[i].powi(2);
                hit[b] = true;
            }
        }
    }
    (out, var, hit)
}

/// Merge all calibrated ROI spectra sharing (element, emission) onto a common grid.
/// Spectra are summed (not averaged), so the result is total photons per bin.
pub fn merge(spectra: &[(&Roi, &RoiSpectrum)], step: f64) -> Vec<EnergySpectrum> {
    let mut groups: Vec<((String, lines::Emission), Vec<&RoiSpectrum>)> = Vec::new();
    for (roi, sp) in spectra {
        if sp.energy.is_none() {
            continue;
        }
        let key = (roi.element.clone(), roi.emission);
        match groups.iter_mut().find(|g| g.0 == key) {
            Some(g) => g.1.push(sp),
            None => groups.push((key, vec![sp])),
        }
    }
    let mut out = Vec::new();
    for ((el, em), sps) in groups {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for sp in &sps {
            for &e in sp.energy.as_ref().unwrap() {
                lo = lo.min(e);
                hi = hi.max(e);
            }
        }
        let e0 = (lo / step).floor() * step;
        let nbins = ((hi - e0) / step).ceil() as usize + 1;
        let mut sig = vec![0.0; nbins];
        let mut var = vec![0.0; nbins];
        let mut nc = vec![0u32; nbins];
        for sp in &sps {
            let (s, v, h) = rebin(sp, e0, step, nbins);
            for b in 0..nbins {
                sig[b] += s[b];
                var[b] += v[b];
                nc[b] += h[b] as u32;
            }
        }
        out.push(EnergySpectrum {
            label: format!("{el} {}", em.name()),
            element: el,
            emission: em,
            energy: (0..nbins).map(|b| e0 + (b as f64 + 0.5) * step).collect(),
            signal: sig,
            error: var.iter().map(|v| v.sqrt()).collect(),
            n_contrib: nc,
            components: sps.iter().map(|s| s.name.clone()).collect(),
        });
    }
    out
}
