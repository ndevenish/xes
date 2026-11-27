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

/// Per-row, background-subtracted profiles of an ROI on the physical x grid.
pub struct RowProfiles {
    /// Physical position of grid point 0 (pixel pitches)
    pub p0: usize,
    /// signal[row][p] in photons (background subtracted)
    pub signal: Vec<Vec<f64>>,
    /// variance[row][p] (photons²)
    pub variance: Vec<Vec<f64>>,
    /// background[row][p] in photons (what was subtracted)
    pub background: Vec<Vec<f64>>,
}

pub fn row_profiles(acc: &Accumulated, roi: &Roi) -> Result<RowProfiles> {
    let nx = acc.energy.ncols();
    if roi.x[1] > nx || roi.x[0] >= roi.x[1] || roi.y[0] >= roi.y[1] || roi.y[1] > acc.energy.nrows() {
        bail!("ROI {} has invalid ranges", roi.name);
    }
    let ph = photon_kev(roi);
    let starts = geometry::column_starts(nx);
    let p0 = starts[roi.x[0]];
    let np = starts[roi.x[1] - 1] + geometry::column_width(roi.x[1] - 1) - p0;
    let nrows = roi.y[1] - roi.y[0];
    let mut signal = vec![vec![0.0; np]; nrows];
    let mut variance = vec![vec![0.0; np]; nrows];
    let mut background = vec![vec![0.0; np]; nrows];
    for x in roi.x[0]..roi.x[1] {
        let (mut bs, mut bn) = (0.0, 0usize);
        for band in &roi.background {
            let (a, b) = column_sum(acc, *band, x);
            bs += a;
            bn += b;
        }
        let bg = if bn > 0 { bs / bn as f64 / ph } else { 0.0 };
        let var_bg = if bn > 0 { bg / bn as f64 } else { 0.0 };
        // Masked pixels are replaced by the mean of the good pixels in this column.
        let (cs, cn) = column_sum(acc, roi.y, x);
        let fill = if cn > 0 { cs / cn as f64 / ph } else { bg };
        let w = geometry::column_width(x);
        for (r, y) in (roi.y[0]..roi.y[1]).enumerate() {
            let v = if acc.mask[[y, x]] { acc.energy[[y, x]] / ph } else { fill };
            for k in 0..w {
                let p = starts[x] + k - p0;
                let f = 1.0 / w as f64;
                signal[r][p] = (v - bg) * f;
                background[r][p] = bg * f;
                variance[r][p] = (v.max(0.0) + var_bg) * f;
            }
        }
    }
    Ok(RowProfiles { p0, signal, variance, background })
}

/// Add `v` at fractional grid position `q` to `out`, split linearly between neighbours.
fn deposit(out: &mut [f64], q: f64, v: f64) {
    let i = q.floor();
    let f = q - i;
    let i = i as isize;
    for (j, w) in [(i, 1.0 - f), (i + 1, f)] {
        if j >= 0 && (j as usize) < out.len() && w > 0.0 {
            out[j as usize] += w * v;
        }
    }
}

/// Sum row profiles into a spectrum, shifting row r by −shift[r] pixels (aligning rows).
pub fn combine_rows(rp: &RowProfiles, shifts: Option<&[f64]>) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let np = rp.signal.first().map_or(0, |r| r.len());
    let mut sig = vec![0.0; np];
    let mut var = vec![0.0; np];
    let mut bg = vec![0.0; np];
    for r in 0..rp.signal.len() {
        let s = shifts.and_then(|s| s.get(r)).cloned().unwrap_or(0.0);
        for p in 0..np {
            let q = p as f64 - s;
            deposit(&mut sig, q, rp.signal[r][p]);
            deposit(&mut var, q, rp.variance[r][p]);
            deposit(&mut bg, q, rp.background[r][p]);
        }
    }
    (sig, var, bg)
}

pub fn extract(acc: &Accumulated, roi: &Roi, cfg: &Config) -> Result<RoiSpectrum> {
    let rp = row_profiles(acc, roi)?;
    let shifts = roi.row_shifts.as_deref().filter(|s| s.len() == rp.signal.len());
    if roi.row_shifts.is_some() && shifts.is_none() {
        eprintln!("warning: ROI {}: row_shifts length does not match ROI height; ignoring", roi.name);
    }
    let (sig, var, bg) = combine_rows(&rp, shifts);
    let xs: Vec<f64> = (0..sig.len()).map(|p| (rp.p0 + p) as f64).collect();
    let energy = roi.calibration.as_ref().map(|c| {
        xs.iter().map(|&x| c.energy_of_x(x, cfg.detector.pixel_size_mm)).collect()
    });
    Ok(RoiSpectrum {
        name: roi.name.clone(),
        x: xs,
        signal: sig,
        background: bg,
        error: var.iter().map(|v| v.max(0.0).sqrt()).collect(),
        energy,
        photon_kev: photon_kev(roi),
    })
}

/// Determine per-row shifts (pixels) that align each row's profile with the ROI sum,
/// by cross-correlation (±`max_shift` px, parabolic sub-pixel refinement), iterated.
/// Rows with < `min_frac` of the strongest row's signal take the shift of the nearest
/// valid row. Shifts are referenced so their intensity-weighted mean is zero.
pub fn align_rows(rp: &RowProfiles, max_shift: usize, min_frac: f64) -> Vec<f64> {
    let nr = rp.signal.len();
    let np = rp.signal.first().map_or(0, |r| r.len());
    let tot: Vec<f64> = rp.signal.iter().map(|r| r.iter().map(|v| v.max(0.0)).sum()).collect();
    let tmax = tot.iter().cloned().fold(0.0, f64::max);
    let valid: Vec<bool> = tot.iter().map(|&t| t > min_frac * tmax && t > 0.0).collect();
    let mut shifts = vec![0.0; nr];
    let ms = max_shift as isize;
    for _iter in 0..3 {
        let (reference, _, _) = combine_rows(rp, Some(&shifts));
        for r in 0..nr {
            if !valid[r] {
                continue;
            }
            let row = &rp.signal[r];
            let cc: Vec<f64> = (-ms..=ms)
                .map(|d| {
                    (0..np)
                        .filter_map(|p| {
                            let q = p as isize - d;
                            (q >= 0 && (q as usize) < np).then(|| row[p] * reference[q as usize])
                        })
                        .sum()
                })
                .collect();
            let i = (0..cc.len()).max_by(|&a, &b| cc[a].total_cmp(&cc[b])).unwrap();
            let mut d = i as f64 - ms as f64;
            if i > 0 && i + 1 < cc.len() {
                let (l, c, rr) = (cc[i - 1], cc[i], cc[i + 1]);
                let den = l - 2.0 * c + rr;
                if den.abs() > 0.0 {
                    d += 0.5 * (l - rr) / den;
                }
            }
            shifts[r] = d;
        }
        // Fill invalid rows from nearest valid one.
        for r in 0..nr {
            if !valid[r] {
                let nearest = (0..nr).filter(|&k| valid[k]).min_by_key(|&k| (k as isize - r as isize).abs());
                shifts[r] = nearest.map_or(0.0, |k| shifts[k]);
            }
        }
        let wsum: f64 = tot.iter().zip(&valid).filter(|(_, v)| **v).map(|(t, _)| t).sum();
        if wsum > 0.0 {
            let mean: f64 = shifts.iter().zip(&tot).zip(&valid).filter(|(_, v)| **v).map(|((s, t), _)| s * t).sum::<f64>() / wsum;
            for s in &mut shifts {
                *s -= mean;
            }
        }
    }
    shifts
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
        if sp.energy.is_none() || !roi.merge {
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
