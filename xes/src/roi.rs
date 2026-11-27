//! Automatic detection of analyser-crystal streaks on the detector.
//!
//! Each crystal produces a band elongated along x (dispersion). We:
//! 1. smooth the accumulated energy image along x and compute its excess over the
//!    (uniform) background in units of the background noise;
//! 2. per row, find the longest contiguous run of significant pixels; rows whose run
//!    is long (default ≥ 40 px) belong to a streak — this rejects the short vertical
//!    "focus" streaks and hot pixels;
//! 3. group contiguous rows into bands, refine each band's y extent from its profile,
//!    find its x extent, and add background bands above/below;
//! 4. identify Kα vs Kβ from the mean deposited energy per hit in low-occupancy pixels.

use crate::config::Roi;
use crate::geometry;
use crate::io::Accumulated;
use crate::lines::{self, Emission};
use ndarray::Array2;

#[derive(Debug, Clone)]
pub struct FindParams {
    pub smooth_x: usize,
    /// Running-median window along y for the high-pass filter (rows)
    pub y_window: usize,
    pub n_sigma: f64,
    pub min_run: usize,
    /// Fraction of the band's peak profile defining its y extent
    pub y_frac: f64,
    /// Fraction of the band's peak column profile defining its x extent
    pub x_frac: f64,
    pub bg_gap: usize,
    pub bg_width: usize,
}

impl Default for FindParams {
    fn default() -> Self {
        FindParams {
            smooth_x: 9,
            y_window: 41,
            n_sigma: 4.0,
            min_run: 40,
            y_frac: 0.05,
            x_frac: 0.02,
            bg_gap: 2,
            bg_width: 8,
        }
    }
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let m = v.len() / 2;
    let (_, x, _) = v.select_nth_unstable_by(m, |a, b| a.total_cmp(b));
    *x
}

/// x-smoothed image, high-pass filtered along y (running median over `y_window` rows
/// subtracted), and its noise σ. The y high-pass removes the uniform background and the
/// broad, vertically-extended out-of-focus contributions, leaving narrow horizontal streaks.
fn excess_image(acc: &Accumulated, smooth: usize, y_window: usize) -> (Array2<f64>, f64) {
    let (ny, nx) = acc.energy.dim();
    // Normalise large pixels to unit area so they don't stand out.
    let norm = |y: usize, x: usize| {
        let a = geometry::column_width(x) * if geometry::is_large_row(y) { 2 } else { 1 };
        acc.energy[[y, x]] / a as f64
    };
    let half = smooth / 2;
    let mut sm = Array2::<f64>::from_elem((ny, nx), f64::NAN);
    for y in 0..ny {
        for x in 0..nx {
            let (mut s, mut n) = (0.0, 0);
            for xx in x.saturating_sub(half)..(x + half + 1).min(nx) {
                if acc.mask[[y, xx]] {
                    s += norm(y, xx);
                    n += 1;
                }
            }
            if n > 0 {
                sm[[y, x]] = s / n as f64;
            }
        }
    }
    let yh = y_window / 2;
    let mut out = Array2::<f64>::zeros((ny, nx));
    let mut buf = Vec::with_capacity(y_window + 1);
    for x in 0..nx {
        for y in 0..ny {
            buf.clear();
            buf.extend(
                (y.saturating_sub(yh)..(y + yh + 1).min(ny)).map(|yy| sm[[yy, x]]).filter(|v| v.is_finite()),
            );
            let v = sm[[y, x]];
            out[[y, x]] = if v.is_finite() && !buf.is_empty() { v - median(&mut buf) } else { 0.0 };
        }
    }
    let mut abs: Vec<f64> = out.iter().map(|v| v.abs()).collect();
    let sigma = 1.4826 * median(&mut abs);
    (out, sigma.max(1e-9))
}

fn longest_run(row: impl Iterator<Item = bool>) -> (usize, usize, usize) {
    // returns (length, start, end)
    let (mut best, mut bs, mut cur, mut cs) = (0, 0, 0, 0);
    for (i, v) in row.enumerate() {
        if v {
            if cur == 0 {
                cs = i;
            }
            cur += 1;
            if cur > best {
                best = cur;
                bs = cs;
            }
        } else {
            cur = 0;
        }
    }
    (best, bs, bs + best)
}

/// Detected streak before classification.
#[derive(Debug, Clone)]
pub struct Band {
    pub y: [usize; 2],
    pub x: [usize; 2],
    pub peak_row: usize,
    /// Column of the maximum of the (smoothed) column profile
    pub peak_col: usize,
    pub total: f64,
}

pub fn find_bands(acc: &Accumulated, p: &FindParams) -> Vec<Band> {
    let (ex, sigma) = excess_image(acc, p.smooth_x, p.y_window);
    let (ny, nx) = ex.dim();
    let thr = p.n_sigma * sigma;
    let streak_row: Vec<bool> = (0..ny)
        .map(|y| longest_run((0..nx).map(|x| ex[[y, x]] > thr)).0 >= p.min_run)
        .collect();
    // Group rows, bridging gaps of up to 2 rows.
    let mut groups: Vec<[usize; 2]> = Vec::new();
    let mut y = 0;
    while y < ny {
        if streak_row[y] {
            let start = y;
            let mut end = y + 1;
            let mut k = y + 1;
            while k < ny && k <= end + 2 {
                if streak_row[k] {
                    end = k + 1;
                }
                k += 1;
            }
            groups.push([start, end]);
            y = end;
        } else {
            y += 1;
        }
    }
    let mut bands = Vec::new();
    for g in groups {
        // x extent: union of long runs over the group's rows
        let (mut x0, mut x1) = (nx, 0);
        for yy in g[0]..g[1] {
            let (len, a, b) = longest_run((0..nx).map(|x| ex[[yy, x]] > thr));
            if len >= p.min_run {
                x0 = x0.min(a);
                x1 = x1.max(b);
            }
        }
        if x0 >= x1 {
            continue;
        }
        // Row profile within x extent, possibly containing several streaks: split at
        // minima below y_frac of the local peak.
        let prof: Vec<f64> = (0..ny)
            .map(|yy| (x0..x1).map(|x| ex[[yy, x]].max(0.0)).sum::<f64>())
            .collect();
        let peak_row = (g[0]..g[1]).max_by(|&a, &b| prof[a].total_cmp(&prof[b])).unwrap();
        let level = p.y_frac * prof[peak_row];
        let mut ya = peak_row;
        while ya > 0 && prof[ya - 1] > level && prof[ya - 1] <= prof[ya] * 1.5 {
            ya -= 1;
        }
        let mut yb = peak_row + 1;
        while yb < ny && prof[yb] > level && prof[yb] <= prof[yb - 1] * 1.5 {
            yb += 1;
        }
        // Column profile within y extent for the x extent (smoothed over 21 columns);
        // threshold = max(x_frac·max, 5σ) with σ from point-to-point differences.
        let raw: Vec<f64> = (0..nx).map(|x| (ya..yb).map(|yy| ex[[yy, x]]).sum::<f64>()).collect();
        let mut diffs: Vec<f64> = raw.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
        let sig_raw = 1.4826 * median(&mut diffs) / std::f64::consts::SQRT_2;
        let cprof: Vec<f64> = (0..nx)
            .map(|x| {
                let a = x.saturating_sub(10);
                let b = (x + 11).min(nx);
                raw[a..b].iter().sum::<f64>() / (b - a) as f64
            })
            .collect();
        // Grow outward from the strongest column (not from the union of runs, which
        // can be widened by crossing out-of-focus streaks).
        let pc = (x0..x1).max_by(|&a, &b| cprof[a].total_cmp(&cprof[b])).unwrap_or(x0);
        let cl = (p.x_frac * cprof[pc]).max(5.0 * sig_raw / 21f64.sqrt());
        let mut xa = pc;
        while xa > 0 && cprof[xa - 1] > cl {
            xa -= 1;
        }
        let mut xb = pc + 1;
        while xb < nx && cprof[xb] > cl {
            xb += 1;
        }
        // Skip artefacts hugging the sensor edge (running-median edge effects).
        if ya < 3 || yb > ny - 3 {
            continue;
        }
        let peak_col = pc;
        let total = (ya..yb).map(|yy| prof[yy]).sum();
        bands.push(Band { y: [ya, yb], x: [xa, xb], peak_row, peak_col, total });
    }
    // Remove duplicates / overlaps (keep stronger).
    bands.sort_by(|a, b| b.total.total_cmp(&a.total));
    let mut kept: Vec<Band> = Vec::new();
    for b in bands {
        let overlaps = kept.iter().any(|k| {
            b.y[0] < k.y[1] && k.y[0] < b.y[1] && b.x[0] < k.x[1] && k.x[0] < b.x[1]
        });
        if !overlaps {
            kept.push(b);
        }
    }
    kept.sort_by_key(|b| b.y[0]);
    kept
}

/// Core region of a band (±`half` columns around its peak) used for energy identification.
pub fn core_rect(b: &Band, half: usize) -> ([usize; 2], [usize; 2]) {
    (b.y, [b.peak_col.saturating_sub(half).max(b.x[0]), (b.peak_col + half + 1).min(b.x[1])])
}

/// Peak (mode) of an energy histogram after light smoothing, in keV; None if too few counts.
pub fn histogram_mode(h: &[u64], e_min: f64, bin: f64) -> Option<f64> {
    let total: u64 = h.iter().sum();
    if total < 50 {
        return None;
    }
    let sm: Vec<f64> = (0..h.len())
        .map(|i| {
            let a = i.saturating_sub(3);
            let b = (i + 4).min(h.len());
            h[a..b].iter().sum::<u64>() as f64 / (b - a) as f64
        })
        .collect();
    let i = (0..sm.len()).max_by(|&a, &b| sm[a].total_cmp(&sm[b]))?;
    // Parabolic refinement.
    let off = if i > 0 && i + 1 < sm.len() {
        let (l, c, r) = (sm[i - 1], sm[i], sm[i + 1]);
        let d = l - 2.0 * c + r;
        if d.abs() > 0.0 { 0.5 * (l - r) / d } else { 0.0 }
    } else {
        0.0
    };
    Some(e_min + (i as f64 + 0.5 + off) * bin)
}

/// Background bands above and below `y`, avoiding any of the `occupied` row ranges.
fn background_bands(y: [usize; 2], ny: usize, occupied: &[[usize; 2]], p: &FindParams) -> Vec<[usize; 2]> {
    let free = |r: usize| {
        !geometry::is_large_row(r) && !occupied.iter().any(|o| r >= o[0].saturating_sub(1) && r < o[1] + 1)
    };
    let mut out = Vec::new();
    // below (smaller y)
    let mut rows: Vec<usize> = Vec::new();
    let mut r = y[0] as isize - 1 - p.bg_gap as isize;
    while r >= 0 && rows.len() < p.bg_width && (y[0] as isize - r) < (p.bg_gap + 4 * p.bg_width) as isize {
        if free(r as usize) {
            rows.push(r as usize);
        } else if !rows.is_empty() {
            break;
        }
        r -= 1;
    }
    if let (Some(&a), Some(&b)) = (rows.last(), rows.first()) {
        out.push([a, b + 1]);
    }
    rows.clear();
    let mut r = y[1] + p.bg_gap;
    while r < ny && rows.len() < p.bg_width && r - y[1] < p.bg_gap + 4 * p.bg_width {
        if free(r) {
            rows.push(r);
        } else if !rows.is_empty() {
            break;
        }
        r += 1;
    }
    if let (Some(&a), Some(&b)) = (rows.first(), rows.last()) {
        out.push([a, b + 1]);
    }
    out
}

/// Classify bands into ROIs for `element`. Returns ROIs and per-band mean hit energy.
/// `energies`: detector-measured photon energy (keV) per band, e.g. from
/// [`histogram_mode`] of isolated events.
pub fn bands_to_rois(
    acc: &Accumulated,
    bands: &[Band],
    energies: Vec<Option<f64>>,
    element: &str,
    p: &FindParams,
) -> Vec<(Roi, Option<f64>)> {
    let ka = lines::lines(element, Emission::Ka).map(|l| l[0].energy_ev / 1000.0);
    let kb = lines::lines(element, Emission::Kb).map(|l| l[0].energy_ev / 1000.0);
    // If the bands' energies form two populations, the lower is Kα and the upper Kβ;
    // otherwise each is assigned to the nearest line.
    let known: Vec<f64> = energies.iter().flatten().cloned().collect();
    let classify = |e: f64| -> Emission {
        match (ka, kb) {
            (Some(a), Some(b)) => {
                if known.len() >= 2 {
                    let lo = known.iter().cloned().fold(f64::INFINITY, f64::min);
                    let hi = known.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    if hi - lo > 0.3 * (b - a) {
                        // two populations: split at the midpoint of observed extremes
                        return if e < (lo + hi) / 2.0 { Emission::Ka } else { Emission::Kb };
                    }
                }
                if (e - a).abs() < (e - b).abs() { Emission::Ka } else { Emission::Kb }
            }
            _ => Emission::Ka,
        }
    };
    let occupied: Vec<[usize; 2]> = bands.iter().map(|b| b.y).collect();
    let ny = acc.energy.nrows();
    bands
        .iter()
        .zip(energies)
        .map(|(b, e)| {
            let em = e.map(classify).unwrap_or(Emission::Ka);
            let tag = match em {
                Emission::Ka => "Ka",
                Emission::Kb => "Kb",
            };
            let roi = Roi {
                name: format!("{element}{tag}_y{}", b.peak_row),
                element: element.to_string(),
                emission: em,
                y: b.y,
                x: b.x,
                background: background_bands(b.y, ny, &occupied, p),
                enabled: true,
                note: None,
                row_shifts: None,
                merge: true,
                fwhm_ev: None,
                xcorr_ev: None,
                calibration: None,
            };
            (roi, e)
        })
        .collect()
}
