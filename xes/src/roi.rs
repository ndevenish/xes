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
            n_sigma: 4.0,
            min_run: 40,
            y_frac: 0.05,
            x_frac: 0.01,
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

/// Background-subtracted, x-smoothed image and its noise σ.
fn excess_image(acc: &Accumulated, smooth: usize) -> (Array2<f64>, f64) {
    let (ny, nx) = acc.energy.dim();
    // Normalise large pixels to unit area so they don't stand out.
    let norm = |y: usize, x: usize| {
        let a = geometry::column_width(x) * if geometry::is_large_row(y) { 2 } else { 1 };
        acc.energy[[y, x]] / a as f64
    };
    let mut vals: Vec<f64> = (0..ny)
        .flat_map(|y| (0..nx).map(move |x| (y, x)))
        .filter(|&(y, x)| acc.mask[[y, x]])
        .map(|(y, x)| norm(y, x))
        .collect();
    let bg = median(&mut vals);
    let half = smooth / 2;
    let mut out = Array2::<f64>::zeros((ny, nx));
    for y in 0..ny {
        for x in 0..nx {
            let (mut s, mut n) = (0.0, 0);
            for xx in x.saturating_sub(half)..(x + half + 1).min(nx) {
                if acc.mask[[y, xx]] {
                    s += norm(y, xx);
                    n += 1;
                }
            }
            out[[y, x]] = if n > 0 { s / n as f64 - bg } else { 0.0 };
        }
    }
    // Noise of the smoothed image from the MAD of its values.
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
    pub total: f64,
}

pub fn find_bands(acc: &Accumulated, p: &FindParams) -> Vec<Band> {
    let (ex, sigma) = excess_image(acc, p.smooth_x);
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
        // Column profile within y extent for the x extent.
        let cprof: Vec<f64> = (0..nx)
            .map(|x| (ya..yb).map(|yy| ex[[yy, x]].max(0.0)).sum::<f64>())
            .collect();
        let cmax = cprof.iter().cloned().fold(0.0, f64::max);
        let cl = p.x_frac * cmax;
        // Extend the detected run outward while the column profile stays above cl.
        let mut xa = x0;
        while xa > 0 && cprof[xa - 1] > cl {
            xa -= 1;
        }
        let mut xb = x1;
        while xb < nx && cprof[xb] > cl {
            xb += 1;
        }
        let total = (ya..yb).map(|yy| prof[yy]).sum();
        bands.push(Band { y: [ya, yb], x: [xa, xb], peak_row, total });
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

/// Mean deposited energy per above-threshold hit (keV) over low-occupancy pixels in
/// the band, which approximates the photon energy seen by the detector.
pub fn mean_hit_energy(acc: &Accumulated, b: &Band, max_occupancy: f64) -> Option<f64> {
    let mut v = Vec::new();
    for y in b.y[0]..b.y[1] {
        for x in b.x[0]..b.x[1] {
            let h = acc.hits[[y, x]];
            if !acc.mask[[y, x]] || h == 0 || geometry::is_large_col(x) || geometry::is_large_row(y) {
                continue;
            }
            if (h as f64) / (acc.n_frames as f64) < max_occupancy {
                v.push(acc.energy[[y, x]] / h as f64);
            }
        }
    }
    (v.len() > 20).then(|| median(&mut v))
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
pub fn bands_to_rois(acc: &Accumulated, bands: &[Band], element: &str, p: &FindParams) -> Vec<(Roi, Option<f64>)> {
    let energies: Vec<Option<f64>> = bands.iter().map(|b| mean_hit_energy(acc, b, 0.05)).collect();
    let ka = lines::lines(element, Emission::Ka).map(|l| l[0].energy_ev / 1000.0);
    let kb = lines::lines(element, Emission::Kb).map(|l| l[0].energy_ev / 1000.0);
    // Detector-measured energies read low (charge sharing). Estimate a common offset
    // assuming the brightest band's identity is whichever line is nearer, then classify
    // all by nearest line after offset — relative ordering is what matters.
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
                // single population: nearest line allowing a ~0.25 keV low bias
                if (e + 0.25 - a).abs() < (e + 0.25 - b).abs() { Emission::Ka } else { Emission::Kb }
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
                calibration: None,
            };
            (roi, e)
        })
        .collect()
}
