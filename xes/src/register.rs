//! Registration of a run's crystal images to the calibration ROIs.
//!
//! In von Hamos geometry a displacement of the emitting volume (e.g. a sample jet at a
//! slightly different position from the calibration foil) moves every crystal image
//! along the non-dispersive direction (y). The energy axis (x) is unaffected to first
//! order, so we only ever search for a common y offset: shifting in x would also
//! remove genuine chemical shifts.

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
