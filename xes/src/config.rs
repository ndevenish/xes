//! TOML configuration: detector settings, ROIs and their energy calibrations.

use crate::lines::Emission;
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::path::Path;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Config {
    #[serde(default)]
    pub detector: Detector,
    #[serde(default)]
    pub geometry: Geometry,
    /// Common output energy grid step (eV) for merged spectra.
    #[serde(default = "default_merge_step")]
    pub merge_step_ev: f64,
    #[serde(default, rename = "roi")]
    pub rois: Vec<Roi>,
}

fn default_merge_step() -> f64 {
    0.25
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Detector {
    /// Pixel pitch (mm)
    pub pixel_size_mm: f64,
    /// Per-pixel values (keV) at or below this are treated as noise and ignored.
    pub threshold_kev: f32,
}

impl Default for Detector {
    fn default() -> Self {
        Detector { pixel_size_mm: 0.075, threshold_kev: 1.5 }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Geometry {
    /// Nominal sample → analyser crystal distance (mm). Used to pick the analyser
    /// reflection and as a fallback dispersion when it cannot be fitted.
    pub distance_mm: f64,
    /// Energy increases with increasing x (fast) pixel index. Set by `calibrate`
    /// from the Kα1/Kα2 ordering when possible.
    pub energy_increases_with_x: bool,
}

impl Default for Geometry {
    fn default() -> Self {
        Geometry { distance_mm: 500.0, energy_increases_with_x: true }
    }
}

/// One analyser-crystal image on the detector.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Roi {
    pub name: String,
    pub element: String,
    pub emission: Emission,
    /// Inclusive-exclusive row range [y0, y1)
    pub y: [usize; 2],
    /// Inclusive-exclusive column range [x0, x1)
    pub x: [usize; 2],
    /// Background row bands [y0, y1) (same x range); per-column mean is subtracted.
    #[serde(default)]
    pub background: Vec<[usize; 2]>,
    /// Set to false to keep the ROI in the file but skip it.
    #[serde(default = "yes")]
    pub enabled: bool,
    /// Per-row x shifts (pixels) aligning the rows of a tilted/segmented crystal image,
    /// determined by `calibrate` (one value per row of `y`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub row_shifts: Option<Vec<f64>>,
    /// Include in the merged (summed) spectrum for its line. `calibrate` clears this
    /// for crystals with markedly worse resolution than the best one.
    #[serde(default = "yes")]
    pub merge: bool,
    /// Measured resolution (FWHM of the main line, eV) from calibration.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fwhm_ev: Option<f64>,
    /// Energy offset (eV) of this crystal's spectrum against the others of the same
    /// line, measured by cross-correlation on the calibration run. Only differences
    /// between crystals matter; `process` registers crystals to reproduce them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub xcorr_ev: Option<f64>,
    /// Why the ROI was disabled / any remark from calibration.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibration: Option<Calibration>,
}

fn yes() -> bool {
    true
}

/// von Hamos energy calibration for one ROI.
///
/// Position along the dispersion direction relates to Bragg angle via
/// `x = x_ref + sign · (2R/p) · (cot θ(E) − cot θ(E_ref))`
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Calibration {
    /// Analyser reflection, e.g. "Ge(440)"
    pub reflection: String,
    pub d_spacing_a: f64,
    /// Effective radius (crystal ↔ source/detector axis distance), mm
    pub radius_mm: f64,
    /// Reference energy (eV) and its fitted x pixel position
    pub e_ref_ev: f64,
    pub x_ref: f64,
    /// +1 if energy increases with x, −1 otherwise
    pub sign: f64,
    /// How this calibration was obtained (for the record)
    #[serde(default)]
    pub method: String,
}

impl Calibration {
    fn cot(th: f64) -> f64 {
        1.0 / th.tan()
    }

    fn theta(&self, e_ev: f64) -> f64 {
        crate::lines::bragg(e_ev, self.d_spacing_a).unwrap_or(std::f64::consts::FRAC_PI_2)
    }

    /// Pixel position of a given energy.
    pub fn x_of_energy(&self, e_ev: f64, pixel_mm: f64) -> f64 {
        let k = 2.0 * self.radius_mm / pixel_mm;
        // Higher energy → smaller θ → larger cot θ; `sign` maps that onto ±x.
        self.x_ref
            + self.sign * k * (Self::cot(self.theta(e_ev)) - Self::cot(self.theta(self.e_ref_ev)))
    }

    /// Energy at a (fractional) pixel position.
    pub fn energy_of_x(&self, x: f64, pixel_mm: f64) -> f64 {
        let k = 2.0 * self.radius_mm / pixel_mm;
        let cot = Self::cot(self.theta(self.e_ref_ev)) + self.sign * (x - self.x_ref) / k;
        let th = (1.0 / cot).atan();
        crate::lines::HC_EV_A / (2.0 * self.d_spacing_a * th.sin())
    }
}

impl Calibration {
    /// |dE/dx| (eV per physical pixel) at position x.
    pub fn dispersion_ev_per_px(&self, x: f64, pixel_mm: f64) -> f64 {
        (self.energy_of_x(x + 0.5, pixel_mm) - self.energy_of_x(x - 0.5, pixel_mm)).abs()
    }
}

impl Config {
    pub fn load(path: &Path) -> Result<Self> {
        let s = std::fs::read_to_string(path)
            .with_context(|| format!("reading config {}", path.display()))?;
        toml::from_str(&s).with_context(|| format!("parsing config {}", path.display()))
    }

    pub fn save(&self, path: &Path) -> Result<()> {
        let header = "# XES analysis configuration (xes). ROI ranges are [start, end) pixel indices,\n\
                      # y = slow/row, x = fast/column (dispersion direction).\n\n";
        std::fs::write(path, format!("{header}{}", toml::to_string(self)?))
            .with_context(|| format!("writing {}", path.display()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn calibration_roundtrip() {
        let c = Calibration {
            reflection: "Ge(440)".into(),
            d_spacing_a: crate::lines::parse_reflection("Ge(440)").unwrap().d_a,
            radius_mm: 480.0,
            e_ref_ev: 6403.84,
            x_ref: 370.0,
            sign: 1.0,
            method: String::new(),
        };
        assert!(c.dispersion_ev_per_px(370.0, 0.075) > 0.0);
        let x = c.x_of_energy(6390.84, 0.075);
        assert!(x < 370.0);
        let e = c.energy_of_x(x, 0.075);
        assert!((e - 6390.84).abs() < 1e-6, "{e}");
        assert!((c.energy_of_x(370.0, 0.075) - 6403.84).abs() < 1e-6);
    }
}
