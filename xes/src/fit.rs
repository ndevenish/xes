//! Multi-peak (split) pseudo-Voigt fitting with Levenberg–Marquardt.
//!
//! Emission lines are generally asymmetric (Kα has low-energy satellites, Kβ1,3 the
//! Kβ′ tail; analyser images add their own asymmetry), so peaks may be *split*:
//! different half-widths below and above the centre. With a split profile the
//! `center` parameter is the position of the peak maximum.

use levenberg_marquardt::{LeastSquaresProblem, LevenbergMarquardt};
use nalgebra::{storage::Owned, DMatrix, DVector, Dyn};

/// Peak parameters (amplitude = peak height, fwhm in x units). `asym` ∈ (−1, 1):
/// the half-width below the centre is `fwhm·(1+asym)/2`, above it `fwhm·(1−asym)/2`
/// (so asym > 0 is a tail towards low x). The area is ∝ amp·fwhm whatever `asym`.
#[derive(Debug, Clone, Copy)]
pub struct Peak {
    pub amp: f64,
    pub center: f64,
    pub fwhm: f64,
    pub asym: f64,
}

impl Peak {
    pub fn new(amp: f64, center: f64, fwhm: f64) -> Self {
        Peak { amp, center, fwhm, asym: 0.0 }
    }
}

#[derive(Debug, Clone)]
pub struct FitResult {
    pub peaks: Vec<Peak>,
    /// Lorentzian fraction shared by all peaks
    pub eta: f64,
    /// Constant background
    pub bg: f64,
    /// Reduced χ²
    pub chi2r: f64,
    pub converged: bool,
}

fn pv(x: f64, p: &Peak, eta: f64) -> f64 {
    let side = if x < p.center { 1.0 + p.asym } else { 1.0 - p.asym };
    let hw = (0.5 * p.fwhm.abs() * side).max(1e-6);
    let d = (x - p.center) / hw;
    let lor = 1.0 / (1.0 + d * d);
    let gau = (-std::f64::consts::LN_2 * d * d).exp();
    p.amp * (eta * lor + (1.0 - eta) * gau)
}

pub fn eval(x: f64, r: &FitResult) -> f64 {
    r.bg + r.peaks.iter().map(|p| pv(x, p, r.eta)).sum::<f64>()
}

/// Position of the maximum of the full fitted model within `x0 ± half` (overlapping
/// tails of neighbouring peaks can move it slightly off a component's centre).
pub fn model_max_near(r: &FitResult, x0: f64, half: f64) -> f64 {
    let n = 400;
    let step = 2.0 * half / n as f64;
    let xs: Vec<f64> = (0..=n).map(|i| x0 - half + i as f64 * step).collect();
    let ys: Vec<f64> = xs.iter().map(|&x| eval(x, r)).collect();
    let i = (0..ys.len()).max_by(|&a, &b| ys[a].total_cmp(&ys[b])).unwrap();
    if i == 0 || i == n {
        return xs[i];
    }
    let (l, c, rr) = (ys[i - 1], ys[i], ys[i + 1]);
    let den = l - 2.0 * c + rr;
    if den.abs() > 0.0 { xs[i] + 0.5 * step * (l - rr) / den } else { xs[i] }
}

struct Problem<'a> {
    x: &'a [f64],
    y: &'a [f64],
    w: Vec<f64>,
    n_peaks: usize,
    /// Fit an asymmetry per peak
    split: bool,
    /// params: [bg, eta_raw, (amp, center, fwhm[, asym_raw]) * n]
    p: DVector<f64>,
}

impl Problem<'_> {
    fn unpack(&self, p: &DVector<f64>) -> (f64, f64, Vec<Peak>) {
        // eta is mapped through a logistic so it stays in [0,1]
        let eta = 1.0 / (1.0 + (-p[1]).exp());
        // asym is mapped through tanh so it stays in (−1, 1)
        let k = if self.split { 4 } else { 3 };
        let peaks = (0..self.n_peaks)
            .map(|i| {
                let b = 2 + k * i;
                let asym = if self.split { p[b + 3].tanh() } else { 0.0 };
                Peak { amp: p[b], center: p[b + 1], fwhm: p[b + 2], asym }
            })
            .collect();
        (p[0], eta, peaks)
    }
    fn model(&self, p: &DVector<f64>) -> Vec<f64> {
        let (bg, eta, peaks) = self.unpack(p);
        self.x.iter().map(|&x| bg + peaks.iter().map(|pk| pv(x, pk, eta)).sum::<f64>()).collect()
    }
}

impl LeastSquaresProblem<f64, Dyn, Dyn> for Problem<'_> {
    type ResidualStorage = Owned<f64, Dyn>;
    type JacobianStorage = Owned<f64, Dyn, Dyn>;
    type ParameterStorage = Owned<f64, Dyn>;

    fn set_params(&mut self, p: &DVector<f64>) {
        self.p.copy_from(p);
    }
    fn params(&self) -> DVector<f64> {
        self.p.clone()
    }
    fn residuals(&self) -> Option<DVector<f64>> {
        let m = self.model(&self.p);
        Some(DVector::from_iterator(
            self.x.len(),
            m.iter().zip(self.y).zip(&self.w).map(|((m, y), w)| (m - y) * w),
        ))
    }
    fn jacobian(&self) -> Option<DMatrix<f64>> {
        // Central finite differences.
        let n = self.p.len();
        let mut j = DMatrix::zeros(self.x.len(), n);
        for k in 0..n {
            let h = 1e-6 * self.p[k].abs().max(1e-3);
            let mut pp = self.p.clone();
            pp[k] += h;
            let mp = self.model(&pp);
            pp[k] -= 2.0 * h;
            let mm = self.model(&pp);
            for i in 0..self.x.len() {
                j[(i, k)] = (mp[i] - mm[i]) / (2.0 * h) * self.w[i];
            }
        }
        Some(j)
    }
}

/// Fit `initial` peaks (+ constant background) to (x, y) with 1σ errors `err`.
/// With `split`, each peak also gets a free asymmetry (split pseudo-Voigt).
pub fn fit_peaks(x: &[f64], y: &[f64], err: &[f64], initial: &[Peak], split: bool) -> FitResult {
    let floor = err.iter().cloned().filter(|e| *e > 0.0).fold(f64::INFINITY, f64::min);
    let floor = if floor.is_finite() { floor } else { 1.0 };
    let w = err.iter().map(|e| 1.0 / e.max(floor)).collect();
    let mut p0 = vec![0.0, 0.0];
    for pk in initial {
        p0.extend([pk.amp, pk.center, pk.fwhm]);
        if split {
            p0.push(pk.asym.clamp(-0.95, 0.95).atanh());
        }
    }
    let problem = Problem { x, y, w, n_peaks: initial.len(), split, p: DVector::from_vec(p0) };
    let (problem, report) = LevenbergMarquardt::new().minimize(problem);
    let (bg, eta, mut peaks) = problem.unpack(&problem.p);
    for p in &mut peaks {
        p.fwhm = p.fwhm.abs();
    }
    let dof = (x.len() as f64 - problem.p.len() as f64).max(1.0);
    FitResult {
        peaks,
        eta,
        bg,
        chi2r: 2.0 * report.objective_function / dof,
        converged: report.termination.was_successful(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn two_peaks() {
        let truth = FitResult {
            peaks: vec![
                Peak::new(100.0, 40.0, 6.0),
                Peak::new(50.0, 60.0, 7.0),
            ],
            eta: 0.6,
            bg: 2.0,
            chi2r: 0.0,
            converged: true,
        };
        let x: Vec<f64> = (0..100).map(|i| i as f64).collect();
        let y: Vec<f64> = x.iter().map(|&x| eval(x, &truth)).collect();
        let e = vec![1.0; 100];
        let r = fit_peaks(
            &x,
            &y,
            &e,
            &[Peak::new(80.0, 42.0, 5.0), Peak::new(40.0, 58.0, 5.0)],
            false,
        );
        assert!((r.peaks[0].center - 40.0).abs() < 1e-3, "{r:?}");
        assert!((r.peaks[1].center - 60.0).abs() < 1e-3, "{r:?}");
    }

    #[test]
    fn split_peaks() {
        let truth = FitResult {
            peaks: vec![
                Peak { amp: 100.0, center: 40.0, fwhm: 6.0, asym: 0.3 },
                Peak { amp: 50.0, center: 60.0, fwhm: 7.0, asym: 0.15 },
            ],
            eta: 0.6,
            bg: 2.0,
            chi2r: 0.0,
            converged: true,
        };
        let x: Vec<f64> = (0..100).map(|i| i as f64 * 1.0).collect();
        let y: Vec<f64> = x.iter().map(|&x| eval(x, &truth)).collect();
        let e = vec![1.0; 100];
        let init = [Peak::new(80.0, 42.0, 5.0), Peak::new(40.0, 58.0, 5.0)];
        let r = fit_peaks(&x, &y, &e, &init, true);
        assert!((r.peaks[0].center - 40.0).abs() < 1e-3, "{r:?}");
        assert!((r.peaks[0].asym - 0.3).abs() < 1e-3, "{r:?}");
        // A symmetric fit to the same data puts the centre on the tail side.
        let s = fit_peaks(&x, &y, &e, &init, false);
        assert!(s.peaks[0].center < 39.8, "{s:?}");
        // The model maximum of the split fit is at the true peak (component maxima
        // overlap only weakly here).
        assert!((model_max_near(&r, 40.0, 5.0) - 40.0).abs() < 0.02);
    }
}
