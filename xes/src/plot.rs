//! Plots: detector image with ROIs, calibration diagnostics, annotated spectra.

use crate::calib::RoiCalibOutcome;
use crate::config::{Config, Roi};
use crate::fit;
use crate::io::Accumulated;
use crate::lines::{self, HC_EV_A};
use crate::spectrum::{EnergySpectrum, RoiSpectrum};
use anyhow::{anyhow, Result};
use plotters::coord::Shift;
use plotters::prelude::*;
use std::path::Path;

fn err<E: std::fmt::Debug>(e: E) -> anyhow::Error {
    anyhow!("plotting: {e:?}")
}

const PALETTE: [RGBColor; 6] = [
    RGBColor(31, 119, 180),
    RGBColor(214, 39, 40),
    RGBColor(44, 160, 44),
    RGBColor(148, 103, 189),
    RGBColor(255, 127, 14),
    RGBColor(23, 190, 207),
];

/// Viridis-like colour map for t ∈ [0,1].
fn cmap(t: f64) -> RGBColor {
    let t = t.clamp(0.0, 1.0);
    let stops = [
        (0.0, (68.0, 1.0, 84.0)),
        (0.25, (59.0, 82.0, 139.0)),
        (0.5, (33.0, 145.0, 140.0)),
        (0.75, (94.0, 201.0, 98.0)),
        (1.0, (253.0, 231.0, 37.0)),
    ];
    for w in stops.windows(2) {
        let (a, ca) = w[0];
        let (b, cb) = w[1];
        if t <= b {
            let f = (t - a) / (b - a);
            let l = |x: f64, y: f64| (x + f * (y - x)) as u8;
            return RGBColor(l(ca.0, cb.0), l(ca.1, cb.1), l(ca.2, cb.2));
        }
    }
    RGBColor(253, 231, 37)
}

/// Log-scaled image of the accumulated energy with ROIs and background bands overlaid.
pub fn detector_image(acc: &Accumulated, rois: &[Roi], title: &str, path: &Path) -> Result<()> {
    let (ny, nx) = acc.energy.dim();
    let mut vals: Vec<f64> = acc.energy.iter().zip(acc.mask.iter()).filter(|(_, m)| **m).map(|(v, _)| *v).collect();
    vals.sort_by(|a, b| a.total_cmp(b));
    let lo = vals[vals.len() / 2].max(1e-3);
    let hi = vals[(vals.len() as f64 * 0.9995) as usize].max(lo * 10.0);
    let (llo, lhi) = (lo.ln(), hi.ln());
    let scale = 2u32;
    let (w, h) = (nx as u32 * scale / 1 + 140, ny as u32 * scale + 80);
    let root = BitMapBackend::new(path, (w, h)).into_drawing_area();
    root.fill(&WHITE).map_err(err)?;
    let mut chart = ChartBuilder::on(&root)
        .caption(title, ("sans-serif", 22))
        .margin(10)
        .x_label_area_size(35)
        .y_label_area_size(50)
        .build_cartesian_2d(0..nx as i32, 0..ny as i32)
        .map_err(err)?;
    chart.configure_mesh().disable_mesh().x_desc("x (fast) pixel").y_desc("y (slow)").draw().map_err(err)?;
    chart
        .draw_series((0..ny).flat_map(|y| (0..nx).map(move |x| (x, y))).map(|(x, y)| {
            let v = acc.energy[[y, x]];
            let c = if !acc.mask[[y, x]] {
                RGBColor(255, 0, 255)
            } else {
                cmap(((v.max(lo)).ln() - llo) / (lhi - llo))
            };
            Rectangle::new([(x as i32, y as i32), (x as i32 + 1, y as i32 + 1)], c.filled())
        }))
        .map_err(err)?;
    for (i, r) in rois.iter().enumerate() {
        let c = if r.enabled { PALETTE[i % PALETTE.len()] } else { RGBColor(128, 128, 128) };
        let rect = |y: [usize; 2], style: ShapeStyle| {
            Rectangle::new([(r.x[0] as i32, y[0] as i32), (r.x[1] as i32, y[1] as i32)], style)
        };
        chart.draw_series(std::iter::once(rect(r.y, c.stroke_width(2)))).map_err(err)?;
        for b in &r.background {
            chart.draw_series(std::iter::once(rect(*b, WHITE.mix(0.7).stroke_width(1)))).map_err(err)?;
        }
        chart
            .draw_series(std::iter::once(Text::new(
                r.name.clone(),
                (r.x[0] as i32, r.y[1] as i32 + 14),
                ("sans-serif", 16).into_font().color(&WHITE),
            )))
            .map_err(err)?;
    }
    root.present().map_err(err)?;
    Ok(())
}

fn panel_grid<'a>(root: &DrawingArea<BitMapBackend<'a>, Shift>, n: usize) -> Vec<DrawingArea<BitMapBackend<'a>, Shift>> {
    let cols = if n > 3 { 2 } else { 1 };
    let rows = n.div_ceil(cols);
    root.split_evenly((rows, cols))
}

/// Per-ROI calibration diagnostics: spectrum vs physical pixel, fitted peaks, assignments.
pub fn calibration_diagnostics(spectra: &[RoiSpectrum], outcomes: &[RoiCalibOutcome], path: &Path) -> Result<()> {
    let n = spectra.len().max(1);
    let cols = if n > 3 { 2 } else { 1 };
    let rows = n.div_ceil(cols);
    let root = BitMapBackend::new(path, (900 * cols as u32, 340 * rows as u32)).into_drawing_area();
    root.fill(&WHITE).map_err(err)?;
    for ((area, sp), oc) in panel_grid(&root, n).iter().zip(spectra).zip(outcomes) {
        let (x0, x1) = (sp.x[0], *sp.x.last().unwrap());
        let ymax = sp.signal.iter().cloned().fold(0.0, f64::max) * 1.1;
        let ymin = sp.signal.iter().cloned().fold(0.0, f64::min).min(0.0);
        let mut ch = ChartBuilder::on(area)
            .caption(format!("{} — {}", sp.name, oc.message), ("sans-serif", 14))
            .margin(8)
            .x_label_area_size(30)
            .y_label_area_size(60)
            .build_cartesian_2d(x0..x1, ymin..ymax.max(1.0))
            .map_err(err)?;
        ch.configure_mesh().x_desc("physical pixel (x)").y_desc("photons").light_line_style(WHITE).draw().map_err(err)?;
        ch.draw_series(LineSeries::new(sp.x.iter().cloned().zip(sp.signal.iter().cloned()), &BLACK)).map_err(err)?;
        ch.draw_series(LineSeries::new(sp.x.iter().cloned().zip(sp.background.iter().cloned()), RGBColor(150, 150, 150)))
            .map_err(err)?;
        if let Some(pf) = &oc.fit {
            let (lo, hi) = pf.window;
            let xs: Vec<f64> = (0..=400).map(|i| sp.x[lo] + (sp.x[hi - 1] - sp.x[lo]) * i as f64 / 400.0).collect();
            ch.draw_series(LineSeries::new(xs.iter().map(|&x| (x, fit::eval(x, &pf.fit))), RED.stroke_width(2)))
                .map_err(err)?;
            for (label, e, x) in &pf.assigned {
                ch.draw_series(LineSeries::new([(*x, ymin), (*x, ymax)], BLUE.mix(0.6))).map_err(err)?;
                ch.draw_series(std::iter::once(Text::new(
                    format!("{label} {e:.2} eV"),
                    (*x, ymax * 0.95),
                    ("sans-serif", 13).into_font().color(&BLUE),
                )))
                .map_err(err)?;
            }
        }
    }
    root.present().map_err(err)?;
    Ok(())
}

/// Annotated spectra, one panel per emission line. Individual ROI spectra are shown
/// scaled to the merged spectrum's peak, merged spectrum in black.
pub fn spectra_plot(
    merged: &[EnergySpectrum],
    rois: &[(&Roi, &RoiSpectrum)],
    title: &str,
    path: &Path,
    _cfg: &Config,
) -> Result<()> {
    let n = merged.len().max(1);
    let root = BitMapBackend::new(path, (1100, 480 * n as u32)).into_drawing_area();
    root.fill(&WHITE).map_err(err)?;
    let root = root.titled(title, ("sans-serif", 24)).map_err(err)?;
    let areas = root.split_evenly((n, 1));
    for (area, m) in areas.iter().zip(merged) {
        let (e0, e1) = (m.energy[0], *m.energy.last().unwrap());
        let ymax = m.signal.iter().cloned().fold(0.0, f64::max) * 1.15;
        let ymin = m.signal.iter().cloned().fold(0.0, f64::min).min(0.0);
        let mut ch = ChartBuilder::on(area)
            .caption(format!("{} emission ({} ROIs: {})", m.label, m.components.len(), m.components.join(", ")), ("sans-serif", 16))
            .margin(10)
            .x_label_area_size(40)
            .y_label_area_size(70)
            .top_x_label_area_size(40)
            .build_cartesian_2d(e0..e1, ymin..ymax.max(1.0))
            .map_err(err)?
            .set_secondary_coord(e0..e1, ymin..ymax.max(1.0));
        ch.configure_mesh()
            .x_desc("Energy (eV)")
            .y_desc("photons / bin")
            .light_line_style(RGBColor(235, 235, 235))
            .draw()
            .map_err(err)?;
        ch.configure_secondary_axes()
            .x_desc("Wavelength (Å)")
            .x_label_formatter(&|e| format!("{:.4}", HC_EV_A / e))
            .y_labels(0)
            .draw()
            .map_err(err)?;
        // Individual ROI spectra, scaled.
        let peak = ymax / 1.15;
        for (i, (r, sp)) in rois.iter().filter(|(r, _)| r.element == m.element && r.emission == m.emission).enumerate() {
            let Some(en) = &sp.energy else { continue };
            let smax = sp.signal.iter().cloned().fold(0.0, f64::max);
            if smax <= 0.0 {
                continue;
            }
            let c = PALETTE[i % PALETTE.len()].mix(0.6);
            ch.draw_series(LineSeries::new(
                en.iter().cloned().zip(sp.signal.iter().map(|s| s / smax * peak)).filter(|(e, _)| *e >= e0 && *e <= e1),
                c,
            ))
            .map_err(err)?
            .label(format!("{} (scaled{})", r.name, if r.merge { "" } else { ", not merged" }))
            .legend(move |(x, y)| PathElement::new([(x, y), (x + 20, y)], c));
        }
        ch.draw_series(LineSeries::new(m.energy.iter().cloned().zip(m.signal.iter().cloned()), BLACK.stroke_width(2)))
            .map_err(err)?
            .label("merged (sum)")
            .legend(|(x, y)| PathElement::new([(x, y), (x + 20, y)], BLACK.stroke_width(2)));
        // Reference lines.
        if let Some(refs) = lines::lines(&m.element, m.emission) {
            for (k, l) in refs.iter().enumerate() {
                if l.energy_ev < e0 || l.energy_ev > e1 {
                    continue;
                }
                ch.draw_series(DashedLineSeries::new(
                    [(l.energy_ev, ymin), (l.energy_ev, ymax)],
                    6,
                    4,
                    RED.mix(0.7).stroke_width(1),
                ))
                .map_err(err)?;
                ch.draw_series(std::iter::once(Text::new(
                    format!("{} {} {:.2} eV / {:.5} Å", m.element, l.label, l.energy_ev, lines::wavelength_a(l.energy_ev)),
                    (l.energy_ev, ymax * (0.97 - 0.06 * k as f64)),
                    ("sans-serif", 14).into_font().color(&RED),
                )))
                .map_err(err)?;
            }
        }
        ch.configure_series_labels()
            .position(SeriesLabelPosition::UpperLeft)
            .background_style(WHITE.mix(0.8))
            .border_style(BLACK)
            .draw()
            .map_err(err)?;
    }
    root.present().map_err(err)?;
    Ok(())
}
