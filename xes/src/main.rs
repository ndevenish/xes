//! xes — X-ray emission spectra from a JUNGFRAU behind a von Hamos analyser array.

mod calib;
mod config;
mod fit;
mod geometry;
mod io;
mod lines;
mod plot;
mod register;
mod roi;
mod spectrum;

use anyhow::{bail, Context, Result};
use clap::{Parser, Subcommand};
use config::{Config, Roi};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Cli {
    /// Directory holding NNNNNNN/ run folders
    #[arg(long, global = true, default_value = io::DEFAULT_DATA_DIR)]
    data_dir: PathBuf,
    /// Only use the first N frames of each run
    #[arg(long, global = true)]
    max_frames: Option<usize>,
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Sum a run into an image (PNG + .npy), with ROIs overlaid if a config is given
    Sum {
        run: String,
        #[arg(short, long)]
        config: Option<PathBuf>,
        #[arg(short, long, default_value = "out")]
        out: PathBuf,
        /// Per-pixel noise threshold (keV) [default: from config, else 1.5]
        #[arg(long)]
        threshold: Option<f32>,
    },
    /// Find analyser-crystal streaks in a calibration run and write a config
    FindRois {
        run: String,
        /// Config file to write
        #[arg(short, long, default_value = "xes.toml")]
        output: PathBuf,
        /// Emitting element (sample/foil)
        #[arg(long, default_value = "Fe")]
        element: String,
        /// Nominal sample → analyser distance (mm)
        #[arg(long, default_value_t = 500.0)]
        distance: f64,
        /// Minimum streak length (pixels) along x
        #[arg(long, default_value_t = 40)]
        min_run: usize,
        /// Detection significance (σ of x-smoothed background)
        #[arg(long, default_value_t = 4.0)]
        n_sigma: f64,
        /// Directory for diagnostic images
        #[arg(long, default_value = "out")]
        out: PathBuf,
    },
    /// Fit the reference lines in each ROI of a calibration run and store the energy calibration
    Calibrate {
        run: String,
        #[arg(short, long, default_value = "xes.toml")]
        config: PathBuf,
        /// Force the analyser reflection for Kα ROIs, e.g. "Ge(440)"
        #[arg(long)]
        ka_reflection: Option<String>,
        /// Force the analyser reflection for Kβ ROIs, e.g. "Ge(620)"
        #[arg(long)]
        kb_reflection: Option<String>,
        /// Keep ROIs that fail quality checks enabled (uncalibrated)
        #[arg(long)]
        keep_all: bool,
        /// Do not determine per-row alignment shifts (sum rows as they are)
        #[arg(long)]
        no_align: bool,
        /// Fit symmetric pseudo-Voigt lines (default: split/asymmetric profiles)
        #[arg(long)]
        symmetric_peaks: bool,
        #[arg(long, default_value = "out")]
        out: PathBuf,
    },
    /// Produce calibrated spectra for one or more runs (e.g. `156 160-165`)
    Process {
        #[arg(required = true)]
        runs: Vec<String>,
        #[arg(short, long, default_value = "xes.toml")]
        config: PathBuf,
        #[arg(short, long, default_value = "out")]
        out: PathBuf,
        /// Sum all given runs into a single spectrum set instead of one per run.
        /// Runs may also be given as run_<label>_sum.h5 files written by a per-run
        /// `process`, which are added without re-reading the raw frames
        #[arg(long)]
        combine: bool,
        /// Vertical (non-dispersive) offset of the crystal images relative to the
        /// calibration run: "auto" (search ±--y-search rows) or a number of rows
        #[arg(long, default_value = "auto")]
        y_offset: String,
        /// Search range (rows) for --y-offset auto
        #[arg(long, default_value_t = 80)]
        y_search: isize,
        /// Do not register crystals against each other along the energy axis
        #[arg(long)]
        no_x_align: bool,
        /// Largest inter-crystal energy correction searched (eV)
        #[arg(long, default_value_t = 8.0)]
        x_align_max: f64,
        /// Minimum main-line significance (signal/σ) of a crystal and of its reference
        /// for the crystal to be registered
        #[arg(long, default_value_t = 15.0)]
        x_align_min_snr: f64,
    },
}

/// Expand "160-165" style ranges; pass other strings (paths, numbers) through.
fn expand_runs(specs: &[String]) -> Result<Vec<String>> {
    let mut out = Vec::new();
    for s in specs {
        if let Some((a, b)) = s.split_once('-') {
            if let (Ok(a), Ok(b)) = (a.parse::<u32>(), b.parse::<u32>()) {
                if b < a {
                    bail!("bad range {s}");
                }
                out.extend((a..=b).map(|r| r.to_string()));
                continue;
            }
        }
        out.push(s.clone());
    }
    Ok(out)
}

fn accumulate_run(spec: &str, cli: &Cli, threshold: f32) -> Result<(io::Run, io::Accumulated)> {
    let path = io::resolve_run(spec, &cli.data_dir)?;
    let run = io::Run::open(&path)?;
    eprintln!("{}: {} frames of {}×{} from {}", run.label, run.n_frames, run.ny, run.nx, path.display());
    let acc = io::accumulate(&run, threshold, cli.max_frames)?;
    Ok((run, acc))
}

/// Where a `process` input came from.
enum Source {
    /// Accumulated now from raw frames; carries what [`io::save_sum`] records.
    Raw(io::SumInfo),
    /// Loaded from a saved per-run sum.
    Sum(io::SumInfo),
}

/// Load a `process` input: a run number / raw .h5 (accumulated now) or a sum file
/// written by an earlier per-run `process`.
fn load_input(spec: &str, cli: &Cli, threshold: f32) -> Result<(String, io::Accumulated, Source)> {
    let path = io::resolve_run(spec, &cli.data_dir)?;
    if io::is_sum_file(&path) {
        let (info, acc) = io::load_sum(&path)?;
        let (ny, nx) = acc.energy.dim();
        eprintln!("{}: {} frames of {}×{} from {}", info.label, info.run_frames, ny, nx, path.display());
        return Ok((info.label.clone(), acc, Source::Sum(info)));
    }
    let run = io::Run::open(&path)?;
    eprintln!("{}: {} frames of {}×{} from {}", run.label, run.n_frames, run.ny, run.nx, path.display());
    let acc = io::accumulate(&run, threshold, cli.max_frames)?;
    let info = io::SumInfo {
        label: run.label.clone(),
        source: path.canonicalize().unwrap_or(path).display().to_string(),
        threshold_kev: threshold,
        max_frames: cli.max_frames,
        run_frames: run.n_frames,
    };
    Ok((run.label, acc, Source::Raw(info)))
}

/// Refuse a saved sum that was not made the way a raw run would be accumulated now.
fn check_sum(info: &io::SumInfo, acc: &io::Accumulated, cli: &Cli, threshold: f32) -> Result<()> {
    if (info.threshold_kev - threshold).abs() > 1e-6 {
        bail!(
            "sum for run {} was made with threshold {} keV, but the config has {threshold} keV",
            info.label, info.threshold_kev
        );
    }
    let want = cli.max_frames.map_or(info.run_frames, |m| m.min(info.run_frames));
    if acc.n_frames != want {
        bail!(
            "sum for run {} holds {} of its {} frames, but {want} are wanted (--max-frames {})",
            info.label,
            acc.n_frames,
            info.run_frames,
            cli.max_frames.map_or("not given".into(), |m| m.to_string())
        );
    }
    Ok(())
}

fn write_npy(path: &Path, acc: &io::Accumulated) -> Result<()> {
    ndarray_npy::write_npy(path, &acc.energy).with_context(|| format!("writing {}", path.display()))
}

fn write_roi_csv(path: &Path, sp: &spectrum::RoiSpectrum) -> Result<()> {
    let mut w = csv::Writer::from_path(path)?;
    w.write_record(["x_physical", "energy_ev", "wavelength_a", "signal_photons", "error", "background_photons"])?;
    for i in 0..sp.x.len() {
        let e = sp.energy.as_ref().map(|e| e[i]);
        w.write_record([
            format!("{}", sp.x[i]),
            e.map_or(String::new(), |e| format!("{e:.4}")),
            e.map_or(String::new(), |e| format!("{:.6}", lines::wavelength_a(e))),
            format!("{:.4}", sp.signal[i]),
            format!("{:.4}", sp.error[i]),
            format!("{:.4}", sp.background[i]),
        ])?;
    }
    w.flush()?;
    Ok(())
}

fn write_merged_csv(path: &Path, m: &spectrum::EnergySpectrum) -> Result<()> {
    let mut w = csv::Writer::from_path(path)?;
    w.write_record(["energy_ev", "wavelength_a", "signal_photons", "error", "n_rois"])?;
    for i in 0..m.energy.len() {
        w.write_record([
            format!("{:.4}", m.energy[i]),
            format!("{:.6}", lines::wavelength_a(m.energy[i])),
            format!("{:.4}", m.signal[i]),
            format!("{:.4}", m.error[i]),
            m.n_contrib[i].to_string(),
        ])?;
    }
    w.flush()?;
    Ok(())
}

fn enabled_spectra(acc: &io::Accumulated, cfg: &Config) -> Result<Vec<spectrum::RoiSpectrum>> {
    cfg.rois.iter().filter(|r| r.enabled).map(|r| spectrum::extract(acc, r, cfg)).collect()
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match &cli.cmd {
        Cmd::Sum { run, config, out, threshold } => {
            let cfg = config.as_deref().map(Config::load).transpose()?;
            let thr = threshold.or(cfg.as_ref().map(|c| c.detector.threshold_kev)).unwrap_or(1.5);
            let (run, acc) = accumulate_run(run, &cli, thr)?;
            std::fs::create_dir_all(out)?;
            let npy = out.join(format!("sum_{}.npy", run.label));
            write_npy(&npy, &acc)?;
            let png = out.join(format!("sum_{}.png", run.label));
            let rois: &[Roi] = cfg.as_ref().map_or(&[], |c| &c.rois);
            plot::detector_image(&acc, rois, &format!("run {} — Σ energy > {thr} keV ({} frames)", run.label, acc.n_frames), &png)?;
            println!("wrote {} and {}", npy.display(), png.display());
        }
        Cmd::FindRois { run, output, element, distance, min_run, n_sigma, out } => {
            if lines::lines(element, lines::Emission::Ka).is_none() {
                bail!("unknown element {element}; known: {:?}", lines::known_elements());
            }
            let mut cfg = Config {
                detector: Default::default(),
                geometry: config::Geometry { distance_mm: *distance, ..Default::default() },
                merge_step_ev: 0.25,
                rois: vec![],
            };
            let (run, acc) = accumulate_run(run, &cli, cfg.detector.threshold_kev)?;
            let params = roi::FindParams { min_run: *min_run, n_sigma: *n_sigma, ..Default::default() };
            let bands = roi::find_bands(&acc, &params);
            let rects: Vec<_> = bands.iter().map(|b| roi::core_rect(b, 40)).collect();
            let (e_min, e_max, bin) = (2.0f32, 20.0f32, 0.05f32);
            let hists = io::isolated_event_histograms(&run, &rects, cfg.detector.threshold_kev, e_min, e_max, bin, cli.max_frames)?;
            let energies = hists.iter().map(|h| roi::histogram_mode(h, e_min as f64, bin as f64)).collect();
            let found = roi::bands_to_rois(&acc, &bands, energies, element, &params);
            println!("{:<14} {:>10} {:>10} {:>12} {:>9}  background", "name", "y", "x", "photon keV", "emission");
            for (r, e) in &found {
                println!(
                    "{:<14} {:>10} {:>10} {:>12} {:>9}  {:?}",
                    r.name,
                    format!("{}-{}", r.y[0], r.y[1]),
                    format!("{}-{}", r.x[0], r.x[1]),
                    e.map_or("-".into(), |e| format!("{e:.3}")),
                    r.emission.name(),
                    r.background
                );
            }
            cfg.rois = found.into_iter().map(|(r, _)| r).collect();
            cfg.save(output)?;
            std::fs::create_dir_all(out)?;
            let png = out.join(format!("rois_{}.png", run.label));
            plot::detector_image(&acc, &cfg.rois, &format!("run {} — detected ROIs", run.label), &png)?;
            println!("wrote {} ({} ROIs) and {}", output.display(), cfg.rois.len(), png.display());
        }
        Cmd::Calibrate { run, config, ka_reflection, kb_reflection, keep_all, no_align, symmetric_peaks, out } => {
            let mut cfg = Config::load(config)?;
            let parse = |s: &Option<String>| -> Result<Option<lines::Reflection>> {
                s.as_deref()
                    .map(|s| lines::parse_reflection(s).with_context(|| format!("bad reflection '{s}' (use e.g. Ge(440))")))
                    .transpose()
            };
            let opts = calib::CalibOptions { ka_reflection: parse(ka_reflection)?, kb_reflection: parse(kb_reflection)?, keep_all: *keep_all, symmetric: *symmetric_peaks };
            let (run, acc) = accumulate_run(run, &cli, cfg.detector.threshold_kev)?;
            for roi in cfg.rois.iter_mut().filter(|r| r.enabled) {
                roi.row_shifts = if *no_align {
                    None
                } else {
                    let rp = spectrum::row_profiles(&acc, roi)?;
                    let s = spectrum::align_rows(&rp, 30, 0.05);
                    let rounded: Vec<f64> = s.iter().map(|v| (v * 100.0).round() / 100.0).collect();
                    let (lo, hi) = rounded.iter().fold((f64::MAX, f64::MIN), |a, &v| (a.0.min(v), a.1.max(v)));
                    println!("{:<14} row alignment: shifts {lo:+.2} … {hi:+.2} px", roi.name);
                    Some(rounded)
                };
            }
            let spectra = enabled_spectra(&acc, &cfg)?;
            let outcomes = calib::calibrate(&mut cfg, &spectra, &opts);
            for o in &outcomes {
                let chi = o.fit.as_ref().map_or(String::new(), |f| format!(" (χ²ᵣ={:.1})", f.fit.chi2r));
                println!("{:<14} {}{}", o.name, o.message, chi);
            }
            // Widen each calibrated ROI along x to its line's full energy window.
            let starts = geometry::column_starts(run.nx);
            for roi in cfg.rois.iter_mut().filter(|r| r.enabled) {
                let (Some(c), Some((elo, ehi))) = (&roi.calibration, lines::energy_window(&roi.element, roi.emission)) else {
                    continue;
                };
                let pa = c.x_of_energy(elo, cfg.detector.pixel_size_mm);
                let pb = c.x_of_energy(ehi, cfg.detector.pixel_size_mm);
                let (plo, phi) = (pa.min(pb), pa.max(pb));
                let x0 = starts.iter().position(|&s| s as f64 >= plo).unwrap_or(0);
                let x1 = starts.iter().rposition(|&s| (s as f64) <= phi).map_or(run.nx, |i| i + 1);
                if x1 > x0 {
                    roi.x = [x0, x1];
                    let e0 = c.energy_of_x(starts[x0] as f64, cfg.detector.pixel_size_mm);
                    let e1 = c.energy_of_x((starts[x1 - 1] + geometry::column_width(x1 - 1) - 1) as f64, cfg.detector.pixel_size_mm);
                    println!("{:<14} x range {x0}-{x1} covers {:.1}–{:.1} eV", roi.name, e0.min(e1), e0.max(e1));
                }
            }
            std::fs::create_dir_all(out)?;
            let png = out.join(format!("calibration_{}.png", run.label));
            plot::calibration_diagnostics(&spectra, &outcomes, &png)?;
            // Also show the now-calibrated spectra of the calibration run.
            let spectra = enabled_spectra(&acc, &cfg)?;
            // Record the crystals' relative offsets on this run: `process` reproduces
            // them, so line-shape differences between crystals don't bias registration.
            for o in register::xalign::measure(&cfg, &spectra, 8.0) {
                cfg.rois[o.roi].xcorr_ev = Some((o.de * 1000.0).round() / 1000.0);
                println!("{:<14} cross-correlation offset {:+.3} eV vs {}", cfg.rois[o.roi].name, o.de, cfg.rois[o.reference].name);
            }
            cfg.save(config)?;
            let enabled: Vec<&Roi> = cfg.rois.iter().filter(|r| r.enabled).collect();
            let pairs: Vec<(&Roi, &spectrum::RoiSpectrum)> = enabled.iter().cloned().zip(spectra.iter()).collect();
            let merged = spectrum::merge(&pairs, cfg.merge_step_ev);
            let png2 = out.join(format!("calibration_{}_spectra.png", run.label));
            plot::spectra_plot(&merged, &pairs, &format!("Calibration run {}", run.label), &png2, &cfg)?;
            println!("updated {}; diagnostics in {} and {}", config.display(), png.display(), png2.display());
        }
        Cmd::Process { runs, config, out, combine, y_offset, y_search, no_x_align, x_align_max, x_align_min_snr } => {
            let x_align = (!*no_x_align).then_some((*x_align_max, *x_align_min_snr));
            let fixed_dy: Option<isize> = match y_offset.as_str() {
                "auto" => None,
                v => Some(v.parse().with_context(|| format!("bad --y-offset {v}"))?),
            };
            let cfg = Config::load(config)?;
            if cfg.rois.iter().filter(|r| r.enabled).any(|r| r.calibration.is_none()) {
                eprintln!("warning: some ROIs are uncalibrated; they will be written per-pixel only");
            }
            let runs = expand_runs(runs)?;
            std::fs::create_dir_all(out)?;
            let mut total: Option<io::Accumulated> = None;
            let mut labels = Vec::new();
            for spec in &runs {
                let (label, acc, source) = match load_input(spec, &cli, cfg.detector.threshold_kev) {
                    Ok(x) => x,
                    Err(e) => {
                        eprintln!("skipping {spec}: {e:#}");
                        continue;
                    }
                };
                if let Source::Sum(info) = &source {
                    check_sum(info, &acc, &cli, cfg.detector.threshold_kev)?;
                }
                if *combine && labels.contains(&label) {
                    bail!("run {label} given twice (as a raw run and/or a sum file)");
                }
                labels.push(label.clone());
                if *combine {
                    match &mut total {
                        None => total = Some(acc),
                        Some(t) => {
                            t.energy += &acc.energy;
                            t.hits += &acc.hits;
                            ndarray::Zip::from(&mut t.mask).and(&acc.mask).for_each(|a, &b| *a &= b);
                            t.n_frames += acc.n_frames;
                            t.frame_total.extend(acc.frame_total);
                        }
                    }
                } else {
                    if let Source::Raw(info) = &source {
                        let sum = out.join(format!("run_{label}_sum.h5"));
                        io::save_sum(&sum, &acc, info)?;
                    }
                    write_outputs(&acc, &cfg, out, &label, fixed_dy, *y_search, x_align)?;
                }
            }
            if let Some(t) = total {
                let label = match labels.as_slice() {
                    [a] => a.clone(),
                    [a, .., b] => format!("{a}-{b}_{}runs", labels.len()),
                    [] => unreachable!(),
                };
                write_outputs(&t, &cfg, out, &label, fixed_dy, *y_search, x_align)?;
            }
        }
    }
    Ok(())
}

/// Register crystals of the same line to each other along the energy axis (see
/// `register::xalign`), reproducing the offsets recorded on the calibration run.
fn register_x(
    acc: &io::Accumulated,
    cfg: &mut Config,
    spectra: &mut Vec<spectrum::RoiSpectrum>,
    max_ev: f64,
    min_snr: f64,
) -> Result<()> {
    let mut total = vec![0.0; cfg.rois.len()];
    let mut reference = vec![None; cfg.rois.len()];
    let mut skipped = vec![None; cfg.rois.len()];
    // Two passes: the second measures (and removes) what the first left over.
    for pass in 0..2 {
        for o in register::xalign::measure(cfg, spectra, max_ev) {
            let expected = cfg.rois[o.roi].xcorr_ev.unwrap_or(0.0) - cfg.rois[o.reference].xcorr_ev.unwrap_or(0.0);
            let de = o.de - expected;
            if o.roi == o.reference {
                continue;
            }
            if o.snr < min_snr || o.ref_snr < min_snr {
                skipped[o.roi] = Some(format!(
                    "signal too weak to register (S/σ {:.1}, reference {} {:.1}; need {min_snr})",
                    o.snr, cfg.rois[o.reference].name, o.ref_snr
                ));
                continue;
            }
            if !o.ok || (pass == 0 && de.abs() > max_ev) {
                skipped[o.roi] = Some(format!("correlation maximum at the ±{max_ev} eV search limit"));
                continue;
            }
            if skipped[o.roi].is_some() {
                continue;
            }
            register::xalign::apply(cfg, o.roi, de);
            total[o.roi] += de;
            reference[o.roi] = Some(o.reference);
        }
        *spectra = enabled_spectra(acc, cfg)?;
    }
    if cfg.rois.iter().any(|r| r.enabled && r.calibration.is_some() && r.xcorr_ev.is_none()) {
        eprintln!("warning: config has no calibration-run cross-correlation offsets (re-run calibrate); assuming 0");
    }
    for i in 0..cfg.rois.len() {
        if let Some(why) = &skipped[i] {
            println!("  {}: not registered: {why}", cfg.rois[i].name);
        } else if let Some(r) = reference[i] {
            println!("  {}: energy registered to {} by {:+.2} eV", cfg.rois[i].name, cfg.rois[r].name, -total[i]);
        }
    }
    Ok(())
}

fn write_outputs(
    acc: &io::Accumulated,
    cfg: &Config,
    out: &Path,
    label: &str,
    fixed_dy: Option<isize>,
    y_search: isize,
    x_align: Option<(f64, f64)>,
) -> Result<()> {
    let dy = match fixed_dy {
        Some(d) => d,
        None => {
            let r = register::find_y_offset(acc, cfg, y_search);
            println!(
                "run {label}: y offset {:+} rows (ROI signal {:.0} photons; {:.0} at offset 0)",
                r.dy, r.signal, r.signal_at_zero
            );
            if r.dy.abs() == y_search {
                eprintln!("warning: run {label}: y offset at the edge of the search range; crystals may have moved — recalibrate?");
            }
            r.dy
        }
    };
    let mut shifted_cfg = register::apply(cfg, dy, acc.energy.nrows());
    if fixed_dy.is_none() {
        for (name, d, gain) in register::refine_per_roi(acc, &mut shifted_cfg, 6, 3.0) {
            println!("  {name}: refined y offset {:+} rows (signal ×{gain:.2})", dy + d);
        }
    }
    let mut spectra = enabled_spectra(acc, &shifted_cfg)?;
    if let Some((max_ev, min_snr)) = x_align {
        register_x(acc, &mut shifted_cfg, &mut spectra, max_ev, min_snr)?;
    }
    let cfg = &shifted_cfg;
    let enabled: Vec<&Roi> = cfg.rois.iter().filter(|r| r.enabled).collect();
    for sp in &spectra {
        write_roi_csv(&out.join(format!("run_{label}_{}.csv", sp.name)), sp)?;
    }
    let pairs: Vec<(&Roi, &spectrum::RoiSpectrum)> = enabled.iter().cloned().zip(spectra.iter()).collect();
    let merged = spectrum::merge(&pairs, cfg.merge_step_ev);
    for m in &merged {
        let tag = format!("{}{}", m.element, match m.emission {
            lines::Emission::Ka => "Ka",
            lines::Emission::Kb => "Kb",
        });
        write_merged_csv(&out.join(format!("run_{label}_{tag}.csv")), m)?;
    }
    let png = out.join(format!("run_{label}.png"));
    if !merged.is_empty() {
        plot::spectra_plot(&merged, &pairs, &format!("run {label} ({} frames, y offset {dy:+})", acc.n_frames), &png, cfg)?;
        let img = out.join(format!("run_{label}_image.png"));
        plot::detector_image(acc, &cfg.rois, &format!("run {label} — ROIs at y offset {dy:+}"), &img)?;
    }
    println!("run {label}: {} ROI spectra, {} merged → {}", spectra.len(), merged.len(), png.display());
    Ok(())
}
