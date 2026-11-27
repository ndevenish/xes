//! Reading JUNGFRAU run files and accumulating thresholded images.

use anyhow::{anyhow, bail, Context, Result};
use hdf5_metno as hdf5;
use ndarray::{s, Array2, Array3, Axis};
use std::path::{Path, PathBuf};

/// Default location of the raw JUNGFRAU data for this beamtime.
pub const DEFAULT_DATA_DIR: &str = "/pal/data/dls/ue_261126_SFX/raw_data_jf";

/// Values at or below this are flagged (masked) pixels in the corrected data.
const MASK_VALUE_LIMIT: f32 = -1000.0;

/// Resolve a run specifier (a run number, or a path to an .h5 file) to a file path.
pub fn resolve_run(spec: &str, data_dir: &Path) -> Result<PathBuf> {
    let p = Path::new(spec);
    if p.is_file() {
        return Ok(p.to_path_buf());
    }
    let run: u32 = spec
        .parse()
        .with_context(|| format!("'{spec}' is neither a file nor a run number"))?;
    let dir = data_dir.join(format!("{run:07}"));
    let mut files: Vec<PathBuf> = std::fs::read_dir(&dir)
        .with_context(|| format!("reading run directory {}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|e| e == "h5"))
        .collect();
    files.sort();
    match files.len() {
        0 => bail!("no .h5 file in {}", dir.display()),
        1 => Ok(files.remove(0)),
        _ => bail!(
            "several .h5 files in {} (multi-module runs are not supported yet): {:?}",
            dir.display(),
            files
        ),
    }
}

/// Short identifier for a run file, e.g. "0000156".
pub fn run_label(path: &Path) -> String {
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("run");
    stem.split('_').next().unwrap_or(stem).to_string()
}

/// An open JUNGFRAU run.
pub struct Run {
    pub label: String,
    data: hdf5::Dataset,
    pub n_frames: usize,
    pub ny: usize,
    pub nx: usize,
    /// true = good pixel
    pub mask: Array2<bool>,
}

impl Run {
    pub fn open(path: &Path) -> Result<Self> {
        let file =
            hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        // Find the single `R*/scan_dat/<detector>/data` dataset.
        let top = file
            .member_names()?
            .into_iter()
            .find(|n| n.starts_with('R'))
            .ok_or_else(|| anyhow!("no R#### group in {}", path.display()))?;
        let scan = file.group(&format!("{top}/scan_dat"))?;
        let det = scan
            .member_names()?
            .into_iter()
            .next()
            .ok_or_else(|| anyhow!("empty scan_dat group"))?;
        let data = scan.dataset(&format!("{det}/data"))?;
        let shape = data.shape();
        if shape.len() != 3 {
            bail!("unexpected data shape {shape:?}");
        }
        let (n_frames, ny, nx) = (shape[0], shape[1], shape[2]);
        let mask = match file.dataset("calib_info/G0_mask") {
            Ok(ds) => ds.read_2d::<u8>()?.mapv(|m| m != 0),
            Err(_) => Array2::from_elem((ny, nx), true),
        };
        Ok(Run {
            label: run_label(path),
            data,
            n_frames,
            ny,
            nx,
            mask,
        })
    }

    /// Read frames `[start, end)`.
    pub fn read_frames(&self, start: usize, end: usize) -> Result<Array3<f32>> {
        Ok(self.data.read_slice(s![start..end, .., ..])?)
    }
}

/// Images accumulated over a run.
pub struct Accumulated {
    /// Σ frames of v·[v > threshold] (keV)
    pub energy: Array2<f64>,
    /// Number of above-threshold pixel values (per pixel)
    pub hits: Array2<u32>,
    /// Combined good-pixel mask (calibration mask & never flagged in data)
    pub mask: Array2<bool>,
    pub n_frames: usize,
    /// Per-frame total above-threshold energy (keV) in the whole image, for diagnostics.
    pub frame_total: Vec<f64>,
}

/// Sum a run, keeping only pixel values above `threshold_kev` (noise rejection).
pub fn accumulate(run: &Run, threshold_kev: f32, max_frames: Option<usize>) -> Result<Accumulated> {
    let n = max_frames.map_or(run.n_frames, |m| m.min(run.n_frames));
    let mut energy = Array2::<f64>::zeros((run.ny, run.nx));
    let mut hits = Array2::<u32>::zeros((run.ny, run.nx));
    let mut mask = run.mask.clone();
    let mut frame_total = Vec::with_capacity(n);
    let chunk = 25;
    let pb = indicatif::ProgressBar::new(n as u64).with_message(run.label.clone());
    pb.set_style(
        indicatif::ProgressStyle::with_template("{msg} {bar:40} {pos}/{len} frames {elapsed}")
            .unwrap(),
    );
    let mut start = 0;
    while start < n {
        let end = (start + chunk).min(n);
        let block = run.read_frames(start, end)?;
        for frame in block.axis_iter(Axis(0)) {
            let mut tot = 0.0f64;
            ndarray::Zip::from(&mut energy)
                .and(&mut hits)
                .and(&mut mask)
                .and(&frame)
                .for_each(|e, h, m, &v| {
                    if v <= MASK_VALUE_LIMIT {
                        *m = false;
                    } else if v > threshold_kev {
                        *e += v as f64;
                        *h += 1;
                        tot += v as f64;
                    }
                });
            frame_total.push(tot);
        }
        pb.inc((end - start) as u64);
        start = end;
    }
    pb.finish_and_clear();
    // Zero out masked pixels so they never contribute.
    ndarray::Zip::from(&mut energy)
        .and(&mut hits)
        .and(&mask)
        .for_each(|e, h, &m| {
            if !m {
                *e = 0.0;
                *h = 0;
            }
        });
    Ok(Accumulated {
        energy,
        hits,
        mask,
        n_frames: n,
        frame_total,
    })
}

/// Energy histograms of *isolated* single-pixel events (pixel above `threshold_kev`
/// with all 8 neighbours below it) inside each rectangle `(y, x)`. Isolated events
/// collect the full photon charge, so their histogram peaks at the true photon energy.
/// Bins are `[e_min + i·bin, e_min + (i+1)·bin)`.
pub fn isolated_event_histograms(
    run: &Run,
    rects: &[([usize; 2], [usize; 2])],
    threshold_kev: f32,
    e_min: f32,
    e_max: f32,
    bin: f32,
    max_frames: Option<usize>,
) -> Result<Vec<Vec<u64>>> {
    let nb = ((e_max - e_min) / bin).ceil() as usize;
    let mut hists = vec![vec![0u64; nb]; rects.len()];
    let n = max_frames.map_or(run.n_frames, |m| m.min(run.n_frames));
    let (ny, nx) = (run.ny, run.nx);
    let mut start = 0;
    while start < n {
        let end = (start + 25).min(n);
        let block = run.read_frames(start, end)?;
        for f in block.axis_iter(Axis(0)) {
            for (h, (ys, xs)) in hists.iter_mut().zip(rects) {
                for y in ys[0].max(1)..ys[1].min(ny - 1) {
                    for x in xs[0].max(1)..xs[1].min(nx - 1) {
                        let v = f[[y, x]];
                        if v <= threshold_kev || v < e_min || v >= e_max || !run.mask[[y, x]] {
                            continue;
                        }
                        let isolated = (y - 1..=y + 1)
                            .all(|yy| (x - 1..=x + 1).all(|xx| (yy == y && xx == x) || f[[yy, xx]] < threshold_kev));
                        if isolated {
                            h[((v - e_min) / bin) as usize] += 1;
                        }
                    }
                }
            }
        }
        start = end;
    }
    Ok(hists)
}

/// Root attribute that marks a file as a saved per-run sum (`run_<label>_sum.h5`).
const SUM_MARKER: &str = "xes_sum";

/// Provenance of a saved per-run sum, checked before sums are combined.
pub struct SumInfo {
    pub label: String,
    /// Raw .h5 file the sum was made from
    pub source: String,
    pub threshold_kev: f32,
    /// --max-frames in force when the sum was made
    pub max_frames: Option<usize>,
    /// Frames in the source run (the sum holds `min(max_frames, run_frames)` of them)
    pub run_frames: usize,
}

/// Is `path` an HDF5 file written by [`save_sum`]?
pub fn is_sum_file(path: &Path) -> bool {
    hdf5::File::open(path)
        .and_then(|f| f.attr_names())
        .is_ok_and(|names| names.iter().any(|n| n == SUM_MARKER))
}

fn str_attr(loc: &hdf5::Location, name: &str, value: &str) -> Result<()> {
    let v: hdf5::types::VarLenUnicode = value.parse().map_err(|e| anyhow!("{e:?}"))?;
    loc.new_attr::<hdf5::types::VarLenUnicode>().shape(()).create(name)?.write_scalar(&v)?;
    Ok(())
}

fn scalar_attr<T: hdf5::H5Type>(loc: &hdf5::Location, name: &str, value: T) -> Result<()> {
    loc.new_attr::<T>().shape(()).create(name)?.write_scalar(&value)?;
    Ok(())
}

/// Write a run's accumulated image (before any registration) so `process --combine`
/// can add it later without re-reading the raw frames.
pub fn save_sum(path: &Path, acc: &Accumulated, info: &SumInfo) -> Result<()> {
    let tmp = path.with_extension("h5.part");
    {
        let f = hdf5::File::create(&tmp).with_context(|| format!("creating {}", tmp.display()))?;
        let (ny, nx) = acc.energy.dim();
        let chunk = (64.min(ny), nx);
        let deflate = hdf5::filters::deflate_available();
        macro_rules! ds {
            ($name:expr, $data:expr) => {{
                let mut b = f.new_dataset_builder().chunk(chunk);
                if deflate {
                    b = b.deflate(4);
                }
                b.with_data($data).create($name)?;
            }};
        }
        ds!("energy", &acc.energy);
        ds!("hits", &acc.hits);
        ds!("mask", &acc.mask.mapv(u8::from));
        f.new_dataset_builder().with_data(&ndarray::Array1::from(acc.frame_total.clone())).create("frame_total")?;
        scalar_attr(&f, SUM_MARKER, 1u8)?;
        str_attr(&f, "label", &info.label)?;
        str_attr(&f, "source", &info.source)?;
        scalar_attr(&f, "threshold_kev", info.threshold_kev)?;
        scalar_attr(&f, "n_frames", acc.n_frames as u64)?;
        scalar_attr(&f, "run_frames", info.run_frames as u64)?;
        if let Some(m) = info.max_frames {
            scalar_attr(&f, "max_frames", m as u64)?;
        }
    }
    std::fs::rename(&tmp, path).with_context(|| format!("renaming to {}", path.display()))?;
    Ok(())
}

/// Read a sum written by [`save_sum`].
pub fn load_sum(path: &Path) -> Result<(SumInfo, Accumulated)> {
    let f = hdf5::File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let s = |n: &str| -> Result<String> {
        Ok(f.attr(n)?.read_scalar::<hdf5::types::VarLenUnicode>()?.as_str().to_string())
    };
    let u = |n: &str| -> Result<usize> { Ok(f.attr(n)?.read_scalar::<u64>()? as usize) };
    let info = SumInfo {
        label: s("label")?,
        source: s("source")?,
        threshold_kev: f.attr("threshold_kev")?.read_scalar()?,
        max_frames: f.attr_names()?.iter().any(|n| n == "max_frames").then(|| u("max_frames")).transpose()?,
        run_frames: u("run_frames")?,
    };
    let energy = f.dataset("energy")?.read_2d::<f64>()?;
    let hits = f.dataset("hits")?.read_2d::<u32>()?;
    let mask = f.dataset("mask")?.read_2d::<u8>()?.mapv(|m| m != 0);
    let frame_total = f.dataset("frame_total")?.read_raw::<f64>()?;
    let n_frames = u("n_frames")?;
    if hits.dim() != energy.dim() || mask.dim() != energy.dim() || frame_total.len() != n_frames {
        bail!("{}: inconsistent sum file", path.display());
    }
    Ok((info, Accumulated { energy, hits, mask, n_frames, frame_total }))
}
