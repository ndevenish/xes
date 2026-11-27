# readme_images

Images used by the `README.md` on `main`. They are kept on this orphan branch so the
main history stays small. Nothing here is needed to build or run `xes`.

| file | made by |
|---|---|
| `images/setup.svg`, `dispersion.svg`, `detector_rois.svg`, `energy_map.svg` | Diagrams based on the "XES von Hamos geometry and energy mapping" note, re-rendered to static SVG with the ROI and calibration numbers taken from `xes156.toml` (see `generate/`). The side-view labels and the end-view detector orientation are corrected. 
| `images/cylinder.svg` | New 3D sketch of the crystal as a cylinder strip (`generate/cylinder.jsx`) |
| `images/rois_0000156.png` | `xes find-rois 156` |
| `images/calibration_0000156.png`, `calibration_0000156_spectra.png` | `xes calibrate 156` |
| `images/row_alignment_0000156.png` | `generate/rowalign.py` on `sum_0000156.npy` with `xes156.toml` |
| `images/process_0000157-0000180_*.png` | `xes process 157-180 --combine` |

To regenerate the diagrams (needs Node with `sucrase`, and Python 3.11+):

```sh
python3 generate/mkdata.py xes156.toml > data.json
node generate/render.cjs data.json images generate/*.jsx
```
