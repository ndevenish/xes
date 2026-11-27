"""Row-alignment illustration: ROI rows of run 156 before/after the calibrate row_shifts."""
import sys, tomllib, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
npy, cfgf, out = sys.argv[1:4]
E = np.load(npy); cfg = tomllib.load(open(cfgf, "rb"))
def width(c):
    l, chip = c % 256, c // 256
    return 2 if (l == 255 and chip < 3) or (l == 0 and chip > 0) else 1
starts = np.cumsum([0] + [width(c) for c in range(1023)])
def profiles(roi):
    x0, x1 = roi["x"]; y0, y1 = roi["y"]
    p0 = starts[x0]; np_ = starts[x1 - 1] + width(x1 - 1) - p0
    bg = np.mean([E[a:b, x0:x1].mean(axis=0) for a, b in roi["background"]], axis=0)
    rows = np.zeros((y1 - y0, np_))
    for i, x in enumerate(range(x0, x1)):
        w = width(x)
        for k in range(w):
            rows[:, starts[x] + k - p0] = (E[y0:y1, x] - bg[i]) / w
    return p0, rows
def shift(rows, s):
    out = np.zeros_like(rows); n = rows.shape[1]; p = np.arange(n)
    for r, sv in enumerate(s):
        q = p - sv; i = np.floor(q).astype(int); f = q - i
        for j, w in ((i, 1 - f), (i + 1, f)):
            ok = (j >= 0) & (j < n)
            np.add.at(out[r], j[ok], (w * rows[r])[ok])
    return out
names = ["FeKa_y61", "FeKb_y186"]
rois = [next(r for r in cfg["roi"] if r["name"] == n) for n in names]
fig, axes = plt.subplots(3, len(rois), figsize=(13, 8.5), gridspec_kw=dict(height_ratios=[1, 1, 1.3]))
for col, roi in enumerate(rois):
    p0, rows = profiles(roi); al = shift(rows, roi["row_shifts"])
    ext = [p0, p0 + rows.shape[1], roi["y"][1], roi["y"][0]]
    norm = lambda a: a / np.maximum(a.max(axis=1, keepdims=True), 1e-9)
    for row, (a, t) in enumerate(((rows, "rows as recorded"), (al, "rows after row_shifts"))):
        ax = axes[row, col]
        ax.imshow(norm(a), aspect="auto", extent=ext, cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
        ax.set_title(f"{roi['name']}: {t} (each row normalised)", fontsize=10)
        ax.set_ylabel("detector row")
    s = np.array(roi["row_shifts"])
    ax = axes[2, col]; x = p0 + np.arange(rows.shape[1])
    ax.plot(x, rows.sum(0), color="0.55", lw=1, label="plain row sum")
    ax.plot(x, al.sum(0), color="C3", lw=1.5, label="aligned row sum")
    ax.set_xlabel("physical pixel (x)"); ax.set_ylabel("photons")
    ax.set_title(f"shifts {s.min():+.1f} … {s.max():+.1f} px", fontsize=10); ax.legend(fontsize=9)
    peak = x[np.argmax(al.sum(0))]; ax.set_xlim(peak - 140, peak + 80)
    for r in range(2): axes[r, col].set_xlim(peak - 140, peak + 80)
fig.suptitle("Calibration run 156: per-row alignment inside a crystal's ROI", fontsize=13)
fig.tight_layout(); fig.savefig(out, dpi=110)
