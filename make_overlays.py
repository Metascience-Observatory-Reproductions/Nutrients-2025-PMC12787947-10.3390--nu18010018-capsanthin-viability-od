"""Draw the file's row means and SDs (and every OD value) on Supplementary Figures S1 and S2
(bar charts, mean +/- SD), and read the published bars and error bars off the images.

Reads sources/nutrients-4017437-supplementary.pdf (the article's supplementary PDF; the figures are
embedded raster images, used at their native resolution), viability_od.csv and compare.csv.
Writes overlays/figure_S1ab_overlay.png, figure_S1cd_overlay.png, figure_S2ab_overlay.png and
figure_comparison.csv.
"""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np               # noqa: E402
import pymupdf                   # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "nutrients-4017437-supplementary.pdf"
COLS = [chr(c) for c in range(ord("D"), ord("R") + 1)]
TOL = 0.003   # OD; about 1.5 pixels at these images' scale (one 0.1 OD step = 50-54 pixels)

# Axis calibration, in pixels of the embedded image (y down). Each panel's y axis is labelled
# 0, 0.1, ..., 0.7 with no tick marks. Value 0 is the x-axis line (AXIS_0). The "0.7" label's
# vertical centre (LABEL_07) is moved by the same offset that separates the "0" label's centre
# (LABEL_0) from the axis line, so that LABEL_07 + (AXIS_0 - LABEL_0) is the 0.7 position.
PANELS = {
    # panel: (image, rows plotted left to right, AXIS_0, LABEL_0, LABEL_07)
    "S1A": (("S1ab", 0), list(range(100, 107)), 493.0, 492.0, 116.5),
    "S1B": (("S1ab", 0), list(range(107, 114)), 987.0, 986.0, 610.5),
    "S1C": (("S1cd", 1), list(range(114, 121)), 430.5, 429.5, 54.0),
    "S1D": (("S1cd", 1), list(range(121, 128)), 957.5, 956.5, 580.0),
    "S2A": (("S2ab", 2), list(range(4, 16)), 436.0, 434.0, 87.5),
    "S2B": (("S2ab", 2), list(range(16, 28)), 936.5, 935.0, 589.0),
}
IMAGES = {   # name: (pdf page index, image index on the page, figure title)
    "S1ab": (0, 0, "Supplementary Fig. S1A-B (6 h, 24 h capsanthin)"),
    "S1cd": (0, 1, "Supplementary Fig. S1C-D (48 h, 72 h capsanthin)"),
    "S2ab": (1, 0, "Supplementary Fig. S2A-B (6 h glutamate, controls)"),
}


def load_image(page, k):
    doc = pymupdf.open(PDF)
    xref = doc[page].get_images(full=True)[k][0]
    pix = pymupdf.Pixmap(doc, xref)
    if pix.n != 3:
        pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, 3)


def runs(mask, minlen=1):
    out, s = [], None
    for i, v in enumerate(list(mask) + [False]):
        if v and s is None:
            s = i
        if not v and s is not None:
            if i - s >= minlen:
                out.append((s, i - 1))
            s = None
    return out


def measure(gray, axis0, label0, label07):
    """Bars (x centre, width) and the published error-bar caps, in pixels."""
    y07 = label07 + (axis0 - label0)
    to_val = lambda y: 0.7 * (axis0 - y) / (axis0 - y07)      # noqa: E731
    to_px = lambda v: axis0 - v / 0.7 * (axis0 - y07)         # noqa: E731
    row = int(axis0) - 8
    bars = runs((gray[row] > 130) & (gray[row] < 200), 8)
    found = []
    for s, e in bars:
        c, w = (s + e) // 2, e - s + 1
        # bar top: where the bar's dark left outline ends
        lc = s - 3 + int(np.argmin(gray[row, s - 3:s]))
        y = row
        while gray[y, lc] < 120:
            y -= 1
        top = y + 1
        # error bar: the continuous dark vertical stroke near the bar's centre (the darkest
        # column within 3 pixels of it, just above and just below the bar's top outline).
        # Asterisks sit above it, separated by white, so they are not part of the stroke.
        cand = range(c - 3, c + 4)
        c = min(cand, key=lambda x: gray[top - 4:top, x].min() + gray[top + 4:top + 8, x].min())
        y = top
        while gray[y - 1, c] < 130:
            y -= 1
        upper = y
        y = top + 4      # below the bar's top outline
        lower = None
        if gray[y, c] < 110:
            while gray[y + 1, c] < 130:
                y += 1
            lower = y
        found.append(dict(x=(s + e) / 2, w=w, top=top, upper=upper, lower=lower))
    return found, to_val, to_px


def main():
    data = {int(r["sheet_row"]): r for r in csv.DictReader(open(HERE / "viability_od.csv", newline=""))}
    reproduced = {r["cell"] for r in csv.DictReader(open(HERE / "compare.csv", newline=""))
                  if abs(float(r["published"]) - float(r["generated"])) <= 1e-15}
    (HERE / "overlays").mkdir(exist_ok=True)
    comparison = []
    for name, (page, k, title) in IMAGES.items():
        img = load_image(page, k)
        gray = img.mean(axis=2)
        h, w = gray.shape
        fig, axes = plt.subplots(1, 2, figsize=(2 * w / 100, h / 100 + 0.9), dpi=100)
        for ax in axes:
            ax.imshow(img)
            ax.set_xlim(0, w)
            ax.set_ylim(h, 0)
            ax.axis("off")
        n_mean = n_sd = n_bars = 0
        for panel, ((img_name, _), plotted, axis0, label0, label07) in PANELS.items():
            if img_name != name:
                continue
            bars, to_val, to_px = measure(gray, axis0, label0, label07)
            assert len(bars) == len(plotted), (panel, len(bars))
            ax = axes[1]
            for bar, r in zip(bars, plotted):
                v = np.array([float(data[r][c]) for c in COLS])
                mean, sd = v.mean(), v.std(ddof=1)
                # published bar and error bar. Both ends of the stroke are the outer edges
                # of the caps, so their midpoint is the mean and half their distance the SD.
                # If the lower half is hidden inside the bar (small SD), the bar top is the mean.
                if bar["lower"] is not None:
                    fig_mean = (to_val(bar["upper"]) + to_val(bar["lower"])) / 2
                    fig_sd = (to_val(bar["upper"]) - to_val(bar["lower"])) / 2
                else:
                    fig_mean = to_val(bar["top"])
                    fig_sd = to_val(bar["upper"]) - fig_mean
                n_rep = sum(f"{c}{r}" in reproduced for c in COLS)
                comparison.append(dict(panel=panel, bar=data[r]["Treatments"].split("-")[0], sheet_row=r,
                                       file_mean=f"{mean:.4f}", file_sd=f"{sd:.4f}",
                                       figure_mean=f"{fig_mean:.4f}", figure_sd=f"{fig_sd:.4f}",
                                       mean_diff=f"{fig_mean - mean:+.4f}", sd_diff=f"{fig_sd - sd:+.4f}",
                                       tolerance=TOL, reproduced_cells=f"{n_rep} of 15"))
                n_bars += 1
                n_mean += abs(fig_mean - mean) <= TOL
                n_sd += abs(fig_sd - sd) <= TOL
                x = bar["x"]
                half = bar["w"] * 0.35
                # each OD value as a short dash right of the bar: red = reproduced, blue = not
                for c, val in zip(COLS, v):
                    colour = "red" if f"{c}{r}" in reproduced else "blue"
                    ax.plot([x + bar["w"] * 0.6, x + bar["w"] * 0.95], [to_px(val)] * 2, color=colour, lw=0.6)
                # recomputed mean +/- SD of the row
                ax.plot([x, x], [to_px(mean - sd), to_px(mean + sd)], color="darkorange", lw=0.9)
                for yv in (mean - sd, mean + sd):
                    ax.plot([x - half, x + half], [to_px(yv)] * 2, color="darkorange", lw=0.9)
                ax.plot(x, to_px(mean), marker="D", mfc="none", mec="darkorange", ms=3.5, mew=0.9)
        axes[0].set_title(f"{title}: as published", fontsize=11)
        axes[1].set_title(f"with the file's values: {n_mean} of {n_bars} bar means and {n_sd} of {n_bars} "
                          f"SDs within ±{TOL} OD", fontsize=11)
        handles = [plt.Line2D([], [], color="red", lw=1, label="OD value in the file, reproduced by RandomState(42)"),
                   plt.Line2D([], [], color="blue", lw=1, label="OD value in the file, not reproduced"),
                   plt.Line2D([], [], color="darkorange", marker="D", mfc="none", lw=1.6,
                              label="mean ± SD of the file's row (n = 15)")]
        fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9, frameon=False)
        fig.subplots_adjust(left=0.01, right=0.99, top=0.95, bottom=0.05, wspace=0.02)
        fig.savefig(HERE / "overlays" / f"figure_{name}_overlay.png", dpi=160)
        plt.close(fig)
        print(f"figure_{name}_overlay.png: {n_mean} of {n_bars} means, {n_sd} of {n_bars} SDs within ±{TOL} OD")
    with open(HERE / "figure_comparison.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(comparison[0]))
        wr.writeheader()
        wr.writerows(comparison)


if __name__ == "__main__":
    main()
