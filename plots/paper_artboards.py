from math import ceil
from textwrap import fill
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from style import NATURE_COLORS, PLOT_DPI as DPI, set_plot_style
from paper_tables import LONG

EXPORT_NAMES = None
manifest = []
WIDTH_MM = 80
HEIGHT_MM = 60
MM_PER_INCH = 25.4
VALUE_OFFSET_MM = 3.5
BLUE, ORANGE, GREEN, SKY, PINK, RED, BLACK = (NATURE_COLORS[k] for k in
    ("blue", "orange", "bluish_green", "sky_blue", "reddish_purple", "vermillion", "black"))
GRAY, NEUTRAL, LIGHT = "#43494d", "#647982", "#dce1e4"
MEASURES = [r"Pearson $r$", r"Spearman $\rho$"]
READ_KEYS = ["direct", "outputs", "embeddings"]
# Fig. 1 rows follow the columns of Fig. 2's legend, top to bottom in each pair.
BACKGROUNDS_WITH_ASSAY = {
    "N025": ("N padding", BLUE),
    "N0": ("Zero padding", SKY),
    "assay": ("Assay context", GREEN),
    "Genomic": ("Genomic context", RED),
    "Random ACGT": ("Random ACGT padding", PINK),
    "Random genomic": ("Random genomic padding", ORANGE),
}
BACKGROUNDS = {key: entry for key, entry in BACKGROUNDS_WITH_ASSAY.items() if key != "assay"}
N_PADDING, N_COLOR = BACKGROUNDS["N025"]
GENOMIC_CONTEXT, GENOMIC_COLOR = BACKGROUNDS["Genomic"]
# Distinguish lengths within a strategy when both lengths appear together.
N_1MB_COLOR, GENOMIC_1MB_COLOR = "#4F93B9", "#8C3800"
ASSAY_CONTEXT, ASSAY_COLOR = BACKGROUNDS_WITH_ASSAY["assay"]
ASSAY_LENGTHS = {"agarwal": (2048, 4096, 8192), "gosai": (2048, 4096)}

def configure(dest, names=None):
    global DEST, EXPORT_NAMES
    DEST, EXPORT_NAMES = dest, names
    DEST.mkdir(exist_ok=True, parents=True)
    manifest.clear()
    set_plot_style()
    matplotlib.rcParams["lines.markersize"] = 3


def sheet(height_mm=HEIGHT_MM, *, width_mm=WIDTH_MM):
    return plt.figure(figsize=(width_mm / MM_PER_INCH, height_mm / MM_PER_INCH), layout="compressed")


def chart(description, square=False):
    a = sheet(WIDTH_MM if square else HEIGHT_MM).subplots()
    if square:
        a.set_box_aspect(1)
    a.set_label(description)
    return a


def rows(description, labels, limits, xlabel, split=None, zero=False):
    n = len(labels)
    # Allow 6 mm per data row, rounding up to a 20 mm step.
    height_mm = max(HEIGHT_MM, 20 * ceil(6 * n / 20))
    a = sheet(height_mm).subplots()
    a.set(label=description, xlim=limits, xlabel=fill(xlabel, 30), ylim=(n-.5, -.5))
    a.set_yticks(range(n), labels)
    a.grid(False, axis="y")
    if split is not None:
        a.axhline(split-.5, color=LIGHT)
    if zero:
        a.axvline(0, color=NEUTRAL)
    return a


def dot(a, x, y, color, k=0, lo=None, hi=None, *, length=False):
    if lo is not None:
        a.hlines(y, lo, hi, color=color)
    a.plot(x, y, marker="s" if length and k else "o", ls="none", color=color,
           mfc="white" if k else color, zorder=4)


def value_label(a, y, value):
    """Anchor the digits after the sign so kerning never shifts the decimal point."""
    pos = dict(xy=(1, y), xycoords=a.get_yaxis_transform(), va="center",
               xytext=(VALUE_OFFSET_MM * 72 / MM_PER_INCH, 0), textcoords="offset points")
    if value < 0:
        a.annotate("−", ha="right", **pos)
    a.annotate(f"{abs(value):.3f}", ha="left", **pos)


def curve_labels(a, label, metric, height_mm):
    """Align the axes and two-line labels across different tick precisions."""
    width = WIDTH_MM - 21 - 2
    a.figure.set_layout_engine("none")
    a.set_position([21 / WIDTH_MM, 11.5 / height_mm, width / WIDTH_MM, (height_mm - 14.5) / height_mm])
    a.set_ylabel(f"{label}\n{metric}")
    a.yaxis.set_label_coords(-12.5 / width, .5)


def length_axis(a, max_bp=LONG):
    if max_bp == 4096:
        a.set_xticks([11, 12], ["2 kb", "4 kb"])
        a.set(xlim=(10.8, 12.2), xlabel="Input length")
        return
    a.set_xticks([11, 14, 17, 20], ["2 kb", "16 kb", "131 kb", "1 Mb"])
    a.grid(True, axis="x", linestyle="--")
    a.set(xlim=(10.68, 20.42), xlabel="Input length")


def export(f, key, title, kind="panel"):
    if EXPORT_NAMES is not None:
        if key not in EXPORT_NAMES:
            plt.close(f)
            return
        key = EXPORT_NAMES[key]
    for folder, ext in [("figures", ".pdf"), ("previews", ".png")]:
        out = DEST / folder / (key + ext)
        out.parent.mkdir(parents=True, exist_ok=True)
        f.savefig(out, metadata={"Title": title})
    width_mm = round(f.get_figwidth() * MM_PER_INCH)
    height_mm = round(f.get_figheight() * MM_PER_INCH, 2)
    manifest.append((key, kind, title.replace("\n", " "), width_mm, height_mm, DPI))
    plt.close(f)


def save(a, key):
    # Keep full descriptions in the file metadata and gallery, independent of visible headings.
    export(a.figure, key, a.get_label())


def legend_handles(entries):
    return [Line2D([], [], color=c, marker=marker, mfc=fill, ls=ls, label=label)
            for label, c, marker, fill, ls in entries]


def legend(key, entries, ncols=1, *, title=None, width_mm=WIDTH_MM):
    lines = ceil(len(entries) / ncols) + (len(title.splitlines()) if title else 0)
    f = sheet(5 * (lines + 1), width_mm=width_mm)
    f.legend(handles=legend_handles(entries), loc="center", ncols=ncols, title=title)
    export(f, key, " / ".join(e[0] for e in entries), "legend")


def metric_entries(color=GRAY):
    return [(MEASURES[0], color, "o", color, "none"),
            (MEASURES[1], color, "o", "white", "none")]


def agarwal_overview_legend():
    entries = [(label, color, "o", color, "-") for label, color in BACKGROUNDS_WITH_ASSAY.values()]
    legend("Fig2/key_overview_agarwal", entries, ncols=3, width_mm=135)


def note(a, x, y, text, color=BLACK, align="left", bold=False):
    a.text(x, y, text, ha=align, va="center", color=color,
           weight="bold" if bold else "normal")


def plot_backgrounds(a, data, column):
    for (bg, agg), line in data.groupby(["background", "aggregation"]):
        line = line.sort_values("M_bp")
        lengths = ASSAY_LENGTHS[line.library.iat[0]] if bg == "assay" else 2**np.arange(11, 21)
        np.testing.assert_array_equal(line.M_bp, lengths)
        color = BACKGROUNDS_WITH_ASSAY[bg][1]
        x, y = np.log2(line.M_bp.to_numpy()), line[column].to_numpy()
        if agg == "mean_correlation":
            a.fill_between(x, y-line.sd.to_numpy(), y+line.sd.to_numpy(),
                           color=color, alpha=.18)
        ensemble = agg == "mean_prediction"
        a.plot(x, y, "o--" if ensemble else "o-", color=color, mfc="white" if ensemble else color,
               zorder={"assay": 6, "N025": 5}.get(bg, 4))
