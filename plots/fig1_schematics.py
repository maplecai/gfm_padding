"""Figure 1. Gray marks the target sequence, orange the genomic context and green the assay context."""
import math
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import (
    Circle,
    Ellipse,
    FancyBboxPatch,
    PathPatch,
    Polygon,
    Rectangle,
)
from matplotlib.path import Path as Curve
from matplotlib.transforms import Affine2D
import numpy as np

import fig1a_schematics as fig1a

MM_PER_INCH = 25.4

# The 180 mm layout reserves 5 mm per panel label and a 10 mm gap between A and B.
W_A, H_A = 70.0, 80.0
W_B, H_B = 90.0, 80.0
W_C, H_C = 175.0, 60.0

INK = "#1F2328"
MUTED = "#5A6672"
SUBTITLE_COLOR = "#3A4652"
RAIL_COLOR = "#8C98A4"
BLUE, TEAL = "#3889BE", "#409F8A"

SEQ_FILL, SEQ_EDGE = "#C1CBD4", "#3E4A56"
PROM_FILL_NEW, PROM_EDGE_NEW = "#F4E8D8", "#9B7B5C"
PLASMID_RING_GREEN = "#4EAE93"

# Same six strategy colors as in paper_artboards.py
C_N_EDGE, C_N_FILL = "#0072B2", "#C2DDF0"
C_0_EDGE, C_0_FILL = "#56B4E9", "#E7F5FD"
C_ASSAY_EDGE, C_ASSAY_FILL = "#009E73", "#B6E3D5"
C_GEN_EDGE, C_GEN_FILL = "#D55E00", "#F3C7AA"
C_RAND_EDGE, C_RAND_FILL = "#CC79A7", "#EED2E2"
C_RGEN_EDGE, C_RGEN_FILL = "#E69F00", "#FCE3AF"


# =============================================================================
# SHARED DRAWING PRIMITIVES (mm coordinates, origin top-left)
# =============================================================================
def _text(ax, x, y, s, align="center", size=6.5, color=INK, **kwargs):
    ax.text(x, y, s, fontsize=size, ha=align, va="center", linespacing=1.12,
            color=color, clip_on=False, **kwargs)


def _line(ax, x, y, c=INK, lw=0.44, **kw):
    ax.plot(x, y, c=c, lw=lw, solid_capstyle="round", solid_joinstyle="round", **kw)


def _arrow(ax, x, y, X, Y, c=INK, lw=0.51, head_l=1.16, head_w=0.49, zorder=4):
    end = np.array([X, Y], dtype=float)
    v = end - np.array([x, y], dtype=float)
    norm = np.linalg.norm(v)
    if norm < 1e-6:
        return
    v = v / norm
    perp = np.array([-v[1], v[0]])
    tip = end - head_l * v
    _line(ax, [x, tip[0]], [y, tip[1]], c=c, lw=lw, zorder=zorder)
    ax.add_patch(Polygon([tip - head_w * perp, end, tip + head_w * perp],
                         ec="none", fc=c, zorder=zorder + 0.1))


def _pill(ax, x, y, w, h, fill, edge, r, lw=0.48, zorder=3, **kw):
    r_eff = min(r, w * 0.48, h * 0.48)
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r_eff}",
                                facecolor=fill, edgecolor=edge, lw=lw, zorder=zorder, **kw))


def _bracket(ax, x0, x1, y, dy, c=INK, lw=0.44):
    _line(ax, [x0, x0, x1, x1], [y + dy, y, y, y + dy], c=c, lw=lw)


def _vbracket(ax, x, y0, y1, dx, c=RAIL_COLOR, lw=0.45):
    _line(ax, [x + dx, x, x, x + dx], [y0, y0, y1, y1], c=c, lw=lw)


def _brace(ax, x, mid, h):
    for d in (-1, 1):
        shape = [
            (x, mid + d * h), (x + 1.50, mid + d * h),
            (x + 1.50, mid + d * (h - 0.90)), (x + 1.50, mid + d * (h - 1.80)),
            (x + 1.50, mid + d * 1.80), (x + 1.50, mid + d * 0.90),
            (x + 1.50, mid), (x + 3.00, mid),
        ]
        ax.add_patch(PathPatch(Curve(shape, [1, 4, 4, 4, 2, 4, 4, 4]),
                               fc="none", ec=INK, lw=0.49))


def _snowflake(ax, cx, cy, radius=1.24, color="#6B6496", lw=0.43):
    for deg in (0, 60, 120):
        rad = math.radians(deg)
        dx, dy = radius * math.cos(rad), radius * math.sin(rad)
        _line(ax, [cx - dx, cx + dx], [cy - dy, cy + dy], c=color, lw=lw, zorder=5)
    for deg in range(0, 360, 60):
        rad = math.radians(deg)
        bx = cx + radius * 0.60 * math.cos(rad)
        by = cy + radius * 0.60 * math.sin(rad)
        for sign in (-1, 1):
            a2 = rad + sign * math.radians(48)
            _line(ax, [bx, bx + radius * 0.34 * math.cos(a2)],
                  [by, by + radius * 0.34 * math.sin(a2)],
                  c=color, lw=lw * 0.85, zorder=5)


# =============================================================================
# PANEL A: ENDOGENOUS GENOMIC REGULATION AND REPORTER ASSAY (70 x 80 mm)
# =============================================================================
def draw_fig1a_panel():
    """Draw the genomic locus and reporter assay in Fig. 1A."""
    fig = plt.figure(figsize=(W_A / MM_PER_INCH, H_A / MM_PER_INCH))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, 700.0)
    ax.set_ylim(0.0, 800.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_label("Endogenous genomic regulation and reporter assay")

    saved = (fig1a.ENH_FILL, fig1a.ENH_EDGE, fig1a.PROM_FILL, fig1a.PROM_EDGE, fig1a.RING_COLOR)
    try:
        fig1a.ENH_FILL, fig1a.ENH_EDGE = SEQ_FILL, SEQ_EDGE
        fig1a.PROM_FILL, fig1a.PROM_EDGE = PROM_FILL_NEW, PROM_EDGE_NEW
        fig1a.RING_COLOR = PLASMID_RING_GREEN

        s = 0.89  # Scale the original 7.4 pt text to 6.59 pt.

        ax.text(16.0, 774.0, "Endogenous genome", ha="left", va="top",
                fontsize=6.6, color=SUBTITLE_COLOR, zorder=10)
        ax.text(16.0, 356.0, "Reporter assay", ha="left", va="top",
                fontsize=6.6, color=SUBTITLE_COLOR, zorder=10)

        # Top native y in [134, 470] (h=336 -> 299.0 at s=0.89): place top at y=724 -> spans [425, 724]
        # Bottom native y in [179, 435] (h=256 -> 227.8 at s=0.89): place bottom at y=72 -> spans [72, 300]
        tx_top = 350.0 - 410.0 * s
        ty_top = 724.0 - 470.0 * s
        tx_bot = 350.0 - 404.0 * s
        ty_bot = 72.0 - 179.0 * s

        fig1a.draw_genomic_locus_into(ax, scale=s, tx=tx_top, ty=ty_top)
        fig1a.draw_reporter_assay_into(ax, scale=s, tx=tx_bot, ty=ty_bot)
    finally:
        (fig1a.ENH_FILL, fig1a.ENH_EDGE, fig1a.PROM_FILL, fig1a.PROM_EDGE, fig1a.RING_COLOR) = saved

    return ax


# =============================================================================
# PANEL B: TWO-STAGE S2F PREDICTION FRAMEWORK (90 x 80 mm)
# =============================================================================
LEFT_B, RIGHT_B = 10.5, 86.5      # 76.0 mm sequence & tracks span
CX_B = 0.5 * (LEFT_B + RIGHT_B)   # 48.5 mm vertical spine
A_B, B_B = CX_B - 9.0, CX_B + 9.0  # 18.0 mm central window


def _density(x, peaks, phase):
    y = np.full_like(x, 0.048)
    for mu, w, h in peaks:
        y += h * np.exp(-0.5 * ((x - mu) / w) ** 2)
    noise = 0.07 * np.sin(3.2 * x + phase) + 0.05 * np.cos(5.4 * x) + 0.035 * np.sin(8.3 * x + phase)
    return (y * (1 + noise) + 0.015 * (1 + np.sin(4.5 * x + phase))).clip(0)


def _shift_peaks(peaks):
    out = []
    for mu, w, h in peaks:
        t = (mu - 6.0) / 68.0
        out.append((LEFT_B + t * (RIGHT_B - LEFT_B), w * (RIGHT_B - LEFT_B) / 68.0, h))
    return out


P1 = _shift_peaks([
    (7.9, .45, .07), (10, .7, .13), (12.5, .72, .08), (14.3, .46, .19), (16.2, .70, .54),
    (17.8, .48, .33), (19.9, .67, .09), (21.6, .42, .13), (25, .7, .09), (26.9, .5, .2),
    (29, .93, .12), (31.4, .48, .09), (33, .53, .24), (34.6, .46, .44), (36.3, .6, .31),
    (37.9, .58, .81), (39.25, .38, .61), (40.1, .4, .5), (41.5, .63, 1.04), (42.85, .39, .31),
    (44.4, .72, .49), (46.75, .6, .19), (48.8, .35, .10), (51, .5, .16), (53.5, .61, .10),
    (57.5, .46, .08), (60.3, .52, .10), (61.8, .68, .22), (62.95, .4, .39), (64.7, .6, .16),
    (67.1, .59, .08), (69.5, .8, .11), (72.2, .55, .05),
])
P2 = _shift_peaks([
    (9.3, 1.1, .18), (12, .8, .1), (15.3, .7, .25), (18.6, 1.26, .44), (22, .7, .18),
    (25.8, .36, .14), (27.9, 1.28, .12), (31, .7, .21), (34, 1.2, .19), (36.4, .7, .49),
    (38.1, .45, .42), (40, 1.1, .61), (41.9, .45, .21), (43, .5, .28), (44.3, .74, .18),
    (47, .7, .09), (50.8, .7, .18), (53.1, .74, .3), (56, .6, .1), (60.9, .9, .28),
    (62.1, .66, .44), (65.7, .83, .10), (68.2, .58, .2), (71, .52, .13),
])


def draw_fig1b_panel():
    """Return the 90 x 80 mm axes for Fig. 1B."""
    fig = plt.figure(figsize=(W_B / MM_PER_INCH, H_B / MM_PER_INCH))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], xlim=(0.0, W_B), ylim=(H_B, 0.0))
    ax.set_axis_off()
    ax.set_aspect("equal")
    ax.set_label("Predicting regulatory activity with a pretrained S2F model")

    def track(peaks, y, height, color, phase=0, mini=None, mini_w=8.8):
        start, end = (LEFT_B, RIGHT_B) if mini is None else (A_B, B_B)
        segs = [(LEFT_B, A_B), (A_B, B_B), (B_B, RIGHT_B)] if mini is None else [(A_B, B_B)]
        for a, b in segs:
            x = np.linspace(a, b, round((b - a) * 12) + 1)
            z = y - height * _density(x, peaks, phase)
            if mini is not None:
                x = mini + (x - start) * mini_w / (end - start)
            edge = color if a == A_B else "#B5C1CB"
            fill = color if a == A_B else "#D6DEE4"
            ax.add_patch(Polygon(np.c_[np.r_[x[0], x, x[-1]], np.r_[y, z, y]],
                                 fc=fill, ec="none"))
            _line(ax, x, z, c=edge, lw=0.29)

    def matrix(x, y, n, m, dx, dy, selected, offset=0):
        for i in range(n):
            for j in range(m):
                k = i + offset
                col = (k * 7 + j * 3 + k * j * 3 + (k + j) ** 2 // 2) % 5
                tones = (
                    ("#EAE6F8", "#D3CCEF", "#B7ACDA", "#9489C4", "#7667A7")
                    if selected(i)
                    else ("#F0F3F5", "#E9EDF0", "#DFE5EA", "#D1DAE1", "#C6D0D8")
                )
                ax.add_patch(Rectangle((x + i * dx, y + j * dy), dx - 0.055, dy - 0.055,
                                       ec="none", fc=tones[col]))

    _vbracket(ax, 7.8, 2.2, 20.0, 1.05)
    _text(ax, 3.9, 11.1, "Input\nconstruction", size=5.9, color=MUTED, rotation=90)
    _vbracket(ax, 7.8, 32.6, 77.2, 1.05)
    _text(ax, 3.9, 54.9, "Output readout", size=6.0, color=MUTED, rotation=90)

    # Stage 1: Two-step Input construction
    _text(ax, CX_B, 3.0, "Sequence of interest", size=6.55)
    _pill(ax, CX_B - 5.0, 4.8, 10.0, 2.45, SEQ_FILL, SEQ_EDGE, 1.22, lw=0.52)

    _arrow(ax, CX_B, 7.9, CX_B, 11.9, lw=0.50)
    _text(ax, CX_B - 2.5, 9.9, "Padding strategy", size=6.45, align="right")

    strand_y = 13.9
    _pill(ax, LEFT_B, strand_y - 0.85, RIGHT_B - LEFT_B, 1.70,
          "#FFFFFF", "#7D8994", 0.85, lw=0.50, ls=(0, (2.3, 1.5)), zorder=2.5)
    _pill(ax, CX_B - 5.4, strand_y - 1.48, 10.8, 2.96, "white", "none", 1.35, lw=0, zorder=2.8)
    _pill(ax, CX_B - 5.0, strand_y - 1.22, 10.0, 2.45, SEQ_FILL, SEQ_EDGE, 1.22, lw=0.52, zorder=3.5)

    _text(ax, 70.5, 9.9, "Flanking sequence", size=6.45)
    _line(ax, [69.5, 66.8], [11.2, 12.95])

    _bracket(ax, LEFT_B, RIGHT_B, 16.6, -0.95)
    _text(ax, CX_B, 19.0, "Input length", size=6.55)

    # Frozen pretrained model (51.5 mm wide inside 76 mm span)
    _arrow(ax, CX_B, 20.6, CX_B, 23.3)
    mod_w = 51.5
    _pill(ax, CX_B - mod_w / 2, 24.0, mod_w, 4.65, "#EAE8F7", "#948DBB", 1.20, lw=0.50)
    _snowflake(ax, CX_B - 13.2, 26.32, radius=1.22, color="#6B6496", lw=0.43)
    _text(ax, CX_B + 1.5, 26.32, "AlphaGenome (frozen)", size=6.55, zorder=5)
    _arrow(ax, CX_B, 29.3, CX_B, 32.0)

    # Stage 2: Spatially resolved outputs + central window
    ax.add_patch(Rectangle((A_B, 32.8), B_B - A_B, 13.0, fc="#E6F2FB", ec="none", zorder=0))

    track(P1, 38.15, 4.45, BLUE)
    track(P2, 41.60, 3.65, TEAL, 1)

    n_cols = 72
    col_w = (RIGHT_B - LEFT_B) / n_cols
    matrix(LEFT_B, 42.4, n_cols, 3, col_w, 0.94, lambda i: A_B <= LEFT_B + (i + 0.5) * col_w < B_B)

    for x in (A_B, B_B):
        _line(ax, [x, x], [32.82, 45.80], c="#3B5263", lw=0.43, ls=(0, (2.2, 2.25)))
    _bracket(ax, A_B, B_B, 47.3, -0.95)
    _text(ax, CX_B, 49.7, "Readout region", size=6.55)
    _arrow(ax, CX_B, 51.5, CX_B, 54.4, lw=0.51)

    # Readout strategy centered on main vertical spine CX_B
    f_x0, f_x1 = LEFT_B, 66.5
    _text(ax, CX_B, 56.8, "Readout strategy", size=6.5)
    _bracket(ax, f_x0, f_x1, 58.8, 0.85, c=RAIL_COLOR, lw=0.43)

    y_direct = 62.5
    y_out_ds = 68.7
    y_func = 0.5 * (y_direct + y_out_ds)  # 65.6 mm
    y_emb = 75.3

    mini_x = LEFT_B + 0.2
    mini_w = 8.8
    src_x = 20.8
    fork_x0 = 38.8
    fork_x1 = 42.9
    meth_x = 44.0

    track(P1, y_func - 0.30, 1.95, BLUE, mini=mini_x, mini_w=mini_w)
    track(P2, y_func + 1.98, 2.22, TEAL, 1, mini=mini_x, mini_w=mini_w)
    _text(ax, src_x, y_func, "Functional tracks", align="left", size=6.35)

    _arrow(ax, fork_x0, y_func - 0.46, fork_x1, y_direct, lw=0.49)
    _arrow(ax, fork_x0, y_func + 0.46, fork_x1, y_out_ds, lw=0.49)
    _text(ax, meth_x, y_direct, "Direct output", align="left", size=6.35)
    _text(ax, meth_x, y_out_ds, "Output regression", align="left", size=6.35)

    n_mini = 18
    matrix(mini_x, y_emb - 1.62, n_mini, 3, mini_w / n_mini, 1.08,
           lambda i: True, offset=round((A_B - LEFT_B) / col_w))
    _text(ax, src_x, y_emb, "Embedding", align="left", size=6.35)
    _arrow(ax, fork_x0, y_emb, fork_x1, y_emb, lw=0.49)
    _text(ax, meth_x, y_emb, "Embedding regression", align="left", size=6.35)

    mid_y = 0.5 * (y_direct + y_emb)  # 68.9 mm
    _brace(ax, 68.5, mid_y, 7.5)
    _arrow(ax, 72.1, mid_y, 74.6, mid_y, lw=0.51)
    _text(ax, 81.6, mid_y, "Predicted\nactivity", size=6.45)

    return ax


# =============================================================================
# PANEL C: SIX PADDING STRATEGIES IN EXACT FIG. 2 LEGEND 2x3 ORDER (175 x 60 mm)
# =============================================================================
def _draw_onehot_icon(ax, cx, cy, *, val_str, fill, edge, txt_color):
    bases = ["A", "C", "G", "T"]
    cw, ch = 5.6, 2.40
    total_h = 4 * ch
    x0 = cx - 0.5
    y0 = cy - total_h / 2

    _text(ax, x0 - 3.3, cy, "N =", size=5.5, color=INK, fontweight="bold", align="right", zorder=6)
    for i, b in enumerate(bases):
        ry = y0 + i * ch
        _text(ax, x0 - 0.85, ry + ch / 2, b, size=4.6, color=MUTED, align="right", zorder=6)
        ax.add_patch(Rectangle((x0, ry), cw, ch, fc=fill, ec=edge, lw=0.45, zorder=4))
        _text(ax, x0 + cw / 2, ry + ch / 2 + 0.04, val_str, size=4.8,
              color=txt_color, fontweight="bold", zorder=6)


def _draw_mini_plasmid(ax, cx, cy):
    r = 4.8
    cy_ring = cy + 0.5
    ax.add_patch(Circle((cx, cy_ring), r, fc="none", ec=PLASMID_RING_GREEN, lw=0.90, zorder=3))

    def arc_seg(deg0, deg1, fill, edge):
        th = np.radians(np.linspace(deg0, deg1, 28))
        r_in, r_out = r - 0.84, r + 0.84
        xo, yo = cx + r_out * np.cos(th), cy_ring - r_out * np.sin(th)
        xi, yi = cx + r_in * np.cos(th[::-1]), cy_ring - r_in * np.sin(th[::-1])
        ax.add_patch(Polygon(np.c_[np.r_[xo, xi], np.r_[yo, yi]], closed=True,
                             fc=fill, ec=edge, lw=0.44, joinstyle="round", zorder=5))

    arc_seg(104, 144, SEQ_FILL, SEQ_EDGE)
    arc_seg(14, 78, C_ASSAY_FILL, C_ASSAY_EDGE)

    py0 = cy_ring - r
    py1 = py0 - 1.65
    _line(ax, [cx, cx, cx + 1.35], [py0, py1, py1], c=INK, lw=0.50, zorder=6)
    ax.add_patch(Polygon([(cx + 1.85, py1), (cx + 1.0, py1 - 0.52), (cx + 1.0, py1 + 0.52)],
                         fc=INK, ec="none", zorder=6.5))


def _draw_mini_genomic_locus(ax, cx, cy):
    y_top, y_bot = cy - 2.05, cy + 2.05
    ymid = cy
    r_loop = 2.05
    x_loop = cx - 4.0
    enh_x = cx - 1.5
    k = 0.55228475

    verts = [
        (cx + 2.0, y_top),
        (x_loop, y_top),
        (x_loop - r_loop * k, y_top), (x_loop - r_loop, ymid - r_loop * k), (x_loop - r_loop, ymid),
        (x_loop - r_loop, ymid + r_loop * k), (x_loop - r_loop * k, y_bot), (x_loop, y_bot),
        (cx + 6.4, y_bot),
    ]
    codes = [Curve.MOVETO, Curve.LINETO,
             Curve.CURVE4, Curve.CURVE4, Curve.CURVE4,
             Curve.CURVE4, Curve.CURVE4, Curve.CURVE4,
             Curve.LINETO]
    path = Curve(verts, codes)
    ax.add_patch(PathPatch(path, fc="none", ec="#A85932", lw=1.10, capstyle="round", zorder=3))
    ax.add_patch(PathPatch(path, fc="none", ec="#DF9068", lw=0.58, capstyle="round", zorder=3.1))

    xs_r = np.linspace(cx + 1.9, cx + 6.3, 30)
    ys_r = y_top - 0.15 * np.sin(2.0 * np.pi * (xs_r - (cx + 1.9)) / 2.6)
    _line(ax, xs_r, ys_r, c="#A85932", lw=1.05, zorder=3)
    _line(ax, xs_r, ys_r, c="#DF9068", lw=0.54, zorder=3.1)

    for dx, dy, rx, ry, fc, ec in [
        (-0.75, 0.0, 0.62, 1.25, "#FBC6B4", "#CB785C"),
        (0.75, 0.0, 0.62, 1.25, "#FFDBA4", "#D1A054"),
        (0.0, 0.30, 0.65, 1.00, "#DAD7EF", "#8F84B8"),
    ]:
        ax.add_patch(Ellipse((enh_x + dx, ymid + dy), 2 * rx, 2 * ry,
                             fc=fc, ec=ec, lw=0.35, zorder=4))

    _pill(ax, enh_x - 1.45, y_top - 0.55, 2.9, 1.1, SEQ_FILL, SEQ_EDGE, 0.52, lw=0.44, zorder=5)
    _pill(ax, enh_x - 1.45, y_bot - 0.55, 2.9, 1.1, PROM_FILL_NEW, PROM_EDGE_NEW, 0.52, lw=0.40, zorder=5)

    for nx in (cx + 3.0, cx + 5.1):
        tr = Affine2D().rotate_deg(15.0).translate(nx, y_top - 0.25) + ax.transData
        _pill(ax, -0.78, -0.92, 1.56, 1.84, "#CCE2F5", "#5E88AF", 0.45, lw=0.36, transform=tr, zorder=5)
        _line(ax, [-0.15, 0.22], [-0.85, 0.85], c="#A85932", lw=0.65, transform=tr, zorder=5.4)
        _line(ax, [-0.15, 0.22], [-0.85, 0.85], c="#DF9068", lw=0.34, transform=tr, zorder=5.5)
        _line(ax, [-0.35, -0.78], [-0.85, -1.55], c="#5E88AF", lw=0.35, transform=tr, zorder=4.8)
        ax.add_patch(Circle((-0.82, -1.62), 0.28, fc="#F49C7C", ec="#B85E40", lw=0.28, transform=tr, zorder=6))

    for px in (cx + 1.8, cx + 4.4):
        ax.add_patch(Ellipse((px, y_bot), 1.95, 1.55, fc="#FBC8B8", ec="#C8775C", lw=0.38, zorder=5))
        t = np.linspace(0.0, 1.0, 40)
        dist = t * 2.55
        v = 0.26 * np.sin(2.0 * np.pi * t)
        ang = math.radians(-38.0)
        xr = px + 0.15 + dist * math.cos(ang) - v * math.sin(ang)
        yr = y_bot - 0.20 + dist * math.sin(ang) + v * math.cos(ang)
        _line(ax, xr, yr, c="#5897CA", lw=0.62, zorder=5.8)


def _draw_mini_slot_machine(ax, cx, cy):
    """Draw the random ACGT padding symbol."""
    w, h = 10.8, 7.0
    x0 = cx - w / 2 - 0.8
    y0 = cy - h / 2 + 0.35

    cap_w, cap_h = 5.8, 1.25
    _pill(ax, x0 + (w - cap_w) / 2, y0 - cap_h + 0.45, cap_w, cap_h,
          C_RAND_FILL, C_RAND_EDGE, 0.62, lw=0.48, zorder=2.6)

    _pill(ax, x0, y0, w, h, C_RAND_FILL, C_RAND_EDGE, 1.05, lw=0.50, zorder=3)

    # Display one nucleotide per reel.
    rw, rh = 2.72, 4.80
    gap = 0.52
    rx0 = x0 + (w - (3 * rw + 2 * gap)) / 2
    ry0 = y0 + (h - rh) / 2
    reels = [("T", "A", "C"), ("C", "G", "T"), ("A", "T", "G")]
    for i, (top_b, mid_b, bot_b) in enumerate(reels):
        rx = rx0 + i * (rw + gap)
        _pill(ax, rx, ry0, rw, rh, "white", C_RAND_EDGE, 0.40, lw=0.40, zorder=4)
        _text(ax, rx + rw / 2, ry0 + 0.90, top_b, size=3.6, color="#C89EB6", zorder=6)
        _text(ax, rx + rw / 2, ry0 + rh / 2 + 0.04, mid_b, size=5.2, color=INK, fontweight="bold", zorder=6)
        _text(ax, rx + rw / 2, ry0 + rh - 0.86, bot_b, size=3.6, color="#C89EB6", zorder=6)

    mx0 = x0 + w - 0.10
    my = y0 + h * 0.58
    _pill(ax, mx0, my - 0.90, 0.88, 1.80, C_RAND_FILL, C_RAND_EDGE, 0.32, lw=0.45, zorder=4.2)
    arm_pts = [
        (mx0 + 0.80, my),
        (mx0 + 1.95, my),
        (mx0 + 2.25, my - 0.40),
        (mx0 + 2.25, my - 3.45),
    ]
    arm_path = Curve(arm_pts, [Curve.MOVETO, Curve.CURVE4, Curve.CURVE4, Curve.CURVE4])
    ax.add_patch(PathPatch(arm_path, fc="none", ec=C_RAND_EDGE, lw=0.78, capstyle="round", zorder=4.5))
    ax.add_patch(Circle((mx0 + 2.25, my - 3.85), 0.92,
                        fc=C_RAND_EDGE, ec=C_RAND_EDGE, lw=0.30, zorder=5.0))


def _draw_x_chromosome_with_scissors(ax, cx, cy):
    chrom_cx, chrom_cy = cx - 2.3, cy + 0.3
    for deg in (-20.0, 20.0):
        tr = Affine2D().rotate_deg(deg).translate(chrom_cx, chrom_cy) + ax.transData
        p_arm = FancyBboxPatch((-1.05, -6.1), 2.1, 5.4,
                               boxstyle="round,pad=0,rounding_size=1.0",
                               fc=C_RGEN_FILL, ec=C_RGEN_EDGE, lw=0.48, transform=tr, zorder=4)
        q_arm = FancyBboxPatch((-1.05, -0.3), 2.1, 6.4,
                               boxstyle="round,pad=0,rounding_size=1.0",
                               fc=C_RGEN_FILL, ec=C_RGEN_EDGE, lw=0.48, transform=tr, zorder=4)
        ax.add_patch(p_arm)
        ax.add_patch(q_arm)
        for by, bh in [(-4.4, 0.95), (1.3, 1.05), (3.8, 0.95)]:
            ax.add_patch(Rectangle((-0.90, by), 1.80, bh,
                                   fc=C_RGEN_EDGE, ec="none", alpha=0.25, transform=tr, zorder=4.4))

    ax.add_patch(Circle((chrom_cx, chrom_cy - 0.5), 0.85,
                        fc="#FFF4DC", ec=C_RGEN_EDGE, lw=0.45, zorder=5.2))

    arm_deg = -20.0
    tr_cut = Affine2D().rotate_deg(arm_deg).translate(chrom_cx, chrom_cy) + ax.transData
    cut_y_local = 3.2
    ax.add_patch(Rectangle((-1.02, cut_y_local - 0.68), 2.04, 1.36,
                           fc="#D98B00", ec="white", lw=0.35, transform=tr_cut, zorder=5.8))
    _line(ax, [-1.45, 2.25], [cut_y_local, cut_y_local], c="#4A5560", lw=0.42, ls=(0, (1.4, 1.1)),
          transform=tr_cut, zorder=6.5)

    pt_edge = Affine2D().rotate_deg(arm_deg).translate(chrom_cx, chrom_cy).transform((1.05, cut_y_local))
    sc_cx, sc_cy = pt_edge[0] + 2.15, pt_edge[1] - 0.78
    tr_s = Affine2D().rotate_deg(arm_deg).translate(sc_cx, sc_cy) + ax.transData
    col_s = "#4A5560"
    _line(ax, [-2.55, 1.35], [-0.90, 0.70], c=col_s, lw=0.62, transform=tr_s, zorder=8)
    _line(ax, [-2.55, 1.35], [0.90, -0.70], c=col_s, lw=0.62, transform=tr_s, zorder=8)
    ax.add_patch(Circle((2.15, 1.10), 0.88, fc="white", ec=col_s, lw=0.52, transform=tr_s, zorder=8))
    ax.add_patch(Circle((2.15, -1.10), 0.88, fc="white", ec=col_s, lw=0.52, transform=tr_s, zorder=8))
    ax.add_patch(Circle((0.0, 0.0), 0.30, fc=col_s, ec="white", lw=0.22, transform=tr_s, zorder=9))


def _draw_single_padded_bar(ax, x0, x1, y, *, fill, edge, letter=None, letter_color=None, divided=False):
    cx = 0.5 * (x0 + x1)
    cap_w, cap_h = 6.8, 3.25
    cell_h = 2.45
    n_cells = 6

    left_end = cx - cap_w / 2 - 0.35
    right_start = cx + cap_w / 2 + 0.35
    side_w_l = left_end - x0
    side_w_r = x1 - right_start

    if divided:
        lw_cell = side_w_l / n_cells
        rw_cell = side_w_r / n_cells
        for side_x0, cw in ((x0, lw_cell), (right_start, rw_cell)):
            ax.add_patch(Rectangle((side_x0, y - cell_h / 2), n_cells * cw, cell_h,
                                   fc=fill, ec="none", zorder=3))
            for k in range(1, n_cells):
                gx = side_x0 + k * cw
                _line(ax, [gx, gx], [y - cell_h / 2, y + cell_h / 2],
                      c=edge, lw=0.35, alpha=0.75, zorder=4)
            ax.add_patch(Rectangle((side_x0, y - cell_h / 2), n_cells * cw, cell_h,
                                   fc="none", ec=edge, lw=0.48, zorder=4.5))
            if letter is not None:
                for k in range(n_cells):
                    _text(ax, side_x0 + (k + 0.5) * cw, y + 0.04, letter,
                          size=4.8, color=letter_color or edge, zorder=6)
    else:
        _pill(ax, x0, y - cell_h / 2, x1 - x0, cell_h, fill, edge, 0.75, lw=0.48, zorder=3)
        _pill(ax, cx - cap_w / 2 - 0.42, y - cap_h / 2 - 0.28, cap_w + 0.84, cap_h + 0.56,
              "white", "none", 1.15, lw=0, zorder=5.2)

    _pill(ax, cx - cap_w / 2, y - cap_h / 2, cap_w, cap_h,
          SEQ_FILL, SEQ_EDGE, 1.15, lw=0.60, zorder=6)
    _text(ax, cx, y + 0.05, "Seq", size=5.2, color=INK, zorder=7)


def draw_fig1c_panel():
    """Return the 175 x 60 mm axes for Fig. 1C (six padding strategies in Fig. 2 legend order)."""
    fig = plt.figure(figsize=(W_C / MM_PER_INCH, H_C / MM_PER_INCH))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], xlim=(0.0, W_C), ylim=(H_C, 0.0))
    ax.set_axis_off()
    ax.set_aspect("equal")
    ax.set_label("Six padding strategies matching Fig. 2 legend")

    col_x0s = [1.0, 60.5, 120.0]
    col_w = 54.0
    row_y0s = [1.6, 32.0]

    for gx in (57.8, 117.2):
        _line(ax, [gx, gx], [2.2, H_C - 2.2], c="#E8EDF1", lw=0.45, zorder=0)
    _line(ax, [1.5, W_C - 1.5], [30.0, 30.0], c="#E8EDF1", lw=0.45, zorder=0)

    cells = [
        (0, 0, "N padding", C_N_EDGE, C_N_FILL, "N"),
        (0, 1, "Assay context", C_ASSAY_EDGE, C_ASSAY_FILL, "assay"),
        (0, 2, "Random ACGT padding", C_RAND_EDGE, C_RAND_FILL, "random"),
        (1, 0, "Zero padding", C_0_EDGE, C_0_FILL, "0"),
        (1, 1, "Genomic context", C_GEN_EDGE, C_GEN_FILL, "genomic"),
        (1, 2, "Random genomic padding", C_RGEN_EDGE, C_RGEN_FILL, "random_genomic"),
    ]

    for r, c, title, edge, fill, kind in cells:
        x0 = col_x0s[c]
        y0 = row_y0s[r]

        ty = y0 + 3.0
        _line(ax, [x0 + 0.8, x0 + 5.0], [ty, ty], c=edge, lw=1.15, zorder=5)
        ax.add_patch(Circle((x0 + 2.9, ty), 0.78, fc=edge, ec="none", zorder=6))
        _text(ax, x0 + 6.6, ty, title, align="left", size=6.5, color=INK)

        icon_cx = x0 + 8.0
        icon_cy = y0 + 16.0
        bar_x0 = x0 + 19.6
        bar_x1 = x0 + col_w - 0.4

        if kind == "N":
            _draw_onehot_icon(ax, icon_cx + 0.6, icon_cy, val_str="0.25",
                              fill=C_N_FILL, edge=C_N_EDGE, txt_color="#005587")
            _arrow(ax, x0 + 14.8, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy,
                                    fill=fill, edge=edge, letter="N", letter_color="#005587", divided=True)
        elif kind == "0":
            _draw_onehot_icon(ax, icon_cx + 0.6, icon_cy, val_str="0",
                              fill=C_0_FILL, edge=C_0_EDGE, txt_color="#2580B5")
            _arrow(ax, x0 + 14.8, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy,
                                    fill=fill, edge=edge, letter="N", letter_color="#2580B5", divided=True)
        elif kind == "assay":
            _draw_mini_plasmid(ax, icon_cx, icon_cy)
            _arrow(ax, x0 + 14.4, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy, fill=fill, edge=edge)
        elif kind == "genomic":
            _draw_mini_genomic_locus(ax, icon_cx - 0.6, icon_cy)
            _arrow(ax, x0 + 15.2, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy, fill=fill, edge=edge)
        elif kind == "random":
            _draw_mini_slot_machine(ax, icon_cx - 0.6, icon_cy)
            _arrow(ax, x0 + 15.5, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy, fill=fill, edge=edge)
        elif kind == "random_genomic":
            _draw_x_chromosome_with_scissors(ax, icon_cx + 0.2, icon_cy)
            _arrow(ax, x0 + 15.8, icon_cy, bar_x0 - 1.1, icon_cy,
                   c=RAIL_COLOR, lw=0.45, head_l=0.95, head_w=0.40)
            _draw_single_padded_bar(ax, bar_x0, bar_x1, icon_cy, fill=fill, edge=edge)

    return ax
