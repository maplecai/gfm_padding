import math
import numpy as np
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, FancyBboxPatch, Circle, Ellipse, Polygon
from matplotlib.transforms import Affine2D

WIDTH_MM, HEIGHT_MM = 80.0, 60.0
MM_PER_INCH = 25.4
W_COORD, H_COORD = 800.0, 600.0

# Soft pastel Nature palette
ENH_FILL, ENH_EDGE = "#84BBE4", "#196CA8"
PROM_FILL, PROM_EDGE = "#DBE0E4", "#687480"
REP_FILL, REP_EDGE = "#82CFBB", "#1F7860"
DNA_FILL, DNA_EDGE = "#DF9068", "#A85932"
NUC_BODY, NUC_FACE, NUC_EDGE = "#CCE2F5", "#EAF4FC", "#5E88AF"
HIST_FILL, HIST_EDGE = "#F49C7C", "#B85E40"
TF1_FILL, TF1_EDGE = "#FBC6B4", "#CB785C"
TF2_FILL, TF2_EDGE = "#FFDBA4", "#D1A054"
TF3_FILL, TF3_EDGE = "#DAD7EF", "#8F84B8"
POL_FILL, POL_CLEFT, POL_EDGE = "#FBC8B8", "#F1AE95", "#C8775C"
RNA_COLOR = "#5897CA"
RING_COLOR = "#7A8590"
INK = "#1F2328"

# Base style constants at 1.0x (80 x 60 mm standalone artboard)
FONT_SIZE_PT = 7.4
EDGE_LW = 0.86
LEADER_LW = 0.72
RNA_LW = 2.05


def _bezier_path(segments, closed=False):
    verts = [segments[0]]
    codes = [MplPath.MOVETO]
    for seg in segments[1:]:
        kind = seg[0]
        if kind == "L":
            verts.append(seg[1])
            codes.append(MplPath.LINETO)
        elif kind == "C":
            verts.extend([seg[1], seg[2], seg[3]])
            codes.extend([MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4])
    if closed:
        verts.append(segments[0])
        codes.append(MplPath.CLOSEPOLY)
    return MplPath(verts, codes)


def _draw_ribbon(ax, path, base_tr, s, outer_lw=3.35, inner_lw=1.80, edge=DNA_EDGE, fill=DNA_FILL, z=2):
    ax.add_patch(PathPatch(
        path, facecolor="none", edgecolor=edge, linewidth=outer_lw * s,
        capstyle="round", joinstyle="round", transform=base_tr, zorder=z,
    ))
    ax.add_patch(PathPatch(
        path, facecolor="none", edgecolor=fill, linewidth=inner_lw * s,
        capstyle="round", joinstyle="round", transform=base_tr, zorder=z + 0.05,
    ))


def _draw_capsule(ax, cx, cy, w, h, fill, edge, base_tr, s, z=5):
    r = h * 0.44
    ax.add_patch(FancyBboxPatch(
        (cx - w / 2 + r, cy - h / 2 + r),
        w - 2 * r, h - 2 * r,
        boxstyle=f"round,pad={r},rounding_size={r}",
        facecolor=fill, edgecolor=edge, linewidth=EDGE_LW * s,
        joinstyle="round", transform=base_tr, zorder=z,
    ))


def _draw_nucleosome(ax, cx, cy, base_tr, s, tilt_deg=-16.0, show_right_dot=False, z=6):
    tr = Affine2D().rotate_deg(tilt_deg).translate(cx, cy) + base_tr
    rx, ry, dx = 10.2, 20.0, 11.8

    tail_ul = _bezier_path([(-5, 16), ("C", (-10, 24), (-16, 29), (-21, 38))])
    tail_lr = _bezier_path([(6, -16), ("C", (11, -24), (16, -29), (20, -38))])
    tail_ur = _bezier_path([(11, 7), ("C", (20, 12), (27, 11), (36, 16))])
    for tp in (tail_ul, tail_lr, tail_ur):
        ax.add_patch(PathPatch(
            tp, facecolor="none", edgecolor=NUC_EDGE, linewidth=2.0 * s,
            capstyle="round", transform=tr, zorder=z - 0.4,
        ))
        ax.add_patch(PathPatch(
            tp, facecolor="none", edgecolor=NUC_BODY, linewidth=0.95 * s,
            capstyle="round", transform=tr, zorder=z - 0.35,
        ))

    theta = np.linspace(-math.pi / 2, math.pi / 2, 48)
    back_arc = np.column_stack([dx + rx * np.cos(theta), ry * np.sin(theta)])
    front_arc = np.column_stack([-dx + rx * np.cos(theta[::-1] + math.pi), ry * np.sin(theta[::-1] + math.pi)])
    ax.add_patch(Polygon(
        np.vstack([back_arc, front_arc]), closed=True, facecolor=NUC_BODY, edgecolor=NUC_EDGE,
        linewidth=EDGE_LW * s, joinstyle="round", transform=tr, zorder=z,
    ))
    ax.add_patch(Ellipse(
        (-dx, 0), width=2 * rx, height=2 * ry,
        facecolor=NUC_FACE, edgecolor=NUC_EDGE, linewidth=EDGE_LW * s,
        transform=tr, zorder=z + 0.1,
    ))

    for shift in (-2.0, 7.2):
        wrap = _bezier_path([
            (shift - 2.6, -ry + 0.8),
            ("C", (shift + 6.4, -ry * 0.52), (shift + 7.2, ry * 0.52), (shift - 1.8, ry - 0.8)),
        ])
        ax.add_patch(PathPatch(
            wrap, facecolor="none", edgecolor=DNA_EDGE, linewidth=2.95 * s,
            capstyle="round", transform=tr, zorder=z + 0.3,
        ))
        ax.add_patch(PathPatch(
            wrap, facecolor="none", edgecolor=DNA_FILL, linewidth=1.55 * s,
            capstyle="round", transform=tr, zorder=z + 0.35,
        ))

    dots_local = [(-17.5, 32.0), (16.5, -32.0)]
    if show_right_dot:
        dots_local.append((30.0, 14.0))
    for lx, ly in dots_local:
        ax.add_patch(Circle(
            (lx, ly), radius=3.6, facecolor=HIST_FILL, edgecolor=HIST_EDGE,
            linewidth=0.80 * s, transform=tr, zorder=z + 0.5,
        ))

    rad = math.radians(tilt_deg)
    ux, uy = dots_local[0]
    return (cx + ux * math.cos(rad) - uy * math.sin(rad),
            cy + ux * math.sin(rad) + uy * math.cos(rad))


def _draw_tf_complex(ax, cx, y_top, y_bot, base_tr, s, z=4):
    ymid = 0.5 * (y_top + y_bot)
    sy = (y_top - y_bot - 5.0) / 88.0
    sx = sy * 0.94
    tr = Affine2D().scale(sx, sy).translate(cx, ymid) + base_tr

    tf_left = _bezier_path([
        (-13.0, 42.0),
        ("C", (-4.0, 42.5), (-1.5, 31.0), (-5.5, 19.0)),
        ("C", (-9.0, 9.0), (-16.5, 3.0), (-17.5, -6.5)),
        ("C", (-18.5, -16.0), (-13.0, -25.0), (-17.5, -33.0)),
        ("C", (-23.0, -40.5), (-35.5, -37.0), (-40.0, -24.5)),
        ("C", (-44.5, -8.5), (-41.5, 14.0), (-32.5, 30.0)),
        ("C", (-27.0, 39.0), (-20.5, 41.8), (-13.0, 42.0)),
    ], closed=True)
    tf_right = _bezier_path([
        (13.0, 42.0),
        ("C", (22.0, 42.0), (33.0, 33.0), (38.0, 19.0)),
        ("C", (43.0, 4.0), (42.0, -14.0), (35.0, -26.5)),
        ("C", (29.0, -36.5), (18.5, -36.5), (16.0, -26.5)),
        ("C", (13.0, -18.0), (18.5, -8.0), (17.0, 4.0)),
        ("C", (15.0, 14.0), (6.0, 18.0), (4.5, 28.0)),
        ("C", (3.5, 36.0), (6.5, 42.0), (13.0, 42.0)),
    ], closed=True)
    tf_mid = _bezier_path([
        (0.0, 11.0),
        ("C", (8.5, 11.0), (12.0, 5.5), (10.0, -4.5)),
        ("C", (8.2, -13.0), (12.8, -19.0), (17.8, -26.0)),
        ("C", (22.5, -33.5), (16.5, -42.0), (0.0, -42.0)),
        ("C", (-16.5, -42.0), (-22.5, -33.5), (-17.8, -26.0)),
        ("C", (-12.8, -19.0), (-8.2, -13.0), (-10.0, -4.5)),
        ("C", (-12.0, 5.5), (-8.5, 11.0), (0.0, 11.0)),
    ], closed=True)

    for path, fill, edge in [
        (tf_left, TF1_FILL, TF1_EDGE),
        (tf_right, TF2_FILL, TF2_EDGE),
        (tf_mid, TF3_FILL, TF3_EDGE),
    ]:
        ax.add_patch(PathPatch(
            path, facecolor=fill, edgecolor=edge, linewidth=EDGE_LW * s,
            joinstyle="round", transform=tr, zorder=z,
        ))
    return cx - 34 * sx, ymid


def _draw_polymerase(ax, cx, cy, base_tr, s, rna_len=92.0, z=5):
    tr = Affine2D().translate(cx, cy) + base_tr

    outer = _bezier_path([
        (-28.5, 0.0),
        ("C", (-28.5, 14.5), (-15.5, 23.0), (1.5, 23.0)),
        ("C", (17.0, 23.0), (28.0, 17.0), (28.0, 9.8)),
        ("C", (28.0, 4.8), (20.5, 4.5), (11.5, 5.5)),
        ("C", (3.0, 6.5), (-4.5, 4.5), (-8.5, 0.0)),
        ("C", (-4.5, -4.5), (3.0, -6.5), (11.5, -5.5)),
        ("C", (20.5, -4.5), (28.0, -4.8), (28.0, -9.8)),
        ("C", (28.0, -17.0), (17.0, -23.0), (1.5, -23.0)),
        ("C", (-15.5, -23.0), (-28.5, -14.5), (-28.5, 0.0)),
    ], closed=True)
    inner = _bezier_path([
        (-10.5, 0.0),
        ("C", (-5.5, 9.5), (14.0, 10.5), (22.0, 6.0)),
        ("L", (22.0, -6.0)),
        ("C", (14.0, -10.5), (-5.5, -9.5), (-10.5, 0.0)),
    ], closed=True)

    ax.add_patch(PathPatch(
        inner, facecolor=POL_CLEFT, edgecolor="none", transform=tr, zorder=z - 1.5,
    ))
    ax.add_patch(PathPatch(
        outer, facecolor=POL_FILL, edgecolor=POL_EDGE, linewidth=EDGE_LW * s,
        joinstyle="round", transform=tr, zorder=z,
    ))

    # Smooth rotated 1-cycle sine-wave nascent RNA matching the reporter RNA style
    dist = np.linspace(0.0, rna_len, 160)
    t = dist / rna_len
    v = 7.0 * np.sin(2.0 * math.pi * t)
    ang = math.radians(38.0)
    x_rna = cx + 4.0 + dist * math.cos(ang) - v * math.sin(ang)
    y_rna = cy + 4.5 + dist * math.sin(ang) + v * math.cos(ang)
    ax.plot(x_rna, y_rna, color=RNA_COLOR, linewidth=RNA_LW * s,
            solid_capstyle="round", transform=base_tr, zorder=z + 0.6)


def draw_genomic_locus_into(ax, *, scale=1.0, tx=0.0, ty=0.0, font_pt=None):
    """Draw the endogenous genomic regulation schematic into an existing 800x600 axes."""
    s = scale
    fpt = FONT_SIZE_PT * s if font_pt is None else font_pt
    base_tr = Affine2D().scale(s, s).translate(tx, ty) + ax.transData

    y_top, y_bot = 362.0, 228.0
    ymid = 0.5 * (y_top + y_bot)
    r_loop = 0.5 * (y_top - y_bot)
    x_loop_cx = 166.0
    enh_cx = 296.0
    cap_w, cap_h = 74.0, 25.0

    k = 0.55228475
    dna_main = _bezier_path([
        (506, y_top),
        ("L", (x_loop_cx, y_top)),
        ("C", (x_loop_cx - r_loop * k, y_top), (x_loop_cx - r_loop, ymid + r_loop * k), (x_loop_cx - r_loop, ymid)),
        ("C", (x_loop_cx - r_loop, ymid - r_loop * k), (x_loop_cx - r_loop * k, y_bot), (x_loop_cx, y_bot)),
        ("L", (706, y_bot)),
    ])
    _draw_ribbon(ax, dna_main, base_tr, s, z=4.5)

    dna_nuc_link = _bezier_path([
        (500, y_top),
        ("C", (516, y_top), (524, y_top + 4), (534, y_top + 9)),
        ("C", (558, y_top + 3), (573, y_top - 10), (594, y_top - 8)),
        ("C", (608, y_top - 6), (616, y_top + 2), (626, y_top + 9)),
        ("C", (648, y_top + 3), (668, y_top - 4), (694, y_top + 2)),
    ])
    _draw_ribbon(ax, dna_nuc_link, base_tr, s, z=4.5)

    _draw_capsule(ax, enh_cx, y_top, cap_w, cap_h, ENH_FILL, ENH_EDGE, base_tr, s, z=6)
    _draw_capsule(ax, enh_cx, y_bot, cap_w, cap_h, PROM_FILL, PROM_EDGE, base_tr, s, z=6)

    tf_lx, tf_ly = _draw_tf_complex(ax, enh_cx, y_top - cap_h / 2, y_bot + cap_h / 2, base_tr, s, z=5.5)

    dot1_x, dot1_y = _draw_nucleosome(ax, 544.0, y_top + 11.0, base_tr, s, tilt_deg=-16.0, show_right_dot=False, z=6)
    _draw_nucleosome(ax, 636.0, y_top + 11.0, base_tr, s, tilt_deg=-16.0, show_right_dot=True, z=6)

    pol1_x, pol2_x = 466.0, 594.0
    _draw_polymerase(ax, pol1_x, y_bot, base_tr, s, rna_len=92.0, z=5.2)
    _draw_polymerase(ax, pol2_x, y_bot, base_tr, s, rna_len=98.0, z=5.2)

    br_x0, br_x1 = 156.0, 436.0
    br_y, br_tick = 436.0, 9.0
    ax.plot([br_x0, br_x0, br_x1, br_x1], [br_y - br_tick, br_y, br_y, br_y - br_tick],
            color=INK, linewidth=LEADER_LW * s, solid_capstyle="butt", solid_joinstyle="miter",
            transform=base_tr, zorder=9)
    ax.text(0.5 * (br_x0 + br_x1), br_y + 9.0, "Chromatin accessibility",
            ha="center", va="bottom", fontsize=fpt, color=INK, transform=base_tr, zorder=9)

    ax.text(234.0, 396.0, "Enhancer", ha="right", va="center",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([240.0, 270.0], [393.0, 371.0], color=INK, linewidth=LEADER_LW * s,
            transform=base_tr, zorder=9)

    ax.text(dot1_x + 34.0, dot1_y + 22.0, "Histone marks", ha="left", va="center",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([dot1_x + 4.0, dot1_x + 28.0], [dot1_y + 3.5, dot1_y + 18.5],
            color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9)

    ax.text(tf_lx - 24.0, tf_ly, "TF binding", ha="right", va="center",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([tf_lx - 18.0, tf_lx + 6.0], [tf_ly, tf_ly],
            color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9)

    y_bot_lbl = 158.0
    ax.text(enh_cx, y_bot_lbl, "Promoter", ha="center", va="top",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([enh_cx, enh_cx], [y_bot - 5.0, y_bot_lbl + 11.0],
            color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9)

    ax.text(pol1_x + 22.0, y_bot_lbl, "Transcription", ha="left", va="top",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([pol1_x + 2.0, pol1_x + 19.0], [y_bot - 15.0, y_bot_lbl + 11.0],
            color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9)


def _annular_capsule_path(cx, cy, r_mid, thick, deg_start, deg_end, corner_r=7.0):
    r_in = r_mid - thick / 2.0
    r_out = r_mid + thick / 2.0
    da_out = math.degrees(corner_r / r_out)
    da_in = math.degrees(corner_r / r_in)

    def pt(r, deg):
        rad = math.radians(deg)
        return (cx + r * math.cos(rad), cy + r * math.sin(rad))

    pts = [pt(r_out, d) for d in np.linspace(deg_start + da_out, deg_end - da_out, 48)]
    p_eo, p_e1 = pt(r_out, deg_end - da_out), pt(r_out, deg_end)
    p_em_o, p_em_i = pt(r_out - corner_r, deg_end), pt(r_in + corner_r, deg_end)
    p_e2, p_ei = pt(r_in, deg_end), pt(r_in, deg_end - da_in)
    for t in np.linspace(0, 1, 10)[1:]:
        pts.append(((1 - t) ** 2 * p_eo[0] + 2 * (1 - t) * t * p_e1[0] + t ** 2 * p_em_o[0],
                    (1 - t) ** 2 * p_eo[1] + 2 * (1 - t) * t * p_e1[1] + t ** 2 * p_em_o[1]))
    pts.append(p_em_i)
    for t in np.linspace(0, 1, 10)[1:]:
        pts.append(((1 - t) ** 2 * p_em_i[0] + 2 * (1 - t) * t * p_e2[0] + t ** 2 * p_ei[0],
                    (1 - t) ** 2 * p_em_i[1] + 2 * (1 - t) * t * p_e2[1] + t ** 2 * p_ei[1]))
    for d in np.linspace(deg_end - da_in, deg_start + da_in, 48)[1:]:
        pts.append(pt(r_in, d))
    p_si, p_s1 = pt(r_in, deg_start + da_in), pt(r_in, deg_start)
    p_sm_i, p_sm_o = pt(r_in + corner_r, deg_start), pt(r_out - corner_r, deg_start)
    p_s2, p_so = pt(r_out, deg_start), pt(r_out, deg_start + da_out)
    for t in np.linspace(0, 1, 10)[1:]:
        pts.append(((1 - t) ** 2 * p_si[0] + 2 * (1 - t) * t * p_s1[0] + t ** 2 * p_sm_i[0],
                    (1 - t) ** 2 * p_si[1] + 2 * (1 - t) * t * p_s1[1] + t ** 2 * p_sm_i[1]))
    pts.append(p_sm_o)
    for t in np.linspace(0, 1, 10)[1:]:
        pts.append(((1 - t) ** 2 * p_sm_o[0] + 2 * (1 - t) * t * p_s2[0] + t ** 2 * p_so[0],
                    (1 - t) ** 2 * p_sm_o[1] + 2 * (1 - t) * t * p_s2[1] + t ** 2 * p_so[1]))

    return MplPath(pts + [pts[0]], [MplPath.MOVETO] + [MplPath.LINETO] * (len(pts) - 1) + [MplPath.CLOSEPOLY])


def draw_reporter_assay_into(ax, *, scale=1.0, tx=0.0, ty=0.0, font_pt=None):
    """Draw the reporter plasmid assay schematic into an existing 800x600 axes."""
    s = scale
    fpt = FONT_SIZE_PT * s if font_pt is None else font_pt
    base_tr = Affine2D().scale(s, s).translate(tx, ty) + ax.transData

    cx, cy = 200.0, 285.0
    r_ring = 104.0
    thick = 25.0

    ax.add_patch(Circle(
        (cx, cy), radius=r_ring, facecolor="none", edgecolor=RING_COLOR,
        linewidth=2.0 * s, transform=base_tr, zorder=2,
    ))

    stem_x = cx
    stem_y0 = cy + r_ring
    stem_y1 = stem_y0 + 25.0
    arrow_x1 = stem_x + 25.0
    ax.plot([stem_x, stem_x, arrow_x1 - 5.0], [stem_y0, stem_y1, stem_y1],
            color=INK, linewidth=1.45 * s, solid_capstyle="butt", solid_joinstyle="miter",
            transform=base_tr, zorder=6)
    ax.add_patch(Polygon(
        [(arrow_x1 + 2.5, stem_y1), (arrow_x1 - 6.8, stem_y1 + 4.6), (arrow_x1 - 6.8, stem_y1 - 4.6)],
        closed=True, facecolor=INK, edgecolor="none", transform=base_tr, zorder=6.5,
    ))

    cre_path = _annular_capsule_path(cx, cy, r_ring, thick, 99.0, 140.0, corner_r=7.0)
    ax.add_patch(PathPatch(
        cre_path, facecolor=ENH_FILL, edgecolor=ENH_EDGE, linewidth=EDGE_LW * s,
        joinstyle="round", transform=base_tr, zorder=5,
    ))

    rep_path = _annular_capsule_path(cx, cy, r_ring, thick, 11.0, 81.0, corner_r=7.0)
    ax.add_patch(PathPatch(
        rep_path, facecolor=REP_FILL, edgecolor=REP_EDGE, linewidth=EDGE_LW * s,
        joinstyle="round", transform=base_tr, zorder=5,
    ))

    rna_x0, rna_x1 = 358.0, 502.0
    xs = np.linspace(rna_x0, rna_x1, 140)
    t_norm = (xs - rna_x0) / (rna_x1 - rna_x0)
    amp = 8.5
    for y_wave in (318.0, 285.0, 252.0):
        ys = y_wave + amp * np.sin(2.0 * math.pi * t_norm)
        ax.plot(xs, ys, color=RNA_COLOR, linewidth=RNA_LW * s,
                solid_capstyle="round", transform=base_tr, zorder=5)

    cre_rad = math.radians(122.0)
    ax.plot(
        [cx + r_ring * math.cos(cre_rad), cx + (r_ring + 36.0) * math.cos(cre_rad)],
        [cy + r_ring * math.sin(cre_rad), cy + (r_ring + 36.0) * math.sin(cre_rad)],
        color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9,
    )
    ax.text(
        cx + (r_ring + 42.0) * math.cos(cre_rad),
        cy + (r_ring + 42.0) * math.sin(cre_rad),
        "CRE", ha="center", va="bottom", fontsize=fpt, color=INK, transform=base_tr, zorder=9,
    )

    rep_rad = math.radians(52.0)
    lx0, ly0 = cx + r_ring * math.cos(rep_rad), cy + r_ring * math.sin(rep_rad)
    lx1, ly1 = cx + (r_ring + 32.0) * math.cos(rep_rad), cy + (r_ring + 32.0) * math.sin(rep_rad)
    ax.plot([lx0, lx1], [ly0, ly1], color=INK, linewidth=LEADER_LW * s, transform=base_tr, zorder=9)
    ax.text(lx1 + 6.0, ly1 + 2.0, "Reporter gene", ha="left", va="bottom",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)

    ax.text(0.5 * (rna_x0 + rna_x1), 344.0, "RNA", ha="center", va="bottom",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)

    eq_y = 285.0
    frac_x0, frac_x1 = 650.0, 710.0
    frac_cx = 0.5 * (frac_x0 + frac_x1)
    ax.text(frac_x0 - 11.0, eq_y, "Activity =", ha="right", va="center",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.plot([frac_x0, frac_x1], [eq_y, eq_y], color=INK, linewidth=0.82 * s,
            solid_capstyle="butt", transform=base_tr, zorder=9)
    ax.text(frac_cx, eq_y + 7.0, "RNA", ha="center", va="bottom",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
    ax.text(frac_cx, eq_y - 8.5, "DNA", ha="center", va="top",
            fontsize=fpt, color=INK, transform=base_tr, zorder=9)
