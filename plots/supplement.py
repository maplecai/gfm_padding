"""Figures S1–S3 and the accompanying Excel tables of reporter activity correlations."""
from datetime import datetime

from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import xlsxwriter

import paper_artboards as art
from paper_tables import CONDITIONS, LIBS, METRICS, RANDOM_BACKGROUNDS, READ_LABELS, READS, SHORT


WORKBOOK = "Supplementary_Tables.xlsx"
INPUTS = tuple(SHORT << i for i in range(10))
# The two libraries share the scale for each readout and metric.
LIMITS = (((0, .7), (-.1, .7)), ((.6, .9), (.3, .9)), ((.65, .9), (.4, .9)))
PALETTE = LinearSegmentedColormap.from_list(
    "correlation", ["#fff3cf", "#c6e3cd", "#77c2bc", "#3988a5", "#284776", "#201b46"])


def enformer(data):
    """Figure S3. Match the readouts, colors and axis layout in Fig. 2A–D."""
    lengths = np.array([2**i for i in range(8, 18)] + [196608])
    assert len(data) == 2 * len(art.BACKGROUNDS) * len(lengths)
    assert data.library.eq("Agarwal").all() and data.cell.eq("K562").all()
    np.testing.assert_array_equal(data.draws, np.where(data.background.str.startswith("Random "), 5, 1))
    for label, tag in zip(READ_LABELS[:2], art.READ_KEYS[:2]):
        frame = data.loc[data.readout == label]
        values = frame[["pearson", "spearman"]].to_numpy()
        assert np.isfinite(values).all() and np.abs(values).max() <= 1
        margin = max(.085 * np.ptp(values), .008)
        for metric, measure in zip(("pearson", "spearman"), art.MEASURES):
            ax = art.chart(f"Enformer, Agarwal K562, {label}, {metric}")
            art.curve_labels(ax, label, measure, art.HEIGHT_MM)
            for bg, (name, color) in art.BACKGROUNDS.items():
                line = frame.loc[frame.background == name].sort_values("M_bp")
                np.testing.assert_array_equal(line.M_bp, lengths)
                ax.plot(np.log2(lengths), line[metric], "o-", color=color, zorder=5 if bg == "N025" else 4)
            ax.set_xticks([8, 11, 14, np.log2(lengths[-1])], ["256 bp", "2 kb", "16 kb", "197 kb"])
            ax.grid(True, axis="x", linestyle="--")
            ax.set(xlabel="Input length", xlim=(7.65, 18.05), ylim=(values.min()-margin, values.max()+margin))
            art.save(ax, f"Fig2/S3/{tag}_{metric}")
    entries = [(label, color, "o", color, "-") for label, color in art.BACKGROUNDS.values()]
    art.legend("Fig2/S3/key", entries, ncols=3, width_mm=135)


def benchmark(data, out):
    """Use one checked set of correlations for both the heatmaps and the tables."""
    with xlsxwriter.Workbook(out / WORKBOOK) as book:
        book.set_properties({"title": "Reporter activity prediction in the Agarwal and Gosai libraries",
                             "created": datetime(2000, 1, 1)})
        for i, lib in enumerate(LIBS, 1):
            cells = [cell for library, cell in CONDITIONS if library == lib]
            keys = [(readout, bg, length) for readout in READS for bg in art.BACKGROUNDS_WITH_ASSAY
                    for length in (art.ASSAY_LENGTHS[lib] if bg == "assay" else INPUTS)]
            frame = data.loc[data.library == lib]
            assert len(frame) == len(keys) * 4
            expected_draws = np.where(frame.background.isin(RANDOM_BACKGROUNDS), 5, 1)
            np.testing.assert_array_equal(frame.draws, expected_draws)
            scores = frame.set_index(["readout", "background", "M_bp", "cell"], verify_integrity=True)[METRICS]
            rows = scores.unstack("cell").loc[keys].swaplevel(axis=1)
            rows = rows.loc[:, pd.MultiIndex.from_product([cells + ["Mean"], METRICS])]
            assert np.isfinite(rows.to_numpy()).all()
            np.testing.assert_allclose(rows["Mean"], sum(rows[c] for c in cells) / 3, atol=1e-12, rtol=0)
            table(book, i, lib, rows)
            for j, (readout, tag) in enumerate(zip(READS, art.READ_KEYS)):
                for k, metric in enumerate(METRICS):
                    values = rows.loc[readout].xs(metric, axis=1, level=1)[cells]
                    heatmap(values, cells, j, k, f"Fig2/S{i}/{tag}_{metric.lower()}")


def heatmap(values, cells, j, k, name):
    fig = art.sheet()
    fig.set_layout_engine("none")
    ax = fig.add_axes([.437, .089, .438, .811])
    colors = fig.add_axes([.894, .089, .020, .811])
    groups = art.BACKGROUNDS_WITH_ASSAY
    grid = np.vstack([values.loc[bg].reindex(INPUTS).values.T for bg in groups])
    lo, hi = LIMITS[j][k]
    assert lo <= np.nanmin(grid) <= np.nanmax(grid) <= hi
    ax.grid(False)
    colors.grid(False)
    ax.set_frame_on(False)
    fig.text(.48, .955, f"{READ_LABELS[j]}    {art.MEASURES[k]}", ha="center", va="center", fontsize=9)
    ax.set_xticks([.5, 3.5, 6.5, 9.5], ["2 kb", "16 kb", "131 kb", "1 Mb"])
    ax.set_yticks(np.arange(len(grid)) + .5, cells * len(groups))
    ax.tick_params(length=0, labelsize=7, pad=2)
    ax.set_ylim(len(grid), 0)
    tiles = ax.pcolormesh(grid, vmin=lo, vmax=hi, cmap=PALETTE, edgecolors="white", linewidth=.22)
    for g, (label, color) in enumerate(groups.values()):
        y = 3 * g
        if g:
            ax.axhline(y, color="white", linewidth=1.4)
        ax.plot([-.98, -.98], [y + .2, y + 2.8], color=color, lw=2, clip_on=False,
                transform=ax.get_yaxis_transform(), solid_capstyle="butt")
        ax.text(-.925, y + 1.5, label.replace("Random ", "Random\n").replace("Genomic context", "Genomic\ncontext"),
                va="center", fontsize=7, transform=ax.get_yaxis_transform())
    step = .05 if hi - lo < .4 else .1
    bar = fig.colorbar(tiles, cax=colors, ticks=np.linspace(lo, hi, round((hi - lo) / step) + 1))
    bar.outline.set_visible(False)
    colors.tick_params(length=0, labelsize=6.3, pad=1.5)
    art.export(fig, name, f"{name}: {READ_LABELS[j]}, {METRICS[k]} by input length and cell line")


def table(book, i, lib, rows):
    sheet = book.add_worksheet(f"S{i} {lib.title()}")
    sheet.hide_gridlines(2)
    sheet.set_tab_color("#217C79" if i == 1 else "#305A86")
    sheet.set_landscape()
    sheet.fit_to_pages(1, 0)
    sheet.repeat_rows(0, 3)
    sheet.freeze_panes(4, 3)
    sheet.set_column("A:A", 27)
    sheet.set_column("B:B", 19)
    sheet.set_column("C:C", 24)
    sheet.set_column("D:K", 15)
    sheet.set_row(0, 25)
    sheet.set_row(1, 20)
    sheet.set_row(2, 20)
    sheet.set_row(3, 23)
    title = book.add_format(dict(bold=True, font_size=14, font_color="white", bg_color="#17354B", valign="vcenter"))
    note = book.add_format(dict(font_color="#274656", bg_color="#EEF4F6", valign="vcenter"))
    sheet.merge_range(0, 0, 0, 10, f"Table S{i}. Reporter activity prediction in the {lib.title()} MPRA library", title)
    sheet.merge_range(1, 0, 1, 10, "Pearson r and Spearman ρ compare predictions with measured reporter activity "
                      "for 10,000 sequences. Means give equal weight to each cell line.", note)
    sheet.merge_range(2, 0, 2, 10, "For random ACGT and random genomic padding, predictions were averaged "
                      "over five draws per sequence before computing correlations.", note)
    headers = ["Padding strategy", "Input length (bp)", "Readout strategy"]
    headers += [f"{cell} {('r' if metric == 'Pearson' else 'ρ')}" for cell, metric in rows.columns]
    for col, header in enumerate(headers):
        fmt = book.add_format(dict(bold=True, font_color="white", valign="vcenter", font_size=10,
                                   bg_color="#166862" if col >= 9 else "#305B72"))
        sheet.write(3, col, header, fmt)
    sheet.autofilter(3, 0, len(rows) + 3, 10)
    formats = {}
    for shade in (0, 1):
        for kind in ("label", "bp", "score", "mean"):
            fmt = {"bg_color": ("#FFFFFF", "#EFF5F8")[shade], "font_color": "#1A364A", "font_size": 10}
            if kind == "bp":
                fmt["num_format"] = "#,##0"
            if kind in ("mean", "score"):
                fmt["num_format"] = "0.000"
            if kind == "mean":
                fmt.update(bold=True, bg_color=("#E3F3EF", "#D7ECE7")[shade])
            formats[shade, kind] = book.add_format(fmt)
    for r, ((readout, bg, length), scores) in enumerate(rows.iterrows(), 4):
        shade = r % 2
        sheet.write(r, 0, art.BACKGROUNDS_WITH_ASSAY[bg][0], formats[shade, "label"])
        sheet.write_number(r, 1, length, formats[shade, "bp"])
        sheet.write(r, 2, READ_LABELS[READS.index(readout)], formats[shade, "label"])
        for col, value in enumerate(scores, 3):
            sheet.write_number(r, col, value, formats[shade, "mean" if col >= 9 else "score"])
