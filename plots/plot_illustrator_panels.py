import matplotlib
import numpy as np
import paper_artboards as art
from paper_artboards import (
    BACKGROUNDS, BLACK, GENOMIC_COLOR, GENOMIC_CONTEXT, GRAY, LIGHT, MEASURES,
    NEUTRAL, N_COLOR, N_PADDING, READ_KEYS, chart, export, legend,
    length_axis, plot_backgrounds, rows, save, sheet,
)
from paper_tables import METRICS, RANDOM_BACKGROUNDS, READ_LABELS, READS, SATMUT_N

def activity_curves(main):
    """Fig. 2A–F. Both metrics share a vertical scale within each readout."""
    for r, tag, label in zip(READS, READ_KEYS, READ_LABELS):
        frame = main[main.readout == r]
        low, high = frame.minmax_estimate.min(), frame.minmax_estimate.max()
        margin = max(.085 * (high - low), .008)
        for metric, measure in zip(METRICS, MEASURES):
            a = sheet(48).subplots()
            a.set(label=f"Agarwal K562, {label}, {metric}", ylim=(low - margin, high + margin))
            art.curve_labels(a, label, measure, 48)
            length_axis(a)
            values = frame[frame.metric == metric]
            plot_backgrounds(a, values.assign(aggregation="single"), "minmax_estimate")
            save(a, f"Fig2/overview/agarwal_K562/{tag}_{metric.lower()}")


def random_draws(individual, summary):
    """Fig. 3E–F expand the two random curves in Fig. 2C on the same scale."""
    def selected(frame):
        return frame[(frame.library == "agarwal") & (frame.cell == "K562")
                     & (frame.readout == "Output-fitted") & (frame.metric == "Pearson")]

    draws, scores = selected(individual), selected(summary)
    limits = draws.loc[draws.background.isin(RANDOM_BACKGROUNDS), "minmax_estimate"]
    lower = min(limits.min(), (scores.mean_correlation - scores.sd).min())
    upper = max(limits.max(), scores.mean_prediction.max(), (scores.mean_correlation + scores.sd).max())
    for bg, tag in zip(RANDOM_BACKGROUNDS, ("acgt", "genomic")):
        label, color = BACKGROUNDS[bg]
        single = draws[draws.background == bg].pivot(index="M_bp", columns="condition", values="minmax_estimate")
        curve = scores[scores.background == bg].set_index("M_bp").loc[single.index]
        assert single.shape == (10, 5)
        np.testing.assert_allclose(single.mean(axis=1), curve.mean_correlation)
        np.testing.assert_allclose(single.std(axis=1), curve.sd)
        x = np.log2(single.index.to_numpy())
        a = sheet().subplots()
        a.set(label=f"Agarwal K562, {READ_LABELS[1]}, {label}", title=label,
              ylabel=f"{READ_LABELS[1]}\nPearson $r$", ylim=(lower-.006, upper+.006))
        length_axis(a)
        a.fill_between(x, curve.mean_correlation - curve.sd, curve.mean_correlation + curve.sd,
                       color=color, alpha=.16, lw=0)
        a.plot(x, single, color=color, alpha=.45, lw=.65)
        a.plot(x, curve.mean_correlation, color=color, marker="o")
        dark = np.array(matplotlib.colors.to_rgb(color)) * .68
        a.plot(x, curve.mean_prediction, "o--", color=dark, mfc="white", zorder=4)
        save(a, f"Fig3/draws_{tag}")
    entries = [("Individual draws", "#a3acb2", None, "none", "-"),
               ("Mean correlation ± 1 SD", NEUTRAL, "o", NEUTRAL, "-"),
               ("Correlation of mean predictions", BLACK, "o", "white", "--")]
    legend("Fig3/key_draws", entries, ncols=3, width_mm=175)


def embedding_panels(prefix, libraries, curves, shape, cosines, height_mm):
    shape = shape.sort_values("M_bp")
    shape["total_variance"] = shape.radius**2
    if cosines is not None:
        shape = shape.merge(cosines, on=["lib", "background", "M_bp", "n"], how="left", validate="one_to_one")
        assert shape.paired_cosine.between(-1, 1).all()
    styles = {
        ("agarwal", "N"): (f"{N_PADDING} (Agarwal)", N_COLOR, "o", N_COLOR, "-"),
        ("gosai", "N"): (f"{N_PADDING} (Gosai)", N_COLOR, "^", "white", "--"),
        ("agarwal", "genome"): (f"{GENOMIC_CONTEXT} (Agarwal)", GENOMIC_COLOR, "o", GENOMIC_COLOR, "-"),
        ("gosai", "genome"): (f"{GENOMIC_CONTEXT} (Gosai)", GENOMIC_COLOR, "^", "white", "--"),
    }
    if len(libraries) == 1:
        styles = {(libraries[0], bg): (label, color, "o", color, "-")
                  for bg, label, color in [("N", N_PADDING, N_COLOR), ("genome", GENOMIC_CONTEXT, GENOMIC_COLOR)]}
    for col, label in curves:
        a = sheet(height_mm).subplots()
        a.set(label=label, ylabel=label)
        length_axis(a)
        for (lib, bg), (_, color, marker, face, line) in styles.items():
            data = shape[(shape.lib == lib) & (shape.background == bg)]
            np.testing.assert_array_equal(data.M_bp, 2**np.arange(11, 21))
            a.plot(np.log2(data.M_bp), data[col], color=color, marker=marker, mfc=face, ls=line)
        save(a, prefix + col)
    legend(prefix + "key_length", styles.values())


def window_panel(sensitivity):
    """Compare equally spaced window categories with a separate whole-fragment estimate."""
    data = sensitivity.query("stage == '2kb'")
    sizes = [1, 32, 64, 128, 256, 512, 1024]
    positions = np.arange(len(sizes))
    fig = sheet(height_mm=80)
    window, whole = fig.subplots(1, 2, sharey=True, width_ratios=[7, 1])
    window.set_xticks(positions, [f"{size:,}" for size in sizes])
    window.set(xlabel="Variant-centered window (bp)", ylabel="Mean correlation", ylim=(.10, .62))
    whole.set_xticks([0], ["Whole\nfragment"])
    for k, metric in enumerate(METRICS):
        frame = data[data.metric == metric.lower()]
        full = frame[frame.scope == "full"].set_index("bp", verify_integrity=True).loc[sizes]
        insert = frame[frame.scope == "insert"]
        assert len(insert) == 1 and insert.min_bp.item() == 187 and insert.max_bp.item() == 601
        assert frame.n.eq(13).all() and frame.snvs.eq(SATMUT_N).all()
        for col in ("min_bp", "max_bp", "mean_bp"):
            np.testing.assert_array_equal(full[col], sizes)
        for col, color in (("N025", N_COLOR), ("genome", GENOMIC_COLOR)):
            face = "white" if k else color
            window.plot(positions, full[col], "o--" if k else "o-", color=color, mfc=face)
            whole.plot(0, insert[col].item(), "o", color=color, mfc=face)
    export(fig, "Fig5/windows", "2 kb input, mean correlation by variant window and whole fragment")
    legend("Fig5/key_context", [
        (N_PADDING, N_COLOR, "none", N_COLOR, "-"),
        (GENOMIC_CONTEXT, GENOMIC_COLOR, "none", GENOMIC_COLOR, "-"),
        (MEASURES[0], GRAY, "o", GRAY, "-"),
        (MEASURES[1], GRAY, "o", "white", "--")])


def variant_panels(data, tracks, paired):
    n = len(tracks)
    assert len(data) == data.source_line.nunique() == SATMUT_N and n == 13
    limits = (1.6, 12.15)
    ticks = np.arange(2, 13, 2)
    for field, key, title, color in [("N025", "N", N_PADDING, N_COLOR),
                                      ("genome", "genomic", GENOMIC_CONTEXT, GENOMIC_COLOR)]:
        ref, alt = data["ref_" + field], data["alt_" + field]
        assert ref.between(*limits).all() and alt.between(*limits).all()
        a = chart(f"{title}, REF and ALT scores at 2 kb")
        a.set_box_aspect(1)
        a.set(title=title + " (2 kb)", xlim=limits, ylim=limits, xticks=ticks, yticks=ticks,
              xlabel=r"REF score ($\log_2$)", ylabel=r"ALT score ($\log_2$)")
        a.grid(alpha=.35)
        a.scatter(ref, alt, s=1, color=color, alpha=.38, edgecolors="none", rasterized=True)
        a.plot(limits, limits, color=BLACK, ls="--", lw=.8)
        a.text(.045, .95, "Median |ALT − REF|\n" + f"{(alt-ref).abs().median():.3f}",
               transform=a.transAxes, va="top", fontsize=8)
        save(a, "Fig5/alleles_" + key)

    # Pair the two flanking conditions within each input length and element.
    styles = [("2kb", "2 kb", N_COLOR, GENOMIC_COLOR),
              ("1Mb", "1 Mb", art.N_1MB_COLOR, art.GENOMIC_1MB_COLOR)]
    entries = []
    for k, (_, length, n_color, genomic_color) in enumerate(styles):
        for label, color in [(N_PADDING, n_color), (GENOMIC_CONTEXT, genomic_color)]:
            entries.append((f"{label} ({length})", color, "s" if k else "o", "white" if k else color, "none"))
    legend("Fig5/key_length", entries)

    assert paired.snvs.eq(paired.index.get_level_values("Element").map(tracks.snvs)).all()
    pearson = paired.loc["pearson", ["N025_2kb", "genome_2kb"]]
    order = pearson.mean(axis=1).sort_values(ascending=False).index
    names = tracks.loc[order, "locus"].replace({"MYCrs6983267": "MYC"})
    assert names.is_unique and names.str.fullmatch(r"[A-Z0-9]+").all()
    labels = [*names, f"Mean ({n})"]
    centers = np.r_[np.arange(n), n+.4]
    a = rows("Pearson correlation for variant effects", labels, (0, .9), MEASURES[0])
    a.figure.set_figheight(80 / art.MM_PER_INCH)
    a.set(ylim=(n+1.1, -.65), xticks=[0, .2, .4, .6, .8])
    a.set_yticks(centers, labels)
    a.get_yticklabels()[-1].set_weight("bold")
    a.hlines(np.arange(n-1)+.5, 0, .9, color=LIGHT, lw=.45, zorder=0)
    a.axhline(n-.45, color=LIGHT)
    data = paired.loc["pearson"].loc[order]
    for k, (suffix, _, n_color, genomic_color) in enumerate(styles):
        values = data[[f"N025_{suffix}", f"genome_{suffix}"]].to_numpy()
        assert values.shape == (n, 2) and np.all((0 <= values) & (values <= .9))
        x_n, x_genome = np.vstack([values, values.mean(axis=0)]).T
        y = centers + (k - .5) * .5
        # Separate nearly coincident symbols vertically without shifting either correlation.
        offset = np.where(np.abs(x_genome - x_n) < .021, .125, 0.)
        a.plot([x_n, x_genome], [y-offset, y+offset], color="#929CA4", lw=.65, zorder=2)
        for x, pos, color in [(x_n, y-offset, n_color), (x_genome, y+offset, genomic_color)]:
            a.plot(x, pos, "s" if k else "o", color=color, mfc="white" if k else color,
                   ms=2.35 if k else 2.7, mew=.6 if k else .25, zorder=3)
    save(a, "Fig5/effects_pearson")
