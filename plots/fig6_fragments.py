from matplotlib import rcParams
from matplotlib.transforms import offset_copy
import numpy as np
import paper_artboards as p

METHODS = {"genome_1Mb": (f"{p.GENOMIC_CONTEXT} (1 Mb)", p.GENOMIC_1MB_COLOR),
           "genome_2kb_N_1Mb": (f"{p.GENOMIC_CONTEXT} (2 kb) + {p.N_PADDING} (1 Mb)", p.NEUTRAL),
           "genome_2kb": (f"{p.GENOMIC_CONTEXT} (2 kb)", p.GENOMIC_COLOR),
           "fragment_N_2kb": (f"{p.N_PADDING} (2 kb)", p.N_COLOR)}


MAIN_INPUTS = ("genome_1Mb", "genome_2kb", "fragment_N_2kb")


SHADES = [p.BLACK, "#a3acb2", "#e2e7e9"]


ROWS = [("Fig6/klein_profile", "Fig6/top_length"),
        ("Fig6/pooled_K562", "Fig6/within_K562"),
        ("Fig6/length_K562",)]


KLEIN_KEYS = ("Fig6/key_klein_context", "Fig6/key_lengths")


METRICS_KEY = "Fig6/key_metrics"


MEASURED = ("Measured activity", p.BLACK, "o", p.BLACK, "none")


def klein(keys, profile, choices):
    np.testing.assert_array_equal(profile.position_bp, np.arange(2048) - 1023.5)
    assert profile.loci.eq(651).all() and profile.mean_dnase.ge(0).all()
    a = p.sheet().subplots()
    a.set_label("Klein HepG2, mean predicted DNase at 651 loci, 2 kb genomic context")
    a.set(xlim=(-490, 490), xticks=np.arange(-384, 385, 128), xlabel="Position relative to enhancer center (bp)",
          ylabel="Mean predicted DNase", ylim=(0, 3.25), yticks=[0, .5, 1, 1.5, 2])
    a.grid(False, axis="x")
    a.vlines([-128, 128], 0, 2.23, color=p.NEUTRAL, lw=.8, linestyle=":")
    a.plot(profile.position_bp, profile.mean_dnase, color=p.GENOMIC_COLOR, lw=1.25)
    for i, width in enumerate([192, 354, 678]):
        edge = width / 2
        y = 2.45 + i*.29
        a.plot([-edge, edge], [y, y], "|-", color=p.GRAY, lw=.9, markersize=4)
        a.text(edge + 16, y, f"{width} bp", va="center", fontsize=7.5, color=p.GRAY)
    p.save(a, ROWS[0][0])

    choices = choices.set_index("input").loc[["Measured", *keys]]
    counts = choices[["n192", "n354", "n678"]]
    labels = ["Measured"] + [METHODS[k][0] for k in keys]
    a = p.rows("Klein HepG2, top-ranked fragment length and accuracy",
               labels, (0, 100), "Fragment groups (%)")
    a.set_xticks([0, 25, 50, 75, 100])
    a.set_yticks([])
    a.grid(False)
    a.spines[:].set_visible(False)

    # Full names sit above each bar. The measured row holds the accuracy heading.
    column = offset_copy(a.get_yaxis_transform(), fig=a.figure, x=9/p.MM_PER_INCH, units="inches")
    a.text(1, 0, "Top-1\naccuracy", transform=column, ha="center", va="center", weight="bold")
    for i, sizes in enumerate(100*counts.to_numpy()/counts.loc["Measured"].sum()):
        y = i+.20
        a.text(0, i-.25, labels[i], ha="left", va="center", fontsize=rcParams["ytick.labelsize"])
        if i:
            a.text(1, y, f"{choices.top1_accuracy.iloc[i]:.1%}", transform=column, ha="center", va="center")
        left = 0
        for j, (size, col) in enumerate(zip(sizes, SHADES)):
            a.barh(y, size, height=.51, left=left, color=col)
            if size > 10:
                p.note(a, left+size/2, y, f"{size:.1f}", "white" if not j else p.BLACK, "center")
            left += size
    p.save(a, ROWS[0][1])


def significance(log10_p):
    """Use log probabilities to retain the very small Holm-adjusted tails."""
    stars = "*" * sum(log10_p < np.log10(cutoff) for cutoff in (.05, .01, .001))
    return stars or "ns"


def pairwise_brackets(a, series, y, tests):
    """Group equal spans together. Disjoint brackets can occupy the same column."""
    column = 0
    start_mm = p.VALUE_OFFSET_MM + 11.5  # 8.5 mm for the estimate, 3 mm to the first bracket.
    spacing = 7
    n = len(series)
    for span in range(1, n):
        for i in range(n-span):
            j = i + span
            x_mm = start_mm + spacing * (column + i % span)
            transform = offset_copy(a.get_yaxis_transform(), fig=a.figure,
                                    x=x_mm/p.MM_PER_INCH, units="inches")
            lo, hi = y[i]+.02, y[j]-.02
            a.plot([.97, 1, 1, .97], [lo, lo, hi, hi], color=p.GRAY,
                   transform=transform, clip_on=False)
            stars = significance(tests[frozenset((series[i], series[j]))])
            a.text(1.015, (lo+hi)/2, stars, transform=transform, va="center")
        column += min(span, n-span)
    return start_mm + spacing * column


def parm(table, tests, cell, rows, inputs, titles):
    assert table.fragments.eq(378037).all() and table.promoters.eq(4418).all()
    stats = table.set_index(["cell", "input", "outcome", "metric"], verify_integrity=True)
    contrasts = tests.query("outcome == 'within'")
    n = 2 * len(inputs) * (len(inputs) - 1)
    assert len(contrasts) == n and contrasts.family_size.eq(n).all()
    paired = {}
    for metric, frame in contrasts[contrasts.cell == cell].groupby("metric"):
        paired[metric] = {frozenset((v.input, v.reference)): v.log10_p_holm for v in frame.itertuples()}
    within = table[table.outcome == "within"]
    activity_limits = (min(-.2, (within.estimate-within.sd).min()-.04),
                       max(1., (within.estimate+within.sd).max()+.04))
    length = table[table.outcome == "length"]
    length_limits = (min(-.5, (length.estimate-length.sd).min()-.04),
                     max(.7, (length.estimate+length.sd).max()+.04))
    panels = [("pooled", titles[0], activity_limits),
              ("within", titles[1], activity_limits),
              ("length", "Correlation with fragment length", length_limits)]
    destinations = (dest for row in rows for dest in row)
    for (outcome, xlabel, limits), dest in zip(panels, destinations, strict=True):
        grouped = outcome in ("within", "length")
        a = p.rows(f"PARM {cell}, {xlabel}", p.MEASURES, limits, xlabel, 1, True)
        a.set_yticks([0, 1], p.MEASURES, rotation=90, va="center")
        series = ["measured", *inputs] if outcome == "length" else list(inputs)
        if grouped:
            a.set_xlabel(xlabel + "\n(Mean ± SD)")
            # Two metric groups, 5 mm per entry, plus 20 mm for headings and axes.
            height_mm = max(p.HEIGHT_MM, 10 * len(series) + 20)
            a.figure.set_figheight(height_mm / p.MM_PER_INCH)
        step = .90/len(series)
        for m, metric in enumerate(("Pearson", "Spearman")):
            positions = m + step*(np.arange(len(series))-(len(series)-1)/2)
            for y, key in zip(positions, series):
                v = stats.loc[(cell, key, outcome, metric)]
                color = p.BLACK if key == "measured" else METHODS[key][1]
                p.value_label(a, y, v.estimate)
                if grouped:
                    a.errorbar(v.estimate, y, xerr=v.sd, fmt="none", ecolor=color, capsize=3)
                p.dot(a, v.estimate, y, color, m)
            if outcome == "within":
                label_mm = pairwise_brackets(a, series, positions, paired[metric])
        if outcome == "within":
            right = offset_copy(a.transAxes, fig=a.figure, x=label_mm/p.MM_PER_INCH, units="inches")
            a.text(1, .5, r"Two-sided $t$ tests", transform=right, rotation=90, va="center")
        p.save(a, dest)


def input_entries(keys):
    return [(label, color, "o", color, "none") for label, color in (METHODS[k] for k in keys)]


def fragment_panels(profile, choices, dnase, main_tests):
    klein(MAIN_INPUTS, profile, choices)
    parm(dnase, main_tests, "K562", ROWS[1:], MAIN_INPUTS,
         ("Pooled fragment correlation", "Within-promoter correlation"))
    p.legend("Fig6/key_measured", [MEASURED])
    p.legend(KLEIN_KEYS[0], input_entries(MAIN_INPUTS))
    p.legend(KLEIN_KEYS[1], [(f"{bp} bp", col, "s", col, "none") for bp, col in zip([192, 354, 678], SHADES)],
             ncols=3, title="Fragment length")
    p.legend(METRICS_KEY, p.metric_entries(), ncols=2)
