from matplotlib import rcParams
import numpy as np
import paper_artboards as panels
from paper_tables import RANDOM_BACKGROUNDS

def main_axis(description):
    """Keep identical plot rectangles in the four 80 x 60 mm panels, even with multiline ticks."""
    a = panels.chart(description)
    a.figure.set_layout_engine("none")
    a.set_position([17 / panels.WIDTH_MM, 12 / panels.HEIGHT_MM,
                    61 / panels.WIDTH_MM, 46 / panels.HEIGHT_MM])
    return a


def resolution_panels(direct, tracks):
    direct = direct.query("library == 'agarwal' and cell == 'K562' and target == 'MPRA' "
                          "and readout == 'Direct DNase' and background == 'N' and metric == 'Pearson'")
    tracks = tracks.query("library == 'agarwal' and cell == 'K562' and background == 'N' and metric == 'Pearson'")
    assert len(direct) == len(tracks) == 1
    for key, label, frame, cols, labels in [
        ("direct_resolution", "Direct DNase", direct, ["128bp_R256", "1bp_R256"], ["128 bp", "1 bp"]),
        ("readouts", "Output regression", tracks, ["full128_R256", "shared128_R256", "shared1_R256"],
         ["128 bp\n4,430 tracks", "128 bp\n1,697 tracks", "1 bp\n1,697 tracks"]),
    ]:
        values = frame[cols].to_numpy(dtype=float)[0]
        assert np.all((0 <= values) & (values <= 1))
        a = main_axis(f"Agarwal K562 {label}, 2 kb N padding, central 256 bp")
        a.set(ylabel=label + " vs.\nreporter activity, " + panels.MEASURES[0], ylim=(0, 1))
        a.grid(False, axis="x")
        positions = [0, 2] if len(cols) == 2 else [0, 1, 2]
        a.set_xlim(-.5, 2.5)
        bars = a.bar(positions, values, width=.62, color="#83898D")
        a.set_xticks(positions, labels)
        a.bar_label(bars, fmt="%.3f", padding=3, bbox=dict(fc="white", ec="none", pad=.6))
        panels.save(a, "Fig3/" + key)


def main_length_axis(description, ylabel):
    """Use the same plotting rectangle and correlation scale in Fig. 3C and 3D."""
    a = main_axis(description)
    panels.length_axis(a)
    a.set(ylabel=ylabel, ylim=(.25, 1), yticks=np.arange(3, 11) / 10)
    return a


def target_curves(activity, by_cell, matrix):
    """Score the same genomic-context prediction against both measurements in Fig. 3D."""
    subset = "library == 'agarwal' and cell == 'K562' and metric == 'Pearson'"
    genomic = subset + " and background == 'Genomic'"
    dnase = by_cell.query(genomic).set_index("M_bp", verify_integrity=True).estimate.sort_index()
    reporter = activity.query(genomic + " and readout == 'Direct DNase'").set_index(
        "M_bp", verify_integrity=True).minmax_estimate.sort_index()
    np.testing.assert_array_equal(dnase.index, 2**np.arange(11, 21))
    np.testing.assert_array_equal(dnase.index, reporter.index)
    pairs = matrix.query(subset).set_index(["M_bp", "variable"], verify_integrity=True)
    reference = pairs.loc[(dnase.index[0], "measured_DNase"), "measured_MPRA"]
    for length in (dnase.index[0], dnase.index[-1]):
        entry = pairs.loc[(length, "predicted_genomic")]
        np.testing.assert_allclose([dnase[length], reporter[length], reference],
                                   [entry.measured_DNase, entry.measured_MPRA,
                                    pairs.loc[(length, "measured_DNase"), "measured_MPRA"]], atol=1e-9)
    a = main_length_axis("Genomic context, Agarwal K562, two measured targets",
                         "Correlation with predicted DNase,\n" + panels.MEASURES[0])
    x = np.log2(dnase.index)
    a.plot(x, dnase, "o-", color=panels.GENOMIC_COLOR)
    a.plot(x, reporter, "s--", color=panels.GENOMIC_COLOR, mfc="white")
    a.axhline(reference, ls=":", color=panels.GRAY)
    for y, text in [(.74, "Measured DNase"), (.575, "Reporter activity"),
                    (.35, f"Measured DNase vs.\nreporter activity ({reference:.3f})")]:
        a.text(15.5, y, text, ha="center", va="center", color=panels.GRAY,
               bbox=dict(fc="white", ec="none", pad=.6),
               fontsize=rcParams["xtick.labelsize"])
    panels.save(a, "Fig3/targets")


def dnase_panels(activity, by_cell, matrix):
    if len(by_cell) != 420:
        raise ValueError("Fig. 3 requires the matched assay scores for both libraries.")
    random = by_cell.background.isin(RANDOM_BACKGROUNDS)
    if "aggregation" not in by_cell or not by_cell.loc[random, "aggregation"].eq("mean_prediction").all():
        raise ValueError("Fig. 3 requires correlations computed after averaging predictions.")
    target_curves(activity, by_cell, matrix)
    main = by_cell.query("library == 'agarwal' and cell == 'K562' and metric == 'Pearson'")
    a = main_length_axis("Agarwal K562, measured DNase at source loci, Pearson",
                         "Direct DNase vs.\nmeasured DNase, " + panels.MEASURES[0])
    panels.plot_backgrounds(a, main.assign(aggregation="single"), "estimate")
    panels.save(a, "Fig3/agarwal/dnase_K562_pearson")
