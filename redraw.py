"""Reproduce Figures 1–6, Figures S1–S3 and Tables S1–S2 from the archived data."""
import argparse
from hashlib import sha256
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "plots"))
import layout
import supplement
import paper_artboards as art
import plot_illustrator_panels as panels
import fig3_source_dnase as accessibility
from fig4_attention_profiles import attention_profile
from fig6_fragments import fragment_panels


def activity(table, draws):
    """Figure 2 and the five-draw comparison in Figure 3E–F."""
    keys = ["library", "cell", "readout", "background", "M_bp", "metric"]
    scores = table[table.cell != "Mean"].melt(
        id_vars=keys[:-1] + ["draws"], value_vars=["Pearson", "Spearman"],
        var_name="metric", value_name="minmax_estimate")
    main = scores.query("library == 'agarwal' and cell == 'K562'")
    panels.activity_curves(main)
    art.agarwal_overview_legend()

    # A correlation after averaging predictions cannot be recovered by averaging correlations.
    single = draws.set_index(keys, verify_integrity=True).sort_index()
    averaged = scores[scores.draws == 5].set_index(keys, verify_integrity=True).sort_index()
    pd.testing.assert_index_equal(single.index, averaged.index)
    assert single.shape == (720, 5) and np.isfinite(single.to_numpy()).all()
    summary = averaged.rename(columns={"minmax_estimate": "mean_prediction"})
    summary["mean_correlation"] = single.mean(axis=1)
    summary["sd"] = single.std(axis=1)
    individual = draws.melt(id_vars=keys, var_name="condition", value_name="minmax_estimate")
    panels.random_draws(individual, summary.reset_index())
    return main


def variants(read):
    data = read("Fig5/alleles")
    paired = read("Fig5/paired").set_index(["metric", "Element"], verify_integrity=True)
    tracks = paired.loc["pearson", ["gene", "snvs"]].rename(columns={"gene": "locus"})
    counts = data.groupby("Element").size()
    np.testing.assert_array_equal(counts.reindex(tracks.index), tracks.snvs)
    panels.variant_panels(data, tracks, paired)
    panels.window_panel(read("Fig5/sensitivity"))


def render(archive, output, font):
    def read(name):
        with archive.open(name + ".tsv") as handle:
            return pd.read_table(handle)

    # Only the published panels and legends are written to the temporary directory.
    names = {key: key for rows in layout.ROWS.values() for row in rows for key in row}
    names.update({key: key for legends in layout.KEYS.values() for key in legends})
    with TemporaryDirectory() as temp:
        work = Path(temp)
        art.configure(work / "artboards", names)
        matplotlib.rcParams["font.family"] = [font]
        layout.design()
        table = read("Fig2/fig2_activity")
        supplement.benchmark(table, output)
        supplement.enformer(read("Fig2/enformer"))
        main = activity(table, read("Fig2/draws"))
        accessibility.resolution_panels(read("Fig3/side_by_side"), read("Fig3/comparison"))
        accessibility.dnase_panels(main, read("Fig3/dnase_by_cell"), read("Fig3/correlation_matrices"))
        attention_profile(read("Fig4/length_attention"))
        panels.embedding_panels("Fig4/", ["agarwal"], layout.FIG4_CURVES, read("Fig4/geometry"),
                                None, height_mm=60)
        variants(read)
        fragment_panels(read("Fig6/klein_profile"), read("Fig6/klein_lengths"), read("Fig6/parm"),
                        read("Fig6/parm_contrasts_main"))
        assert set(names) == {entry[0] for entry in art.manifest}
        for number in layout.ROWS:
            layout.sheets(work, f"fig{number}", [number], side_keys=False, figures=output, font=font)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "figures")
    parser.add_argument("--font", choices=["Arial", "Liberation Sans", "DejaVu Sans"], default="Arial")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O to enable data checks.")
    if not shutil.which("xelatex"):
        raise SystemExit("XeLaTeX is required. See README.md.")
    font_manager.findfont(font_manager.FontProperties(family=[args.font]), fallback_to_default=False)
    path = ROOT / "figure_source_data.zip"
    expected = next(line.split()[0] for line in (ROOT / "SHA256SUMS").read_text().splitlines()
                    if line.endswith("  " + path.name))
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit("The source data do not match this version of the code.")
    args.out.mkdir(parents=True, exist_ok=True)
    with ZipFile(path) as archive:
        render(archive, args.out.resolve(), args.font)


if __name__ == "__main__":
    main()
