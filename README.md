# Input context and regulatory activity prediction

This repository contains the plotting code and source data for *Dissecting input context effects in long-context sequence-to-function models for short-sequence regulatory prediction*.

[Download the figure source data](https://raw.githubusercontent.com/maplecai/gfm_padding/main/figure_source_data.zip) · [Python dependencies](requirements.txt) · [File checksums](SHA256SUMS)

Run `redraw.py` to reproduce Figures 1–6, Figures S1–S3 and Supplementary Tables S1–S2. The ZIP contains 17 tab-separated tables and a `README.txt` that maps each panel to its source values.

## Reproduce the figures and tables

The reference environment used Linux, Python 3.12.11, TeX Live 2026 and Arial (regular and bold). Install XeLaTeX with the `standalone`, `graphicx` and `fontspec` packages. No GPU or model weights are needed.

```sh
git clone https://github.com/maplecai/gfm_padding.git
cd gfm_padding
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python redraw.py
```

If Arial is unavailable, install DejaVu Sans for both Matplotlib and XeLaTeX and use `python redraw.py --font "DejaVu Sans"` for the last step. The alternative font changes text widths and spacing.

The script reads the ZIP directly. It verifies the data checksum and the means across cell lines. It writes one PDF and one 400 dpi PNG per figure and the Excel workbook `Supplementary_Tables.xlsx` to `figures/`. Use `--out path/to/figures` to select another directory. Files with matching names are overwritten.

## Find a figure

| Figure | Output filename without extension | Data inside the ZIP |
| --- | --- | --- |
| 1 | `fig1` | Schematic drawn in Python |
| 2 | `fig2` | `Fig2/fig2_activity.tsv` for Agarwal K562 |
| 3 | `fig3` | `Fig3/` for A–D, `Fig2/fig2_activity.tsv` for the activity curve in D, and `Fig2/draws.tsv` for the individual draws in E–F |
| 4 | `fig4` | `Fig4/` for attention weights and embedding summaries |
| 5 | `fig5` | `Fig5/` for allele scores (A–B), Pearson correlations by element (C) and readout windows (D) |
| 6 | `fig6` | `Fig6/` for the Klein and PARM comparisons |
| S1 | `figS1` | `Fig2/fig2_activity.tsv`, Agarwal cell lines |
| S2 | `figS2` | `Fig2/fig2_activity.tsv`, Gosai cell lines |
| S3 | `figS3` | `Fig2/enformer.tsv`, Enformer predictions for Agarwal K562 |

The heatmaps show each cell line separately. Corresponding panels use the same color scale in both libraries. White cells indicate untested input lengths. The Excel sheets **S1 Agarwal** (159 rows) and **S2 Gosai** (156 rows) also give the unweighted means across the three cell lines. The workbook displays three decimal places and retains the underlying numeric values.

Figure S3 uses Enformer on the same 10,000 Agarwal sequences and chromosome splits as Figure 2. Each of the five strategies was tested at 11 input lengths from 256 to 196,608 bp. Panels A–B use the K562 DNase track and panels C–D use regression on all 5,313 human tracks.

## Interpret the random padding results

For both random strategies, `fig2_activity.tsv` reports the correlation after averaging five predictions per sequence. Each row of `draws.tsv` contains five single-draw correlations. The script computes their mean and sample standard deviation for Figure 3E–F.

## Scope and license

This release starts with the derived scores and statistics used in the figures. It excludes raw assay data, model inference and regression fitting. The [MIT license](LICENSE) applies to the plotting code. Third-party data, model weights and fonts remain subject to their respective terms.
