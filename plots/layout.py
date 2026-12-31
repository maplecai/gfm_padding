from contextlib import closing
import shutil
from string import ascii_uppercase
import subprocess
import pypdfium2 as pdf
import paper_artboards as art
from fig1_schematics import draw_fig1a_panel, draw_fig1b_panel, draw_fig1c_panel

FIG4_CURVES = [('paired_cosine', 'Centered cosine\nsimilarity to 2 kb'),
 ('total_variance', 'Total embedding\nvariance'),
 ('effective', 'Effective\ndimensionality')]

ROWS = {1: [('measurements', 'framework'), ('backgrounds',)],
 2: [('Fig2/overview/agarwal_K562/direct_pearson',
      'Fig2/overview/agarwal_K562/direct_spearman'),
     ('Fig2/overview/agarwal_K562/outputs_pearson',
      'Fig2/overview/agarwal_K562/outputs_spearman'),
     ('Fig2/overview/agarwal_K562/embeddings_pearson',
      'Fig2/overview/agarwal_K562/embeddings_spearman')],
 3: [('Fig3/direct_resolution', 'Fig3/readouts'),
     ('Fig3/agarwal/dnase_K562_pearson', 'Fig3/targets'),
     ('Fig3/draws_acgt', 'Fig3/draws_genomic')],
 4: [('Fig4/profile', 'Fig4/paired_cosine'),
     ('Fig4/total_variance', 'Fig4/effective')],
 5: [('Fig5/alleles_N', 'Fig5/alleles_genomic'),
     ('Fig5/effects_pearson', 'Fig5/windows')],
 6: [('Fig6/klein_profile', 'Fig6/top_length'),
     ('Fig6/pooled_K562', 'Fig6/within_K562'),
     ('Fig6/length_K562',)],
 'S1': [('Fig2/S1/direct_pearson', 'Fig2/S1/direct_spearman'),
        ('Fig2/S1/outputs_pearson', 'Fig2/S1/outputs_spearman'),
        ('Fig2/S1/embeddings_pearson', 'Fig2/S1/embeddings_spearman')],
 'S2': [('Fig2/S2/direct_pearson', 'Fig2/S2/direct_spearman'),
        ('Fig2/S2/outputs_pearson', 'Fig2/S2/outputs_spearman'),
        ('Fig2/S2/embeddings_pearson', 'Fig2/S2/embeddings_spearman')],
 'S3': [('Fig2/S3/direct_pearson', 'Fig2/S3/direct_spearman'),
        ('Fig2/S3/outputs_pearson', 'Fig2/S3/outputs_spearman')]}

KEYS = {2: ('Fig2/key_overview_agarwal',),
 3: ('Fig2/key_overview_agarwal', 'Fig3/key_draws'),
 4: ('Fig4/key_inputs', 'Fig4/key_length'),
 5: ('Fig5/key_length', 'Fig5/key_context'),
 6: ('Fig6/key_klein_context',
     'Fig6/key_lengths',
     'Fig6/key_metrics',
     'Fig6/key_measured'),
 'S3': ('Fig2/S3/key',)}

SOURCE = {3: ('agarwal', 'K562')}

def design():
    """Editable vector study-design panels (A: 70x80 mm, B: 90x80 mm, C: 175x60 mm)."""
    art.save(draw_fig1a_panel(), "measurements")
    art.save(draw_fig1b_panel(), "framework")
    art.save(draw_fig1c_panel(), "backgrounds")


def typeset(work, stem, source):
    (work / (stem+".tex")).write_text(source)
    run = subprocess.run(["xelatex", "-halt-on-error", "-interaction=nonstopmode", stem+".tex"],
                         cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
    if run.returncode or "Missing character:" in run.stdout:
        raise RuntimeError(run.stdout[-2400:])


def picture(number, *, side_keys=False):
    """Two columns of 5 mm labels and 80 mm artboards, with a 10 mm gap."""
    def image(key):
        return rf"\panelimage{{panels/{art.EXPORT_NAMES[key]}.pdf}}"

    def stack(keys):
        return r"\begin{tabular}[t]{@{}c@{}}" + r"\\".join(keys) + r"\end{tabular}"

    # Place each group of legends with its panels, including in the Illustrator sheets.
    legends = [image(k) for k in KEYS.get(number, ())]
    last = len(ROWS[number]) - 1
    if number == 3:
        by_row = {1: legends[:1], last: legends[1:]}
    elif number == 5:
        by_row = {last: legends}
    elif number == 6:
        by_row = {0: legends[:2], last: legends[2:]}
    elif number == 4 or (number in SOURCE and number != 3):
        by_row = {0: legends}
    else:
        by_row = {last // 2 if side_keys else last: legends}
    side_column = ""
    rows = []
    letters = iter(ascii_uppercase)
    for i, pair in enumerate(ROWS[number]):
        cells = []
        for key in pair:
            letter = next(letters)
            # Place the baseline 4 mm below the artboard top without changing row height.
            label = rf"\raisebox{{\dimexpr 1em-4mm\relax}}[0mm][0mm]{{{letter}}}"
            cells.append(rf"\makebox[5mm][l]{{\hspace{{1mm}}{label}}}{image(key)}")
        row = " & ".join(cells)
        keys = by_row.get(i, [])
        if pair == ("backgrounds",):
            # One 5 mm letter column and a 175 mm plot span the two panel columns.
            row = r"\multicolumn{2}{c}{" + row + "}"
        elif len(pair) == 1:
            key_block = stack(keys)
            if number == 6:
                # Center the legends alongside the last 60 mm panel.
                key_block = r"\raisebox{\dimexpr 1em-30mm+(\depth-\height)/2\relax}{" + key_block + "}"
            row += " & " + key_block
        elif len(keys) == 2:
            row += r"\\" + " & ".join(r"\hspace{5mm}" + key for key in keys)
        elif keys and side_keys:
            side_column = r"@{\hspace{5mm}}l"
            row += " & " + keys[0]
        elif keys:
            row += r"\\\multicolumn{2}{c}{" + keys[0] + "}"
        rows.append(row)
    columns = r"c@{\hspace{10mm}}c" + side_column
    body = (r"\\\noalign{\vskip 5mm}" + "\n").join(rows)
    return "\n".join([r"\begin{tabular}{" + columns + "}", body, r"\end{tabular}"])


def sheets(work, stem, numbers, *, side_keys, figures=None, font="Arial"):
    if not (work / "panels").exists():
        (work / "panels").symlink_to((art.DEST / "figures").resolve(), target_is_directory=True)
    tex = [r"\documentclass[multi=gridpage,border=0mm]{standalone}",
           r"\usepackage{graphicx,fontspec}\setmainfont{" + font + "}",
           r"\newenvironment{gridpage}{}{}",
           r"\newcommand{\panelimage}[1]{\raisebox{\dimexpr 1em-\height\relax}{\includegraphics{#1}}}",
           r"\setlength{\tabcolsep}{0mm}",
           r"\begin{document}\fontsize{12bp}{14bp}\selectfont\bfseries"]
    for i in numbers:
        grid = picture(i, side_keys=side_keys)
        tex.append(r"\begin{gridpage}" + grid + r"\end{gridpage}")
    tex.append(r"\end{document}")
    typeset(work, stem, "\n".join(tex))
    path = work / (stem+".pdf")
    with closing(pdf.PdfDocument(path)) as doc:
        assert len(doc) == len(numbers)
        if not side_keys:
            doc[0].render(scale=art.DPI / 72).to_pil().save(
                figures / (stem+".png"), dpi=(art.DPI, art.DPI))
    shutil.copyfile(path, (art.DEST if side_keys else figures) / path.name)
    print(stem, flush=True)
