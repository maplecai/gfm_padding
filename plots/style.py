import matplotlib.pyplot as plt
import seaborn as sns

NATURE_COLORS = {
    "black": "#000000",
    "orange": "#e69f00",
    "sky_blue": "#56b4e9",
    "bluish_green": "#009e73",
    "yellow": "#f0e442",
    "blue": "#0072b2",
    "vermillion": "#d55e00",
    "reddish_purple": "#cc79a7",
}


NATURE_PALETTE = tuple(NATURE_COLORS.values())


PLOT_CONTEXT = "paper"


PLOT_DPI = 400


def set_plot_style(*, context=PLOT_CONTEXT):
    """Apply the shared theme using the requested Seaborn context."""
    plt.rcdefaults()
    sns.set_theme(context=context, style="whitegrid", font="Arial", palette=NATURE_PALETTE, rc={
        "mathtext.fontset": "stix",
        "pdf.fonttype": 42,
        "figure.dpi": PLOT_DPI,
        "savefig.dpi": PLOT_DPI,
        "savefig.bbox": None,
    })
