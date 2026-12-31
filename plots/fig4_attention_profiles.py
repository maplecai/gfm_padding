import numpy as np
import paper_artboards as art

def attention_profile(table):
    """Mean attention per 128 bp key. Each successive input spans eight times as many keys."""
    a = art.sheet(60).subplots()
    styles = {2048: ("2 kb", "#70A8CD"), 16384: ("16 kb", art.N_COLOR), 131072: ("131 kb", "#003452")}
    entries = []
    for m, (label, color) in styles.items():
        data = table[table.M_bp == m]
        np.testing.assert_array_equal(data.position_bp, np.arange(64, m, 128) - m // 2)
        np.testing.assert_allclose(data.readout.sum(), 1, rtol=0, atol=5e-6)
        assert data.readout.gt(0).all()
        a.plot(data.position_bp / 1000, 100 * data.readout, color=color, lw=1.35)
        entries.append((label, color, "", color, "-"))
    a.set_xscale("symlog", base=2, linthresh=1, linscale=1.5)
    ticks = [-64, -8, -1, 0, 1, 8, 64]
    a.set_xticks(ticks, [str(x).replace("-", "−") for x in ticks])
    a.set_yscale("log")
    a.set_yticks([.1, 1, 10], ["0.1", "1", "10"])
    a.set(label="Agarwal, mean attention per 128 bp bin with N padding",
          xlabel="Position relative to center (kb)", ylabel="Mean attention\nweight (%)")
    a.minorticks_off()
    art.save(a, "Fig4/profile")
    art.legend("Fig4/key_inputs", entries, ncols=3, title=art.N_PADDING)
