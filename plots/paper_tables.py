SATMUT_N = 15576


METRICS = ["Pearson", "Spearman"]


READS = ["Direct DNase", "Output-fitted", "Embedding-fitted"]


READ_LABELS = ["Direct DNase", "Output regression", "Embedding regression"]


LIBS = ["agarwal", "gosai"]


CONDITIONS = [("agarwal", c) for c in ["HepG2", "K562", "WTC11"]] + [
              ("gosai", c) for c in ["HepG2", "K562", "SK-N-SH"]]


RANDOM_BACKGROUNDS = ("Random ACGT", "Random genomic")

SHORT, LONG = 2048, 1048576
