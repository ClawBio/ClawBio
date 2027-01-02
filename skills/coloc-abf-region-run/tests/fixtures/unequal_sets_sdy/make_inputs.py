"""Write the unequal-variant-set inputs for capture_r_reference_unequal_sets.R.

Two quantitative traits share 100 variants; trait 1 also measures 200 of its own and
trait 2 50 of its own. The shared rows are drawn with sdY 0.3 and each trait's own rows
with sdY 1.0, so an sdY estimated over the shared rows differs from one estimated over
the whole file, which is what R coloc does. Run from this directory:

    python make_inputs.py .
"""

import sys

import numpy as np

rng = np.random.default_rng(7)
out_dir = sys.argv[1]
N = 10000


def rows(ids, maf, sdy, signal):
    se = sdy / np.sqrt(2 * N * maf * (1 - maf))
    beta = rng.normal(0, se) + signal * se
    return [(i, 1, 100 + k, "A", "G", b, s, m, N)
            for k, (i, b, s, m) in enumerate(zip(ids, beta, se, maf))]


def write(path, recs):
    with open(path, "w") as f:
        f.write("variant_id\tchromosome\tposition\tref\talt\tbeta\tse\teaf\tn\n")
        for i, c, _, r, a, b, s, m, n in recs:
            pos = int(i.split("_")[1])
            f.write(f"{i}\t{c}\t{pos}\t{r}\t{a}\t{b:.17g}\t{s:.17g}\t{m:.17g}\t{n}\n")


shared = [f"1_{100 + k}_A_G" for k in range(100)]
own_1 = [f"1_{1000 + k}_A_G" for k in range(200)]
own_2 = [f"1_{5000 + k}_A_G" for k in range(50)]
maf_shared = rng.uniform(0.05, 0.5, 100)
signal = np.zeros(100)
signal[40] = 5
write(f"{out_dir}/trait1.tsv", rows(shared, maf_shared, 0.3, signal)
      + rows(own_1, rng.uniform(0.05, 0.5, 200), 1.0, np.zeros(200)))
write(f"{out_dir}/trait2.tsv", rows(shared, maf_shared, 0.3, signal)
      + rows(own_2, rng.uniform(0.05, 0.5, 50), 1.0, np.zeros(50)))
