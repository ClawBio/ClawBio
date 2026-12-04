#!/usr/bin/env python3
"""Generate a deterministic, wholly synthetic PLINK demo."""
import argparse
from pathlib import Path

import numpy as np
import yaml
from scipy.special import expit, logit

from gwas_sim_genotypes import MAGIC, encode
from gwas_sim_simulate import CONFIG


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    rng = np.random.default_rng(41723)
    n, variants = 144, 3200
    ancestry = np.repeat([-1, 1], n // 2)
    base = logit(rng.uniform(.15, .45, variants))
    divergence = rng.normal(0, .35, size=variants)
    calls = rng.binomial(2, expit(base[:, None] + divergence[:, None] * ancestry))
    with (args.out / "demo.bed").open("wb") as handle:
        handle.write(MAGIC)
        encode(calls, handle)
    (args.out / "demo.bim").write_text("".join(
        f"{1 + i % 22}\tdemo_{i+1}\t0\t{1000 * (1 + i // 22)}\tA\tC\n"
        for i in range(variants)))
    (args.out / "demo.fam").write_text("".join(
        f"demo\tsynthetic_{i+1}\t0\t0\t{1 + i % 2}\t-9\n" for i in range(n)))
    config = yaml.safe_load(CONFIG.read_text())
    config["benchmark"]["repetitions"] = 3
    config["binary"]["prevalence"] = .35
    (args.out / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))


if __name__ == "__main__":
    main()
