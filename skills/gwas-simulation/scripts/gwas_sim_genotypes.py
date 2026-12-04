"""Variant-major PLINK BED I/O and genotype-only QC."""
from pathlib import Path

import numpy as np
import pandas as pd

BIM = "chrom id cm pos a1 a2".split()
FAM = "FID IID father mother sex legacy".split()
MAGIC = bytes([108, 27, 1])


class Bed:
    def __init__(self, prefix):
        self.prefix = Path(prefix)
        self.fam = pd.read_csv(str(prefix) + ".fam", sep=r"\s+", names=FAM,
                               dtype=str, keep_default_na=False)
        self.bim = pd.read_csv(str(prefix) + ".bim", sep=r"\s+", names=BIM,
                               dtype={"chrom": str, "id": str}, keep_default_na=False)
        self.n = len(self.fam)
        self.width = (self.n + 3) // 4
        path = Path(str(prefix) + ".bed")
        with path.open("rb") as source:
            if source.read(3) != MAGIC:
                raise ValueError("Expected a variant-major PLINK BED")
        if path.stat().st_size != 3 + len(self.bim) * self.width:
            raise ValueError("BED size disagrees with BIM/FAM")
        self.packed = np.memmap(path, dtype=np.uint8, mode="r", offset=3,
                                shape=(len(self.bim), self.width))

    def read(self, variants, samples=None):
        packed = self.packed[variants]
        codes = ((packed[:, :, None] >> np.arange(0, 8, 2, dtype=np.uint8)) & 3)
        calls = np.array([2, -1, 1, 0], np.int8)[codes.reshape(len(packed), -1)[:, :self.n]]
        return calls if samples is None else calls[:, samples]

    def export(self, prefix, variants, samples, sex):
        prefix.parent.mkdir(parents=True, exist_ok=True)
        fam = self.fam.iloc[samples].copy()
        fam["sex"] = sex
        fam["legacy"] = "-9"
        for parent in ("father", "mother"):
            ids = set(zip(fam.FID, fam.IID))
            fam[parent] = [p if (f, p) in ids else "0" for f, p in zip(fam.FID, fam[parent])]
        self.bim.iloc[variants].to_csv(str(prefix) + ".bim", sep="\t", index=False, header=False)
        fam.to_csv(str(prefix) + ".fam", sep="\t", index=False, header=False)
        with open(str(prefix) + ".bed", "wb") as target:
            target.write(MAGIC)
            for idx in chunks(variants):
                encode(self.read(idx, samples), target)


def encode(calls, target):
    codes = np.array([1, 3, 2, 0], np.uint8)[calls + 1]
    codes = np.pad(codes, ((0, 0), (0, (-calls.shape[1]) % 4)))
    packed = np.bitwise_or.reduce(codes.reshape(len(calls), -1, 4)
                                  << np.arange(0, 8, 2, dtype=np.uint8), axis=2)
    target.write(packed.tobytes())


def chunks(indices, size=8192):
    for start in range(0, len(indices), size):
        yield indices[start:start + size]


def frequency(calls):
    observed = calls >= 0
    return np.maximum(calls, 0).sum(axis=1) / (2 * observed.sum(axis=1).clip(1))


def impute(calls):
    return np.where(calls >= 0, calls, 2 * frequency(calls)[:, None])


def eligible(bed, samples, cfg):
    bim = bed.bim
    candidates = np.flatnonzero(
        bim.chrom.isin(map(str, range(1, 23))) & (bim.pos > 0)
        & bim.a1.isin(list("ACGT")) & bim.a2.isin(list("ACGT")) & (bim.a1 != bim.a2)
        & ~bim.id.isin(["", ".", "0"]) & ~bim.id.duplicated(keep=False)
        & ~bim.duplicated(["chrom", "pos"], keep=False)
    )
    good = []
    for idx in chunks(candidates):
        calls = bed.read(idx, samples)
        freq = frequency(calls)
        good.append(idx[(np.minimum(freq, 1 - freq) >= cfg["min_maf"])
                        & ((calls < 0).mean(axis=1) <= cfg["max_variant_missing"])])
    return candidates, np.concatenate(good)


def prune(bed, variants, samples, cfg, rng):
    chosen = rng.choice(variants, min(len(variants), cfg["pca_candidates"]), replace=False)
    meta = bed.bim.iloc[chosen]
    order = np.lexsort((meta.pos, meta.chrom))
    chosen = chosen[order]
    chrom = meta.chrom.to_numpy()[order]
    pos = meta.pos.to_numpy()[order]
    dosage = impute(bed.read(chosen, samples))
    dosage -= dosage.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(dosage, axis=1)
    dosage /= norm.clip(1e-12)[:, None]
    kept = []
    start = 0
    for i, row in enumerate(dosage):
        while start < len(kept) and (chrom[kept[start]] != chrom[i]
                                    or pos[i] - pos[kept[start]] > cfg["ld_window_bp"]):
            start += 1
        if norm[i] > 0 and not np.any((dosage[kept[start:]] @ row)**2 > cfg["ld_r2"]):
            kept.append(i)
    return chosen[kept]


def king(calls):
    het = (calls == 1).astype(float)
    hom0 = (calls == 0).astype(float)
    hom2 = (calls == 2).astype(float)
    het_observed = het.T @ (calls >= 0)
    lower = np.minimum(het_observed, het_observed.T)
    opposed = hom0.T @ hom2
    numerator = lower - (het_observed + het_observed.T) / 2 + het.T @ het - 2 * (opposed + opposed.T)
    # Between-family KING robust estimator, using the smaller heterozygote count.
    return np.divide(numerator, 2 * lower, out=np.full_like(lower, np.nan), where=lower > 0)


def unrelated(bed, samples, kinship, cutoff):
    fam = bed.fam.iloc[samples]
    ids = {(f, i): idx for idx, (f, i) in enumerate(zip(fam.FID, fam.IID))}
    edges = set(zip(*np.where(np.triu(kinship >= cutoff, 1))))
    for child, (f, father, mother) in enumerate(zip(fam.FID, fam.father, fam.mother)):
        for parent in (father, mother):
            if parent != "0" and (f, parent) in ids:
                edges.add(tuple(sorted((child, ids[f, parent]))))
    remaining = np.ones(len(samples), dtype=bool)
    active = set(edges)
    while active:
        degree = np.bincount(np.array(sorted(active)).ravel(), minlength=len(samples))
        remove = int(np.argmax(degree))
        remaining[remove] = False
        active = {edge for edge in active if remove not in edge}
    return samples[remaining], sorted(edges)


def pca(calls):
    matrix = impute(calls)
    freq = frequency(calls)
    matrix = (matrix - 2 * freq[:, None]) / np.sqrt(2 * freq * (1 - freq)).clip(1e-12)[:, None]
    _, vec = np.linalg.eigh(matrix.T @ matrix)
    pcs = vec[:, -10:][:, ::-1].copy()
    sign = np.sign(pcs[np.abs(pcs).argmax(axis=0), np.arange(10)])
    return pcs * sign * np.sqrt(len(pcs))
