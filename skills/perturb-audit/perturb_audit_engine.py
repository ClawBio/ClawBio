"""Independent numerical engine for Perturbation Response Audit.

Default programmatic behavior preserves the legacy CRISPRi contract. The public
adapter supplies explicit generic eligibility, biological identity and condition
policy. Historical target_gene/cell_line names are internal signature/context
IDs in generic mode; original modalities are retained. See references/ for the
methodology. No originating project or ClawBio import is required here.
"""

from __future__ import annotations

import hashlib
import heapq
import json
from collections.abc import Callable, Sequence
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import rankdata

SOURCE_COMMIT = "991e0e9e9ae914451d691bf28690336794a72a71"
SOURCE_PATH = "src/vcc2026/data/assemble.py"
PRESERVED_CORE_SHA256 = "6a7aa6734ff4dcd352bc3cf72bc1819a1b180f824a45f1904fc8118916330285"

# BEGIN AUDIT ENGINE. Deliberately refactored from the fingerprinted extraction.

# Paired-source agreement and signed attenuation diagnostics.
METRICS = ("cosine", "spearman", "sign_agreement", "magnitude_ratio")
PAIR_KEYS = ["tier", "view", "source_left", "source_right", "target_gene"]


def _reference_contexts(contexts):
    """Neutral inclusion policy; the legacy exclusion flag is compatibility only."""
    return contexts.loc[contexts.include] if "include" in contexts else contexts.loc[~contexts.is_challenge.astype(bool)]


def _paired_metadata(effects, contexts, *, compatibility_mode="legacy_crispri",
                     eligible_modalities=None, pairing_policy="legacy"):
    if compatibility_mode not in {"legacy_crispri", "generic"}:
        raise ValueError("Unknown compatibility mode")
    required = {"source", "cell_line", "target_gene", "modality"}
    if compatibility_mode == "legacy_crispri":
        required.add("target_type")
    if not required <= set(effects):
        raise ValueError(f"Missing paired-comparison metadata: {sorted(required - set(effects))}")
    keys = ["source", "cell_line", "target_gene"]
    if effects[keys].isna().any().any() or effects.duplicated(keys).any():
        raise ValueError("Paired comparison requires unique nonmissing effect keys")
    meta = effects[keys].copy().reset_index(drop=True)
    meta["effect_row"] = np.arange(len(meta))
    if compatibility_mode == "legacy_crispri":
        keep = effects.modality.eq("crispri").to_numpy() & effects.target_type.eq("gene").to_numpy()
    else:
        if not eligible_modalities or pairing_policy not in {"same_condition", "cross_biology_any_condition"}:
            raise ValueError("Generic comparisons require explicit eligibility and pairing policy")
        keep = effects.modality.isin(eligible_modalities).to_numpy(copy=True)
    columns = [c for c in effects if c.startswith("delta_")]
    measured = np.zeros(len(effects), bool)
    # Bounded masks avoid allocating a second full rows x genes Boolean matrix.
    for start in range(0, len(effects), 256):
        block = effects.iloc[start : start + 256][columns].to_numpy()
        if np.isinf(block).any():
            raise ValueError("Infinite perturbation deltas")
        measured[start : start + len(block)] = np.isfinite(block).any(axis=1)
    lookup = {}
    baseline_available = {}
    if contexts is not None and len(contexts):
        reference = _reference_contexts(contexts)
        if reference.duplicated(["source", "cell_line"]).any():
            raise ValueError("Ambiguous baseline context keys")
        lookup = {
            (r.source, r.cell_line): r.context if pd.notna(r.context) else r.cell_line
            for r in reference.itertuples()
        }
        baseline_columns = [c for c in reference if c.startswith("baseline_fraction_")]
        for _, row in reference.iterrows():
            usable = row.get("baseline_usable", True)
            baseline_available[(row.source, row.cell_line)] = (
                pd.notna(usable) and bool(usable) and row[baseline_columns].notna().any()
            )
    meta["context"] = [
        lookup.get((s, line), line)
        for s, line in meta[["source", "cell_line"]].itertuples(index=False, name=None)
    ]
    if compatibility_mode == "generic":
        explicit = contexts.set_index(["source", "cell_line"])
        for field in ("biological_id", "condition_id"):
            meta[field] = [explicit.loc[(s, c), field] for s, c in
                           meta[["source", "cell_line"]].itertuples(index=False, name=None)]
        meta["biological_line"] = meta.biological_id
        meta["pairing_policy"] = pairing_policy
        included = set(reference[["source", "cell_line"]].itertuples(index=False, name=None))
        keep &= np.array([(s, c) in included for s, c in
                          meta[["source", "cell_line"]].itertuples(index=False, name=None)])
    else:
        meta["biological_line"] = meta.context.astype(str).str.partition("::")[0]
    meta["baseline_available"] = [
        baseline_available.get((s, line), False)
        for s, line in meta[["source", "cell_line"]].itertuples(index=False, name=None)
    ]
    meta = meta.loc[keep & measured].reset_index(drop=True)
    if meta.duplicated(["source", "context", "target_gene"]).any():
        raise ValueError("Resolved aliases produce multiple effects for one source/context/target")
    exclusions = pd.DataFrame(
        [
            dict(
                reason=("Not gene-targeting CRISPRi (no tier restriction)" if compatibility_mode == "legacy_crispri"
                        else "Excluded intervention type or context"), n_rows=int((~keep).sum())
            ),
            dict(
                reason="Eligible rows without measured effects",
                n_rows=int((keep & ~measured).sum()),
            ),
        ]
    )
    return meta, columns, exclusions


def paired_source_availability(
    effects: pd.DataFrame, contexts: pd.DataFrame | None = None, **metadata_options
) -> dict[str, Any]:
    """Count answerable source/target/line pair keys before any agreement analysis.

    A: same resolved biological line AND full context label. B: different
    biological lines. Same-line/different-condition comparisons are excluded
    explicitly, rather than misclassified as technical replication or Tier B.
    Counts refer to context pairs; distinct target counts are reported separately.
    """
    meta, columns, exclusions = _paired_metadata(effects, contexts, **metadata_options)
    groups = {s: g for s, g in meta.groupby("source", sort=True)}
    rows = []
    tier_targets: dict[str, set[str]] = {"A": set(), "B": set()}
    source_targets = {
        s: {t: part for t, part in g.groupby("target_gene", sort=False)} for s, g in groups.items()
    }
    for left, right in combinations(sorted(groups), 2):
        a, b = groups[left], groups[right]
        shared = sorted(set(a.target_gene) & set(b.target_gene))
        counts = {"A": 0, "B": 0}
        targets: dict[str, set[str]] = {"A": set(), "B": set()}
        baseline_counts = {"A": 0, "B": 0}
        mismatches = 0
        la, rb = source_targets[left], source_targets[right]
        for target in shared:
            x, y = la[target], rb[target]
            same_line = (
                x.biological_line.to_numpy()[:, None] == y.biological_line.to_numpy()[None, :]
            )
            same_context = x.context.to_numpy()[:, None] == y.context.to_numpy()[None, :]
            cross = ~same_line
            if "pairing_policy" in x and x.pairing_policy.iloc[0] == "same_condition":
                cross &= x.condition_id.to_numpy()[:, None] == y.condition_id.to_numpy()[None, :]
            na, nb = int((same_line & same_context).sum()), int(cross.sum())
            known_baseline = (
                x.baseline_available.to_numpy(bool)[:, None]
                & y.baseline_available.to_numpy(bool)[None, :]
            )
            baseline_counts["A"] += int((same_line & same_context & known_baseline).sum())
            baseline_counts["B"] += int((cross & known_baseline).sum())
            counts["A"] += na
            counts["B"] += nb
            if na:
                targets["A"].add(target)
                tier_targets["A"].add(target)
            if nb:
                targets["B"].add(target)
                tier_targets["B"].add(target)
            mismatches += int((same_line & ~same_context).sum())
        rows.append(
            dict(
                source_left=left,
                source_right=right,
                n_shared_targets=len(shared),
                n_pairs_A=counts["A"],
                n_pairs_B=counts["B"],
                n_targets_A=len(targets["A"]),
                n_targets_B=len(targets["B"]),
                n_pairs_with_baselines_A=baseline_counts["A"],
                n_pairs_with_baselines_B=baseline_counts["B"],
                n_same_line_context_mismatch=mismatches,
            )
        )
    availability = pd.DataFrame(
        rows,
        columns=[
            "source_left",
            "source_right",
            "n_shared_targets",
            "n_pairs_A",
            "n_pairs_B",
            "n_targets_A",
            "n_targets_B",
            "n_pairs_with_baselines_A",
            "n_pairs_with_baselines_B",
            "n_same_line_context_mismatch",
        ],
    )
    totals = pd.DataFrame(
        [
            dict(
                tier=tier,
                n_context_pairs=int(availability[f"n_pairs_{tier}"].sum()),
                n_source_pairs=int(availability[f"n_pairs_{tier}"].gt(0).sum()),
                n_distinct_targets=len(tier_targets[tier]),
                n_pairs_with_baselines=int(availability[f"n_pairs_with_baselines_{tier}"].sum()),
            )
            for tier in ("A", "B")
        ]
    )
    return dict(
        availability=availability,
        tier_totals=totals,
        metadata=meta,
        delta_columns=columns,
        exclusions=exclusions,
    )


def _center_comparison_vectors(x, y, col_left, col_right, centering):
    """Transform only the actual common, expressed comparison gene axis."""
    if centering == "raw":
        return x, y
    if centering in {"target_centered", "double_centered", "col_orthogonal"}:
        if col_left is None or col_right is None:
            raise ValueError("Context column means are required for this centering")
        if centering == "col_orthogonal":
            transformed = []
            for v, mu in ((x, col_left), (y, col_right)):
                # The residual PCA lives in the row-centered gene space.
                # Remove the row offset before projecting onto col-grand.
                v = v - v.mean() if len(v) else v
                mu = mu - mu.mean() if len(mu) else mu
                denom = float(np.sum(mu * mu))
                transformed.append(v - np.sum(v * mu) / denom * mu if denom else v)
            return tuple(transformed)
        x, y = x - col_left, y - col_right
    if centering in {"gene_centered", "double_centered"}:
        x = x - x.mean() if len(x) else x
        y = y - y.mean() if len(y) else y
    elif centering != "target_centered":
        raise ValueError(f"Unknown centering: {centering}")
    return x, y


def centering_diagnostic(
    effects,
    *,
    metadata=None,
    values=None,
    seed=0,
    compute_pca=True,
    pca_parallel_threshold=0.8,
):
    """Raw-energy ANOVA and residual PC1, with bounded working arrays.

    Row energy includes the grand mean; column energy uses col-grand. On
    column-constant missingness these and the interaction are orthogonal.
    For irregular NaNs, measured-entry nanmeans give an approximate ANOVA:
    persist the actual residual energy and the closure error, not a forced sum.
    Missing entries are mean-imputed only inside the residual PCA operator.
    """
    from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, svds

    if not 0 <= pca_parallel_threshold <= 1:
        raise ValueError("PCA alignment threshold must be in [0,1]")
    if metadata is None:
        metadata = paired_source_availability(effects)["metadata"]
    columns = [c for c in effects if c.startswith("delta_")]
    genes = [c.removeprefix("delta_") for c in columns]
    values = effects[columns].to_numpy() if values is None else values
    block_rows, row_rows, projection_rows, means_rows, pc_rows = [], [], [], [], []
    column_lookup = {}
    for (source, line), group in metadata.groupby(["source", "cell_line"], sort=True):
        indices = group.effect_row.to_numpy(int)
        n, g = len(indices), len(genes)
        counts = np.zeros(g, int)
        sums = np.zeros(g)
        observed_row_sums = np.zeros(g)
        row_means = np.full(n, np.nan)
        row_counts = np.zeros(n, int)
        raw_ss = 0.0
        for start in range(0, n, 512):
            x = values[indices[start : start + 512]].astype(float, copy=False)
            valid = np.isfinite(x)
            z = np.where(valid, x, 0)
            rc = valid.sum(axis=1)
            rm = np.divide(z.sum(axis=1), rc, out=np.full(len(x), np.nan), where=rc > 0)
            row_means[start : start + len(x)], row_counts[start : start + len(x)] = rm, rc
            counts += valid.sum(axis=0)
            sums += z.sum(axis=0)
            observed_row_sums += np.sum(valid * np.nan_to_num(rm)[:, None], axis=0)
            raw_ss += float(np.sum(z * z))
        n_obs = int(counts.sum())
        grand = float(sums.sum() / n_obs) if n_obs else np.nan
        col = np.divide(sums, counts, out=np.full(g, np.nan), where=counts > 0)
        column_lookup[(source, line)] = col
        constant = bool(np.all((counts == 0) | (counts == n)))
        row_ss = float(np.nansum(row_counts * row_means**2))
        col_ss = float(np.nansum(counts * (col - grand) ** 2))
        grand_ss = float(n_obs * grand**2)
        residual_col_mean = grand - np.divide(
            observed_row_sums, counts, out=np.zeros(g), where=counts > 0
        )
        measured_columns = np.flatnonzero(counts > 0)
        interaction_ss, pca_ss = 0.0, 0.0
        targets = group.target_gene.tolist()
        for start in range(0, n, 512):
            x = values[indices[start : start + 512]].astype(float, copy=False)
            valid = np.isfinite(x)
            rm = row_means[start : start + len(x)]
            residual = np.where(valid, x - rm[:, None] - col[None, :] + grand, 0)
            interaction_ss += float(np.sum(residual * residual))
            pca_residual = np.where(valid, residual - residual_col_mean[None, :], 0)
            pca_ss += float(np.sum(pca_residual * pca_residual))
            mu = np.where(valid, col, 0)
            z = np.where(valid, x, 0)
            denominator = np.sum(mu * mu, axis=1)
            coefficients = np.divide(
                np.sum(z * mu, axis=1),
                denominator,
                out=np.full(len(x), np.nan),
                where=denominator > 0,
            )
            mean_col = np.divide(
                mu.sum(axis=1), valid.sum(axis=1), out=np.zeros(len(x)), where=valid.sum(axis=1) > 0
            )
            contrast = np.where(valid, col - mean_col[:, None], 0)
            centered_z = np.where(valid, x - rm[:, None], 0)
            contrast_norm = np.sum(contrast * contrast, axis=1)
            shape_coefficients = np.divide(
                np.sum(centered_z * contrast, axis=1),
                contrast_norm,
                out=np.full(len(x), np.nan),
                where=contrast_norm > 0,
            )
            for j, coefficient in enumerate(coefficients):
                row_rows.append(
                    dict(
                        source=source,
                        cell_line=line,
                        target_gene=targets[start + j],
                        row_mean=float(rm[j]),
                        n_measured_genes=int(row_counts[start + j]),
                    )
                )
                projection_rows.append(
                    dict(
                        source=source,
                        cell_line=line,
                        target_gene=targets[start + j],
                        col_projection_coefficient=float(coefficient),
                        col_centered_projection_coefficient=float(shape_coefficients[j]),
                    )
                )
        pc1 = np.full(g, np.nan)
        singular = np.nan
        pca_status = "not_requested"
        if (
            compute_pca
            and n >= 2
            and len(measured_columns) >= 2
            and pca_ss > 1e-24 * max(1.0, raw_ss)
        ):

            def residual_chunk(
                start,
                indices=indices,
                measured_columns=measured_columns,
                row_means=row_means,
                col=col,
                grand=grand,
                residual_col_mean=residual_col_mean,
            ):
                x = values[indices[start : start + 512]][:, measured_columns].astype(
                    float, copy=False
                )
                valid = np.isfinite(x)
                r = x - row_means[start : start + len(x), None] - col[measured_columns] + grand
                return np.where(valid, r - residual_col_mean[measured_columns], 0)

            def matvec(v, n=n, residual_chunk=residual_chunk):
                result = np.empty(n)
                for start in range(0, n, 512):
                    r = residual_chunk(start)
                    result[start : start + len(r)] = r @ np.asarray(v).reshape(-1)
                return result

            def rmatvec(v, n=n, measured_columns=measured_columns, residual_chunk=residual_chunk):
                result = np.zeros(len(measured_columns))
                v = np.asarray(v).reshape(-1)
                for start in range(0, n, 512):
                    r = residual_chunk(start)
                    result += r.T @ v[start : start + len(r)]
                return result

            operator = LinearOperator(
                (n, len(measured_columns)), matvec=matvec, rmatvec=rmatvec, dtype=float
            )
            try:
                _, s, vh = svds(
                    operator,
                    k=1,
                    tol=1e-6,
                    maxiter=200,
                    v0=np.random.default_rng(seed).standard_normal(min(operator.shape)),
                )
                pc1[measured_columns] = vh[0]
                singular = float(s[0])
                pca_status = "measured"
            except ArpackNoConvergence:
                pca_status = "not_converged"
        elif compute_pca:
            pca_status = "zero_or_insufficient_interaction"

        def alignment(mu, pc1=pc1):
            mask = np.isfinite(pc1) & np.isfinite(mu)
            a, b = pc1[mask], mu[mask]
            denom = np.sqrt(np.sum(a * a) * np.sum(b * b))
            return float(abs(np.sum(a * b) / denom)) if denom else np.nan

        parallel, parallel_centered = alignment(col), alignment(col - grand)
        block_rows.append(
            dict(
                source=source,
                cell_line=line,
                n_targets=n,
                n_genes=len(measured_columns),
                n_observed_entries=n_obs,
                nan_column_constant=constant,
                decomposition="exact" if constant else "approximate_irregular_nans",
                grand_mean=grand,
                raw_ss=raw_ss,
                grand_ss=grand_ss,
                row_ss=row_ss,
                col_ss=col_ss,
                interaction_ss=interaction_ss,
                row_share=row_ss / raw_ss if raw_ss else np.nan,
                col_share=col_ss / raw_ss if raw_ss else np.nan,
                interaction_share=interaction_ss / raw_ss if raw_ss else np.nan,
                grand_share=grand_ss / raw_ss if raw_ss else np.nan,
                closure_error=(raw_ss - row_ss - col_ss - interaction_ss) / raw_ss
                if raw_ss
                else np.nan,
                pca_status=pca_status,
                pc1_interaction_share=singular**2 / pca_ss if pca_ss else np.nan,
                abs_cos_pc1_col=parallel,
                abs_cos_pc1_col_centered=parallel_centered,
                multiplicative_followup=bool(
                    pca_status == "measured"
                    and max(np.nan_to_num(parallel), np.nan_to_num(parallel_centered))
                    >= pca_parallel_threshold
                ),
            )
        )
        means_rows.append(
            dict(
                source=source,
                cell_line=line,
                grand_mean=grand,
                **{f"col_{gene}": float(c) for gene, c in zip(genes, col, strict=True)},
            )
        )
        pc_rows.append(
            dict(
                source=source,
                cell_line=line,
                **{f"pc1_{gene}": float(c) for gene, c in zip(genes, pc1, strict=True)},
            )
        )
    blocks = pd.DataFrame(
        block_rows,
        columns=[
            "source",
            "cell_line",
            "n_targets",
            "n_genes",
            "n_observed_entries",
            "nan_column_constant",
            "decomposition",
            "grand_mean",
            "raw_ss",
            "grand_ss",
            "row_ss",
            "col_ss",
            "interaction_ss",
            "row_share",
            "col_share",
            "interaction_share",
            "grand_share",
            "closure_error",
            "pca_status",
            "pc1_interaction_share",
            "abs_cos_pc1_col",
            "abs_cos_pc1_col_centered",
            "multiplicative_followup",
        ],
    )
    source_rows = []
    for source, group in blocks.groupby("source", sort=True):
        total = group.raw_ss.sum()
        source_rows.append(
            dict(
                source=source,
                n_blocks=len(group),
                raw_ss=total,
                **{
                    f"{term}_share": group[f"{term}_ss"].sum() / total if total else np.nan
                    for term in ("row", "col", "interaction", "grand")
                },
                decomposition="exact"
                if group.nan_column_constant.all()
                else "approximate_irregular_nans",
            )
        )
    row_table = pd.DataFrame(
        row_rows, columns=["source", "cell_line", "target_gene", "row_mean", "n_measured_genes"]
    )
    row_summary = []
    for source, group in row_table.groupby("source", sort=True):
        r = group.row_mean.dropna()
        row_summary.append(
            dict(
                source=source,
                n_target_contexts=len(r),
                median=r.median(),
                q25=r.quantile(0.25),
                q75=r.quantile(0.75),
            )
        )
    return dict(
        blocks=blocks,
        source_summary=pd.DataFrame(
            source_rows,
            columns=[
                "source",
                "n_blocks",
                "raw_ss",
                "row_share",
                "col_share",
                "interaction_share",
                "grand_share",
                "decomposition",
            ],
        ),
        row_means=row_table,
        row_mean_summary=pd.DataFrame(row_summary),
        context_means=pd.DataFrame(means_rows),
        projection_coefficients=pd.DataFrame(projection_rows),
        pca_loadings=pd.DataFrame(pc_rows),
        _columns=column_lookup,
    )


def paired_delta_metrics(
    left,
    right,
    baseline_left,
    baseline_right,
    *,
    magnitude_threshold=0.5,
    expression_floor=1e-5,
    min_shared_genes=50,
    min_responding_genes=20,
    centering="raw",
    col_left=None,
    col_right=None,
):
    """Compare one paired delta on shared expressed and raw responding gene axes."""
    return _paired_delta_views(
        left,
        right,
        baseline_left,
        baseline_right,
        magnitude_threshold=magnitude_threshold,
        expression_floor=expression_floor,
        min_shared_genes=min_shared_genes,
        min_responding_genes=min_responding_genes,
        centerings=[centering],
        col_left=col_left,
        col_right=col_right,
    )[centering]


def _paired_delta_views(
    left,
    right,
    baseline_left,
    baseline_right,
    *,
    magnitude_threshold,
    expression_floor,
    min_shared_genes,
    min_responding_genes,
    centerings,
    col_left=None,
    col_right=None,
):
    """All shared expressed genes and their responding union, on the same axes.

    Responding = abs(delta) > threshold in either source. Signs use that union;
    ratios use genes above threshold in BOTH sources, with right/left orientation.
    Raw sign/ratio estimates are identical in both reported views. Centered
    vectors use each view's common axis, so transformed signs/ratios may differ.
    Zero norms/constant ranks are NaN; raw responder selection stays fixed.
    """
    x, y, bx, by = [
        np.asarray(v, dtype=float) for v in (left, right, baseline_left, baseline_right)
    ]
    if not (x.shape == y.shape == bx.shape == by.shape) or x.ndim != 1:
        raise ValueError("Paired delta and baseline gene axes must match")
    shared = np.isfinite(x) & np.isfinite(y)
    expressed = (
        shared
        & np.isfinite(bx)
        & np.isfinite(by)
        & (bx >= expression_floor)
        & (by >= expression_floor)
    )
    responding = expressed & ((np.abs(x) > magnitude_threshold) | (np.abs(y) > magnitude_threshold))
    results: dict[str, list[dict[str, Any]]] = {mode: [] for mode in centerings}
    for view, mask, minimum in (
        ("all", expressed, min_shared_genes),
        ("responding", responding, min_responding_genes),
    ):
        rank_cache = {}
        x_view, y_view = x[mask], y[mask]
        mu_left = None if col_left is None else np.asarray(col_left)[mask]
        mu_right = None if col_right is None else np.asarray(col_right)[mask]
        for centering in centerings:
            a, b = _center_comparison_vectors(
                x_view,
                y_view,
                mu_left,
                mu_right,
                centering,
            )
            enough = len(a) >= minimum
            response_mask = responding[mask]
            sign = (
                float(np.mean(np.sign(a[response_mask]) == np.sign(b[response_mask])))
                if response_mask.sum() >= min_responding_genes
                and np.isfinite(a[response_mask]).all()
                and np.isfinite(b[response_mask]).all()
                and (np.any(a[response_mask] != 0) or np.any(b[response_mask] != 0))
                else np.nan
            )
            ratio_mask = (np.abs(a) > magnitude_threshold) & (np.abs(b) > magnitude_threshold)
            ratio = np.abs(b[ratio_mask]) / np.abs(a[ratio_mask])
            norm = float(np.sqrt(np.sum(a * a) * np.sum(b * b)))
            cosine = float(np.clip(np.sum(a * b) / norm, -1, 1)) if enough and norm > 0 else np.nan
            # Translation by a scalar preserves ranks: raw/gene and target/double
            # share one rank calculation on this exact gene axis.
            rank_key = {"gene_centered": "raw", "double_centered": "target_centered"}.get(
                centering, centering
            )
            if rank_key not in rank_cache:
                rho = np.nan
                if enough and np.ptp(a) > 0 and np.ptp(b) > 0:
                    ra, rb = rankdata(a), rankdata(b)
                    ra, rb = ra - ra.mean(), rb - rb.mean()
                    rho = float(
                        np.clip(np.sum(ra * rb) / np.sqrt(np.sum(ra * ra) * np.sum(rb * rb)), -1, 1)
                    )
                rank_cache[rank_key] = rho
            rho = rank_cache[rank_key]
            enough_ratio = len(ratio) >= min_responding_genes
            quantiles = np.quantile(ratio, [0.25, 0.5, 0.75]) if enough_ratio else [np.nan] * 3
            results[centering].append(
                dict(
                    view=view,
                    n_shared_genes=int(shared.sum()),
                    n_expressed_genes=int(expressed.sum()),
                    n_genes=len(a),
                    n_responding_genes=int(responding.sum()),
                    n_ratio_genes=int(ratio_mask.sum()),
                    cosine=cosine,
                    spearman=rho,
                    sign_agreement=sign,
                    magnitude_ratio=float(quantiles[1]),
                    ratio_q25=float(quantiles[0]),
                    ratio_q75=float(quantiles[2]),
                    status="ok" if enough else "insufficient_expressed_or_responding_genes",
                )
            )
    return results


def _baselines(contexts, genes):
    columns = [f"baseline_fraction_{g}" for g in genes]
    result: dict[tuple[str, str], np.ndarray] = {}
    if contexts is None or contexts.empty:
        return result
    for _, row in _reference_contexts(contexts).iterrows():
        vector = pd.to_numeric(row.reindex(columns), errors="coerce").to_numpy(
            dtype=float, na_value=np.nan, copy=True
        )
        if "baseline_usable" in row and (
            pd.isna(row.baseline_usable) or not bool(row.baseline_usable)
        ):
            vector[:] = np.nan
        result[(row.source, row.cell_line)] = vector
    return result


def _target_source_pairs(pairs):
    columns = [*PAIR_KEYS, "n_context_pairs", *METRICS]
    if pairs.empty:
        return pd.DataFrame(columns=columns)
    group = pairs.groupby(PAIR_KEYS, sort=True)
    values = group[list(METRICS)].median()
    values["n_context_pairs"] = group.size()
    for metric in METRICS:
        values[f"n_valid_{metric}"] = group[metric].count()
    return values.reset_index()


def _source_summary(target_pairs, min_targets):
    rows = []
    for keys, group in target_pairs.groupby(PAIR_KEYS[:-1], sort=True):
        row = dict(zip(PAIR_KEYS[:-1], keys, strict=True))
        row["n_targets"] = len(group)
        row["n_context_pairs"] = int(group.n_context_pairs.sum())
        for metric in METRICS:
            measured = group[metric].dropna()
            row[f"n_valid_{metric}"] = len(measured)
            for label, q in (
                ("median", 0.5),
                ("q25", 0.25),
                ("q75", 0.75),
                ("p10", 0.1),
                ("p90", 0.9),
            ):
                row[f"{metric}_{label}"] = float(measured.quantile(q)) if len(measured) else np.nan
        low, high = row["magnitude_ratio_q25"], row["magnitude_ratio_q75"]
        row["ratio_iqr_fold"] = high / low if low > 0 else np.nan
        if row["n_valid_sign_agreement"] < min_targets:
            decision = "insufficient_direction_evidence"
        elif row["sign_agreement_median"] <= 0.6 or row["cosine_median"] <= 0.1:
            decision = "weak_transfer_use_more_aggressive_shrinkage"
        elif (
            row["sign_agreement_median"] >= 0.8
            and row["cosine_median"] >= 0.5
            and row["n_valid_cosine"] >= min_targets
        ):
            decision = (
                "direction_first_supported_magnitudes_variable"
                if row["ratio_iqr_fold"] >= 2
                else "direction_first_supported"
            )
        else:
            decision = "mixed_direction_evidence"
        row["decision"] = decision
        rows.append(row)
    return (
        pd.DataFrame(
            rows,
            columns=[
                *PAIR_KEYS[:-1],
                "n_targets",
                "n_context_pairs",
                *[
                    name
                    for m in METRICS
                    for name in [
                        f"n_valid_{m}",
                        *[f"{m}_{s}" for s in ("median", "q25", "q75", "p10", "p90")],
                    ]
                ],
                "ratio_iqr_fold",
                "decision",
            ],
        )
        if not rows
        else pd.DataFrame(rows)
    )


def _target_reproducibility(target_pairs, metadata):
    rows = []
    responding = target_pairs.loc[target_pairs.view.eq("responding")]
    grouped = {key: group for key, group in responding.groupby(["tier", "target_gene"], sort=False)}
    source_counts = metadata.groupby("target_gene").source.nunique()
    empty = responding.iloc[:0]
    for tier in ("A", "B"):
        for target in sorted(metadata.target_gene.unique()):
            group = grouped.get((tier, target), empty)
            row = dict(
                tier=tier,
                target_gene=target,
                n_sources_available=int(source_counts.get(target, 0)),
                n_source_pairs=len(group),
                n_context_pairs=int(group.n_context_pairs.sum()),
            )
            for metric in METRICS:
                row[f"median_{metric}"] = (
                    float(group[metric].median()) if group[metric].notna().any() else np.nan
                )
            row["n_measured_source_pairs"] = int(group.cosine.notna().sum())
            row["reproducibility"] = row["median_cosine"]
            score = row["reproducibility"]
            row["fitting_weight_hint"] = (
                float(np.clip(score, 0, 1)) if np.isfinite(score) else np.nan
            )
            row["prediction_shrinkage_hint"] = 1 - row["fitting_weight_hint"]
            row["status"] = (
                "measured"
                if row["n_measured_source_pairs"]
                else "insufficient_controlled_response_measurements"
                if len(group)
                else "no_pairs_in_tier"
            )
            rows.append(row)
    return pd.DataFrame(
        rows,
        columns=[
            "tier",
            "target_gene",
            "n_sources_available",
            "n_source_pairs",
            "n_context_pairs",
            *[f"median_{m}" for m in METRICS],
            "n_measured_source_pairs",
            "reproducibility",
            "fitting_weight_hint",
            "prediction_shrinkage_hint",
            "status",
        ],
    )


def _disjoint_source_groups(line_sets):
    """Maximal source groups whose biological-line sets are pairwise disjoint."""
    vertices = set(line_sets)
    neighbours = {
        s: {t for t in vertices if s != t and line_sets[s].isdisjoint(line_sets[t])}
        for s in vertices
    }

    def visit(chosen, candidates, excluded):
        if not candidates and not excluded:
            if len(chosen) >= 2:
                yield tuple(sorted(chosen))
            return
        pivot = max(candidates | excluded, key=lambda s: (len(neighbours[s] & candidates), s))
        for source in sorted(candidates - neighbours[pivot]):
            yield from visit(
                chosen | {source}, candidates & neighbours[source], excluded & neighbours[source]
            )
            candidates = candidates - {source}
            excluded = excluded | {source}

    return list(visit(set(), vertices, set())) if vertices else []


def signed_attenuation(
    metadata, values, baselines, genes, *, expression_floor, magnitude_threshold
):
    """|mean_source(delta)| / mean_source(|delta|), without mixing tiers.

    A fixes target and full context. B first averages lines WITHIN each source,
    then uses maximal groups with disjoint biological-line sets across sources.
    Thus matched-line sources never enter the same B attenuation group. The B
    statistic remains context-confounded and can include within-source cancellation.
    Target/group ratios are averaged within each target/coverage bin first, so
    targets with more compatible groups cannot dominate the per-gene aggregate.
    Zero denominator is undefined; no response is never an attenuation of zero.
    """
    if "pairing_policy" in metadata and metadata.pairing_policy.eq("same_condition").all():
        # Keep the cancellation denominator within the declared condition policy.
        parts = [signed_attenuation(frame.drop(columns="pairing_policy"), values, baselines, genes,
                                    expression_floor=expression_floor, magnitude_threshold=magnitude_threshold)
                 for _, frame in metadata.groupby("condition_id", sort=True)]
        conditions = sorted(metadata.condition_id.unique())
        return tuple(pd.concat([part[i].assign(condition_id=condition) for condition, part in
                                zip(conditions, parts, strict=True)], ignore_index=True)
                     for i in range(3))
    totals: dict[tuple[str, str, int], list[np.ndarray]] = {}
    group_counts = {"A": 0, "B": 0}
    for target, frame in metadata.groupby("target_gene", sort=False):
        if frame.source.nunique() < 2:
            continue
        vectors = {}
        for r in frame.itertuples():
            baseline = baselines.get((r.source, r.cell_line), np.full(len(genes), np.nan))
            v = values[r.effect_row].astype(float, copy=True)
            v[~(np.isfinite(baseline) & (baseline >= expression_floor))] = np.nan
            vectors[r.effect_row] = v
        groups = []
        for _, context in frame.groupby("context", sort=True):
            if context.source.nunique() >= 2:
                groups.append(
                    ("A", np.stack([vectors[r.effect_row] for r in context.itertuples()]))
                )
        profiles, line_sets = {}, {}
        for source, source_rows in frame.groupby("source", sort=True):
            matrix = np.stack([vectors[r.effect_row] for r in source_rows.itertuples()])
            finite = np.isfinite(matrix)
            profiles[source] = np.divide(
                np.nansum(matrix, axis=0),
                finite.sum(axis=0),
                out=np.full(len(genes), np.nan),
                where=finite.sum(axis=0) > 0,
            )
            line_sets[source] = set(source_rows.biological_line)
        compatible = _disjoint_source_groups(line_sets)
        if len(compatible) > 256:
            raise ValueError(
                f"Too many cross-line attenuation groups for {target}; select a source subset"
            )
        groups.extend(("B", np.stack([profiles[s] for s in sources])) for sources in compatible)
        local: dict[tuple[str, str, int], list[np.ndarray]] = {}
        for tier, matrix in groups:
            group_counts[tier] += 1
            count = np.isfinite(matrix).sum(axis=0)
            numerator = np.abs(np.nansum(matrix, axis=0))
            denominator = np.nansum(np.abs(matrix), axis=0)
            ratio = np.divide(
                numerator, denominator, out=np.full(len(genes), np.nan), where=denominator > 0
            )
            responding = (np.abs(matrix) > magnitude_threshold).any(axis=0)
            for n_sources in sorted(set(count[count >= 2])):
                for view, signal in (
                    ("all", np.ones(len(genes), bool)),
                    ("responding", responding),
                ):
                    selected = (count == n_sources) & signal
                    valid = selected & np.isfinite(ratio)
                    key = (tier, view, int(n_sources))
                    state = local.setdefault(
                        key,
                        [
                            np.zeros(len(genes)),
                            np.zeros(len(genes), int),
                            np.zeros(len(genes), int),
                        ],
                    )
                    state[0][valid] += ratio[valid]
                    state[1][valid] += 1
                    state[2][selected & (denominator == 0)] += 1
        for key, (sums, counts, zeros) in local.items():
            state = totals.setdefault(
                key,
                [
                    np.zeros(len(genes)),
                    np.zeros(len(genes), int),
                    np.zeros(len(genes), int),
                    np.zeros(len(genes), int),
                ],
            )
            valid = counts > 0
            state[0][valid] += sums[valid] / counts[valid]
            state[1][valid] += 1
            state[2] += counts
            state[3] += zeros
    records = []
    for (tier, view, n_sources), (sums, targets, instances, zeros) in sorted(totals.items()):
        for i in np.flatnonzero((targets > 0) | (zeros > 0)):
            records.append(
                dict(
                    tier=tier,
                    view=view,
                    gene=genes[i],
                    n_sources=n_sources,
                    mean_attenuation=float(sums[i] / targets[i]) if targets[i] else np.nan,
                    n_targets=int(targets[i]),
                    n_instances=int(instances[i]),
                    n_zero_denominator=int(zeros[i]),
                )
            )
    table = pd.DataFrame(
        records,
        columns=[
            "tier",
            "view",
            "gene",
            "n_sources",
            "mean_attenuation",
            "n_targets",
            "n_instances",
            "n_zero_denominator",
        ],
    )
    curves = (
        table.groupby(["tier", "view", "n_sources"], sort=True)
        .mean_attenuation.agg(mean_attenuation="mean", n_genes="count")
        .reset_index()
    )
    return (
        table,
        curves,
        pd.DataFrame([dict(tier=t, n_context_or_source_groups=n) for t, n in group_counts.items()]),
    )


def _summarize_null_targets(context_metrics, min_null_for_weight):
    """Keep the context-median estimand distinct from the pooled win rate."""
    target_columns = [
        *PAIR_KEYS,
        "matched_cosine",
        "mismatched_cosine",
        "excess_cosine",
        "discrimination_score",
        "discrimination_pooled",
        "n_context_pairs",
        "n_valid_context_pairs",
        "n_null_sampled",
        "n_valid_null",
        "n_wins",
        "n_ties",
        "n_valid_null_min_context",
        "n_valid_null_median_context",
        "n_valid_null_max_context",
        "n_weight_context_pairs",
        "weight_discrimination_score",
        "weight_cosine",
    ]
    target_rows = []
    for keys, group in context_metrics.groupby(PAIR_KEYS, sort=True):
        controlled = group.loc[group.discrimination_score.notna()]
        weight_contexts = controlled.loc[controlled.n_valid_null.ge(min_null_for_weight)]
        row = dict(zip(PAIR_KEYS, keys, strict=True))
        for metric in (
            "matched_cosine",
            "mismatched_cosine",
            "excess_cosine",
            "discrimination_score",
        ):
            row[metric] = float(controlled[metric].median()) if len(controlled) else np.nan
        row["n_context_pairs"], row["n_valid_context_pairs"] = len(group), len(controlled)
        for column in ("n_null_sampled", "n_valid_null", "n_wins", "n_ties"):
            row[column] = int(group[column].sum())
        row["discrimination_pooled"] = (
            (row["n_wins"] + 0.5 * row["n_ties"]) / row["n_valid_null"]
            if row["n_valid_null"]
            else np.nan
        )
        for label, method in (("min", "min"), ("median", "median"), ("max", "max")):
            row[f"n_valid_null_{label}_context"] = (
                float(getattr(controlled.n_valid_null, method)()) if len(controlled) else np.nan
            )
        row["n_weight_context_pairs"] = len(weight_contexts)
        row["weight_discrimination_score"] = (
            float(weight_contexts.discrimination_score.median()) if len(weight_contexts) else np.nan
        )
        row["weight_cosine"] = (
            float(weight_contexts.matched_cosine.median()) if len(weight_contexts) else np.nan
        )
        target_rows.append(row)
    return pd.DataFrame(target_rows, columns=target_columns)


_PAIR_COLUMNS = [
    "tier",
    "source_left",
    "source_right",
    "target_gene",
    "context_left",
    "context_right",
    "view",
    "n_shared_genes",
    "n_expressed_genes",
    "n_genes",
    "n_responding_genes",
    "n_ratio_genes",
    *METRICS,
    "ratio_q25",
    "ratio_q75",
    "status",
]
_NULL_CONTEXT_KEYS = ["tier", "source_left", "source_right", "context_left", "context_right"]
_NULL_CONTEXT_COLUMNS = [
    *_NULL_CONTEXT_KEYS,
    "target_gene",
    "view",
    "matched_cosine",
    "n_null_candidates",
    "n_null_sampled",
    "n_valid_null",
    "n_wins",
    "n_ties",
    "mismatched_cosine",
    "excess_cosine",
    "discrimination_score",
    "weight_eligible",
    "status",
]
_NULL_DRAW_COLUMNS = [*_NULL_CONTEXT_KEYS, "target_gene", "null_target_gene", "view", "cosine"]


def _null_report_tables(context_metrics, draws, min_null_for_weight, min_targets):
    target_metrics = _summarize_null_targets(context_metrics, min_null_for_weight)
    summary_columns = [
        *PAIR_KEYS[:-1],
        "n_targets",
        "n_valid_targets",
        "n_valid_null",
        "matched_cosine_median",
        "mismatched_cosine_median",
        "excess_cosine",
        "discrimination_median",
        "discrimination_q25",
        "discrimination_q75",
        "specificity_decision",
    ]
    summary_rows = []
    for keys, group in target_metrics.groupby(PAIR_KEYS[:-1], sort=True):
        valid = group.loc[group.discrimination_score.notna()]
        row = dict(zip(PAIR_KEYS[:-1], keys, strict=True))
        row.update(
            n_targets=len(group),
            n_valid_targets=len(valid),
            n_valid_null=int(valid.n_valid_null.sum()),
        )
        for metric in ("matched_cosine", "mismatched_cosine"):
            row[f"{metric}_median"] = float(valid[metric].median()) if len(valid) else np.nan
        row["excess_cosine"] = row["matched_cosine_median"] - row["mismatched_cosine_median"]
        for name, q in (("median", 0.5), ("q25", 0.25), ("q75", 0.75)):
            row[f"discrimination_{name}"] = (
                float(valid.discrimination_score.quantile(q)) if len(valid) else np.nan
            )
        row["specificity_decision"] = (
            "insufficient_specificity_evidence"
            if len(valid) < min_targets
            else "shared_signature_not_target_specific"
            if row["discrimination_median"] <= 0.55 or row["excess_cosine"] <= 0.02
            else "target_specific_signal"
        )
        summary_rows.append(row)
    return dict(
        null_context_metrics=context_metrics,
        null_target_source_pairs=target_metrics,
        null_source_pair_summary=pd.DataFrame(summary_rows, columns=summary_columns),
        null_plot_draws=draws,
    )


def _checkpoint_run(root, values, metadata, baselines, column_means, columns, modes, options):
    """Content-addressed cache: never resume against different input or policy."""
    if root is None:
        return None
    digest = hashlib.sha256()
    settings = dict(engine_version=2, columns=columns, modes=modes, **options)
    digest.update(json.dumps(settings, sort_keys=True).encode())
    digest.update(metadata.to_json(orient="split", index=False).encode())
    digest.update(str((values.shape, values.dtype)).encode())
    # Hash in bounded row chunks; no second full matrix or finite mask.
    for start in range(0, len(values), 256):
        digest.update(np.ascontiguousarray(values[start : start + 256]).tobytes())
    for mapping in (baselines, column_means):
        for key in sorted(mapping):
            digest.update(json.dumps(key).encode())
            digest.update(np.ascontiguousarray(mapping[key]).tobytes())
    run = Path(root) / digest.hexdigest()
    run.mkdir(parents=True, exist_ok=True)
    manifest = run / "manifest.json"
    if not manifest.exists():
        temporary = manifest.with_suffix(".tmp")
        temporary.write_text(json.dumps(settings, indent=2), encoding="utf-8")
        temporary.replace(manifest)
    return run


def _read_comparison_checkpoint(run, key, resume):
    if run is None or not resume:
        return None
    marker = run / f"{key}.json"
    if not marker.exists():
        return None
    state = json.loads(marker.read_text(encoding="utf-8"))
    tables = {name: pd.read_parquet(run / f"{key}.{name}.parquet") for name in state["tables"]}
    return tables, state


def _write_comparison_checkpoint(run, key, tables, **state):
    if run is None:
        return
    # The completion marker is published last. An interrupted shard is retried.
    marker = run / f"{key}.json"
    marker.unlink(missing_ok=True)
    for name, table in tables.items():
        path = run / f"{key}.{name}.parquet"
        temporary = path.with_suffix(".tmp")
        table.to_parquet(temporary, index=False)
        temporary.replace(path)
    temporary = marker.with_suffix(".tmp")
    temporary.write_text(json.dumps(dict(tables=list(tables), **state)), encoding="utf-8")
    temporary.replace(marker)


def _joint_matched_pairs(
    metadata,
    values,
    baselines,
    column_means,
    modes,
    *,
    options,
    checkpoint,
    resume,
    chunk_size,
    progress,
):
    targets = list(metadata.groupby("target_gene", sort=True))
    missing = np.full(values.shape[1], np.nan)
    parts = []
    for start in range(0, len(targets), chunk_size):
        key = f"agreement-{start:08d}"
        cached = _read_comparison_checkpoint(checkpoint, key, resume)
        if cached is not None:
            part = cached[0]["pairs"]
        else:
            records = []
            for target, frame in targets[start : start + chunk_size]:
                for x, y in combinations(frame.sort_values(["source", "context"]).itertuples(), 2):
                    if x.source == y.source:
                        continue
                    tier = (
                        "A"
                        if x.context == y.context
                        else "B"
                        if x.biological_line != y.biological_line
                        else None
                    )
                    if (getattr(x, "pairing_policy", None) == "same_condition"
                            and x.condition_id != y.condition_id):
                        tier = None
                    if tier is None:
                        continue
                    metrics = _paired_delta_views(
                        values[x.effect_row],
                        values[y.effect_row],
                        baselines.get((x.source, x.cell_line), missing),
                        baselines.get((y.source, y.cell_line), missing),
                        centerings=modes,
                        col_left=column_means[(x.source, x.cell_line)],
                        col_right=column_means[(y.source, y.cell_line)],
                        **{
                            name: options[name]
                            for name in (
                                "magnitude_threshold",
                                "expression_floor",
                                "min_shared_genes",
                                "min_responding_genes",
                            )
                        },
                    )
                    for mode, rows in metrics.items():
                        for row in rows:
                            records.append(
                                dict(
                                    centering=mode,
                                    tier=tier,
                                    source_left=x.source,
                                    source_right=y.source,
                                    target_gene=target,
                                    context_left=x.context,
                                    context_right=y.context,
                                    **row,
                                )
                            )
            part = pd.DataFrame(records, columns=["centering", *_PAIR_COLUMNS])
            _write_comparison_checkpoint(checkpoint, key, {"pairs": part})
        parts.append(part)
        if progress is not None:
            progress(
                "all_centerings", "agreement", min(start + chunk_size, len(targets)), len(targets)
            )
    joined = (
        pd.concat(parts, ignore_index=True)
        if parts
        else pd.DataFrame(columns=["centering", *_PAIR_COLUMNS])
    )
    return {
        mode: joined.loc[joined.centering.eq(mode)].drop(columns="centering").reset_index(drop=True)
        for mode in modes
    }


def _batch_centered_cosines(a, b, mask, minimum):
    """Raw and row-centered cosine reuse dot products; stable fallback for cancellation."""
    count = mask.sum(axis=1)
    aa = np.einsum("ij,ij->i", a, a)
    bb = np.einsum("ij,ij->i", b, b)
    ab = np.einsum("ij,ij->i", a, b)
    sa, sb = a.sum(axis=1), b.sum(axis=1)
    inv = np.divide(1.0, count, out=np.zeros(len(count)), where=count > 0)
    va, vb, cov = aa - sa * sa * inv, bb - sb * sb * inv, ab - sa * sb * inv
    # Large common offsets can make moment subtraction inaccurate, including
    # turning a truly zero vector into a spurious positive-norm residual.
    unstable = (va <= 1e-4 * aa) | (vb <= 1e-4 * bb)
    if unstable.any():
        ac = a[unstable] - (sa[unstable] * inv[unstable])[:, None] * mask[unstable]
        bc = b[unstable] - (sb[unstable] * inv[unstable])[:, None] * mask[unstable]
        va[unstable] = np.einsum("ij,ij->i", ac, ac)
        vb[unstable] = np.einsum("ij,ij->i", bc, bc)
        cov[unstable] = np.einsum("ij,ij->i", ac, bc)
    results = []
    for numerator, left_norm, right_norm in ((ab, aa, bb), (cov, va, vb)):
        denominator = np.sqrt(np.maximum(left_norm, 0) * np.maximum(right_norm, 0))
        valid = (count >= minimum) & (denominator > 0)
        cosine = np.full(len(a), np.nan)
        np.divide(numerator, denominator, out=cosine, where=valid)
        results.append(np.clip(cosine, -1, 1))
    return results


def _null_cosine_views(x, y, mask, mu_left, mu_right, modes, minimum):
    a, b = np.where(mask, x, 0), np.where(mask, y, 0)
    raw, gene = _batch_centered_cosines(a, b, mask, minimum)
    result = dict(raw=raw, gene_centered=gene)
    if any(mode in modes for mode in ("target_centered", "double_centered")):
        c, d = a - np.where(mask, mu_left, 0), b - np.where(mask, mu_right, 0)
        target, double = _batch_centered_cosines(c, d, mask, minimum)
        result.update(target_centered=target, double_centered=double)
    if "col_orthogonal" in modes:
        count = mask.sum(axis=1)
        for vectors, mu in ((a, mu_left), (b, mu_right)):
            basis = np.where(mask, mu, 0)
            inv = np.divide(1.0, count, out=np.zeros(len(count)), where=count > 0)
            vectors -= (vectors.sum(axis=1) * inv)[:, None] * mask
            basis -= (basis.sum(axis=1) * inv)[:, None] * mask
            denom = np.einsum("ij,ij->i", basis, basis)
            coefficient = np.divide(
                np.einsum("ij,ij->i", vectors, basis),
                denom,
                out=np.zeros(len(count)),
                where=denom > 0,
            )
            vectors -= coefficient[:, None] * basis
        denom = np.sqrt(np.einsum("ij,ij->i", a, a) * np.einsum("ij,ij->i", b, b))
        cosine = np.full(len(a), np.nan)
        np.divide(
            np.einsum("ij,ij->i", a, b), denom, out=cosine, where=(count >= minimum) & (denom > 0)
        )
        result["col_orthogonal"] = np.clip(cosine, -1, 1)
    return {mode: result[mode] for mode in modes}


def _trim_null_draws(draws, cap):
    if draws.empty:
        return draws
    keys = ["centering", "tier", "view", "source_left", "source_right"]
    return (
        draws.sort_values("_priority", kind="stable")
        .groupby(keys, sort=False)
        .head(cap)
        .reset_index(drop=True)
    )


def _joint_null_controls(
    pair_views,
    metadata,
    values,
    baselines,
    column_means,
    *,
    options,
    checkpoint,
    resume,
    chunk_size,
    batch_size,
    progress,
):
    """One candidate/mask pass across variants, with resumable scalar shards."""
    modes = list(pair_views)
    reference = next(iter(pair_views.values()))
    groups = reference.groupby(_NULL_CONTEXT_KEYS, sort=True)
    lookup = {
        (r.source, r.context, r.target_gene): (r.effect_row, r.cell_line)
        for r in metadata.itertuples()
    }
    # O(n_pairs), not a full frame scan for every query or context group.
    matched = {
        (
            r.tier,
            r.source_left,
            r.source_right,
            r.context_left,
            r.context_right,
            r.target_gene,
            r.view,
        ): index
        for index, r in enumerate(reference.itertuples())
    }
    matched_values = np.column_stack([frame.cosine.to_numpy() for frame in pair_views.values()])
    rng = np.random.default_rng(options["null_seed"])
    plot_rngs = {
        mode: np.random.default_rng(np.random.SeedSequence([options["null_seed"], 1]))
        for mode in modes
    }
    missing = np.full(values.shape[1], np.nan)
    parts, draw_sample = [], pd.DataFrame(columns=["centering", *_NULL_DRAW_COLUMNS, "_priority"])
    done, total = 0, len(reference) // 2
    for keys, group in groups:
        tier, left, right, context_left, context_right = keys
        base = dict(zip(_NULL_CONTEXT_KEYS, keys, strict=True))
        candidates = sorted(group.target_gene.unique())
        support = {(r.target_gene, r.view): r.n_genes for r in group.itertuples()}
        axes = {}
        group_key = hashlib.sha256(json.dumps(keys).encode()).hexdigest()[:24]
        for start in range(0, len(candidates), chunk_size):
            key = f"null-{group_key}-{start:08d}"
            cached = _read_comparison_checkpoint(checkpoint, key, resume)
            if cached is not None:
                tables, state = cached
                rng.bit_generator.state = state["rng"]
                for mode in modes:
                    plot_rngs[mode].bit_generator.state = state["plot_rngs"][mode]
            else:
                rows = []
                reservoir: dict[str, dict[str, list[tuple[float, int, dict[str, Any]]]]] = {
                    mode: {"all": [], "responding": []} for mode in modes
                }
                for target_index in range(start, min(start + chunk_size, len(candidates))):
                    target = candidates[target_index]
                    left_row, left_line = lookup[(left, context_left, target)]
                    _, right_line = lookup[(right, context_right, target)]
                    line_key = (left_line, right_line)
                    if line_key not in axes:
                        bx, by = (
                            baselines.get((left, left_line), missing),
                            baselines.get((right, right_line), missing),
                        )
                        axis = np.flatnonzero(
                            np.isfinite(bx)
                            & np.isfinite(by)
                            & (bx >= options["expression_floor"])
                            & (by >= options["expression_floor"])
                        )
                        axes[line_key] = (
                            axis,
                            column_means[(left, left_line)][axis],
                            column_means[(right, right_line)][axis],
                        )
                    axis, mu_left, mu_right = axes[line_key]
                    matched_scores = {
                        view: matched_values[matched[(*keys, target, view)]]
                        for view in ("all", "responding")
                    }
                    x = values[left_row, axis].astype(float, copy=False)
                    n_candidates = len(candidates) - 1
                    controlled = (
                        support[(target, "all")] >= options["min_shared_genes"]
                        or support[(target, "responding")] >= options["min_responding_genes"]
                    )
                    n = min(options["null_targets_per_query"], n_candidates) if controlled else 0
                    sampled = (
                        rng.choice(n_candidates, size=n, replace=False) if n else np.empty(0, int)
                    )
                    scores: dict[str, dict[str, list[float]]] = {
                        mode: {"all": [], "responding": []} for mode in modes
                    }
                    for offset in range(0, n, batch_size):
                        targets = [
                            candidates[int(i) + (int(i) >= target_index)]
                            for i in sampled[offset : offset + batch_size]
                        ]
                        indices = [lookup[(right, context_right, t)][0] for t in targets]
                        y = values[np.ix_(indices, axis)].astype(float, copy=False)
                        shared = np.isfinite(x)[None, :] & np.isfinite(y)
                        responding = shared & (
                            (np.abs(x)[None, :] > options["magnitude_threshold"])
                            | (np.abs(y) > options["magnitude_threshold"])
                        )
                        same_axes = np.array_equal(shared, responding)
                        common_cosines = None
                        for view, mask, minimum in (
                            ("all", shared, options["min_shared_genes"]),
                            ("responding", responding, options["min_responding_genes"]),
                        ):
                            if same_axes:
                                if common_cosines is None:
                                    common_cosines = _null_cosine_views(
                                        x,
                                        y,
                                        mask,
                                        mu_left,
                                        mu_right,
                                        modes,
                                        min(
                                            options["min_shared_genes"],
                                            options["min_responding_genes"],
                                        ),
                                    )
                                enough = mask.sum(axis=1) >= minimum
                                cosines = {
                                    mode: np.where(enough, cosine, np.nan)
                                    for mode, cosine in common_cosines.items()
                                }
                            else:
                                cosines = _null_cosine_views(
                                    x, y, mask, mu_left, mu_right, modes, minimum
                                )
                            for mode_index, (mode, cosine) in enumerate(cosines.items()):
                                scores[mode][view].extend(cosine.tolist())
                                if not np.isfinite(matched_scores[view][mode_index]):
                                    continue
                                valid = np.flatnonzero(np.isfinite(cosine))
                                priorities = plot_rngs[mode].random(len(valid))
                                bucket = reservoir[mode][view]
                                # Instantiate records only if they can enter the bounded sample.
                                cutoff = (
                                    -bucket[0][0]
                                    if len(bucket) >= options["null_plot_samples"]
                                    else 1.0
                                )
                                admitted = priorities <= cutoff
                                for j, priority in zip(
                                    valid[admitted], priorities[admitted], strict=True
                                ):
                                    record = dict(
                                        base,
                                        centering=mode,
                                        target_gene=target,
                                        null_target_gene=targets[j],
                                        view=view,
                                        cosine=float(cosine[j]),
                                        _priority=float(priority),
                                    )
                                    entry = (
                                        -float(priority),
                                        -(
                                            target_index * options["null_targets_per_query"]
                                            + offset
                                            + int(j)
                                        ),
                                        record,
                                    )
                                    if len(bucket) < options["null_plot_samples"]:
                                        heapq.heappush(bucket, entry)
                                    elif entry > bucket[0]:
                                        heapq.heapreplace(bucket, entry)
                    for mode_index, mode in enumerate(modes):
                        for view in ("all", "responding"):
                            score = matched_scores[view][mode_index]
                            null = np.asarray(scores[mode][view], dtype=float)
                            null = null[np.isfinite(null)] if np.isfinite(score) else np.array([])
                            ties = np.isclose(null, score, rtol=0, atol=1e-12)
                            wins = (score > null) & ~ties
                            median = float(np.median(null)) if len(null) else np.nan
                            rows.append(
                                dict(
                                    base,
                                    centering=mode,
                                    target_gene=target,
                                    view=view,
                                    matched_cosine=score,
                                    n_null_candidates=n_candidates,
                                    n_null_sampled=n,
                                    n_valid_null=len(null),
                                    n_wins=int(wins.sum()),
                                    n_ties=int(ties.sum()),
                                    mismatched_cosine=median,
                                    excess_cosine=score - median if len(null) else np.nan,
                                    discrimination_score=float(
                                        (wins.sum() + 0.5 * ties.sum()) / len(null)
                                    )
                                    if len(null)
                                    else np.nan,
                                    weight_eligible=len(null) >= options["min_null_for_weight"],
                                    status="measured"
                                    if len(null)
                                    else "matched_cosine_unavailable"
                                    if not np.isfinite(score)
                                    else "no_other_shared_targets"
                                    if not n_candidates
                                    else "no_valid_null_comparisons",
                                )
                            )
                draws = [
                    entry[2]
                    for buckets in reservoir.values()
                    for bucket in buckets.values()
                    for entry in bucket
                ]
                tables = dict(
                    contexts=pd.DataFrame(rows, columns=["centering", *_NULL_CONTEXT_COLUMNS]),
                    draws=pd.DataFrame(
                        draws, columns=["centering", *_NULL_DRAW_COLUMNS, "_priority"]
                    ),
                )
                _write_comparison_checkpoint(
                    checkpoint,
                    key,
                    tables,
                    rng=rng.bit_generator.state,
                    plot_rngs={mode: pr.bit_generator.state for mode, pr in plot_rngs.items()},
                )
            parts.append(tables["contexts"])
            if not tables["draws"].empty:
                draw_sample = _trim_null_draws(
                    pd.concat([draw_sample, tables["draws"]], ignore_index=True),
                    options["null_plot_samples"],
                )
            done += min(chunk_size, len(candidates) - start)
            if progress is not None:
                progress("all_centerings", "null", done, total)
    contexts = (
        pd.concat(parts, ignore_index=True)
        if parts
        else pd.DataFrame(columns=["centering", *_NULL_CONTEXT_COLUMNS])
    )
    return {
        mode: _null_report_tables(
            contexts.loc[contexts.centering.eq(mode)]
            .drop(columns="centering")
            .reset_index(drop=True),
            draw_sample.loc[draw_sample.centering.eq(mode)]
            .drop(columns=["centering", "_priority"])
            .reset_index(drop=True),
            options["min_null_for_weight"],
            options["min_targets_for_decision"],
        )
        for mode in modes
    }


def _validate_comparison_options(
    *,
    magnitude_threshold,
    expression_floor,
    min_shared_genes,
    min_responding_genes,
    min_targets_for_decision,
    null_targets_per_query,
    null_plot_samples,
    min_null_for_weight,
    null_seed,
):
    if (
        magnitude_threshold < 0
        or expression_floor <= 0
        or not np.isfinite([magnitude_threshold, expression_floor]).all()
    ):
        raise ValueError(
            "Require a finite nonnegative magnitude threshold and positive expression floor"
        )
    if min(min_shared_genes, min_responding_genes, min_targets_for_decision) < 1:
        raise ValueError("Minimum support counts must be positive")
    if any(
        not isinstance(n, (int, np.integer)) or n < 1
        for n in (null_targets_per_query, null_plot_samples, min_null_for_weight)
    ):
        raise ValueError("Null sample counts must be positive integers")
    if not isinstance(null_seed, (int, np.integer)) or null_seed < 0:
        raise ValueError("Null seed must be a nonnegative integer")


def _paired_comparison_view(
    effects: pd.DataFrame,
    contexts: pd.DataFrame,
    *,
    availability=None,
    magnitude_threshold=0.5,
    expression_floor=1e-5,
    min_shared_genes=50,
    min_responding_genes=20,
    min_targets_for_decision=20,
    null_targets_per_query=256,
    min_null_for_weight=200,
    null_plot_samples=256,
    null_seed=0,
    progress: Callable[[int, int], None] | None = None,
    null_progress: Callable[[int, int], None] | None = None,
    centering="raw",
    column_means=None,
    _values=None,
    _pairs=None,
    _null_report=None,
) -> dict[str, Any]:
    """Aggregate precomputed context pairs and nulls without repeating vector work."""
    _validate_comparison_options(
        magnitude_threshold=magnitude_threshold,
        expression_floor=expression_floor,
        min_shared_genes=min_shared_genes,
        min_responding_genes=min_responding_genes,
        min_targets_for_decision=min_targets_for_decision,
        null_targets_per_query=null_targets_per_query,
        null_plot_samples=null_plot_samples,
        min_null_for_weight=min_null_for_weight,
        null_seed=null_seed,
    )
    available = (
        paired_source_availability(effects, contexts) if availability is None else availability
    )
    metadata, columns = available["metadata"], available["delta_columns"]
    genes = [c.removeprefix("delta_") for c in columns]
    values = effects[columns].to_numpy() if _values is None else _values
    baselines = _baselines(contexts, genes)
    if _pairs is None:
        raise ValueError("Comparison aggregation requires precomputed matched results")
    pairs = _pairs
    target_pairs = _target_source_pairs(pairs)
    source_summary = _source_summary(target_pairs, min_targets_for_decision)
    reproducibility = _target_reproducibility(target_pairs, metadata)
    if _null_report is None:
        raise ValueError("Comparison aggregation requires precomputed null results")
    null_report = _null_report
    null_targets = null_report["null_target_source_pairs"]
    responding_null = null_targets.loc[null_targets.view.eq("responding")]
    null_reliability = (
        responding_null.groupby(["tier", "target_gene"])[
            [
                "discrimination_score",
                "excess_cosine",
                "weight_discrimination_score",
                "weight_cosine",
            ]
        ]
        .median()
        .reset_index()
    )
    null_support = responding_null.groupby(["tier", "target_gene"]).discrimination_score.count()
    null_reliability["n_null_source_pairs"] = [
        int(null_support.loc[(r.tier, r.target_gene)]) for r in null_reliability.itertuples()
    ]
    weight_support = responding_null.groupby(
        ["tier", "target_gene"]
    ).weight_discrimination_score.count()
    null_reliability["n_weight_source_pairs"] = [
        int(weight_support.loc[(r.tier, r.target_gene)]) for r in null_reliability.itertuples()
    ]
    reproducibility = reproducibility.merge(
        null_reliability, on=["tier", "target_gene"], how="left"
    )
    reproducibility["n_null_source_pairs"] = reproducibility.n_null_source_pairs.fillna(0).astype(
        int
    )
    reproducibility["n_weight_source_pairs"] = reproducibility.n_weight_source_pairs.fillna(
        0
    ).astype(int)
    reproducibility["fitting_weight_hint"] = reproducibility.weight_cosine.clip(0, 1) * (
        2 * reproducibility.weight_discrimination_score - 1
    ).clip(0, 1)
    reproducibility["prediction_shrinkage_hint"] = 1 - reproducibility.fitting_weight_hint
    attenuation, attenuation_curves, attenuation_groups = (
        signed_attenuation(
            metadata,
            values,
            baselines,
            genes,
            expression_floor=expression_floor,
            magnitude_threshold=magnitude_threshold,
        )
        if centering == "raw"
        else (pd.DataFrame(), pd.DataFrame(), pd.DataFrame())
    )
    policy = dict(
        artifact_schema_version=3,
        magnitude_threshold=magnitude_threshold,
        expression_floor=expression_floor,
        expression_units="equal-cell mean_fraction on the stored panel; required in both source controls",
        min_shared_genes=min_shared_genes,
        min_responding_genes=min_responding_genes,
        min_targets_for_decision=min_targets_for_decision,
        magnitude_ratio="abs(right)/abs(left)",
        response_definition="above magnitude threshold in either source; ratios require both",
        high_direction_sign=0.8,
        high_direction_cosine=0.5,
        low_direction_sign=0.6,
        low_direction_cosine=0.1,
        scattered_magnitude_iqr_fold=2.0,
        source_calibration="unavailable; no fitted multiplier",
        aggregation="context medians within target/source pair, then equal target or source-pair votes",
        reliability_hint="clip(weight_cosine,0,1) * clip(2*weight_discrimination_score-1,0,1); only contexts with at least min_null_for_weight valid distinct mismatches; rebuild within training folds",
        null_targets_per_query=null_targets_per_query,
        min_null_for_weight=min_null_for_weight,
        null_plot_samples=null_plot_samples,
        null_seed=int(null_seed),
        null_pairing="left target g vs uniformly sampled distinct right targets h shared in both fixed contexts; without replacement",
        null_discrimination="(wins + 0.5*ties)/valid draws; cosine ties within absolute tolerance 1e-12",
        null_discrimination_columns="discrimination_score is median context rate; discrimination_pooled is (summed wins + half summed ties)/summed valid draws",
        null_gene_axis="same pairwise finite/expression/response policy as matched; axes may differ by candidate, so PDS-style diagnostic, not official scoring",
        null_aggregation="context medians within target/source pair; equal targets for summaries, equal source pairs for target reliability",
        null_min_discrimination=0.55,
        null_min_excess_cosine=0.02,
        attenuation_B="within-source signed line means; maximal pairwise-disjoint biological-line source groups",
    )
    return dict(
        availability=available["availability"],
        tier_totals=available["tier_totals"],
        exclusions=available["exclusions"],
        pair_metrics=pairs,
        target_source_pairs=target_pairs,
        source_pair_summary=source_summary,
        target_reproducibility=reproducibility,
        attenuation_genes=attenuation,
        attenuation_curves=attenuation_curves,
        attenuation_groups=attenuation_groups,
        policy=policy,
        **null_report,
    )


def compare_paired_sources(
    effects,
    contexts,
    *,
    centering_report=None,
    compute_pca=True,
    pca_parallel_threshold=0.8,
    centering_progress=None,
    checkpoint_dir=None,
    resume=True,
    checkpoint_queries=250,
    null_batch_size=32,
    **options,
):
    """Keep raw evidence and compare all four two-way centering variants.

    Main effects are fitted only within each source/cell-line block. Row
    centering is applied after finite/expression/view restriction, separately
    for every matched and mismatched comparison. Raw responder masks stay
    fixed across variants; ratio/sign values describe transformed vectors.
    No dense centered dataset is stored or substituted for assembly effects.
    """
    available = options.pop("availability", None)
    if available is None:
        available = paired_source_availability(effects, contexts)
    columns = available["delta_columns"]
    values = effects[columns].to_numpy()
    diagnostic = (
        centering_report
        if centering_report is not None
        else centering_diagnostic(
            effects,
            metadata=available["metadata"],
            values=values,
            seed=options.get("null_seed", 0),
            compute_pca=compute_pca,
            pca_parallel_threshold=pca_parallel_threshold,
        )
    )
    centerings = ["raw", "gene_centered", "target_centered", "double_centered"]
    if diagnostic["blocks"].multiplicative_followup.any():
        centerings.append("col_orthogonal")
    from inspect import signature

    bound = signature(_paired_comparison_view).bind(effects, contexts, **options)
    bound.apply_defaults()
    parameter_names = (
        "magnitude_threshold",
        "expression_floor",
        "min_shared_genes",
        "min_responding_genes",
        "min_targets_for_decision",
        "null_targets_per_query",
        "min_null_for_weight",
        "null_plot_samples",
        "null_seed",
    )
    parameters = {
        name: bound.arguments[name].item()
        if isinstance(bound.arguments[name], np.generic)
        else bound.arguments[name]
        for name in parameter_names
    }
    _validate_comparison_options(**parameters)
    if any(
        not isinstance(n, (int, np.integer)) or n < 1 for n in (checkpoint_queries, null_batch_size)
    ):
        raise ValueError("Checkpoint and null batch sizes must be positive integers")
    baselines = _baselines(contexts, [c.removeprefix("delta_") for c in columns])
    checkpoint = _checkpoint_run(
        checkpoint_dir,
        values,
        available["metadata"],
        baselines,
        diagnostic["_columns"],
        columns,
        centerings,
        dict(
            **parameters,
            checkpoint_queries=int(checkpoint_queries),
            null_batch_size=int(null_batch_size),
            pca_parallel_threshold=float(pca_parallel_threshold),
        ),
    )

    def combined_progress(mode, stage, done, total):
        if centering_progress is not None:
            centering_progress(mode, stage, done, total)
        callback = options.get("progress" if stage == "agreement" else "null_progress")
        if callback is not None:
            callback(done, total)

    pair_views = _joint_matched_pairs(
        available["metadata"],
        values,
        baselines,
        diagnostic["_columns"],
        centerings,
        options=parameters,
        checkpoint=checkpoint,
        resume=resume,
        chunk_size=checkpoint_queries,
        progress=combined_progress,
    )
    null_views = _joint_null_controls(
        pair_views,
        available["metadata"],
        values,
        baselines,
        diagnostic["_columns"],
        options=parameters,
        checkpoint=checkpoint,
        resume=resume,
        chunk_size=checkpoint_queries,
        batch_size=null_batch_size,
        progress=combined_progress,
    )
    tables: dict[str, list[pd.DataFrame]] = {}
    raw_report = None
    shares = diagnostic["source_summary"].set_index("source").interaction_share
    block_shares = diagnostic["blocks"].set_index(["source", "cell_line"]).interaction_share
    context_shares = {
        (r.source, r.context): block_shares.loc[(r.source, r.cell_line)]
        for r in available["metadata"].drop_duplicates(["source", "context"]).itertuples()
    }
    target_shares = available["metadata"][["target_gene", "source"]].drop_duplicates()
    target_shares["interaction_share"] = target_shares.source.map(shares)
    target_shares = target_shares.groupby("target_gene").interaction_share.median()
    for centering in centerings:
        report = _paired_comparison_view(
            effects,
            contexts,
            availability=available,
            centering=centering,
            column_means=diagnostic["_columns"],
            _values=values,
            _pairs=pair_views[centering],
            _null_report=null_views[centering],
            **parameters,
        )
        for name, table in report.items():
            if (
                not isinstance(table, pd.DataFrame)
                or name.startswith("attenuation")
                or name in {"availability", "tier_totals", "exclusions"}
            ):
                continue
            # Carry the headline interaction energy with every source-pair table.
            if "source_left" in table and "source_right" in table:
                table["interaction_share_left"] = table.source_left.map(shares)
                table["interaction_share_right"] = table.source_right.map(shares)
                if "context_left" in table and "context_right" in table:
                    table["interaction_share_left"] = [
                        context_shares.get((r.source_left, r.context_left), np.nan)
                        for r in table.itertuples()
                    ]
                    table["interaction_share_right"] = [
                        context_shares.get((r.source_right, r.context_right), np.nan)
                        for r in table.itertuples()
                    ]
            elif name == "target_reproducibility":
                table["interaction_share_available_sources"] = table.target_gene.map(target_shares)
            tables.setdefault(name, []).append(table.assign(centering=centering))
        if centering == "raw":
            raw_report = report
    assert raw_report is not None
    for name, parts in tables.items():
        raw_report[f"centering_{name}"] = pd.concat(parts, ignore_index=True)
    for name, table in diagnostic.items():
        if isinstance(table, pd.DataFrame):
            raw_report[f"centering_{name}"] = table
    raw_report["policy"].update(
        artifact_schema_version=5,
        comparison_engine="joint masks and candidates across variants; translation-invariant ranks and paired dot products reused",
        checkpoint_directory=str(checkpoint) if checkpoint is not None else None,
        checkpoint_queries=int(checkpoint_queries),
        checkpoint_resume=bool(resume),
        null_batch_size=int(null_batch_size),
        centering_variants=centerings,
        centering_response_mask="raw responding union fixed across variants; row means recomputed on actual all/responding common expressed gene axis",
        centering_variance="raw sum of squares: row includes grand; column contribution col-grand; irregular NaNs have measured residual energy and closure error",
        centering_nan_pca="column-constant: measured columns only; irregular: nanmeans and mean-imputed residual only in PCA",
        centering_pca_parallel_threshold=pca_parallel_threshold,
        centering_projection="raw col and row-removed col-contrast source-panel coefficients persisted; col_orthogonal removes row offset then col-contrast projection on common axis; zero contrast leaves row-centered direction unchanged",
        centering_zero_null_floor=0.1,
        centering_training="fit context means and projections within training folds; held-out effect rows must not determine their own zero point",
    )
    nulls = raw_report["centering_null_source_pair_summary"]
    decisions = []
    projection_sources = set(
        diagnostic["blocks"].loc[
            diagnostic["blocks"].multiplicative_followup.astype(bool), "source"
        ]
    )
    for keys, group in nulls.groupby(["tier", "view", "source_left", "source_right"], sort=True):
        double = group.loc[group.centering.eq("double_centered")].iloc[0]
        projection_followup = keys[2] in projection_sources or keys[3] in projection_sources
        direction = "col_orthogonal" if projection_followup else "double_centered"
        evaluated = group.loc[group.centering.eq(direction)].iloc[0]
        primary = "undecided"
        if evaluated.n_valid_targets < raw_report["policy"]["min_targets_for_decision"]:
            verdict = "insufficient_centered_evidence"
        elif evaluated.mismatched_cosine_median > 0.1:
            verdict = "shared_structure_remains_null_required"
        elif (
            evaluated.matched_cosine_median > 0.1
            and evaluated.excess_cosine > 0.02
            and evaluated.discrimination_median > 0.55
        ):
            primary = direction
            verdict = (
                "col_orthogonal_primary_scalar_amplitude_separate"
                if projection_followup
                else "double_centered_primary_null_sanity_check"
            )
        else:
            verdict = "no_target_specific_centered_signal"
        decisions.append(
            dict(
                zip(["tier", "view", "source_left", "source_right"], keys, strict=True),
                primary_centering=primary,
                direction_centering=direction,
                projection_followup=projection_followup,
                decision=verdict,
                matched=evaluated.matched_cosine_median,
                mismatched=evaluated.mismatched_cosine_median,
                excess=evaluated.excess_cosine,
                discrimination=evaluated.discrimination_median,
                interaction_share_left=double.interaction_share_left,
                interaction_share_right=double.interaction_share_right,
            )
        )
    raw_report["centering_decisions"] = pd.DataFrame(
        decisions,
        columns=[
            "tier",
            "view",
            "source_left",
            "source_right",
            "primary_centering",
            "direction_centering",
            "projection_followup",
            "decision",
            "matched",
            "mismatched",
            "excess",
            "discrimination",
            "interaction_share_left",
            "interaction_share_right",
        ],
    )
    return raw_report


def paired_source_summary(report) -> str:
    """State technical identifiability, direction-first evidence and cancellation explicitly."""
    lines = []
    if "centering_source_summary" in report:
        for r in report["centering_source_summary"].itertuples():
            lines.append(
                f"{r.source} raw-energy decomposition: row={r.row_share:.1%}, column={r.col_share:.1%}, interaction={r.interaction_share:.1%} ({r.decomposition}; grand mean included in row)."
            )
    counts = report["tier_totals"].set_index("tier")
    if counts.loc["A", "n_context_pairs"] == 0:
        lines.append(
            "Tier A is empty: technical scale cannot be separated from biology with this data."
        )
    elif counts.loc["A", "n_pairs_with_baselines"] == 0:
        lines.append(
            "Tier A has matching keys but no pairs with usable controls; technical-scale agreement is not assessable."
        )
    else:
        lines.append(
            f"Tier A: {int(counts.loc['A', 'n_context_pairs'])} same-line/context pairs. Check experimental matching before attributing magnitude differences to technique."
        )
    summary = report["source_pair_summary"]
    null_summary = report.get("null_source_pair_summary", pd.DataFrame())
    null_lookup = {
        (r.tier, r.source_left, r.source_right): r
        for r in null_summary.itertuples()
        if r.view == "responding"
    }
    for tier in ("A", "B"):
        selected = (
            summary.loc[summary.tier.eq(tier) & summary.view.eq("responding")]
            if len(summary)
            else summary
        )
        if selected.empty:
            lines.append(f"Tier {tier}: no controlled agreement estimates.")
            continue
        for r in selected.itertuples():
            label = f"Tier {tier}, {r.source_left} vs {r.source_right}"
            if r.decision == "direction_first_supported_magnitudes_variable":
                conclusion = "High overall direction agreement with scattered magnitudes; perturbation specificity requires the mismatched control."
            elif r.decision == "direction_first_supported":
                conclusion = "Overall direction alignment is high; this alone does not establish perturbation-specific transfer."
            elif r.decision == "weak_transfer_use_more_aggressive_shrinkage":
                conclusion = "Poor direction agreement indicates weak observed cross-source agreement; reliability hints remain descriptive."
            else:
                conclusion = "Direction-first evidence is mixed or insufficient; no strong transfer conclusion."
            lines.append(
                f"{label}: {conclusion} (n targets={r.n_targets}, responding sign={r.sign_agreement_median:.3g}, cosine={r.cosine_median:.3g}, ratio IQR fold={r.ratio_iqr_fold:.3g})"
            )
            null = null_lookup.get((tier, r.source_left, r.source_right))
            if null is not None:
                verdict = (
                    "Matched targets exceed the mismatched baseline; target-specific discrimination is present on the controlled target set."
                    if null.specificity_decision == "target_specific_signal"
                    else "Little target-specific excess: a shared generic signature can explain the alignment."
                    if null.specificity_decision == "shared_signature_not_target_specific"
                    else "Too few controlled targets to decide target specificity."
                )
                lines.append(
                    f"{label} mismatched control: {verdict} (n targets={null.n_valid_targets}, matched={null.matched_cosine_median:.3g}, mismatched={null.mismatched_cosine_median:.3g}, excess={null.excess_cosine:.3g}, discrimination={null.discrimination_median:.3g})"
                )
    curves = report["attenuation_curves"]
    for tier in ("A", "B"):
        c = curves.loc[curves.tier.eq(tier) & curves.view.eq("responding") & curves.n_genes.gt(0)]
        if c.n_sources.nunique() >= 2:
            slope = float(
                np.polyfit(c.n_sources.to_numpy(float), c.mean_attenuation.to_numpy(float), 1)[0]
            )
            lines.append(
                f"Tier {tier} signed attenuation: coverage-bin slope={slope:.3g}. "
                + (
                    "Decline describes cancellation across the observed coverage bins; it does not establish a causal coverage effect."
                    if slope < 0
                    else "No declining bin trend; this diagnostic does not establish coverage-driven cancellation."
                )
            )
        else:
            lines.append(
                f"Tier {tier} signed attenuation: too few populated coverage bins to assess a trend."
            )
    lines.append(
        "Tier B remains biology/context-confounded. Reliability hints are not automatically applied and must be recomputed inside fitting folds."
    )
    lines.append(
        "Discrimination is a sampled PDS-style reference diagnostic, not the official scorer or a hard model-performance ceiling."
    )
    if "centering_decisions" in report:
        for r in report["centering_decisions"].itertuples():
            if r.view != "responding":
                continue
            lines.append(
                f"Tier {r.tier}, {r.source_left} vs {r.source_right}, {r.direction_centering}: {r.decision}; matched={r.matched:.3g}, mismatched={r.mismatched:.3g}, excess={r.excess:.3g}, discrimination={r.discrimination:.3g}; interaction energy={r.interaction_share_left:.1%}/{r.interaction_share_right:.1%}."
            )
        blocks = report["centering_blocks"]
        flagged = blocks.loc[blocks.multiplicative_followup.astype(bool)]
        if len(flagged):
            lines.append(
                f"Residual PC1 aligns with a context-mean axis in {len(flagged)} blocks. Inspect col_orthogonal comparisons and persisted col projection coefficients; amplitude is separate from direction."
            )
        else:
            lines.append(
                "No measured PC1/column alignment triggered the multiplicative follow-up; unavailable PCA results are not negative evidence."
            )
        lines.append(
            "Raw effects, context means, grand means and projection scalars are retained. These descriptive zero points use supplied rows; use fold-isolated inputs for model development."
        )
    return "\n".join(lines)


def save_paired_source_report(report, directory: str | Path) -> Path:
    """Persist target reliability and every denominator/result needed to audit it."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name, table in report.items():
        if isinstance(table, pd.DataFrame):
            temporary = directory / f"{name}.parquet.tmp"
            table.to_parquet(temporary, index=False)
            temporary.replace(directory / f"{name}.parquet")
    (directory / "policy.json").write_text(json.dumps(report["policy"], indent=2), encoding="utf-8")
    (directory / "summary.txt").write_text(paired_source_summary(report), encoding="utf-8")
    return directory


def _centering_report_view(report, centering):
    if centering == "raw":
        return report
    return {
        name: report[f"centering_{name}"].loc[report[f"centering_{name}"].centering.eq(centering)]
        for name in ("target_source_pairs", "null_target_source_pairs", "null_plot_draws")
    }


def render_pair_agreement(report, tier, centering="raw"):
    """Per-target distributions, separated by tier and full/response gene view."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    data = _centering_report_view(report, centering)["target_source_pairs"]
    data = data.loc[data.tier.eq(tier)]
    keys = sorted(set(zip(data.source_left, data.source_right, strict=True)))
    figure = Figure(figsize=(16, max(4, 0.34 * len(keys) + 2)), layout="constrained")
    axes = figure.subplots(1, 3, sharey=True)
    if not keys:
        axes[0].text(
            0.5, 0.5, f"Tier {tier}: no available pairs", transform=axes[0].transAxes, ha="center"
        )
    for axis, metric in zip(axes, ("cosine", "spearman", "magnitude_ratio"), strict=True):
        if data[metric].notna().sum() == 0:
            axis.text(0.5, 0.5, "No controlled estimates", transform=axis.transAxes, ha="center")
        for view, offset, color in (("all", -0.16, "#4776a8"), ("responding", 0.16, "#d57900")):
            if metric == "magnitude_ratio" and view == "all":
                continue  # Plot the response-restricted ratio once per centering.
            boxes, positions = [], []
            for i, (left, right) in enumerate(keys):
                values = data.loc[
                    data.source_left.eq(left) & data.source_right.eq(right) & data.view.eq(view),
                    metric,
                ].dropna()
                if len(values):
                    boxes.append(
                        dict(
                            med=values.median(),
                            q1=values.quantile(0.25),
                            q3=values.quantile(0.75),
                            whislo=values.quantile(0.1),
                            whishi=values.quantile(0.9),
                            fliers=[],
                        )
                    )
                    positions.append(i + offset if metric != "magnitude_ratio" else i)
            if boxes:
                axis.bxp(
                    boxes,
                    positions=positions,
                    widths=0.28,
                    orientation="horizontal",
                    showfliers=False,
                    patch_artist=True,
                    boxprops=dict(facecolor=color, alpha=0.55),
                    medianprops=dict(color="black"),
                )
        axis.set(xlabel=metric.replace("_", " "), yticks=range(len(keys)))
        axis.grid(axis="x", alpha=0.15)
        if metric == "magnitude_ratio":
            axis.set_xscale("log")
            axis.axvline(1, color="grey", linestyle="--", linewidth=1)
        else:
            axis.set_xlim(-1.05, 1.05)
    axes[0].set_yticklabels([f"{a}\n{b}" for a, b in keys], fontsize=8)
    axes[0].legend(
        handles=[
            Patch(facecolor="#4776a8", label="All shared expressed genes"),
            Patch(facecolor="#d57900", label="Responding genes"),
        ],
        fontsize=8,
    )
    figure.suptitle(
        f"Tier {tier}, {centering}: same-target agreement (per-target medians; boxes IQR, whiskers 10–90%)\nMagnitude ratio = right/left; no source multiplier fitted",
        fontsize=11,
    )
    return figure


def render_target_specificity(report, tier, view="responding", centering="raw"):
    """Matched target cosines, sampled mismatches and target discrimination."""
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch

    report = _centering_report_view(report, centering)
    targets = report["null_target_source_pairs"]
    targets = targets.loc[targets.tier.eq(tier) & targets.view.eq(view)]
    draws = report["null_plot_draws"]
    draws = draws.loc[draws.tier.eq(tier) & draws.view.eq(view)]
    keys = sorted(set(zip(targets.source_left, targets.source_right, strict=True)))
    figure = Figure(figsize=(13, max(4, 0.34 * len(keys) + 2)), layout="constrained")
    axes = figure.subplots(1, 2, sharey=True)
    for i, (left, right) in enumerate(keys):
        selected = targets.loc[targets.source_left.eq(left) & targets.source_right.eq(right)]
        selected = selected.loc[selected.discrimination_score.notna()]
        null = draws.loc[draws.source_left.eq(left) & draws.source_right.eq(right), "cosine"]
        for axis, values, position, color in (
            (axes[0], selected.matched_cosine, i - 0.16, "#4776a8"),
            (axes[0], null, i + 0.16, "#d57900"),
            (axes[1], selected.discrimination_score, i, "#4776a8"),
        ):
            values = values.dropna()
            if values.empty:
                continue
            box = dict(
                med=values.median(),
                q1=values.quantile(0.25),
                q3=values.quantile(0.75),
                whislo=values.quantile(0.1),
                whishi=values.quantile(0.9),
                fliers=[],
            )
            axis.bxp(
                [box],
                positions=[position],
                orientation="horizontal",
                widths=0.25,
                patch_artist=True,
                manage_ticks=False,
                boxprops={"facecolor": color, "alpha": 0.6},
            )
    axes[0].set(
        xlabel="Cosine: matched targets vs sampled different targets",
        xlim=(-1.05, 1.05),
        yticks=list(range(len(keys))),
        yticklabels=[f"{a}\n{b}" for a, b in keys],
    )
    axes[1].set(xlabel="Per-target discrimination (ties count half)", xlim=(-0.02, 1.02))
    axes[1].axvline(0.5, color="gray", linestyle="--", linewidth=1)
    axes[0].legend(
        handles=[
            Patch(color="#4776a8", label="Matched, valid-null targets"),
            Patch(color="#d57900", label="Sampled mismatched context pairs"),
        ],
        loc="upper left",
        fontsize=8,
    )
    if targets.discrimination_score.notna().sum() == 0:
        for axis in axes:
            axis.text(
                0.5,
                0.5,
                f"Tier {tier}: no controlled mismatched-target estimates",
                transform=axis.transAxes,
                ha="center",
            )
    figure.suptitle(
        f"Tier {tier}, {centering}: target specificity ({view}); boxes IQR, whiskers 10-90%"
    )
    return figure


def render_centering_variance(diagnostic):
    """One source bar, raw-energy-weighted blocks; approximate closure is visible."""
    from matplotlib.figure import Figure

    table = diagnostic["source_summary"]
    figure = Figure(figsize=(max(8, len(table) * 1.2), 4), layout="constrained")
    axis = figure.subplots()
    bottom = np.zeros(len(table))
    for term, color in (("row", "#4776a8"), ("col", "#d57900"), ("interaction", "#368b60")):
        fraction = table[f"{term}_share"].fillna(0).to_numpy()
        axis.bar(np.arange(len(table)), fraction, bottom=bottom, label=term, color=color)
        bottom += fraction
    axis.set(
        xticks=np.arange(len(table)),
        xticklabels=[
            f"{r.source}{'*' if r.decomposition != 'exact' else ''}" for r in table.itertuples()
        ],
        ylabel="Share of raw delta sum of squares",
        ylim=(0, max(1.05, float(bottom.max()) + 0.05) if len(bottom) else 1.05),
    )
    axis.tick_params(axis="x", labelrotation=25)
    axis.legend()
    axis.set_title(
        "Row (includes grand mean), column contrast, interaction\n* marks approximate NaN decomposition",
        fontsize=10,
    )
    return figure


def render_row_mean_distribution(diagnostic):
    """Descriptive row-mean histograms; no significance or magnitude cutoff."""
    from matplotlib.figure import Figure

    data = diagnostic["row_means"]
    sources = sorted(data.source.unique())
    figure = Figure(figsize=(12, max(3, 3 * ((len(sources) + 1) // 2))), layout="constrained")
    axes = figure.subplots(max(1, (len(sources) + 1) // 2), 2, squeeze=False)
    for axis, source in zip(axes.flat, sources, strict=False):
        row = data.loc[data.source.eq(source), "row_mean"].dropna()
        axis.hist(row, bins=50, color="#4776a8", alpha=0.8)
        axis.axvline(0, color="gray", linestyle="--", linewidth=1)
        axis.set(
            title=source,
            xlabel="Mean stored delta across measured genes",
            ylabel="Target/context rows",
        )
    for axis in list(axes.flat)[len(sources) :]:
        axis.set_visible(False)
    return figure


def render_signed_attenuation(report):
    """Gene-level cancellation and equal-gene bin means, never combining A and B."""
    from matplotlib.figure import Figure

    figure = Figure(figsize=(12, 4), layout="constrained")
    axes = figure.subplots(1, 2, sharey=True)
    genes, curves = report["attenuation_genes"], report["attenuation_curves"]
    maximum = max(2, int(genes.n_sources.max()) if len(genes) else 2)
    bins = list(range(2, maximum + 1))
    for axis, tier in zip(axes, ("A", "B"), strict=True):
        points = genes.loc[genes.tier.eq(tier) & genes.view.eq("responding")]
        axis.scatter(points.n_sources, points.mean_attenuation, s=6, alpha=0.08)
        for view, color in (("all", "#4776a8"), ("responding", "#d57900")):
            line = curves.loc[curves.tier.eq(tier) & curves.view.eq(view)]
            if len(line):
                line = line.set_index("n_sources").reindex(bins)
                axis.plot(bins, line.mean_attenuation, marker="o", label=view, color=color)
        axis.set(
            title=f"Tier {tier}",
            xlabel="Contributing sources for this target/gene",
            ylabel="|mean(delta)| / mean(|delta|)",
            ylim=(-0.02, 1.02),
            xticks=bins,
            xlim=(1.5, maximum + 0.5),
        )
        if points.empty:
            axis.text(
                0.5, 0.5, "No controlled multi-source ratios", transform=axis.transAxes, ha="center"
            )
        else:
            axis.legend(fontsize=8)
    return figure

# END AUDIT ENGINE.


# Extension contracts are intentionally separate from the preserved engine.
CAPABILITIES = {
    "pairing_and_coverage": "implemented_legacy_crispri_policy",
    "cosine_rank_sign_and_magnitude": "implemented",
    "sampled_mismatch_discrimination": "implemented_not_official_pds",
    "centering_and_residual_pca": "implemented_not_first_svd_removal",
    "signed_attenuation": "implemented",
    "reliability_hints": "implemented_heuristic_not_calibrated",
    "checkpoint_resume_and_plots": "implemented",
    "generic_signature_adapter": "not_implemented",
    "training_reference_fit_transform": "not_implemented",
    "first_svd_residualization": "not_implemented",
    "noise_corrected_cosine": "not_implemented",
    "independent_split_magnitude_structure": "not_implemented",
    "de_frequency_baseline": "not_implemented",
    "bootstrap_uncertainty": "not_implemented",
    "explicit_direct_target_masking": "not_implemented",
    "clawbio_native_bundle": "not_implemented",
}


def fit_training_reference(
    training_effects: pd.DataFrame, *, gene_names: Sequence[str], method: str
) -> dict[str, Any]:
    """TODO: fit a serializable reference on training rows only.

    Define a separate transform API for held-out rows. Existing compare calls
    fit descriptive context means on all supplied rows, not a held-out test.
    """
    raise NotImplementedError("Training-only reference fit/transform is not implemented")


def first_svd_residuals(
    effects: np.ndarray, *, n_components: int = 1, missing_policy: str
) -> dict[str, Any]:
    """TODO: uncentered SVD removal with recorded fitting rows and gene axis.

    Specify missingness, direct-target masking, strength selection, fit/transform
    boundaries and factor-estimation uncertainty. Existing double centering and
    col_orthogonal are different operations and must retain distinct names.
    """
    raise NotImplementedError("First-SVD-factor residualization is not implemented")


def noise_corrected_cosine(
    left: np.ndarray,
    right: np.ndarray,
    se_left: np.ndarray,
    se_right: np.ndarray,
    *,
    assumptions: dict[str, Any],
) -> dict[str, Any]:
    """TODO: subtract summed error variances from squared norms.

    Require compatible effect/SE scales, common finite genes, justified error
    independence (including shared controls), and an explicit low-signal rule.
    Preserve unclipped estimates, exclusions and support; never silently clip
    unsupported estimates into apparently valid correlations.
    """
    raise NotImplementedError("Standard-error-based noise-corrected cosine is not implemented")


def independent_split_magnitude_structure(
    split_left: np.ndarray, split_right: np.ndarray, *, split_metadata: dict[str, Any]
) -> dict[str, Any]:
    """TODO: independent-split residual products and magnitude rank-one energy.

    Match axes, justify independent split errors/control pools, specify how
    factors are estimated and report sensitivity to component removal/outliers.
    Absolute observed effects alone are not a noise-corrected substitute.
    """
    raise NotImplementedError("Independent-split residual-magnitude analysis is not implemented")


def evaluate_de_frequency_baseline(
    training_discoveries: pd.DataFrame,
    held_out_discoveries: pd.DataFrame,
    *,
    measured_gene_masks: dict[str, Any],
) -> dict[str, Any]:
    """TODO: train-only gene discovery frequencies and held-out ranking recovery.

    Distinguish unmeasured from tested-negative genes, original from residual
    discoveries and oracle set-size evaluation from predicting discovery counts.
    Record discovery thresholds, split assignments and response-strength strata.
    """
    raise NotImplementedError("Training-set DE-frequency baseline is not implemented")


def bootstrap_concordance_uncertainty(
    report: dict[str, Any], *, resampling_unit: str, seed: int, n_resamples: int
) -> dict[str, Any]:
    """TODO: uncertainty using justified biological/sample resampling units.

    Existing quartiles describe observed distributions; they are not confidence
    intervals. Account for overlapping context/source pairs and gene dependence.
    """
    raise NotImplementedError("Bootstrap confidence intervals are not implemented")


def mask_direct_target_outcomes(
    effects: pd.DataFrame, *, signature_to_target: dict[str, str], policy: str
) -> pd.DataFrame:
    """TODO: explicit direct-target exclusion on a documented gene mapping.

    The legacy pairwise engine does not explicitly remove delta_<target_gene>.
    This policy is only meaningful for signatures with an identified gene target;
    drug or environmental signatures must not receive invented target genes.
    """
    raise NotImplementedError("Explicit direct-target outcome masking is not implemented")


def make_demo_inputs(seed: int = 17) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Deterministic synthetic effects with shared and target-specific structure.

    Three sources give both same-context Tier A and different-line Tier B pairs.
    Missing features, amplitude changes and a shared gene pattern are intentional.
    These are simulation labels, not a reference biological dataset.
    """
    rng = np.random.default_rng(seed)
    n_targets, n_genes = 24, 96
    genes = [f"G{i:03d}" for i in range(n_genes)]
    targets = [f"T{i:03d}" for i in range(n_targets)]
    shared = rng.normal(0, 0.6, n_genes)
    specific = rng.normal(0, 1, (n_targets, n_genes))
    effects, contexts = [], []
    for source, line, amplitude in (("study_a", "line_a", 1.0),
                                    ("study_b", "line_a", 1.3),
                                    ("study_c", "line_b", 0.8)):
        matrix = 0.25 + shared + amplitude * specific + rng.normal(0, 0.1, specific.shape)
        if source == "study_c":
            matrix[:, -4:] = np.nan
        frame = pd.DataFrame(matrix, columns=[f"delta_{gene}" for gene in genes])
        frame["source"], frame["cell_line"], frame["target_gene"] = source, line, targets
        frame["modality"], frame["target_type"] = "crispri", "gene"
        effects.append(frame)
        row = dict(source=source, cell_line=line, context=line,
                   is_challenge=False, baseline_usable=True)
        row.update({f"baseline_fraction_{gene}": 1 / n_genes for gene in genes})
        contexts.append(row)
    return pd.concat(effects, ignore_index=True), pd.DataFrame(contexts)


