"""Strict local schemas; adapters preserve values and explicit metadata.

The engine's internal historical target_gene/cell_line names stand for neutral
signature/context IDs here. Modalities and biological identities are never inferred.
"""
from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


@dataclass
class PreparedAudit:
    effects: pd.DataFrame
    contexts: pd.DataFrame
    manifest: dict[str, Any]
    signatures: pd.DataFrame
    context_metadata: pd.DataFrame
    inputs: list[Path]


SCALES = {
    "log2fc_mean_fraction": "mean_fraction",
    "difference_mean_log_expression": "mean_log_expression",
}


def required(frame, fields, label):
    missing = set(fields) - set(frame)
    if missing:
        raise ValueError(f"Missing {label} columns: {sorted(missing)}")


def keys(frame, fields, label):
    required(frame, fields, label)
    if frame[fields].isna().any().any() or frame.duplicated(fields).any():
        raise ValueError(f"Missing or duplicate {label} keys; replicate aggregation is upstream")
    for field in fields:
        if not frame[field].map(lambda v: isinstance(v, str) and bool(v.strip())).all():
            raise ValueError(f"{label}.{field} requires nonempty string identifiers")


def boolean(series, label, *, nullable=False):
    if not series.map(lambda v: (nullable and pd.isna(v)) or isinstance(v, (bool, np.bool_))).all():
        raise ValueError(f"{label} must contain real boolean values")


def numeric(series, label):
    try:
        values = pd.to_numeric(series, errors="raise").astype(float)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"{label} must be numeric or missing") from exc
    if np.isinf(values).any():
        raise ValueError(f"Infinite {label}")
    if series.map(lambda v: isinstance(v, (bool, np.bool_))).any():
        raise ValueError(f"{label} cannot be boolean")
    return values


def validate_manifest(manifest):
    m = dict(manifest)
    for field in ("effect_scale", "effect_definition", "effect_direction", "gene_namespace",
                  "baseline_scale", "baseline_mode", "pairing_policy"):
        if not isinstance(m.get(field), str) or not m[field].strip():
            raise ValueError(f"Declare {field} explicitly")
    if m.get("schema_version") != 1 or m.get("mode") not in {"generic", "legacy_crispri"}:
        raise ValueError("Require schema_version=1 and explicit generic or legacy_crispri mode")
    if m["effect_scale"] not in SCALES or SCALES[m["effect_scale"]] != m["baseline_scale"]:
        raise ValueError("Incompatible effect_scale/baseline_scale; no automatic conversion")
    if m["effect_direction"] != "perturbed_minus_control":
        raise ValueError("effect_direction must be perturbed_minus_control (ratio numerator is perturbed)")
    if m["baseline_mode"] != "expressed":
        raise ValueError("Only expressed baseline mode is available; baseline_free is unavailable")
    if m["pairing_policy"] not in {"same_condition", "cross_biology_any_condition", "legacy"}:
        raise ValueError("Unknown pairing_policy")
    if m["mode"] == "generic":
        if m["pairing_policy"] == "legacy":
            raise ValueError("Generic input requires an explicit neutral pairing policy")
        types = m.get("eligible_intervention_types")
        if not isinstance(types, list) or not types or any(not isinstance(t, str) or not t.strip() for t in types):
            raise ValueError("Declare eligible_intervention_types")
    elif (m["pairing_policy"] != "legacy" or m["effect_scale"] != "log2fc_mean_fraction"):
        raise ValueError("legacy_crispri requires legacy pairing and log2fc_mean_fraction")
    for field in ("magnitude_threshold", "expression_floor"):
        value = m.get(field)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not np.isfinite(value):
            raise ValueError(f"Declare a finite {field} in the declared input units")
        if value < 0 or (field == "expression_floor" and value == 0):
            raise ValueError(f"Invalid {field}")
    return m


def consistent(frame, manifest):
    for field in ("effect_scale", "effect_definition", "effect_direction", "gene_namespace", "baseline_scale"):
        if field in frame and not frame[field].eq(manifest[field]).all():
            raise ValueError(f"Mixed or missing {field}; all rows must match the manifest")


def adapt_generic_signature_tables(*, effects, contexts, baselines, signatures, manifest):
    """Long or wide effects to aligned engine tables; no effect or control imputation."""
    m = validate_manifest(manifest)
    effects, contexts, baselines, signatures = [x.copy(deep=True) for x in
                                               (effects, contexts, baselines, signatures)]
    for frame in (effects, contexts, baselines, signatures):
        if frame.columns.duplicated().any():
            raise ValueError("duplicate table column names")
        consistent(frame, m)
    if effects.empty:
        raise ValueError("No effect measurements")
    ekeys = ["source_id", "context_id", "signature_id"]
    ckeys = ["source_id", "context_id"]
    keys(contexts, ckeys, "context")
    required(contexts, ["biological_id", "condition_id", "include"], "context")
    for field in ("biological_id", "condition_id"):
        if not contexts[field].map(lambda v: isinstance(v, str) and bool(v.strip())).all():
            raise ValueError(f"Declare context {field}; identity is never inferred")
    boolean(contexts.include, "context.include")
    if "baseline_usable" in contexts:
        boolean(contexts.baseline_usable, "baseline_usable", nullable=True)
    keys(signatures, ["signature_id"], "signature")
    for field in ("intervention_type", "intervention_id", "dose_id", "time_id"):
        required(signatures, [field], "signature")
        if not signatures[field].map(lambda v: isinstance(v, str) and bool(v.strip())).all():
            raise ValueError(f"Declare signature {field}; use an explicit not_applicable if justified")
    if "outcome_gene" in effects or "effect" in effects:
        keys(effects, [*ekeys, "outcome_gene"], "effect")
        required(effects, ["effect"], "effect")
        effects["effect"] = numeric(effects.effect, "effect")
        wide = effects.pivot(index=ekeys, columns="outcome_gene", values="effect")
        wide.columns = [f"delta_{g}" for g in wide.columns]
        wide = wide.reset_index()
    else:
        keys(effects, ekeys, "effect")
        columns = sorted(c for c in effects if c.startswith("effect_"))
        # Semantic declarations are metadata, not outcome-gene columns.
        columns = [c for c in columns if c not in {"effect_scale", "effect_definition", "effect_direction"}]
        if not columns or any(c == "effect_" for c in columns):
            raise ValueError("Wide input requires effect_<outcome_gene> columns")
        wide = effects[ekeys + columns].copy()
        for column in columns:
            wide[column] = numeric(wide[column], column)
        wide = wide.rename(columns={c: "delta_" + c.removeprefix("effect_") for c in columns})
    if not set(wide.signature_id) <= set(signatures.signature_id):
        raise ValueError("Effect signature has no signature metadata")
    known = set(contexts[ckeys].itertuples(index=False, name=None))
    if not set(wide[ckeys].itertuples(index=False, name=None)) <= known:
        raise ValueError("Effect context has no context metadata")
    keys(baselines, [*ckeys, "outcome_gene"], "baseline")
    required(baselines, ["baseline_value", "baseline_scale"], "baseline")
    if not set(baselines[ckeys].itertuples(index=False, name=None)) <= known:
        raise ValueError("Baseline has unknown context")
    baselines["baseline_value"] = numeric(baselines.baseline_value, "baseline_value")
    if m["baseline_scale"] == "mean_fraction" and not baselines.baseline_value.dropna().between(0, 1).all():
        raise ValueError("mean_fraction baseline must lie in [0,1]")
    base = baselines.pivot(index=ckeys, columns="outcome_gene", values="baseline_value")
    base.columns = [f"baseline_fraction_{g}" for g in base.columns]
    contexts = contexts.merge(base.reset_index(), on=ckeys, how="left", validate="one_to_one")
    # This JSON tuple is a collision-free exact key, never a parsed display name.
    contexts["context"] = [json.dumps([b, c], ensure_ascii=True) for b, c in
                           contexts[["biological_id", "condition_id"]].itertuples(index=False, name=None)]
    if contexts.duplicated(["source_id", "context"]).any():
        raise ValueError("Multiple context IDs resolve to the same biological identity/condition; aggregate upstream")
    wide = wide.merge(signatures[["signature_id", "intervention_type"]], on="signature_id", validate="many_to_one")
    rename = dict(source_id="source", context_id="cell_line", signature_id="target_gene", intervention_type="modality")
    wide = wide.rename(columns=rename).sort_values(["source", "cell_line", "target_gene"]).reset_index(drop=True)
    columns = ["source", "cell_line", "target_gene", "modality"] + sorted(c for c in wide if c.startswith("delta_"))
    return PreparedAudit(wide[columns], contexts.rename(columns=rename).sort_values(["source", "cell_line"]).reset_index(drop=True),
                         m, signatures.sort_values("signature_id").reset_index(drop=True),
                         contexts.drop(columns=[c for c in contexts if c.startswith("baseline_fraction_")]), [])


def read_table(path):
    path = Path(path)
    if path.suffix.lower() == ".parquet":
        return pd.read_parquet(path)
    if path.suffix.lower() not in {".csv", ".tsv"}:
        raise ValueError(f"Expected CSV, TSV or Parquet: {path.name}")
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    with path.open(encoding="utf-8-sig", newline="") as handle:
        header = next(csv.reader(handle, delimiter=sep), [])
    if len(set(header)) != len(header):
        raise ValueError("duplicate table column names")
    return pd.read_csv(path, sep=sep)


def load_manifest(path):
    path = Path(path).resolve()
    m = validate_manifest(json.loads(path.read_text(encoding="utf-8")))
    names = ("effects", "contexts", "baselines", "signatures") if m["mode"] == "generic" else ("effects", "contexts")
    paths = {}
    for name in names:
        if not isinstance(m.get(name), str) or not m[name].strip():
            raise ValueError(f"Manifest requires local {name} table path")
        paths[name] = (path.parent / m[name]).resolve()
    frames = {name: read_table(p) for name, p in paths.items()}
    if m["mode"] == "generic":
        prepared = adapt_generic_signature_tables(**frames, manifest=m)
    else:
        effects, contexts = frames["effects"], frames["contexts"]
        keys(effects, ["source", "cell_line", "target_gene"], "legacy effect")
        required(effects, ["modality", "target_type"], "legacy effect")
        keys(contexts, ["source", "cell_line"], "legacy context")
        required(contexts, ["context", "is_challenge"], "legacy context")
        boolean(contexts.is_challenge, "is_challenge")
        if "baseline_usable" in contexts:
            boolean(contexts.baseline_usable, "baseline_usable", nullable=True)
        for frame, prefix in ((effects, "delta_"), (contexts, "baseline_fraction_")):
            consistent(frame, m)
            for column in frame:
                if column.startswith(prefix):
                    frame[column] = numeric(frame[column], column)
                    if prefix == "baseline_fraction_" and not frame[column].dropna().between(0, 1).all():
                        raise ValueError("Legacy baseline fractions must lie in [0,1]")
        if not set(effects[["source", "cell_line"]].itertuples(index=False, name=None)) <= set(contexts[["source", "cell_line"]].itertuples(index=False, name=None)):
            raise ValueError("Missing legacy context metadata")
        prepared = PreparedAudit(effects, contexts, m, pd.DataFrame(), pd.DataFrame(), [])
    prepared.inputs = [path, *paths.values()]
    # Output manifests describe inputs by filename; replay uses the real paths separately.
    prepared.manifest = {**m, **{name: p.name for name, p in paths.items()}}
    return prepared
