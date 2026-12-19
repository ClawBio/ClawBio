"""Load file-based skill modules under unique names, as the runner does."""
import importlib.util
import sys
from pathlib import Path

import pytest

SKILL = Path(__file__).resolve().parents[1]


def load(name):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    try:
        spec.loader.exec_module(module)
    except Exception:
        sys.modules.pop(name, None)
        raise
    return module


if (SKILL / "perturb_audit_engine.py").exists():
    load("perturb_audit_engine")


@pytest.fixture
def audit():
    return load("perturb_audit")


@pytest.fixture
def bundle():
    import pandas as pd

    effects, contexts, baselines, signatures = [], [], [], []
    for i in range(3):
        signatures.append(dict(signature_id=f"p{i}", intervention_type="chemical",
                               intervention_id=f"compound{i}", dose_id="10uM", time_id="24h"))
    for source, bio in (("a", "line::one"), ("b", "line::one"), ("c", "line::two")):
        contexts.append(dict(source_id=source, context_id="local", biological_id=bio,
                             condition_id="resting", include=True, baseline_usable=True))
        for g in range(3):
            baselines.append(dict(source_id=source, context_id="local", outcome_gene=f"g{g}",
                                  baseline_value=0.1, baseline_scale="mean_fraction"))
        for i in range(3):
            for g in range(3):
                effects.append(dict(source_id=source, context_id="local", signature_id=f"p{i}",
                                    outcome_gene=f"g{g}", effect=2.0 if i == g else 0.0))
    manifest = dict(schema_version=1, mode="generic", effect_scale="log2fc_mean_fraction",
                    effect_definition="equal-cell fractions; pseudocount=1e-6; matched controls",
                    effect_direction="perturbed_minus_control", gene_namespace="synthetic-v1",
                    baseline_scale="mean_fraction", baseline_mode="expressed",
                    pairing_policy="same_condition", eligible_intervention_types=["chemical"],
                    magnitude_threshold=0.5, expression_floor=1e-5)
    return dict(effects=pd.DataFrame(effects), contexts=pd.DataFrame(contexts),
                baselines=pd.DataFrame(baselines), signatures=pd.DataFrame(signatures), manifest=manifest)
