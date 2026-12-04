#!/usr/bin/env python3
"""Smoke-test the workspace GWAS harmonizer on truth-blind simulation summaries."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

from gwas_sim_genotypes import Bed, frequency


def run(simulation, harmonizer, output, build):
    manifest = json.loads((simulation / "simulation_manifest.json").read_text())
    if not manifest["source"]["hashes_verified"] or manifest["cohorts"]["participant_overlap"]:
        raise ValueError("The simulation did not pass input integrity checks")
    output.mkdir()
    prefix = simulation / "controlled_errors" / "baseline" / "genotypes"
    panel = output / "reference.tsv.gz"
    subprocess.run([sys.executable, str(harmonizer / "plink_panel.py"), "--prefix",
                    str(prefix), "--output", str(panel)], check=True)
    bed = Bed(prefix)
    by_id = pd.Series(frequency(bed.read(slice(None))), index=bed.bim.id)
    summary = pd.read_csv(simulation / "benchmark" / "null.tsv", sep="\t")
    summary = summary.loc[summary.qc_pass, ["chrom", "pos", "id", "a1", "a2", "beta", "se", "p"]].copy()
    summary["eaf"] = summary.id.map(by_id)
    phenotype = pd.read_csv(simulation / "phenotype_quantitative.tsv", sep="\t")
    summary["n"] = int(phenotype["null"].notna().sum())
    # The GWAS mean-imputes on the full panel, while the harmonizer uses observed effect-allele frequencies.
    if phenotype["null"].isna().any():
        raise ValueError("This matched-panel smoke test requires a complete null phenotype")
    summary.to_csv(output / "clean.tsv", sep="\t", index=False)

    configuration = {
        "source_build": build, "target_build": build,
        "study_ancestry": "same simulated sample", "reference_ancestry": "same simulated sample",
        "reference_id": "Simulation matched genotype panel for software validation",
        "effect_scale": "beta", "se_scale": "beta", "panel_format": "plink_a2",
        "columns": {"ea": "a1", "oa": "a2"},
    }
    config_file = output / "harmonizer_config.json"
    config_file.write_text(json.dumps(configuration, indent=2) + "\n")

    def harmonize(label):
        subprocess.run([sys.executable, str(harmonizer / "harmonize.py"), "run",
                        "--input", str(output / f"{label}.tsv"), "--config", str(config_file),
                        "--reference", str(panel), "--output", str(output / label)], check=True)
        return pd.read_csv(output / label / "audit.tsv.gz", sep="\t")

    clean = harmonize("clean")
    accepted = pd.read_csv(output / "clean" / "accepted.tsv.gz", sep="\t")
    beta = accepted.merge(summary[["id", "beta"]], left_on="source_id", right_on="id")
    if len(beta) != len(accepted) or not np.allclose(beta.beta_panel_a2, -beta.beta):
        raise ValueError("Accepted harmonizer effects disagree with expected A2 direction")
    candidates = summary.loc[
        ~summary.a1.str.cat(summary.a2).isin(["AT", "TA", "CG", "GC"])
        & (summary.eaf.sub(0.5).abs() > 0.15)]
    chosen = candidates.index[:3]
    if len(chosen) != 3:
        raise ValueError("Not enough unambiguous variants for summary QC probe")
    broken = summary.copy()
    error_rows = {"frequency_mismatch": int(chosen[0]), "invalid_p": int(chosen[1]),
                  "duplicate_variant": int(chosen[2])}
    broken.loc[chosen[0], ["a1", "a2"]] = summary.loc[chosen[0], ["a2", "a1"]].to_numpy()
    broken.loc[chosen[1], "p"] = 1.2
    broken = pd.concat([broken, summary.loc[[chosen[2]]]])
    broken.to_csv(output / "injected.tsv", sep="\t", index=False)
    audit = harmonize("injected")
    expected = {reason: str(summary.loc[idx, "id"]) for reason, idx in error_rows.items()}
    observed = {reason: int((audit.loc[audit.id == variant, "reason"] == reason).sum())
                for reason, variant in expected.items()}
    result = {"clean_accepted": len(accepted), "clean_rejected": int((clean.status == "rejected").sum()),
              "a2_effect_directions_validated": len(beta), "injected_variants": expected,
              "detections": observed, "passed": observed == {"frequency_mismatch": 1,
                                                             "invalid_p": 1, "duplicate_variant": 2}}
    (output / "validation.json").write_text(json.dumps(result, indent=2) + "\n")
    if not result["passed"]:
        raise ValueError(f"Harmonizer detection checks failed: {observed}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulation", type=Path, required=True)
    parser.add_argument("--harmonizer-scripts", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--build", required=True)
    arguments = parser.parse_args()
    run(arguments.simulation, arguments.harmonizer_scripts, arguments.out, arguments.build)


if __name__ == "__main__":
    main()
