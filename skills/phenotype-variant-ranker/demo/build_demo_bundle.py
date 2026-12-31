#!/usr/bin/env python3
"""Rebuild the demo slices in this folder from the three pinned full files.

Usage: python skills/phenotype-variant-ranker/demo/build_demo_bundle.py --full-data-dir <dir>
<dir> must hold phenomix_results.tsv.gz, genes_to_phenotype.txt and hp.obo with the pinned SHA-256.
Rows of the two tables are copied unchanged (plus source_line); the ontology slice and the term
statistics are derived from hp.obo and genes_to_phenotype.txt by the skill's own functions.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.util
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("pvr_build", HERE.parent / "phenotype_variant_ranker.py")
pvr = importlib.util.module_from_spec(_spec)
sys.modules["pvr_build"] = pvr
_spec.loader.exec_module(pvr)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full-data-dir", type=Path, required=True)
    full = ap.parse_args().full_data_dir
    for src in (pvr.PHENOMIX, pvr.G2P, pvr.HPO_OBO):
        pvr.ensure_reference_file(src, full)  # verifies the SHA-256 only; files are already there
    terms = pvr.load_hpo_terms(pvr.DEMO_HPO)
    genes = {c["gene"] for c in pvr.load_candidates(pvr.DEMO_CANDIDATES)}

    with gzip.open(full / pvr.PHENOMIX["file"], "rt", encoding="utf-8", newline="") as f:
        rows = [[r[k] for k in pvr.PHENOMIX_FIELDS] for r in csv.DictReader(f) if r["hpo_id"] in terms]
    rows.sort(key=lambda x: (x[2], x[0], x[3]))
    with open(pvr.DEMO_PHENOMIX, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(pvr.PHENOMIX_FIELDS)
        w.writerows(rows)

    with open(full / pvr.G2P["file"], encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        kept = [[str(i + 2), *r] for i, r in enumerate(reader) if r[1] in genes]
    with open(pvr.DEMO_G2P, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["source_line", *header])
        w.writerows(kept)

    onto = pvr.parse_obo(full / pvr.HPO_OBO["file"])
    keep = set().union(*(onto.descendants(t) for t in terms))
    edges = sorted((t, onto.names[t], p) for t in keep for p in (onto.parents.get(t, set()) & keep) or {"-"})
    with open(pvr.DEMO_ONTOLOGY, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["term_id", "name", "parent_id"])
        w.writerows(edges)

    stats = pvr.compute_term_stats(sorted(terms), onto, pvr._read_g2p(full / pvr.G2P["file"]))
    pvr.DEMO_TERM_STATS.write_text(json.dumps(stats, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"phenomix rows {len(rows)}, gene rows {len(kept)}, ontology terms {len(keep)}, "
          f"genes matching all terms {stats['genes_matching_all_terms']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
