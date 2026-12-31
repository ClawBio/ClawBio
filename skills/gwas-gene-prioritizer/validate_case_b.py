"""Compare finished Case B rankings with answers fixed before any real run.

Case B loci are known-locus positive controls: they were known when the islet datasets were
chosen, so a match shows the method behaves as expected there. It is not independent
biological validation, which would need held-out loci with an external gold standard.
Reads expected_answers.json only here, after ranking. The prioritiser never sees it.
Usage: python validate_case_b.py --results-root <dir containing case_b_*/result.json>
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _flags(g: dict) -> str:
    f = g.get("flags") or ""
    return f if isinstance(f, str) else ", ".join(f)


def validate(results_root: Path) -> list[dict]:
    expected = json.loads((HERE / "case_studies" / "expected_answers.json").read_text(encoding="utf-8"))
    rows = []
    for case, exp in expected.items():
        if case.startswith("_"):
            continue
        f = results_root / case / "result.json"
        if not f.exists():
            rows.append({"case": case, "expected": exp["expected_gene"], "outcome": "not run"})
            continue
        r = json.loads(f.read_text(encoding="utf-8"))
        r = r.get("data", r)  # standard ClawBio result.json envelope
        ranking = r["ranking"]
        symbols = [g["symbol"] for g in ranking]
        gene = exp["expected_gene"]
        rank = symbols.index(gene) + 1 if gene in symbols else None
        g = ranking[rank - 1] if rank else {}
        tier = g.get("tier")
        if rank == 1 and tier in (1, 2):
            outcome = "MATCH (expected gene rank 1, clean colocalisation)"
        elif rank == 1:
            outcome = f"PARTIAL MATCH (expected gene rank 1 but Tier {tier}: {_flags(g) or g.get('reason', '')})"
        elif rank:
            outcome = f"NO MATCH (expected gene rank {rank}, Tier {tier})"
        else:
            outcome = "NO MATCH (expected gene not among candidates)"
        rows.append({"case": case, "expected": gene, "rank": rank, "tier": tier,
                     "best_pp_h4": g.get("best_pp_h4"), "top_gene": symbols[0] if symbols else None,
                     "nearest_gene": r["locus"].get("nearest_gene"), "outcome": outcome})
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-root", required=True, type=Path)
    a = ap.parse_args(argv)
    rows = validate(a.results_root)
    print("| Case | Expected | Rank | Tier | Best PP.H4 | Top gene | Nearest gene | Outcome |")
    print("|---|---|---|---|---|---|---|---|")
    for x in rows:
        pp = x.get("best_pp_h4")
        print(f"| {x['case']} | {x['expected']} | {x.get('rank')} | {x.get('tier')} | "
              f"{'' if pp is None else f'{pp:.3f}'} | {x.get('top_gene')} | {x.get('nearest_gene')} | {x['outcome']} |")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
