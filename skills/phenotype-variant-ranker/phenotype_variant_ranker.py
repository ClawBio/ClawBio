#!/usr/bin/env python3
"""Phenotype Variant Ranker - rank a proband's candidate variants against their HPO terms.

For each candidate gene, the skill finds which of the proband's HPO terms the gene is
annotated to in the official HPO gene annotations, counting annotations to more specific
(descendant) terms and leaving out annotations observed in zero patients. Each matched
term is weighted by its information content, so a rare phenotype counts for more than a
common one. Every rank lists the annotation lines behind it, the best single disease is
shown, ties are named, and genes with no link go to a "cannot decide" list.

For each HPO term the skill also lists the enriched cell types (q < 0.05, positive estimate) from the
published phenotype-cell type associations of Schilder et al. 2026 (Genome Med,
doi:10.1186/s13073-026-01692-0).

No model call is made anywhere in the scoring.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import sys
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = SKILL_DIR.parents[1]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import (
    Dataset,
    generate_report_footer,
    generate_report_header,
    skill_version,
    write_result_json,
)
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.textio import write_text_lf

SKILL_NAME = "phenotype-variant-ranker"
DEFAULT_Q_MAX = 0.05
SCORE_DIGITS = 9
HPO_ID = re.compile(r"^HP:\d{7}$")
EXCLUDED_FREQUENCY_TERM = "HP:0040285"  # Excluded (0%)

DEMO_DIR = SKILL_DIR / "demo"
DEMO_HPO = DEMO_DIR / "synthetic_proband_hpo.txt"
DEMO_CANDIDATES = DEMO_DIR / "synthetic_candidates.tsv"
DEMO_PHENOMIX = DEMO_DIR / "demo_phenomix_subset.tsv"
DEMO_G2P = DEMO_DIR / "demo_genes_to_phenotype_subset.tsv"
DEMO_ONTOLOGY = DEMO_DIR / "demo_hpo_subset.tsv"
DEMO_TERM_STATS = DEMO_DIR / "demo_term_stats.json"

_GH = "https://github.com"
PHENOMIX = {
    "file": "phenomix_results.tsv.gz",
    "url": f"{_GH}/neurogenomics/MSTExplorer/releases/download/v0.1.10/phenomix_results.tsv.gz",
    "release": "v0.1.10",
    "sha256": "f9c0deaf2c82c8a6ffdbf5993908606daec9b8e1effb07aedb7f11fb0c038a13",
    "dataset": Dataset(_GH, "neurogenomics/MSTExplorer/releases/v0.1.10/phenomix_results.tsv.gz", "v0.1.10"),
}
G2P = {
    "file": "genes_to_phenotype.txt",
    "url": f"{_GH}/obophenotype/human-phenotype-ontology/releases/download/v2026-09-01/genes_to_phenotype.txt",
    "release": "v2026-09-01",
    "sha256": "507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c",
    "dataset": Dataset(_GH, "obophenotype/human-phenotype-ontology/releases/v2026-09-01/genes_to_phenotype.txt",
                       "v2026-09-01"),
}
HPO_OBO = {
    "file": "hp.obo",
    "url": f"{_GH}/obophenotype/human-phenotype-ontology/releases/download/v2026-09-01/hp.obo",
    "release": "v2026-09-01",
    "sha256": "93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22",
    "dataset": Dataset(_GH, "obophenotype/human-phenotype-ontology/releases/v2026-09-01/hp.obo", "v2026-09-01"),
}

PHENOMIX_FIELDS = ("ctd", "model_id", "hpo_id", "CellType", "estimate", "p", "q")
G2P_FIELDS = ("gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id")


# --------------------------------------------------------------------------- #
# Inputs
# --------------------------------------------------------------------------- #

def _data_lines(path: Path) -> list[str]:
    with open(path, encoding="utf-8-sig") as f:  # -sig: a byte-order mark (Excel, Notepad) is dropped
        return [line.rstrip("\r\n") for line in f if line.strip() and not line.startswith("#")]


def load_hpo_terms(path: Path) -> list[str]:
    """One HPO ID per line (an optional label may follow a tab). Lines starting with # are comments."""
    terms: list[str] = []
    for line in _data_lines(Path(path)):
        term = line.split("\t")[0].strip()
        if not HPO_ID.match(term):
            raise ValueError(f"Not an HPO ID (expected HP:0000000): {term!r}")
        if term not in terms:
            terms.append(term)
    if not terms:
        raise ValueError(f"No HPO terms found in {Path(path).name}")
    return terms


def load_candidates(path: Path) -> list[dict]:
    """TSV with columns gene, variant, consequence. Lines starting with # are comments."""
    lines = _data_lines(Path(path))
    if not lines:
        raise ValueError(f"No candidates found in {Path(path).name}")
    reader = csv.DictReader(lines, delimiter="\t")
    missing = [c for c in ("gene", "variant", "consequence") if c not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"Candidate file needs columns gene, variant, consequence; missing: {', '.join(missing)}")
    rows, seen = [], set()
    for r in reader:
        gene = (r["gene"] or "").strip()
        if not gene:
            raise ValueError("Candidate row with an empty gene")
        variant = (r["variant"] or "").strip()
        if (gene, variant) in seen:
            raise ValueError(f"Candidate {gene} {variant} is listed more than once")
        seen.add((gene, variant))
        rows.append({"gene": gene, "variant": variant, "consequence": (r["consequence"] or "").strip()})
    if not rows:
        raise ValueError(f"No candidates found in {Path(path).name} (only a header)")
    return rows


def is_zero_frequency(value: str) -> bool:
    """True when an annotation's frequency says the feature was seen in no patient (0/n, 0%, HP:0040285)."""
    v = (value or "").strip()
    if v == EXCLUDED_FREQUENCY_TERM:
        return True
    m = re.fullmatch(r"(\d+)/(\d+)", v)
    if m:
        return int(m.group(1)) == 0
    m = re.fullmatch(r"(\d+(?:\.\d+)?)%", v)
    if m:
        return float(m.group(1)) == 0
    return False


# --------------------------------------------------------------------------- #
# Ontology
# --------------------------------------------------------------------------- #

@dataclass
class Ontology:
    names: dict[str, str]
    parents: dict[str, set[str]]
    obsolete: set[str]
    release: str
    alt_ids: dict[str, str] = field(default_factory=dict)  # merged (alt_id) term -> current term
    replaced_by: dict[str, str] = field(default_factory=dict)  # obsolete term -> its replacement
    _children: dict[str, set[str]] | None = field(default=None, repr=False)

    def children(self) -> dict[str, set[str]]:
        if self._children is None:
            kids: dict[str, set[str]] = {}
            for child, ps in self.parents.items():
                for p in ps:
                    kids.setdefault(p, set()).add(child)
            self._children = kids
        return self._children

    def resolve(self, term: str) -> tuple[str, str] | None:
        """A merged or replaced term's current ID and how it was found; None if the term has no current ID."""
        if term in self.alt_ids:
            return self.alt_ids[term], "alt_id"
        new = self.replaced_by.get(term)
        if term in self.obsolete and new in self.names and new not in self.obsolete:
            return new, "replaced_by"
        return None

    def descendants(self, term: str) -> set[str]:
        """The term and every term below it (is_a)."""
        kids = self.children()
        seen, stack = {term}, [term]
        while stack:
            for c in kids.get(stack.pop(), ()):
                if c not in seen:
                    seen.add(c)
                    stack.append(c)
        return seen


def parse_obo(path: Path) -> Ontology:
    names: dict[str, str] = {}
    parents: dict[str, set[str]] = {}
    obsolete: set[str] = set()
    alt_ids: dict[str, str] = {}
    replaced_by: dict[str, str] = {}
    release = ""
    current: str | None = None
    in_term = False
    with open(path, encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\r\n")  # also a Windows line ending
            if line.startswith("data-version:") and not release:
                release = "v" + line.split("releases/")[-1].strip()
            if line.startswith("["):
                in_term, current = line == "[Term]", None
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                current = line[4:].strip()
            elif current and line.startswith("name: "):
                names[current] = line[6:].strip()
            elif current and line.startswith("is_a: "):
                parents.setdefault(current, set()).add(line[6:].split("!")[0].strip())
            elif current and line.startswith("alt_id: "):
                alt_ids[line[8:].strip()] = current
            elif current and line.startswith("replaced_by: "):
                replaced_by[current] = line[13:].strip()
            elif current and line.strip() == "is_obsolete: true":
                obsolete.add(current)
    return Ontology(names, parents, obsolete, release or "unknown", alt_ids, replaced_by)


def load_ontology_subset(path: Path, release: str) -> Ontology:
    """The demo ontology slice: rows of term_id, name, parent_id ('-' for none)."""
    names: dict[str, str] = {}
    parents: dict[str, set[str]] = {}
    with open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            names[r["term_id"]] = r["name"]
            if r["parent_id"] != "-":
                parents.setdefault(r["term_id"], set()).add(r["parent_id"])
    return Ontology(names, parents, set(), release)


# --------------------------------------------------------------------------- #
# Reference data
# --------------------------------------------------------------------------- #

@dataclass
class ReferenceData:
    phenomix_rows: list[dict]
    g2p_rows: list[dict]
    ontology: Ontology
    term_stats: dict | None = None
    datasets: list[Dataset] = field(default_factory=list)


def default_cache_dir() -> Path:
    base = os.environ.get("CLAWBIO_CACHE")
    root = Path(base) if base else Path.home() / ".cache" / "clawbio"
    return root / SKILL_NAME


def ensure_reference_file(source: dict, cache_dir: Path) -> Path:
    """Return the cached file, downloading it once. The SHA-256 must match the pinned release."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / source["file"]
    if not target.exists():
        print(f"Downloading {source['file']} ({source['release']}) to {cache_dir} ...", file=sys.stderr)
        part = target.with_name(target.name + ".part")
        try:
            with urllib.request.urlopen(source["url"], timeout=600) as resp, open(part, "wb") as out:
                shutil.copyfileobj(resp, out)
            part.replace(target)
        except BaseException:
            part.unlink(missing_ok=True)  # no half-downloaded file left in the cache
            raise
    digest = sha256_file(target)
    if digest != source["sha256"]:
        raise RuntimeError(
            f"{target.name}: SHA-256 {digest} does not match the pinned {source['release']} "
            f"release ({source['sha256']}). Delete the file to download it again."
        )
    return target


def _require_columns(path: Path, found: list[str] | None, required: tuple[str, ...], delimiter: str) -> None:
    missing = [c for c in required if c not in (found or [])]
    if missing:
        name = "tab" if delimiter == "\t" else "comma"
        raise ValueError(
            f"{path.name}: missing column(s) {', '.join(missing)} when read as {name}-separated. "
            "The file format may have changed upstream; check the delimiter and header."
        )


def _read_phenomix(path: Path, terms: set[str] | None) -> list[dict]:
    # The upstream release file phenomix_results.tsv.gz (MSTExplorer v0.1.10) is comma-separated
    # despite its .tsv name. The bundled demo slice (.tsv, not gzipped) is tab-separated.
    gz = path.suffix == ".gz"
    opener = gzip.open if gz else open
    delimiter = "," if gz else "\t"
    rows = []
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        _require_columns(path, reader.fieldnames, PHENOMIX_FIELDS, delimiter)
        for line_no, r in enumerate(reader, start=2):
            if terms is None or r["hpo_id"] in terms:
                try:
                    q = float(r["q"])
                except ValueError:
                    q = math.nan
                if not 0 <= q <= 1:  # also catches NA, nan and inf: a q value must be a probability
                    raise ValueError(
                        f"{path.name}: column q is not a number between 0 and 1 on line {line_no} "
                        f"(hpo_id {r['hpo_id']}, value {r['q']!r})."
                    )
                try:
                    estimate = float(r["estimate"])
                except ValueError:
                    estimate = math.nan
                if not math.isfinite(estimate):
                    raise ValueError(
                        f"{path.name}: column estimate is not a finite number on line {line_no} "
                        f"(hpo_id {r['hpo_id']}, value {r['estimate']!r})."
                    )
                rows.append({k: r[k] for k in PHENOMIX_FIELDS})
    return rows


def _read_g2p(path: Path) -> list[dict]:
    rows = []
    with open(path, encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        _require_columns(path, reader.fieldnames, G2P_FIELDS, "\t")
        has_line = "source_line" in (reader.fieldnames or [])
        for i, r in enumerate(reader):
            row = {k: r[k] for k in G2P_FIELDS}
            row["source_line"] = int(r["source_line"]) if has_line else i + 2
            rows.append(row)
    return rows


def load_reference_data(*, demo: bool = False, terms: list[str] | None = None,
                        phenomix_path: Path | None = None, g2p_path: Path | None = None,
                        obo_path: Path | None = None, cache_dir: Path | None = None) -> ReferenceData:
    """The bundled demo slices, explicit file paths, or the pinned files from the cache."""
    term_set = set(terms) if terms else None
    if demo:
        stats = json.loads(DEMO_TERM_STATS.read_text(encoding="utf-8"))
        return ReferenceData(
            phenomix_rows=_read_phenomix(DEMO_PHENOMIX, term_set),
            g2p_rows=_read_g2p(DEMO_G2P),
            ontology=load_ontology_subset(DEMO_ONTOLOGY, HPO_OBO["release"]),
            term_stats=stats,
            datasets=[PHENOMIX["dataset"], G2P["dataset"], HPO_OBO["dataset"]],
        )
    cache = cache_dir or default_cache_dir()
    phenomix_path = phenomix_path or ensure_reference_file(PHENOMIX, cache)
    g2p_path = g2p_path or ensure_reference_file(G2P, cache)
    obo_path = obo_path or ensure_reference_file(HPO_OBO, cache)
    ontology = parse_obo(Path(obo_path))
    if term_set is not None:  # also read cell-type rows for the current IDs of merged or replaced terms
        term_set |= {found[0] for t in list(term_set) if (found := ontology.resolve(t))}
    return ReferenceData(
        phenomix_rows=_read_phenomix(Path(phenomix_path), term_set),
        g2p_rows=_read_g2p(Path(g2p_path)),
        ontology=ontology,
        datasets=[PHENOMIX["dataset"], G2P["dataset"], HPO_OBO["dataset"]],
    )


# --------------------------------------------------------------------------- #
# Analysis
# --------------------------------------------------------------------------- #

def resolve_terms(terms: list[str], ontology: Ontology) -> tuple[list[str], list[dict], list[dict]]:
    """Usable current IDs, terms not used (with a reason), and merged or replaced terms mapped to current IDs."""
    usable, not_used, mapped = set(), [], []
    for t in sorted(set(terms)):
        if t in ontology.names and t not in ontology.obsolete:
            usable.add(t)
        elif found := ontology.resolve(t):
            usable.add(found[0])
            mapped.append({"hpo_id": t, "used_as": found[0], "via": found[1]})
        elif t in ontology.obsolete:
            not_used.append({"hpo_id": t, "reason": f"obsolete in HPO {ontology.release}"})
        else:
            not_used.append({"hpo_id": t, "reason": f"not in HPO {ontology.release}"})
    return sorted(usable), not_used, mapped


def split_terms(terms: list[str], ontology: Ontology) -> tuple[list[str], list[dict]]:
    usable, not_used, _ = resolve_terms(terms, ontology)
    return usable, not_used


def compute_term_stats(terms: list[str], ontology: Ontology, g2p_rows: list[dict]) -> dict:
    """Genes annotated to each term or a descendant (zero-frequency rows left out), and IC = -ln(n / N)."""
    gene_terms: dict[str, set[str]] = {}
    for r in g2p_rows:
        if not is_zero_frequency(r["frequency"]):
            gene_terms.setdefault(r["gene_symbol"], set()).add(r["hpo_id"])
    total = len(gene_terms)
    desc = {t: ontology.descendants(t) for t in terms}
    stats: dict = {"total_genes": total, "terms": {}}
    for t in terms:
        n = sum(1 for ts in gene_terms.values() if ts & desc[t])
        stats["terms"][t] = {"name": ontology.names.get(t, ""), "genes": n,
                             "ic": -math.log(n / total) if n and total else None}
    stats["genes_matching_all_terms"] = (
        sum(1 for ts in gene_terms.values() if all(ts & desc[t] for t in terms)) if terms else 0)
    return stats


def cell_types_for_terms(terms: list[str], phenomix_rows: list[dict], q_max: float) -> dict:
    by_term: dict[str, list[dict]] = {t: [] for t in terms}
    for r in phenomix_rows:
        if r["hpo_id"] in by_term:
            by_term[r["hpo_id"]].append(r)
    out = {}
    for term in terms:
        rows = by_term[term]
        # Only significant rows with a positive estimate (enriched) are listed as behind the phenotype;
        # significant rows with a negative estimate are depleted cell types and are counted, not listed.
        sig = sorted(
            ({"atlas": r["ctd"], "cell_type": r["CellType"], "q": float(r["q"]), "model_id": r["model_id"]}
             for r in rows if float(r["q"]) < q_max and float(r["estimate"]) > 0),
            key=lambda x: (x["q"], x["atlas"], x["cell_type"]),
        )
        depleted = sum(1 for r in rows if float(r["q"]) < q_max and float(r["estimate"]) <= 0)
        status = "not_in_published_results" if not rows else ("significant" if sig else "no_significant_cell_type")
        out[term] = {"status": status, "tested_rows": len(rows), "cell_types": sig,
                     "significant_depleted_rows": depleted}
    return out


def _ic(stats: dict, term: str) -> float:
    return stats["terms"][term]["ic"] or 0.0


def _most_specific(terms: set[str], desc: dict[str, set[str]] | None) -> list[str]:
    """Matched terms minus any that a more specific matched term already implies, so a symptom scores once."""
    if not desc:
        return sorted(terms)
    return sorted(t for t in terms if not any(u != t and u in desc.get(t, ()) for u in terms))


def _best_disease(evidence: list[dict], stats: dict, desc: dict[str, set[str]] | None = None) -> dict:
    by_disease: dict[str, set[str]] = {}
    for e in evidence:
        by_disease.setdefault(e["disease_id"], set()).add(e["proband_term"])
    scored = [(round(sum(_ic(stats, t) for t in _most_specific(ts, desc)), SCORE_DIGITS), d, sorted(ts))
              for d, ts in by_disease.items()]
    score, disease, terms = min(scored, key=lambda x: (-x[0], x[1]))
    # The smallest ID is shown first; every other disease with the same score is named, as rank ties are.
    tied = sorted(d for sc, d, _ in scored if sc == score and d != disease)
    return {"disease_id": disease, "matched_terms": terms, "score": score, "tied_with": tied}


def link_candidates(terms: list[str], candidates: list[dict], refs: ReferenceData, stats: dict):
    desc = {t: refs.ontology.descendants(t) for t in terms}
    rows_by_gene: dict[str, list[dict]] = {}
    for r in refs.g2p_rows:
        rows_by_gene.setdefault(r["gene_symbol"], []).append(r)
    linked, undecided = [], []
    for c in candidates:
        evidence, excluded = [], []
        for r in rows_by_gene.get(c["gene"], []):
            for t in terms:
                if r["hpo_id"] in desc[t]:
                    entry = {"proband_term": t, "annotated_term": r["hpo_id"], "annotated_name": r["hpo_name"],
                             "relation": "direct" if r["hpo_id"] == t else "descendant",
                             "disease_id": r["disease_id"], "frequency": r["frequency"],
                             "source_line": r["source_line"]}
                    (excluded if is_zero_frequency(r["frequency"]) else evidence).append(entry)
        order = lambda e: (e["proband_term"], e["source_line"])
        evidence.sort(key=order)
        excluded.sort(key=order)
        if evidence:
            matched = sorted({e["proband_term"] for e in evidence})
            scored = _most_specific(set(matched), desc)  # a parent implied by a matched child is not added again
            linked.append({**c, "matched_terms": matched, "scored_terms": scored,
                           "score": round(sum(_ic(stats, t) for t in scored), SCORE_DIGITS),
                           "best_disease": _best_disease(evidence, stats, desc),
                           "evidence": evidence, "excluded_evidence": excluded})
            continue
        if c["gene"] not in rows_by_gene:
            code, reason = "gene_not_in_annotations", "Gene has no rows in the HPO gene annotations."
            other_case = sorted(g for g in rows_by_gene if g.upper() == c["gene"].upper())
            if other_case:  # symbols are matched exactly; point out a likely typo in letter case
                reason += f" The annotations have {', '.join(other_case)} (different letter case)."
        elif excluded:
            code, reason = ("only_zero_frequency_annotations",
                            "Gene's only links to these terms were observed in zero patients.")
        else:
            code, reason = "no_matching_terms", "Gene has HPO annotations, but none to these terms or below them."
        undecided.append({**c, "reason_code": code, "reason": reason, "excluded_evidence": excluded})
    return linked, undecided


def rank(linked: list[dict]) -> list[dict]:
    """Competition ranking on score: equal scores share a rank, and ties are named."""
    ordered = sorted(linked, key=lambda r: (-r["score"], r["gene"], r["variant"]))
    ranked: list[dict] = []
    for i, row in enumerate(ordered):
        prev = ranked[-1] if ranked else None
        ranked.append({**row, "rank": prev["rank"] if prev and prev["score"] == row["score"] else i + 1})
    for row in ranked:
        row["tied_with"] = sorted(f"{o['gene']}:{o['variant']}" for o in ranked
                                  if o is not row and o["score"] == row["score"])
    return ranked


def analyse(terms: list[str], candidates: list[dict], refs: ReferenceData,
            q_max: float = DEFAULT_Q_MAX) -> dict:
    usable, not_used, mapped = resolve_terms(terms, refs.ontology)
    if refs.term_stats is None:
        stats = compute_term_stats(usable, refs.ontology, refs.g2p_rows)
    else:
        bundled = refs.term_stats
        if not set(usable) <= set(bundled["terms"]):
            raise ValueError("Bundled demo statistics cover only the demo HPO terms; run without --demo.")
        stats = {"total_genes": bundled["total_genes"],
                 "terms": {t: bundled["terms"][t] for t in usable},
                 "genes_matching_all_terms": (bundled["genes_matching_all_terms"]
                                              if sorted(bundled["terms"]) == usable else None)}
    linked, undecided = link_candidates(usable, candidates, refs, stats)
    ranked = rank(linked)
    undecided.sort(key=lambda r: (r["gene"], r["variant"]))
    result = {
        "hpo_terms": usable,
        "terms_not_used": not_used,
        "q_max": q_max,
        "term_stats": stats,
        "cell_types": cell_types_for_terms(usable, refs.phenomix_rows, q_max),
        "ranked": ranked,
        "cannot_decide": undecided,
        "top_is_tied": len([r for r in ranked if r["rank"] == 1]) > 1,
    }
    if mapped:  # only present when a merged or replaced HPO ID was given
        result["terms_mapped"] = mapped
    return result


# --------------------------------------------------------------------------- #
# Outputs
# --------------------------------------------------------------------------- #

def _write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def _label(term: str, stats: dict) -> str:
    return f"{term} {stats['terms'].get(term, {}).get('name', '')}".rstrip()


def _implied_note(r: dict) -> str:
    """Name matched terms left out of the score because a more specific matched term implies them."""
    implied = [t for t in r["matched_terms"] if t not in r["scored_terms"]]
    return f" (not scored, implied by a more specific match: {', '.join(implied)})" if implied else ""


def _report(result: dict, header: str) -> str:
    stats, k = result["term_stats"], len(result["hpo_terms"])
    lines = [header, "## Proband HPO terms", "",
             (f"Information content (IC) = -ln(genes annotated to the term or below / {stats['total_genes']:,} "
             "annotated genes). Rarer phenotypes weigh more."), "",
             "| Term | Genes annotated | IC |", "|---|---|---|"]
    for t in result["hpo_terms"]:
        s = stats["terms"][t]
        ic = f"{s['ic']:.3f}" if s["ic"] is not None else "-"
        lines.append(f"| {_label(t, stats)} | {s['genes']:,} | {ic} |")
    for t in result.get("terms_mapped", []):
        lines.append(f"\nMapped: {t['hpo_id']} is used as {t['used_as']} ({t['via']} in HPO).")
    for t in result["terms_not_used"]:
        lines.append(f"\nNot used: {t['hpo_id']} ({t['reason']}).")
    if stats["genes_matching_all_terms"] is not None:
        lines += ["", "## How specific is this phenotype?", "",
                  (f"{stats['genes_matching_all_terms']:,} of {stats['total_genes']:,} annotated genes match all "
                  f"{k} terms. Phenotype alone cannot single out one gene among them; variant evidence is needed.")]
    lines += ["", "## Ranked candidates", "",
              ("Score = sum of IC over the proband's terms the gene is annotated to (or below). "
              "Annotations observed in zero patients are not counted."), "",
              "| Rank | Gene | Variant | Consequence | Score | Terms matched | Best single disease |",
              "|---|---|---|---|---|---|---|"]
    for r in result["ranked"]:
        bd = r["best_disease"]
        lines.append(f"| {r['rank']} | {r['gene']} | {r['variant']} | {r['consequence']} | {r['score']:.3f} | "
                     f"{len(r['matched_terms'])} of {k}{_implied_note(r)} | "
                     f"{bd['disease_id']} ({len(bd['matched_terms'])} of {k})"
                     + (f"; tied with {', '.join(bd['tied_with'])}" if bd["tied_with"] else "") + " |")
    if not result["ranked"]:
        lines.append("No candidate gene is annotated to any of these terms.")
    if result["top_is_tied"]:
        top = [r["gene"] for r in result["ranked"] if r["rank"] == 1]
        lines += ["", (f"**Cannot separate the top candidates ({', '.join(top)}):** they share the highest score "
                      "on phenotype evidence. The best single disease column shows which one disease explains "
                      "the most terms.")]
    lines += ["", "### Evidence", "", ("Every line number refers to genes_to_phenotype.txt "
              "(all rows in tables/evidence.tsv)."), ""]
    for r in result["ranked"]:
        parts = []
        for t in r["matched_terms"]:
            ev = [e for e in r["evidence"] if e["proband_term"] == t]
            first = ev[0]
            how = "" if first["relation"] == "direct" else f" via {first['annotated_term']} {first['annotated_name']}"
            parts.append(f"{t}{how} (line {first['source_line']}, {first['disease_id']}"
                         f"{f'; +{len(ev) - 1} more' if len(ev) > 1 else ''})")
        lines.append(f"- **{r['gene']}**: " + "; ".join(parts))
    lines += ["", "## Cannot decide", ""]
    if result["cannot_decide"]:
        lines += ["| Gene | Variant | Reason |", "|---|---|---|"]
        for r in result["cannot_decide"]:
            note = "".join(f" (line {e['source_line']}: {e['annotated_term']} {e['annotated_name']}, "
                           f"{e['frequency']})" for e in r["excluded_evidence"][:3])
            lines.append(f"| {r['gene']} | {r['variant']} | {r['reason']}{note} |")
    else:
        lines.append("None.")
    lines += ["", f"## Cell types behind each phenotype (q < {result['q_max']}, enriched)", "",
              ("From the published phenotype-cell type associations (Schilder et al. 2026). Only enriched cell "
              "types (positive estimate) are listed; significantly depleted ones are counted, not listed. "
              "Top five per term; all listed rows are in tables/celltypes_per_term.tsv."), ""]
    for t, v in result["cell_types"].items():
        if v["status"] == "not_in_published_results":
            lines.append(f"- **{_label(t, stats)}**: not in the published results; cannot decide.")
        elif v["status"] == "no_significant_cell_type":
            lines.append(f"- **{_label(t, stats)}**: no enriched cell type at q < {result['q_max']} "
                         f"({v['tested_rows']} tested, {v['significant_depleted_rows']} significantly depleted); "
                         "cannot decide.")
        else:
            top = ", ".join(f"{c['cell_type']} ({c['atlas']}, q={c['q']:.2g})" for c in v["cell_types"][:5])
            lines.append(f"- **{_label(t, stats)}**: {len(v['cell_types'])} enriched"
                         f" ({v['significant_depleted_rows']} significantly depleted, not listed). {top}")
    lines += ["", "## Method and limits", "",
              ("- Gene-term links follow the HPO hierarchy: an annotation to a more specific term counts for the "
              "broader proband term, never the reverse."),
              ("- The score weighs terms, not genes: genes matching the same terms tie. Cell types describe the "
              "phenotype and do not change the score."),
              "- Variant evidence (ClinVar, population frequency, predicted effect) is not assessed here.",
              generate_report_footer()]
    return "\n".join(lines)


def write_outputs(result: dict, output_dir: Path, input_files: list[Path], demo: bool) -> list[Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    tables = output_dir / "tables"
    _write_tsv(tables / "ranked_variants.tsv",
               ["rank", "gene", "variant", "consequence", "score", "matched_terms", "scored_terms", "best_disease",
                "best_disease_terms", "best_disease_tied_with", "tied_with"],
               [[r["rank"], r["gene"], r["variant"], r["consequence"], f"{r['score']:.6f}",
                 ",".join(r["matched_terms"]), ",".join(r["scored_terms"]), r["best_disease"]["disease_id"],
                 ",".join(r["best_disease"]["matched_terms"]), ",".join(r["best_disease"]["tied_with"]) or "-",
                 ",".join(r["tied_with"]) or "-"]
                for r in result["ranked"]])
    ev_rows = []
    for r in result["ranked"] + result["cannot_decide"]:
        for status, key in (("counted", "evidence"), ("excluded_zero_frequency", "excluded_evidence")):
            for e in r.get(key, []):
                ev_rows.append([r["gene"], e["proband_term"], e["relation"], e["annotated_term"],
                                e["annotated_name"], e["disease_id"], e["frequency"], e["source_line"], status])
    _write_tsv(tables / "evidence.tsv",
               ["gene", "proband_term", "relation", "annotated_term", "annotated_name", "disease_id",
                "frequency", "source_line", "status"], ev_rows)
    _write_tsv(tables / "celltypes_per_term.tsv", ["hpo_id", "status", "atlas", "cell_type", "q", "model_id"],
               [[t, v["status"], c["atlas"], c["cell_type"], f"{c['q']:.4g}", c["model_id"]]
                for t, v in result["cell_types"].items() for c in v["cell_types"]]
               + [[t, v["status"], "-", "-", "-", "-"] for t, v in result["cell_types"].items() if not v["cell_types"]])
    _write_tsv(tables / "cannot_decide.tsv", ["gene", "variant", "consequence", "reason_code", "reason"],
               [[r["gene"], r["variant"], r["consequence"], r["reason_code"], r["reason"]]
                for r in result["cannot_decide"]])

    version = skill_version(__file__)
    header = generate_report_header(
        "Phenotype Variant Ranker Report", SKILL_NAME, version, input_files,
        {"Data": f"HPO {G2P['release']} (hp.obo, genes_to_phenotype); phenomix_results {PHENOMIX['release']} "
                 f"(Schilder et al. 2026){' - bundled demo slices' if demo else ''}"},
    )
    write_text_lf(output_dir / "report.md", _report(result, header))

    top = [r["gene"] for r in result["ranked"] if r["rank"] == 1]
    summary = {
        "hpo_terms": len(result["hpo_terms"]), "terms_not_used": len(result["terms_not_used"]),
        "candidates": len(result["ranked"]) + len(result["cannot_decide"]),
        "ranked": len(result["ranked"]), "cannot_decide": len(result["cannot_decide"]),
        "top_candidates": top, "top_is_tied": result["top_is_tied"],
        "genes_matching_all_terms": result["term_stats"]["genes_matching_all_terms"],
    }
    input_checksum = hashlib.sha256("".join(sha256_file(p) for p in input_files).encode()).hexdigest()
    datasets = [PHENOMIX["dataset"], G2P["dataset"], HPO_OBO["dataset"]]
    write_result_json(output_dir, SKILL_NAME, version, summary, result,
                      input_checksum=input_checksum, datasets=datasets)
    return [output_dir / "report.md", output_dir / "result.json", tables / "ranked_variants.tsv",
            tables / "evidence.tsv", tables / "celltypes_per_term.tsv", tables / "cannot_decide.tsv"]


def write_reproducibility(output_dir: Path, args: argparse.Namespace, outputs: list[Path]) -> None:
    script = Path("skills") / SKILL_NAME / "phenotype_variant_ranker.py"
    cmd_args: list = ["--demo"] if args.demo else [
        "--input", ReproPath(Path(args.input).resolve()), "--hpo", ReproPath(Path(args.hpo).resolve())]
    cmd_args += ["--q-max", str(args.q_max), "--output", ReproPath(output_dir, anchor="output_dir")]
    write_portable_commands_sh(output_dir, ReproCommand(script, cmd_args, comment="Replay this run"),
                               repo_root=_PROJECT_ROOT)
    env = write_environment_yml(output_dir, "clawbio-phenotype-variant-ranker", [])
    write_checksums([*outputs, env], output_dir, anchor=output_dir)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, help="Candidate variants TSV (columns: gene, variant, consequence)")
    p.add_argument("--hpo", type=Path, help="Proband HPO terms, one ID per line")
    p.add_argument("--output", type=Path, required=True, help="Output directory")
    p.add_argument("--q-max", type=float, default=DEFAULT_Q_MAX, help="q-value cut-off for cell types (default 0.05)")
    p.add_argument("--cache-dir", type=Path, help="Where the reference files are cached (default ~/.cache/clawbio)")
    p.add_argument("--demo", action="store_true", help="Run on the synthetic proband with bundled data slices")
    args = p.parse_args(argv)
    if not args.demo and (args.input is None or args.hpo is None):
        p.error("provide --input and --hpo, or --demo")
    if not 0 < args.q_max <= 1:
        p.error("--q-max must be in (0, 1]")
    return args


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    hpo_path = DEMO_HPO if args.demo else args.hpo
    cand_path = DEMO_CANDIDATES if args.demo else args.input
    try:
        terms = load_hpo_terms(hpo_path)
        candidates = load_candidates(cand_path)
        refs = load_reference_data(demo=args.demo, terms=terms, cache_dir=args.cache_dir)
        result = analyse(terms, candidates, refs, args.q_max)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    if not result["hpo_terms"]:
        print("Error: none of the HPO terms is usable: "
              + "; ".join(f"{t['hpo_id']} {t['reason']}" for t in result["terms_not_used"]), file=sys.stderr)
        return 1
    output_dir = args.output.resolve()
    outputs = write_outputs(result, output_dir, [Path(hpo_path), Path(cand_path)], args.demo)
    write_reproducibility(output_dir, args, outputs)
    top = [r["gene"] for r in result["ranked"] if r["rank"] == 1]
    print(f"Ranked {len(result['ranked'])}, cannot decide {len(result['cannot_decide'])}, "
          f"top: {', '.join(top) or 'none'}{' (tied)' if result['top_is_tied'] else ''}")
    print(f"Report: {output_dir / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
