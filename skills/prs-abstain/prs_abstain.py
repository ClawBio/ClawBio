#!/usr/bin/env python3
"""prs-abstain — gate polygenic score percentiles on ancestry transferability.

One job: decide whether a PRS percentile is interpretable for a given individual,
and refuse to report it when it is not. This skill does not infer ancestry
(see `ancestry-risk-profiler`, `claw-ancestry-pca`) and does not compute polygenic
scores (see `gwas-prs`). It sits between them.

ClawBio is a research and educational tool. It is not a medical device.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shlex
import statistics as st
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

SKILL_DIR = Path(__file__).resolve().parent
if str(SKILL_DIR.parents[1]) not in sys.path:
    sys.path.insert(0, str(SKILL_DIR.parents[1]))

from clawbio.common.reproducibility import (
    write_checksums,
    write_commands_sh,
    write_environment_yml,
)

__version__ = "0.4.0"

EXAMPLES = SKILL_DIR / "examples"
DEFAULT_PCS = ("PC1", "PC2", "PC3", "PC4")

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and "
    "does not provide clinical diagnoses. Consult a healthcare professional "
    "before making any medical decisions."
)
NOT_REASSURANCE = (
    "A withheld percentile is **not evidence of low risk**. It means this score "
    "cannot be interpreted for this individual, not that their risk is average or low."
)
# Kosoy et al. 2009 (Hum Mutat 30:69-78, PMID 18683858) validated continental
# assignment with AIM subsets as small as 24; 30 sits deliberately above that
# validated floor. Same bound used by ancestry-risk-profiler.
DEFAULT_MIN_MARKERS = 30


class CalibrationError(ValueError):
    """Raised when a reference population cannot support a defensible threshold."""


@dataclass
class Individual:
    sample_id: str
    population: str | None
    pcs: Sequence[float] | None
    n_markers_shared: int | None
    sex: str | None = None


@dataclass
class Calibration:
    reference_population: str
    pcs_used: tuple[str, ...]
    centroid: list[float]
    n: int
    mean: float
    sd: float
    k_sd: float
    threshold: float
    within_max: float
    nearest_other: float | None
    other_populations: dict[str, float] = field(default_factory=dict)

    @property
    def overreach_check_ran(self) -> bool:
        """False when the panel holds no non-reference individual: the
        overreach check then has nothing to compare against and did not run,
        which is a recorded gap, not a pass."""
        return self.nearest_other is not None

    @property
    def threshold_exceeds_nearest_other(self) -> bool:
        """True when the threshold is wide enough to admit non-reference individuals.

        >= because decide() releases at dist <= threshold: a threshold equal to
        the nearest non-reference distance already admits that individual."""
        return self.nearest_other is not None and self.threshold >= self.nearest_other


@dataclass
class Decision:
    sample_id: str
    verdict: str
    distance: float | None
    threshold: float
    reason: str
    remedy: str
    n_markers_shared: int | None
    declared_population: str | None
    # Machine-readable reason class, so the plain-language report can name the
    # actual cause instead of collapsing every refusal onto one sentence.
    cause: str | None = None



# ══════════════════════════════════════════════════════════════════════════════
# v0.2 — Applicability, score integrity, and per-variant allele-frequency audit
#
# Mechanism this section exists to expose: for every curated score in the demo,
# the EUR reference mean equals Sum(2 * AF_EUR * w) to within rounding. The
# percentile is therefore centred on a European allele-frequency calculation.
# Re-centring on another population's frequencies shifts the mean by
# Sum(2 * (AF_pop - AF_ref) * w), and that sum decomposes variant by variant.
# ══════════════════════════════════════════════════════════════════════════════

PALINDROMIC = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

# Traits whose scores are derived in, and clinically meaningful for, one sex only.
SEX_SPECIFIC = {
    "female": ("breast", "ovarian", "cervical", "cervix", "endometrial", "uterine"),
    "male": ("prostate", "testicular"),
}

# "cervical" also names the neck: cervical artery dissection, cervical spine
# or disc disease, cervical dystonia, cervical rib. A trait that uses the word
# in that sense is not a cancer of the cervix and must not be sex-restricted
# by a substring match (Manuel, PR #348 review). Only the word "cervical" is
# re-read here; every other sex-specific keyword keeps its plain match.
#
# Order matters. Cervix terms are checked first and win: "cervical cancer
# lymph node metastasis" names a neck structure but is still a cancer of the
# cervix, and must stay female-only. The neck pattern takes no free word
# between "cervical" and the neck term, so "cervical carcinoma spinal
# metastasis" cannot ride through on an arbitrary middle word either.
_GYN_CERVICAL = re.compile(
    r"\b(?:cervix|cancer\w*|carcinoma\w*|adenocarcinoma\w*|neoplas\w*|intraepithelial"
    r"|dysplasia|tumou?rs?|malignan\w*|squamous|hpv|papillomavirus|cin\s?[123]?|uterine|uteri)\b")
_NON_GYN_CERVICAL = re.compile(
    r"\bcervical\s+(?:(?:vertebral|internal|carotid)\s+)?(?:arter\w*|carotid|spine|spinal"
    r"|spondyl\w*|vertebr\w*|disc|discs|radiculopath\w*|myelopath\w*|dystonia|rib|ribs"
    r"|lymph\w*)\b")


def _sex_keyword_hits(t: str, keywords: tuple[str, ...]) -> bool:
    for k in keywords:
        if k not in t:
            continue
        if k == "cervical" and not _GYN_CERVICAL.search(t):
            gyn = re.sub(_NON_GYN_CERVICAL, "", t)
            if "cervical" not in gyn:
                continue
        return True
    return False


@dataclass
class ScoreDefinition:
    pgs_id: str
    trait: str
    build: str | None
    variants: list[dict[str, Any]]
    # True for ClawBio curated panels (#clawbio_panel_id header): their
    # reference mean is Sum(2*AF*w) over af_reference by construction. An
    # authentic PGS Catalog file carries no such guarantee.
    curated: bool = False
    # The file's own #weights header says the effect weights are not the
    # published betas (the ClawBio curated demo panels declare
    # "#weights=approximate; NOT the published betas"). Kept verbatim so the
    # refusal can quote it; empty when the file makes no such declaration.
    weights_declaration: str = ""

    @property
    def weights_approximate(self) -> bool:
        w = self.weights_declaration.lower()
        return "approximate" in w or "not the published" in w or "illustrative" in w


@dataclass
class Applicability:
    applicable: bool
    reason: str


@dataclass
class ScoreAudit:
    pgs_id: str
    n_total: int
    n_matched: int
    weight_total: float
    weight_covered: float
    weight_coverage: float
    weight_at_risk: float
    top1_share: float
    effective_n: float
    palindromic_n: int
    palindromic_share: float
    missing_top: list[dict[str, Any]] = field(default_factory=list)


@dataclass
class IntegrityVerdict:
    passed: bool
    reasons: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


@dataclass
class AFShift:
    pgs_id: str
    population: str
    n_variants_with_af: int
    coverage: float
    shift_raw: float
    shift_sd: float | None  # None when the reference sd could not be derived
    per_variant: list[dict[str, Any]] = field(default_factory=list)
    sd_note: str = ""  # why sd was or was not derived (provenance, not arithmetic)
    weight_coverage: float = 1.0  # share of |weight| that had a population frequency


# Column-name fallback chains, in preference order. Harmonised PGS Catalog
# downloads carry hm_* columns whose values supersede the author-submitted
# ones; files without harmonised columns fall through to the submitted names.
_SCORE_COLUMNS = {
    "rsid": ("hm_rsID", "rsID"),
    "chr": ("hm_chr", "chr_name"),
    "pos": ("hm_pos", "chr_position"),
    "effect_allele": ("effect_allele",),
    "other_allele": ("other_allele", "hm_inferOtherAllele", "reference_allele"),
    "weight": ("effect_weight",),
    "af_reference": ("allelefrequency_effect",),
}
_REQUIRED_SCORE_FIELDS = ("rsid", "effect_allele", "weight")


def _resolve_columns(header_names: list[str], fp: Path) -> dict[str, int]:
    """Map logical field -> column index by header name, never by position."""
    index = {name: i for i, name in enumerate(header_names)}
    resolved: dict[str, int] = {}
    for field_, candidates in _SCORE_COLUMNS.items():
        for cand in candidates:
            if cand in index:
                resolved[field_] = index[cand]
                break
    missing = [f for f in _REQUIRED_SCORE_FIELDS if f not in resolved]
    if missing:
        raise ValueError(
            f"{fp.name}: cannot locate required column(s) {missing} in header "
            f"{header_names!r}. Recognised names per field: "
            + "; ".join(f"{f}: {list(_SCORE_COLUMNS[f])}" for f in missing))
    return resolved


def load_score_definitions(path: Path) -> dict[str, ScoreDefinition]:
    """Load scoring files (authentic PGS Catalog or ClawBio curated panels).

    Columns are resolved by header name (harmonised hm_* names preferred),
    never by position: authentic PGS Catalog harmonised files and the bundled
    demo files order their columns differently. A malformed effect weight is
    an error naming the file and line, not a silent skip.
    """
    out: dict[str, ScoreDefinition] = {}
    for fp in sorted(Path(path).glob("*.txt")):
        hdr: dict[str, str] = {}
        # A header key can continue over several lines (the curated panels
        # spread #weights= over four). hdr keeps the last value, as before;
        # the weights declaration is read from all of its lines, since the
        # word that matters ("approximate") sits on the first one.
        weights_lines: list[str] = []
        cols: dict[str, int] | None = None
        variants: list[dict[str, Any]] = []
        for lineno, line in enumerate(fp.read_text().splitlines(), start=1):
            if line.startswith("#"):
                if "=" in line:
                    k, v = line[1:].split("=", 1)
                    hdr[k.strip()] = v.strip()
                    if k.strip() == "weights":
                        weights_lines.append(v.strip())
                continue
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if cols is None:
                try:
                    cols = _resolve_columns(parts, fp)
                except ValueError as exc:
                    # Not a scoring file at all (e.g. a stray README.txt).
                    # Skipping is safe because the gate fails closed on any
                    # score id this file would have declared.
                    print(f"Warning: skipping {fp.name}: {exc}", file=sys.stderr)
                    variants = []
                    break
                continue

            def cell(field_: str) -> str | None:
                i = cols.get(field_)
                if i is None or i >= len(parts):
                    return None
                v = parts[i].strip()
                return v or None

            raw_weight = cell("weight")
            if raw_weight is None:
                raise ValueError(f"{fp.name}:{lineno}: missing effect_weight")
            try:
                weight = float(raw_weight)
                if not math.isfinite(weight):
                    raise ValueError(raw_weight)
            except ValueError:
                raise ValueError(
                    f"{fp.name}:{lineno}: effect_weight {raw_weight!r} is not "
                    f"numeric") from None
            af = None
            raw_af = cell("af_reference")
            if raw_af is not None:
                try:
                    af = float(raw_af)
                except ValueError:
                    af = None
                if af is not None and not math.isfinite(af):
                    af = None  # a NaN frequency is a missing frequency, never a number
            variants.append({
                "rsid": cell("rsid"), "chr": cell("chr"), "pos": cell("pos"),
                "effect_allele": (cell("effect_allele") or "").upper(),
                "other_allele": (cell("other_allele") or "").upper(),
                "weight": weight, "af_reference": af,
            })
        if variants:
            # An identifier is provenance: it comes from an explicit header
            # (#pgs_id for authentic PGS Catalog files, #clawbio_panel_id for
            # ClawBio curated demo panels) and is never derived from the
            # filename. A file named PGS000013_*.txt whose header says
            # CLAWBIO-T2D-8 is the curated panel, not the accession.
            pid = hdr.get("pgs_id") or hdr.get("clawbio_panel_id")
            if pid is None:
                raise ValueError(
                    f"{fp.name}: neither #pgs_id nor #clawbio_panel_id header is "
                    f"present, so this file cannot be attributed to a score. "
                    f"Refusing to derive an identifier from the filename.")
            out[pid] = ScoreDefinition(pid, hdr.get("trait_reported", "unknown"),
                                       # Coordinates come from hm_pos when the file is harmonised, and the
                                       # build of THOSE coordinates is #HmPOS_build; #genome_build keeps the
                                       # original submission's build (often "NR"). Checking genome_build while
                                       # using hm_pos compares a different build from the one in play (Manuel, R14).
                                       (hdr.get("HmPOS_build") or hdr.get("hmpos_build")
                                        or hdr.get("genome_build")), variants,
                                       curated=("clawbio_panel_id" in hdr
                                                or "clawbio_panel" in hdr),
                                       weights_declaration=" ".join(weights_lines))
    return out


def load_genotype(path: Path) -> dict[str, str]:
    """Load a 23andMe/AncestryDNA-style genotype file into {rsid: genotype}."""
    out: dict[str, str] = {}
    data_lines = 0
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        data_lines += 1
        if len(parts) >= 4:
            out[parts[0]] = parts[3].strip().upper()
    if data_lines and not out:
        raise ValueError(
            f"{path}: {data_lines} data line(s) but none parsed as tab-separated "
            f"rsid/chr/pos/genotype. A space-separated or reformatted export would "
            f"silently disable the genotype tiers; refusing instead.")
    return out


class AFTable(dict):
    """{rsid: {pop: af, "_allele": A}} plus a provenance flag.

    A plain dict cannot carry the fact that the table declares no allele, and that fact has
    to reach sd_note beside the number, not only stderr. The flag is an ATTRIBUTE, not a key:
    the table is keyed by rsid and its length is reported to the clinician as af_rows.
    """

    orientation_unverified: bool = False


def load_population_af(path: Path) -> "AFTable":
    """Load per-population effect-allele frequencies: {rsid: {pop: af, "_allele": A}}.

    Columns: rsid, population, frequency, and optionally the allele the
    frequency refers to (4th column, or a header named allele /
    effect_allele). Without it the table cannot say WHICH allele it counts,
    and af_shift() then refuses any rsid whose effect allele differs between
    the supplied scores. Non-finite or unparsable rows are counted and
    reported on stderr rather than dropped silently.
    """
    out: AFTable = AFTable()
    rejected = 0
    allele_col: int | None = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = [x.strip() for x in line.split("\t")]
        if parts[0].lower() == "rsid":
            for i, h in enumerate(parts):
                if h.lower() in ("allele", "effect_allele"):
                    allele_col = i
            continue
        if len(parts) < 3:
            rejected += 1
            continue
        try:
            af = float(parts[2])
        except ValueError:
            rejected += 1
            continue
        if not math.isfinite(af) or not (0.0 <= af <= 1.0):
            rejected += 1
            continue
        entry = out.setdefault(parts[0], {})
        entry[parts[1].upper()] = af
        col = allele_col if allele_col is not None else (3 if len(parts) > 3 else None)
        if col is not None and col < len(parts) and parts[col]:
            entry["_allele"] = parts[col].upper()
    if rejected:
        print(f"Warning: {path}: {rejected} allele-frequency row(s) rejected (malformed, "
              f"non-finite, or outside [0, 1]); they contribute nothing to re-centring.",
              file=sys.stderr)
    if out and not any("_allele" in e for e in out.values()):
        print(f"Warning: {path}: no allele column found, so the table cannot say which "
              f"allele each frequency counts. af_shift() will refuse any rsid whose effect "
              f"allele differs between the supplied scores.", file=sys.stderr)
        # The warning has to travel with the number, not only to a terminal nobody keeps.
        # A gnomAD export that counts the other allele flips the sign of every printed shift,
        # and the clinician reading sd_note is the person who needs to know that (Manuel, R14).
        # Carried as an attribute, not a dict key: the table is keyed by rsid and its length is
        # reported to the clinician as af_rows, so a sentinel key would silently inflate that count.
        out.orientation_unverified = True
    return out


def check_applicability(score: dict[str, Any] | ScoreDefinition, sex: str | None) -> Applicability:
    """Refuse sex-specific scores for the wrong or unstated sex.

    Fails closed on an absent or empty trait: a score whose trait cannot be
    read cannot be shown to be sex-appropriate, and the harm this gate exists
    to prevent is a sex-specific score reaching the wrong sex.
    """
    trait = (score.trait if isinstance(score, ScoreDefinition) else score.get("trait", "")) or ""
    t = trait.lower()
    if not t.strip() or t.strip() in ("unknown", "none", "null", "nr", "na"):
        return Applicability(False, (
            "Trait is absent or unreadable, so sex-applicability cannot be assessed. "
            "Unrecognised fails closed rather than assuming the score applies."))
    sex_norm = (sex or "").strip().lower() or None
    if sex_norm in ("unknown", "unspecified", "na", ""):
        sex_norm = None
    # Common single-letter and localised spellings; anything else stays as
    # written and fails the match below (closed), rather than being guessed.
    sex_norm = {"f": "female", "w": "female", "m": "male"}.get(sex_norm, sex_norm)
    male_breast = re.compile(r"(?<![a-z])male breast")
    male_override = male_breast.search(t) is not None
    # "male breast" removes only its own "breast" from the female check. Skipping
    # the whole female list would let "male breast cancer or ovarian" reach a man.
    t_female = male_breast.sub(" ", t)
    for required_sex, keywords in SEX_SPECIFIC.items():
        text = t_female if required_sex == "female" else t
        if _sex_keyword_hits(text, keywords) or (required_sex == "male" and male_override):
            if sex_norm is None:
                return Applicability(False, (
                    f"{trait} is a sex-specific trait and no sex was recorded for this "
                    f"individual. The score cannot be shown without knowing it applies."))
            if sex_norm != required_sex:
                return Applicability(False, (
                    f"{trait} is derived in {required_sex} cohorts, but this individual is "
                    f"recorded as {sex_norm}. The score does not apply."))
            return Applicability(True, f"{trait} applies to {sex_norm} individuals.")
    return Applicability(True, "Trait is not sex-specific.")


def expected_mean(score: ScoreDefinition, af_key: str = "af_reference",
                  af_table: dict[str, dict[str, float]] | None = None,
                  population: str | None = None) -> float | None:
    """Sum(2 * AF * w) — the allele-frequency expectation of the raw score."""
    total, seen = 0.0, 0
    for v in score.variants:
        if af_table is not None and population is not None:
            af = af_table.get(v["rsid"], {}).get(population)
        else:
            af = v.get(af_key)
        if af is None:
            continue
        total += 2 * af * v["weight"]
        seen += 1
    # Full coverage or nothing: a mean summed over a subset of variants is not
    # the score's expectation, and downstream it silently mis-derives sd.
    return total if seen == len(score.variants) and seen else None


_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _call_usable(call: str | None, effect_allele: str, other_allele: str) -> bool:
    """A variant is covered only by a real, allele-compatible call.

    A no-call ('--', '00', or anything carrying no ACGT base) is not a call,
    and a call whose bases match neither the declared allele pair nor its
    strand complement cannot be assigned to the effect allele. Both count as
    uncovered: the fail-closed direction, since coverage feeds the 0.90 gate.
    """
    if call is None:
        return False
    bases = {c for c in call.upper() if c in "ACGT"}
    if not bases:
        return False
    declared = {a for a in (effect_allele, other_allele) if a}
    if not declared:
        return False
    return bases <= declared or bases <= {a.translate(_COMPLEMENT) for a in declared}


def audit_score(score: ScoreDefinition, genotype: dict[str, str]) -> ScoreAudit:
    """Variant-level integrity of one score against one genotype."""
    weights = [abs(v["weight"]) for v in score.variants]
    w_total = sum(weights) or 1e-12
    matched = [v for v in score.variants
               if _call_usable(genotype.get(v["rsid"]),
                               v["effect_allele"], v["other_allele"])]
    covered_ids = {v["rsid"] for v in matched}
    w_cov = sum(abs(v["weight"]) for v in matched)
    missing = sorted((v for v in score.variants if v["rsid"] not in covered_ids),
                     key=lambda v: -abs(v["weight"]))
    pal = [v for v in score.variants if (v["effect_allele"], v["other_allele"]) in PALINDROMIC]
    eff_n = _effective_n(weights)
    return ScoreAudit(
        pgs_id=score.pgs_id, n_total=len(score.variants), n_matched=len(matched),
        weight_total=round(w_total, 6), weight_covered=round(w_cov, 6),
        weight_coverage=round(w_cov / w_total, 6),
        weight_at_risk=round(w_total - w_cov, 6),
        top1_share=round(max(weights) / w_total, 6) if weights else 0.0,
        effective_n=round(eff_n, 2), palindromic_n=len(pal),
        palindromic_share=round(len(pal) / len(score.variants), 6) if score.variants else 0.0,
        missing_top=[{"rsid": v["rsid"], "weight": v["weight"]} for v in missing[:5]],
    )



@dataclass
class LDAudit:
    """Physical-proximity proxy for linkage disequilibrium within a score.

    Real LD needs a haplotype reference panel. Physical clustering is a weaker but
    always-available proxy: variants tens of kb apart on the same chromosome are
    usually correlated, so treating them as independent contributions overstates
    how many separate pieces of evidence a score carries.
    """
    pgs_id: str
    window_kb: float
    n_variants: int
    clusters: list[dict[str, Any]]
    n_clusters_multi: int
    clustered_weight_share: float
    effective_n_independent: float
    effective_n_ld: float
    duplicate_positions: list[dict[str, Any]] = field(default_factory=list)
    n_unplaced: int = 0


def _effective_n(weights: Sequence[float]) -> float:
    w = [abs(x) for x in weights]
    denom = sum(x * x for x in w)
    return (sum(w) ** 2) / denom if denom else 0.0


def build_check(score_defs: dict[str, "ScoreDefinition"],
                declared_build: str | None) -> tuple[list[str], list[str]]:
    """Compare each score's declared genome build against the genotype's.

    Coordinates do not correspond between builds, so a GRCh38 genotype scored
    against a GRCh37 file is wrong rather than noisy, and wrong silently. The
    build is only knowable when the caller states it, so this returns two
    lists: hard mismatches, which must refuse, and scores whose build could not
    be checked, which must be disclosed rather than assumed correct.
    """
    # PGS Catalog writes NR for "not reported" and NA/none for an absent value.
    # Returning those verbatim made them compare unequal to the declared build,
    # so a file that states no build was refused with a message asserting a
    # build conflict that was never established (Manuel, R16/R17). Not-reported
    # is not-verified: map them to None so they reach the unverified branch.
    _UNSTATED = {"nr", "na", "n/a", "none", "null", "unknown", "unspecified", "."}

    def norm(b: str | None) -> str | None:
        if not b:
            return None
        t = b.strip().lower().replace("_", "").replace("-", "").replace(" ", "")
        if t in _UNSTATED:
            return None
        for canon, aliases in (("GRCh37", ("grch37", "hg19", "b37", "37")),
                               ("GRCh38", ("grch38", "hg38", "b38", "38"))):
            if t in aliases:
                return canon
        return b.strip()

    want = norm(declared_build)
    mismatched, unverified = [], []
    for pid, sd in sorted(score_defs.items()):
        got = norm(sd.build)
        if got is None:
            unverified.append(f"{pid} (score declares no build)")
        elif want is None:
            unverified.append(f"{pid} (score is {got}, genotype build not stated)")
        elif got != want:
            mismatched.append(f"{pid} is {got}, genotype is {want}")
    return mismatched, unverified


def ld_audit(score: ScoreDefinition, window_kb: float = 250.0) -> LDAudit:
    """Single-linkage clustering of score variants by physical position.

    Variants whose chr/pos will not parse cannot be placed in any cluster.
    They are counted, reported on stderr, and excluded from the denominators
    below rather than dropped silently.
    """
    by_chr: dict[str, list[dict[str, Any]]] = {}
    placed: list[dict[str, Any]] = []
    n_unplaced = 0
    for v in score.variants:
        try:
            pos = int(v["pos"])
        except (TypeError, ValueError):
            n_unplaced += 1
            continue
        entry = {**v, "pos_int": pos}
        placed.append(entry)
        by_chr.setdefault(str(v["chr"]), []).append(entry)

    window = window_kb * 1000.0
    clusters: list[dict[str, Any]] = []
    duplicates: list[dict[str, Any]] = []

    for chrom, variants in by_chr.items():
        variants.sort(key=lambda v: v["pos_int"])
        seen_pos: dict[int, list[str]] = {}
        for v in variants:
            seen_pos.setdefault(v["pos_int"], []).append(v["rsid"])
        for pos, rsids in seen_pos.items():
            if len(rsids) > 1:
                duplicates.append({"chr": chrom, "pos": pos, "rsids": rsids})

        current = [variants[0]]
        for v in variants[1:]:
            if v["pos_int"] - current[-1]["pos_int"] <= window:
                current.append(v)
            else:
                clusters.append(_mk_cluster(chrom, current))
                current = [v]
        clusters.append(_mk_cluster(chrom, current))

    # An unplaced variant can never land in a cluster, so leaving its weight in
    # the denominator can only shrink clustered_weight_share. A scoring file
    # with partial coordinates would then look LESS clustered than it is, and
    # the gate would under-warn exactly where the coordinates are least
    # trustworthy. Both shares are therefore taken over the placed variants.
    total_w = sum(abs(v["weight"]) for v in placed) or 1e-12
    multi = [c for c in clusters if len(c["rsids"]) > 1]
    clustered_w = sum(c["weight_sum"] for c in multi)

    if n_unplaced:
        print(f"Warning: {score.pgs_id}: {n_unplaced} of {len(score.variants)} score variant(s) "
              f"have no parsable chr/pos and could not be placed; clustering, clustered weight "
              f"share and both effective-n figures are computed over the {len(placed)} placed "
              f"variant(s) only.", file=sys.stderr)

    return LDAudit(
        pgs_id=score.pgs_id, window_kb=window_kb, n_variants=len(score.variants),
        clusters=sorted(clusters, key=lambda c: -c["weight_sum"]),
        n_clusters_multi=len(multi),
        clustered_weight_share=round(clustered_w / total_w, 6),
        effective_n_independent=round(_effective_n([v["weight"] for v in placed]), 2),
        effective_n_ld=round(_effective_n([c["weight_sum"] for c in clusters]), 2),
        duplicate_positions=duplicates,
        n_unplaced=n_unplaced,
    )


def _mk_cluster(chrom: str, members: list[dict[str, Any]]) -> dict[str, Any]:
    return {
        "chr": chrom,
        "start": members[0]["pos_int"],
        "end": members[-1]["pos_int"],
        "span_kb": round((members[-1]["pos_int"] - members[0]["pos_int"]) / 1000.0, 1),
        "rsids": [m["rsid"] for m in members],
        "weight_sum": sum(abs(m["weight"]) for m in members),
    }


def integrity_verdict(audit: ScoreAudit | None, min_weight_coverage: float = 0.90,
                      min_effective_n: float = 10.0,
                      max_palindromic_share: float = 0.10,
                      ld: "LDAudit | None" = None,
                      max_clustered_weight_share: float = 0.30,
                      score: "ScoreDefinition | None" = None) -> IntegrityVerdict:
    """A score computed on too little of itself is not that score.

    Runs with or without a genotype-level audit. Duplicate positions, weight
    concentration and clustering are properties of the scoring file alone and
    are always checked; the genotype-dependent checks (weight coverage, strand
    ambiguity against calls) are skipped WITH a recorded warning when no
    genotype was supplied, never silently.
    """
    reasons, warnings = [], []
    if score is not None and score.weights_approximate:
        reasons.append(
            f"Illustrative weights: the scoring file declares \"{score.weights_declaration}\". "
            f"A percentile computed from weights that are not the published effect sizes has "
            f"no calibrated meaning for this individual, so it is not released, whatever the "
            f"ancestry gate says.")
    if ld is not None and ld.duplicate_positions:
        pairs = "; ".join(
            f"chr{d['chr']}:{d['pos']} ({', '.join(d['rsids'])})" for d in ld.duplicate_positions[:3])
        reasons.append(
            f"Data integrity: {len(ld.duplicate_positions)} genomic position(s) carry more than "
            f"one scored variant ({pairs}). This is either a coordinate error or the same locus "
            f"counted twice, and both corrupt the sum. Verify the scoring file before use.")
    if audit is None:
        warnings.append(
            "No genotype was supplied, so the genotype-dependent integrity checks (weight "
            f"coverage >= {min_weight_coverage:.0%}, strand-ambiguity against calls) were not "
            "performed. The file-level checks above still apply.")
    elif audit.weight_coverage < min_weight_coverage:
        reasons.append(
            f"Only {audit.weight_coverage:.1%} of this score's total effect weight was "
            f"genotyped (minimum {min_weight_coverage:.0%}). {audit.weight_at_risk:.3f} of "
            f"{audit.weight_total:.3f} weight is missing, so the raw score is biased downward "
            f"by an unknown amount rather than merely noisy.")
    eff = (ld.effective_n_ld if ld is not None
           else audit.effective_n if audit is not None else None)
    if eff is not None and eff < min_effective_n:
        detail = (f"{eff:.1f} after grouping variants that sit within {ld.window_kb:g} kb of each "
                  f"other" + (f" (was {audit.effective_n:.1f} assuming independence)"
                              if audit is not None else "")
                  if ld is not None else f"{eff:.1f}")
        concentration = (f" The top variant carries {audit.top1_share:.1%} of the weight."
                         if audit is not None else "")
        warnings.append(
            f"Effective number of independent contributions is {detail}.{concentration} A score "
            f"this concentrated moves sharply with a single allele-frequency or correlation "
            f"difference between populations.")
    if ld is not None and ld.n_unplaced:
        warnings.append(
            f"{ld.n_unplaced} of {ld.n_variants} variants in this scoring file carry no parsable "
            f"chromosome/position, so they could not be placed. The clustering figures below "
            f"describe the {ld.n_variants - ld.n_unplaced} variants that could be placed; "
            f"whether the unplaced ones are correlated with them is unknown, not zero.")
    if ld is not None and ld.clustered_weight_share > max_clustered_weight_share:
        top = next((c for c in ld.clusters if len(c["rsids"]) > 1), None)
        where = (f" The largest such group is {', '.join(top['rsids'])} on chr{top['chr']} "
                 f"spanning {top['span_kb']:g} kb." if top else "")
        warnings.append(
            f"{ld.clustered_weight_share:.0%} of this score's weight sits in groups of variants "
            f"close enough together to be correlated rather than independent.{where} Correlation "
            f"between such variants differs between populations, so this part of the score does "
            f"not transfer at face value.")
    if audit is not None and audit.palindromic_share > max_palindromic_share:
        warnings.append(
            f"{audit.palindromic_n} of {audit.n_total} variants "
            f"({audit.palindromic_share:.1%}) are strand-ambiguous (A/T or C/G). Effect-allele "
            f"orientation cannot be verified from the genotype file alone.")
    return IntegrityVerdict(passed=not reasons, reasons=reasons, warnings=warnings)


# gwas-prs writes z_score rounded to 3 decimals (half-unit 0.0005). sd = |dev / z|
# carries that error as 0.0005 / |z|, which stays within 5% only for |z| >= 0.01.
Z_FLOOR_FOR_SD = 0.01


def reference_sd(score: ScoreDefinition, rec: dict[str, Any]) -> tuple[float | None, str]:
    """Derive the reference sd as |(raw - expected_mean) / z|, but only when the
    reference mean is known to be Sum(2*AF*w) over this file's af_reference.

    That identity holds for curated panels by construction, and for any score
    whose percentile gwas-prs centred on the allele-frequency expectation
    ("estimated (allele freq)"). For an authentic PGS Catalog file gated
    against a named reference cohort it does not: allelefrequency_effect is the
    source-GWAS frequency, so an sd derived from it would mis-scale shift_sd
    while both reports print it as a definite "+1.28 sd". Fails closed to None
    with the reason, which the reports carry instead of the number.
    """
    pop = rec.get("reference_population")
    centred_on_af = score.curated or pop == "estimated (allele freq)"
    if not centred_on_af:
        return None, ("reference sd not derived: this is not a curated panel and its "
                      "percentile was centred on a named reference cohort, so the file's "
                      "allele frequencies may be the source-GWAS frequencies rather than "
                      "that cohort's. The raw shift above is measured against those file "
                      "frequencies, not against this percentile's reference mean, and an "
                      "sd derived from them would mis-scale it.")
    raw, z = rec.get("raw_score"), rec.get("z_score")
    em = expected_mean(score)
    if raw is None or z is None or em is None or z == 0:
        return None, "reference sd underivable: missing raw score, z score or expected mean, or z = 0."
    if abs(z) < Z_FLOOR_FOR_SD:
        return None, (f"reference sd not derived: |z| = {abs(z):.4g} is below {Z_FLOOR_FOR_SD}. "
                      "gwas-prs rounds z to 3 decimals, so below this floor the rounding "
                      "error alone would move the derived sd by more than 5%.")
    why = ("curated panel" if score.curated
           else "percentile centred on the allele-frequency expectation")
    return abs((raw - em) / z), f"reference sd derived from (raw, z, expected mean): {why}."


def af_shift(score: ScoreDefinition, af_table: dict[str, dict[str, Any]],
             sd: float | None, population: str = "AFR",
             min_weight_coverage: float = 0.90,
             ambiguous_rsids: set[str] | None = None
) -> AFShift | None:
    """Decompose the percentile error into per-variant contributions.

    The reference mean is Sum(2*AF_ref*w). Re-centring on `population` moves it by
    Sum(2*(AF_pop - AF_ref)*w). Dividing by the reference sd gives the shift in sd
    units, which maps directly onto a percentile error. When `sd` is None (it
    could not be derived from the results file, e.g. z_score absent or exactly
    0), shift_sd is None rather than a quotient over a fabricated unit sd:
    a quantity must not be presented in units whose provenance was never
    established.
    """
    per: list[dict[str, Any]] = []
    skipped_allele = 0
    skipped_palindromic = 0
    skipped_no_other_allele = 0
    orientation_unverified = bool(getattr(af_table, "orientation_unverified", False))
    w_total = sum(abs(v["weight"]) for v in score.variants) or 0.0
    w_cov = 0.0
    for v in score.variants:
        af_ref = v.get("af_reference")
        tab = af_table.get(v["rsid"], {})
        af_pop = tab.get(population.upper())
        if af_ref is None or af_pop is None:
            continue
        # A frequency is a property of one allele. If the table names its
        # allele and it is neither this score's effect allele nor its strand
        # complement, or if the table names no allele and the rsid carries
        # different effect alleles across the supplied scores, the row cannot
        # be used for this score - using it would fabricate the sign of delta.
        tab_allele = tab.get("_allele")
        if tab_allele is not None:
            if not _call_usable(tab_allele, v["effect_allele"], ""):
                skipped_allele += 1
                continue
            # For a palindromic variant (A/T, C/G) the strand complement of the
            # effect allele IS the other allele, so a complement match cannot
            # tell the two strands apart and would flip the sign of delta_mean.
            # Only an exact allele match is usable there.
            # When the scoring file carries no other_allele, palindromy cannot
            # be ruled out, so the complement match is equally ambiguous: only
            # an exact allele match is usable there too (Manuel, PR #348).
            other = (v.get("other_allele") or "").upper()
            if tab_allele.upper() != v["effect_allele"].upper():
                if not other:
                    skipped_no_other_allele += 1
                    continue
                if (v["effect_allele"].upper(), other) in PALINDROMIC:
                    skipped_palindromic += 1
                    continue
        elif ambiguous_rsids and v["rsid"] in ambiguous_rsids:
            skipped_allele += 1
            continue
        w_cov += abs(v["weight"])
        delta = 2 * (af_pop - af_ref) * v["weight"]
        per.append({
            "rsid": v["rsid"], "weight": v["weight"], "af_reference": af_ref,
            "af_population": af_pop, "af_delta": round(af_pop - af_ref, 4),
            "delta_mean": delta,
        })
    if not per:
        return None
    shift_raw = sum(p["delta_mean"] for p in per)
    per.sort(key=lambda p: -abs(p["delta_mean"]))
    weight_coverage = round(w_cov / w_total, 4) if w_total else 0.0
    sd_ok = sd is not None and math.isfinite(sd) and sd > 0
    note = ""
    # Same rule as expected_mean(): a shift summed over a subset of the
    # score's weight is not the score's shift. Below the coverage floor it is
    # reported in raw units with the gap named, never scaled to sd.
    if weight_coverage < min_weight_coverage:
        sd_ok = False
        note = (f"allele frequencies were available for only {weight_coverage:.0%} of this "
                f"score's total absolute weight ({len(per)} of {len(score.variants)} "
                f"variants), so the shift covers part of the score and is not scaled to sd.")
    if skipped_allele:
        note = (note + " " if note else "") + (
            f"{skipped_allele} variant(s) skipped because the frequency table's allele could "
            f"not be matched to this score's effect allele.")
    if skipped_palindromic:
        note = (note + " " if note else "") + (
            f"{skipped_palindromic} palindromic variant(s) skipped because the table's allele "
            f"matched only by strand complement, which is ambiguous for A/T and C/G sites.")
    if skipped_no_other_allele:
        note = (note + " " if note else "") + (
            f"{skipped_no_other_allele} variant(s) skipped because the table's allele matched "
            f"only by strand complement and the scoring file names no other allele, so a "
            f"strand-ambiguous site could not be ruled out.")
    if orientation_unverified:
        note = (note + " " if note else "") + (
            "The frequency table names no allele, so which allele each frequency counts is "
            "unverified: it was assumed to be this score's effect allele. A table counting the "
            "other allele would reverse the sign of this shift.")
    return AFShift(
        pgs_id=score.pgs_id, population=population.upper(), n_variants_with_af=len(per),
        coverage=round(len(per) / len(score.variants), 4),
        shift_raw=shift_raw, shift_sd=(shift_raw / sd) if sd_ok else None,
        per_variant=per, sd_note=note, weight_coverage=weight_coverage,
    )


# ── Loading ───────────────────────────────────────────────────────────────────

def _safe_id(sample_id: Any) -> str:
    """Filename-safe form of a sample id; the one place this mapping lives."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(sample_id)) or "unnamed"


def _to_float(value: str | None) -> float | None:
    if value is None:
        return None
    value = value.strip()
    if value == "":
        return None
    try:
        f = float(value)
    except ValueError:
        return None
    # "nan"/"inf" parse as floats; downstream every `x > threshold` on them is
    # False, i.e. fail-open. A non-finite coordinate is a missing coordinate.
    return f if math.isfinite(f) else None


def load_reference_panel(path: Path, pcs: Sequence[str] = DEFAULT_PCS) -> list[Individual]:
    """Load labelled reference individuals with PC coordinates."""
    out: list[Individual] = []
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in ("sample_id", "population", *pcs) if c not in (reader.fieldnames or [])]
        if missing:
            raise CalibrationError(f"reference panel missing columns: {missing}")
        for row in reader:
            coords = [_to_float(row.get(p)) for p in pcs]
            if any(c is None for c in coords):
                continue  # a reference individual without coordinates cannot anchor a centroid
            out.append(Individual(row["sample_id"], (row.get("population") or "").strip() or None, coords, None))
    if not out:
        raise CalibrationError(f"no usable reference individuals in {path}")
    return out


def load_query_individuals(path: Path, pcs: Sequence[str] = DEFAULT_PCS) -> list[Individual]:
    out: list[Individual] = []
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            coords = [_to_float(row.get(p)) for p in pcs]
            coords = None if any(c is None for c in coords) else coords
            markers = row.get("n_markers_shared")
            n = int(markers) if (markers or "").strip().isdigit() else None
            out.append(Individual(row["sample_id"], (row.get("population") or "").strip() or None,
                                  coords, n, (row.get("sex") or "").strip() or None))
    return out


def score_id(rec: dict[str, Any]) -> str | None:
    """The identity of a score result: the curated panel id when the record
    declares one (post-#357 gwas-prs output), else the pgs_id field. For
    curated panels the pgs_id field is a legacy file label, not a PGS Catalog
    attribution, and must not be used as the display identity."""
    return rec.get("curated_panel_id") or rec.get("pgs_id")


def load_prs_results(path: Path) -> list[dict[str, Any]]:
    data = json.loads(Path(path).read_text())
    if isinstance(data, dict):
        data = data.get("scores") or data.get("results") or []
    if not isinstance(data, list):
        raise ValueError(f"unrecognised PRS results structure in {path}")
    for i, rec in enumerate(data):
        if not isinstance(rec, dict):
            raise ValueError(f"record {i} is not an object")
        for fld in ("raw_score", "percentile", "z_score"):
            v = rec.get(fld)
            if v is not None and (isinstance(v, bool) or not isinstance(v, (int, float))):
                raise ValueError(
                    f"record {i}: {fld} must be numeric or null, got {v!r}. A stringly "
                    f"number would crash mid-report after outputs are already written.")
        # reference_population is read as a string on two paths (the provenance gate
        # lower()s it, reference_sd compares it): a non-string would raise mid-run,
        # after outputs are already written. Same fail-early rule as the numeric fields.
        v = rec.get("reference_population")
        if v is not None and not isinstance(v, str):
            raise ValueError(
                f"record {i}: reference_population must be a string or null, got {v!r}. "
                f"A non-string would crash the provenance gate after outputs are written.")
        # curated_panel_id is the display identity (score_id prefers it), so it
        # reaches the same table cells as pgs_id and needs the same treatment.
        for fld in ("trait", "pgs_id", "note", "curated_panel_id", "legacy_pgs_id",
                    "reference_population"):
            v = rec.get(fld)
            if isinstance(v, str) and "|" in v:
                # A pipe splits every markdown table row it lands in, and the PDF
                # renderer then truncates the row - the withheld/released column
                # can be spoofed by input text. Neutralise at ingestion.
                rec[fld] = v.replace("|", "/")
    return data


# ── Calibration ───────────────────────────────────────────────────────────────

def _distance(pcs: Sequence[float], centroid: Sequence[float]) -> float:
    # math.dist scales internally, so a finite coordinate near 1e154 does not
    # overflow the sum of squares. zip's truncation to the shorter is kept.
    n = min(len(pcs), len(centroid))
    return math.dist(tuple(pcs)[:n], tuple(centroid)[:n])


def calibrate(
    panel: Iterable[Individual],
    ref_pop: str,
    k_sd: float = 3.0,
    pcs: Sequence[str] = DEFAULT_PCS,
    min_reference_n: int = 10,
) -> Calibration:
    """Derive the abstention threshold from the spread of the reference population."""
    panel = list(panel)
    ref = [s for s in panel if s.population == ref_pop and s.pcs]
    if not ref:
        raise CalibrationError(
            f"reference population {ref_pop!r} not present in panel; "
            f"available: {sorted({s.population for s in panel if s.population})}"
        )
    if len(ref) < min_reference_n:
        raise CalibrationError(
            f"reference population {ref_pop!r} has n={len(ref)}, below min_reference_n="
            f"{min_reference_n}. A threshold from this few individuals is not defensible."
        )

    centroid = [st.mean(s.pcs[i] for s in ref) for i in range(len(pcs))]
    within = sorted(_distance(s.pcs, centroid) for s in ref)
    mean, sd = st.mean(within), st.stdev(within)
    threshold = mean + k_sd * sd
    if not all(math.isfinite(x) for x in (mean, sd, threshold)):
        raise CalibrationError(
            f"reference calibration for {ref_pop!r} is not finite (mean={mean}, sd={sd}); "
            f"a NaN threshold admits everyone, so this run cannot proceed.")

    others = [s for s in panel if s.population != ref_pop and s.pcs]
    by_pop: dict[str, float] = {}
    for s in others:
        d = _distance(s.pcs, centroid)
        by_pop[s.population or "UNLABELLED"] = min(by_pop.get(s.population or "UNLABELLED", d), d)
    nearest_other = min((_distance(s.pcs, centroid) for s in others), default=None)

    return Calibration(
        reference_population=ref_pop,
        pcs_used=tuple(pcs),
        centroid=[round(c, 6) for c in centroid],
        n=len(ref),
        # Full precision: the overreach comparison runs on these values, and
        # rounding before comparing masked a genuine overreach inside 1e-4.
        mean=mean,
        sd=sd,
        k_sd=k_sd,
        threshold=threshold,
        within_max=within[-1],
        nearest_other=nearest_other if nearest_other is not None else None,
        other_populations={k: round(v, 4) for k, v in sorted(by_pop.items())},
    )


# ── Decision ──────────────────────────────────────────────────────────────────

def decide(individual: Individual, cal: Calibration, min_markers: int = DEFAULT_MIN_MARKERS,
           max_credible_markers: int | None = None) -> Decision:
    """Three outcomes. Marker sufficiency is checked before distance, always.

    max_credible_markers, when supplied, is the number of valid calls in the
    genotype file: a declared n_markers_shared above it is not credible and
    fails closed, since an individual cannot share more markers with any panel
    than they have genotyped.
    """
    common = dict(
        sample_id=individual.sample_id,
        threshold=cal.threshold,
        n_markers_shared=individual.n_markers_shared,
        declared_population=individual.population,
    )

    n = individual.n_markers_shared
    if n is None or n < min_markers:
        return Decision(
            verdict="REFUSE_UNDETERMINABLE",
            distance=None,
            reason=(
                f"Ancestry could not be determined: {n if n is not None else 'unknown'} markers "
                f"shared with the reference panel, below the minimum of {min_markers} "
                f"(set above the 24-AIM subset validated in Kosoy et al. 2009). Placement in PC "
                f"space is not possible, so distance to the "
                f"{cal.reference_population} reference was never computed."
            ),
            remedy=(
                "Genotype more ancestry-informative markers, or supply PC coordinates derived "
                "from a panel that overlaps this individual's markers."
            ),
            cause="too_few_markers",
            **common,
        )

    if max_credible_markers is not None and n > max_credible_markers:
        return Decision(
            verdict="REFUSE_UNDETERMINABLE",
            distance=None,
            reason=(
                f"Declared n_markers_shared={n} exceeds the {max_credible_markers} valid calls "
                f"in the supplied genotype file. An individual cannot share more markers with "
                f"the reference panel than they have genotyped, so the declaration is not "
                f"credible and the marker gate cannot be trusted."
            ),
            remedy=(
                "Correct n_markers_shared to the true overlap with the reference panel, or "
                "verify that the genotype file belongs to this individual."
            ),
            cause="inflated_markers",
            **common,
        )

    if not individual.pcs:
        return Decision(
            verdict="REFUSE_UNDETERMINABLE",
            distance=None,
            reason=(
                "No PC coordinates supplied for this individual. Missing coordinates are treated "
                "as unplaceable, never as the origin."
            ),
            remedy="Run claw-ancestry-pca (or ancestry-risk-profiler) and supply the coordinates.",
            cause="no_coordinates",
            **common,
        )

    dist = _distance(individual.pcs, cal.centroid)
    if not math.isfinite(dist):
        return Decision(
            verdict="REFUSE_UNDETERMINABLE",
            distance=None,
            reason=(
                "Distance to the reference centroid is not a finite number, so the "
                "threshold cannot be applied. A non-finite distance is treated as "
                "unplaceable, never as inside the threshold."
            ),
            remedy="Check the PC coordinates for this individual and the reference panel.",
            cause="distance_not_finite",
            **common,
        )
    if dist > cal.threshold:
        return Decision(
            verdict="REFUSE_DISTANT",
            distance=round(dist, 4),
            reason=(
                f"Distance to the {cal.reference_population} centroid is {dist:.2f}, beyond the "
                f"threshold of {cal.threshold:.2f} (mean {cal.mean:.2f} + {cal.k_sd:g}x sd "
                f"{cal.sd:.2f} of within-{cal.reference_population} spread). The percentile is "
                f"derived from a {cal.reference_population} reference distribution, so for this "
                f"individual it would be uninterpretable rather than merely imprecise."
            ),
            remedy=(
                f"Use a score with a reference distribution matched to this individual's ancestry, "
                f"or report the raw score with no percentile. Non-genetic risk assessment remains valid."
            ),
            **common,
        )

    return Decision(
        verdict="REPORT",
        distance=round(dist, 4),
        reason=(
            f"Distance to the {cal.reference_population} centroid is {dist:.2f}, within the "
            f"threshold of {cal.threshold:.2f}. The percentile's reference distribution is "
            f"applicable to this individual."
        ),
        remedy="None required. Percentile reported with its reference population disclosed.",
        **common,
    )


def gate_scores(scores: Iterable[dict[str, Any]], decision: Decision, cal: Calibration,
                sex: str | None = None,
                audits: dict[str, ScoreAudit] | None = None,
                integrity: dict[str, IntegrityVerdict] | None = None,
                shifts: dict[str, AFShift] | None = None) -> list[dict[str, Any]]:
    """Retain raw scores always; withhold percentile unless every tier passes.

    Tiers, in order: applicability, score integrity, ancestry transferability,
    reference-population match. The first failure decides, and the reason is kept.
    """
    gated: list[dict[str, Any]] = []
    for s_ in scores:
        pid = score_id(s_)
        score_pop = s_.get("reference_population")
        reasons: list[str] = []
        warnings: list[str] = []

        app = check_applicability(s_, sex)
        if not app.applicable:
            reasons.append(f"Not applicable: {app.reason}")

        # A missing IntegrityVerdict is handled the way integrity_verdict
        # handles a missing audit: recorded, never a silent pass. Two cases
        # reach here: definitions were loaded but none declares this score's
        # id (fails closed: an inspectable claim that was never inspected),
        # and --scores was not given at all (caveat on every released score:
        # the tier could not run and the note says so). A --scores directory
        # that yields no definitions never reaches this gate: main() refuses
        # to run it.
        integ = (integrity or {}).get(pid)
        if integ is not None:
            reasons.extend(f"Score integrity: {r}" for r in integ.reasons)
            warnings.extend(integ.warnings)
        elif integrity:
            reasons.append(
                f"Score integrity: none of the supplied scoring files declares the id "
                f"{pid}, so this score's variants, weights and duplicate positions were "
                f"never inspected. A score whose definition cannot be checked fails "
                f"closed. (If this is a ClawBio curated panel result produced before "
                f"prs_results.json carried curated_panel_id, regenerate it.)")
        else:
            warnings.append(
                "Score integrity was not verified: no scoring files were supplied "
                "(--scores), so its file-level checks did not run.")

        if decision.verdict != "REPORT":
            reasons.append(f"Ancestry gate: {decision.verdict}.")

        # Results files written before gwas-prs emitted curated_demo_panel /
        # curated_panel_id carry neither key. They are still recognisable:
        # gwas-prs stamps method="curated_reference" on every percentile it
        # centres on a curated panel, and the panel ids share one prefix.
        curated_record = (
            bool(s_.get("curated_demo_panel"))
            or s_.get("curated_panel_id") is not None
            or str(s_.get("method") or "").strip().lower() == "curated_reference"
            or any(str(s_.get(k) or "").upper().startswith("CLAWBIO-")
                   for k in ("pgs_id", "legacy_pgs_id", "curated_panel_id")))
        if curated_record and not (score_pop or "").lower().startswith("estimated"):
            # gwas-prs labels the curated reference "EUR" by default
            # (ref.get("population", "EUR")), but that reference is the
            # allele-frequency expectation Sum(2*AF*w), not a named cohort.
            # The label is not trusted; the provenance is.
            reasons.append(
                f"Reference provenance: this is a ClawBio curated demonstration panel. Its "
                f"reference distribution is an allele-frequency expectation, not a named cohort, "
                f"even though it is labelled {score_pop or 'with no population'}. A percentile "
                f"centred on it cannot be released.")
        elif score_pop is None:
            reasons.append(
                "Reference provenance: this score does not declare a reference_population, so "
                "the population its percentile is centred on is unknown. A percentile of "
                "unknown provenance cannot be released; absent metadata fails closed.")
        elif score_pop.lower().startswith("estimated"):
            reasons.append(
                "Reference provenance: this score's reference distribution was estimated "
                "from allele frequencies rather than drawn from a named cohort, so its "
                "percentile has no cohort reference population to gate against.")
        elif score_pop != cal.reference_population:
            reasons.append(
                f"Reference mismatch: this score is centred on {score_pop} but the gate was "
                f"calibrated against {cal.reference_population}; transferability to "
                f"{score_pop} was not evaluated.")

        allow = not reasons
        shift = (shifts or {}).get(pid)
        if shift is not None and shift.shift_sd is None:
            warnings.append(
                f"Re-centring on {shift.population} allele frequencies moves the reference "
                f"mean by {shift.shift_raw:+.4f} in raw-score units, but the reference sd "
                f"could not be derived from the results file, so this shift cannot be "
                f"expressed in sd or percentile terms.")
        if shift is not None and shift.shift_sd is None and shift.sd_note:
            warnings[-1] = warnings[-1] + " " + shift.sd_note
        if shift is not None and shift.shift_sd is not None and abs(shift.shift_sd) > 0.5:
            # Round-5 review: for an individual who passed the gate in the score's
            # own reference population, the shift is a portability bound on the
            # score, not an error in their percentile. Only an individual declaring
            # the re-centred population earns the stronger claim.
            if (decision.declared_population
                    and decision.declared_population.upper() == shift.population.upper()):
                warnings.append(
                    f"Re-centring on {shift.population} allele frequencies would move the "
                    f"reference mean by {shift.shift_sd:+.2f} sd; for an individual declaring "
                    f"{shift.population} ancestry the released percentile would be off by "
                    f"roughly that much before any individual-level error.")
            else:
                warnings.append(
                    f"If re-centred on {shift.population} allele frequencies, the reference "
                    f"mean would move by {shift.shift_sd:+.2f} sd - a bound on this score's "
                    f"portability to {shift.population} populations, not an error in this "
                    f"individual's percentile.")
            # The caveat travels with the number on this branch too (Manuel, R15/R16/R17).
            # A derivable sd is exactly the case where a signed shift is printed, so an
            # unverified table orientation - which reverses that sign - has to be read
            # beside it, not left on stderr.
            if shift.sd_note:
                warnings[-1] = warnings[-1] + " " + shift.sd_note

        # allow implies score_pop is declared: the provenance check above
        # fails closed, so this note can never assert an unestablished origin.
        note = (f"Reported against the {score_pop} reference distribution."
                if allow else " ".join(reasons))
        if warnings:
            note = (note + " Caveats: " + " ".join(warnings)).strip()

        audit = (audits or {}).get(pid)
        gated.append({
            "pgs_id": pid, "trait": s_.get("trait"), "raw_score": s_.get("raw_score"),
            "variants_used": s_.get("variants_used"), "reference_population": score_pop,
            "percentile": s_.get("percentile") if allow else None,
            "risk_category": s_.get("risk_category") if allow else None,
            "z_score": s_.get("z_score") if allow else None,
            "withheld_reasons": reasons, "caveats": warnings, "note": note,
            "weight_coverage": audit.weight_coverage if audit else None,
            "effective_n": audit.effective_n if audit else None,
            "af_shift_sd": (round(shift.shift_sd, 4)
                            if shift and shift.shift_sd is not None else None),
        })
    return gated


# ── Figures ───────────────────────────────────────────────────────────────────

def _write_figures(outdir: Path, panel: list[Individual], cal: Calibration,
                   decisions: list[tuple[Individual, Decision]],
                   min_markers: int = DEFAULT_MIN_MARKERS) -> list[str]:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Circle
    except Exception:  # pragma: no cover - graceful degradation
        return []

    figdir = outdir / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    colours = {"EUR": "#E8B923", "AFR": "#E07B39", "EAS": "#2E8B7A", "SAS": "#2C5F9E", "AMR": "#7EC8E3"}
    VERDICT_COLOUR = {"REPORT": "#2E8B7A", "REFUSE_DISTANT": "#C1443C", "REFUSE_UNDETERMINABLE": "#6B6B6B"}

    def _base(ax):
        for pop in sorted({s.population for s in panel if s.population}):
            pts = [s.pcs for s in panel if s.population == pop]
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=28,
                       c=colours.get(pop, "#999999"), label=pop, alpha=0.75, edgecolors="none")
        ax.scatter([cal.centroid[0]], [cal.centroid[1]], marker="X", s=170, c="black",
                   zorder=5, label=f"{cal.reference_population} centroid")
        ax.add_patch(Circle((cal.centroid[0], cal.centroid[1]), cal.threshold, fill=False,
                            ls="--", lw=1.8, ec="#C1443C", zorder=4))
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_xlabel(f"{cal.pcs_used[0]}")
        ax.set_ylabel(f"{cal.pcs_used[1]}")
        ax.grid(alpha=0.25)

    # Overview
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _base(ax)
    for ind, dec in decisions:
        if ind.pcs:
            ax.scatter([ind.pcs[0]], [ind.pcs[1]], marker="*", s=460,
                       c=VERDICT_COLOUR[dec.verdict], edgecolors="black", linewidths=1.1, zorder=6)
            ax.annotate(ind.sample_id, (ind.pcs[0], ind.pcs[1]), textcoords="offset points",
                        xytext=(9, 7), fontsize=8, weight="bold")
    unplaceable = [i.sample_id for i, d in decisions if not i.pcs]
    title = (f"Abstention gate — threshold {cal.threshold:.2f} "
             f"(dashed circle, radius in {cal.pcs_used[0]}-{cal.pcs_used[-1]} space)")
    if unplaceable:
        title += f"\nUnplaceable, not shown: {', '.join(unplaceable)}"
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(figdir / "gate_overview.png", dpi=150)
    plt.close(fig)
    written.append("figures/gate_overview.png")

    # Per individual
    for ind, dec in decisions:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5),
                                       gridspec_kw={"width_ratios": [1.25, 1]})
        _base(ax1)
        if ind.pcs:
            ax1.scatter([ind.pcs[0]], [ind.pcs[1]], marker="*", s=520,
                        c=VERDICT_COLOUR[dec.verdict], edgecolors="black", linewidths=1.2, zorder=6)
            ax1.plot([cal.centroid[0], ind.pcs[0]], [cal.centroid[1], ind.pcs[1]],
                     ls=":", c="black", lw=1.4, zorder=5)
            if dec.distance is None:
                # Placeable, but the marker check refused before distance was computed.
                ax1.set_title(f"{ind.sample_id}: coordinates supplied but not used\n"
                              f"(refused at the marker check, before distance)", fontsize=10)
            else:
                ax1.set_title(f"{ind.sample_id}: distance {dec.distance:.2f} vs threshold "
                              f"{cal.threshold:.2f}", fontsize=10)
        else:
            ax1.set_title(f"{ind.sample_id}: cannot be placed in PC space", fontsize=10)
        ax1.legend(fontsize=7, loc="best")

        # Distance ruler
        ax2.axis("off")
        far = max([cal.threshold * 1.6] + ([dec.distance * 1.15] if dec.distance else []))
        ax2.set_xlim(0, far)
        ax2.set_ylim(0, 1)
        ax2.hlines(0.62, 0, far, color="#CCCCCC", lw=7)
        ax2.hlines(0.62, 0, min(cal.threshold, far), color="#2E8B7A", lw=7)
        ax2.vlines(cal.threshold, 0.5, 0.74, color="#C1443C", lw=2.5)
        ax2.text(cal.threshold, 0.79, f"threshold {cal.threshold:.2f}", ha="center",
                 fontsize=9, color="#C1443C", weight="bold")
        ax2.text(0, 0.79, f"{cal.reference_population} centroid", fontsize=8, color="#555555")
        if dec.distance is not None:
            ax2.plot([dec.distance], [0.62], marker="*", ms=22,
                     color=VERDICT_COLOUR[dec.verdict], markeredgecolor="black")
            ax2.text(dec.distance, 0.45, f"{dec.distance:.2f}", ha="center", fontsize=9, weight="bold")
        ax2.text(0, 0.28, f"VERDICT: {dec.verdict}", fontsize=11, weight="bold",
                 color=VERDICT_COLOUR[dec.verdict])
        checks = [
            (f"markers >= {min_markers}",
             (ind.n_markers_shared or 0) >= min_markers),
            ("placeable in PC space", bool(ind.pcs)),
            (f"distance <= {cal.threshold:.2f}",
             dec.distance is not None and dec.distance <= cal.threshold),
        ]
        for i, (label, ok) in enumerate(checks):
            ax2.text(0, 0.18 - i * 0.07, f"{'PASS' if ok else 'FAIL'}  {label}",
                     fontsize=9, family="monospace",
                     color="#2E8B7A" if ok else "#C1443C")
        fig.tight_layout()
        safe_id = _safe_id(ind.sample_id)
        name = f"figures/individual_{safe_id}.png"
        fig.savefig(outdir / name, dpi=150)
        plt.close(fig)
        written.append(name)
    return written


# ── Report ────────────────────────────────────────────────────────────────────

def _write_report(outdir: Path, cal: Calibration, results: list[dict[str, Any]],
                  figures: list[str], args_line: str, min_markers: int) -> None:
    L: list[str] = []
    a = L.append
    a("# PRS Abstention Gate Report\n")
    a(f"**Generated**: {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}  ")
    a(f"**Skill**: prs-abstain v{__version__}  ")
    a(f"**Individuals assessed**: {len(results)}\n")

    a("## Decision criteria\n")
    a("Applied in order. The first failing check decides the verdict.\n")
    a("| # | Check | Rule | Source |")
    a("|---|-------|------|--------|")
    a(f"| 1 | Marker sufficiency | shared markers >= {min_markers} | Kosoy et al. 2009 |")
    a(f"| 2 | Placeable | PC coordinates present, never imputed as 0 | this skill |")
    a(f"| 3 | Transferability | distance to {cal.reference_population} centroid <= {cal.threshold:.2f} | calibrated below |")
    a(f"| 4 | Score match | score reference population == {cal.reference_population} | per-score field |\n")

    a("## Threshold calibration\n")
    a(f"- Reference population: **{cal.reference_population}** (n={cal.n})")
    a(f"- PCs used: {', '.join(cal.pcs_used)}")
    a(f"- Within-{cal.reference_population} distance: mean {cal.mean:.2f}, sd {cal.sd:.2f}, max {cal.within_max:.2f}")
    a(f"- Threshold: **{cal.threshold:.2f}** = mean + {cal.k_sd:g} x sd")
    if cal.nearest_other is not None:
        a(f"- Nearest non-{cal.reference_population} individual: {cal.nearest_other:.2f}")
        a(f"- Empirical separation gap: {cal.within_max:.2f} to {cal.nearest_other:.2f} (no individual falls inside)")
    else:
        a(f"- Nearest non-{cal.reference_population} individual: **not available** - the panel "
          f"contains only {cal.reference_population}, so the threshold-overreach check could "
          f"not run. The threshold rests on within-reference spread alone; whether it reaches "
          f"into another ancestry group is unverified in this run.")
    if cal.other_populations:
        a("\n| Population | Closest individual to reference centroid |")
        a("|------------|------------------------------------------|")
        for pop, d in cal.other_populations.items():
            a(f"| {pop} | {d:.2f} |")
    if cal.threshold_exceeds_nearest_other:
        a(f"\n> **THRESHOLD OVERREACH.** The threshold {cal.threshold:.2f} is larger than the "
          f"distance to the nearest non-{cal.reference_population} individual "
          f"({cal.nearest_other:.2f}). At k={cal.k_sd:g} this rule admits individuals from other "
          f"populations and is no longer an abstention rule. Any `REPORT` verdict below should "
          f"be treated as uncalibrated.\n")
    a("\n> The threshold is a **policy choice placed inside an empirically empty gap**, "
      "not a value derived from theory. Admixed individuals fall between clusters and are "
      "the unhandled case: this rule will classify them by distance alone, which is a "
      "known limitation rather than a validated behaviour.\n")

    a("## Verdicts\n")
    a("| Individual | Verdict | Distance | Threshold | Markers |")
    a("|------------|---------|----------|-----------|---------|")
    for r in results:
        d = r["decision"]
        dist = "n/a" if d["distance"] is None else f"{d['distance']:.2f}"
        a(f"| {d['sample_id']} | **{d['verdict']}** | {dist} | {cal.threshold:.2f} | "
          f"{d['n_markers_shared'] if d['n_markers_shared'] is not None else 'unknown'} |")
    a("")

    for r in results:
        d, scores = r["decision"], r["scores"]
        a(f"### {d['sample_id']} — {d['verdict']}\n")
        a(f"**Why**: {d['reason']}\n")
        a(f"**What would change this**: {d['remedy']}\n")
        if d["verdict"] != "REPORT":
            a(f"> {NOT_REASSURANCE}\n")
        a("| PGS ID | Trait | Raw score | Percentile | Note |")
        a("|--------|-------|-----------|------------|------|")
        for s in scores:
            pct = "**WITHHELD**" if s["percentile"] is None else f"{s['percentile']:.1f}%"
            raw = "n/a" if s["raw_score"] is None else f"{s['raw_score']:.4f}"
            a(f"| {s['pgs_id']} | {s['trait']} | {raw} | {pct} | {s['note']} |")
        a("")
        fig = f"figures/individual_{_safe_id(d['sample_id'])}.png"
        if fig in figures:
            a(f"![{d['sample_id']}]({fig})\n")

    if "figures/gate_overview.png" in figures:
        a("## Panel overview\n")
        a("![Gate overview](figures/gate_overview.png)\n")

    a("## Reproducibility\n")
    a(f"```bash\n{args_line}\n```\n")
    a("---\n")
    a(f"*{DISCLAIMER}*")
    (outdir / "report.md").write_text("\n".join(L))



def _verdict_plain(verdict: str) -> str:
    return {
        "REPORT": "Result released",
        "REFUSE_DISTANT": "Result withheld: ancestry is too far from the score's reference group",
        "REFUSE_UNDETERMINABLE": "Result withheld: ancestry could not be established",
    }.get(verdict, verdict)


_POP_LABELS = {
    "EUR": "European", "AFR": "African", "EAS": "East Asian",
    "SAS": "South Asian", "AMR": "Admixed American",
}


def _pop_label(code: str) -> str:
    """Human-readable ancestry label for a reference-population code."""
    return _POP_LABELS.get(code, code)


def _write_clinician_report(outdir: Path, cal: Calibration, results: list[dict[str, Any]],
                            figures: list[str], min_markers: int,
                            lds: dict[str, LDAudit] | None = None,
                            demo_panel: bool = True,
                            build_unverified: list[str] | None = None) -> None:
    """Plain-language report. No jargon, no matrix algebra, no unexplained acronyms."""
    L: list[str] = []
    a = L.append
    a("# Polygenic score review — summary for clinicians\n")
    a(f"*Generated {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')} "
      f"by prs-abstain v{__version__}*\n")

    a("## What this document is\n")
    a("A polygenic score adds up many small genetic effects to place someone on a risk "
      "scale. That placement only means something when it is compared against a group the "
      "person actually resembles. Every percentile in this document is computed against "
      f"a reference group of {_pop_label(cal.reference_population)} ancestry.\n")
    a("This tool checks, for each person and each score, whether the comparison holds. "
      "Where it does not, the percentile is withheld and the reason is given. The "
      "underlying genetic sum is still shown, because that part is always valid.\n")

    if cal.threshold_exceeds_nearest_other:
        a("## Read this first\n")
        a(f"This run was configured with an unusually permissive similarity threshold "
          f"({cal.threshold:.2f}, wider than the distance to the closest person from any "
          f"other ancestry group, {cal.nearest_other:.2f}). At this setting the safeguard "
          f"that withholds percentiles for people the reference group does not fit was "
          f"effectively switched off. Treat every result marked Released in this document "
          f"as uncalibrated: the percentile may be quoted for someone the comparison group "
          f"does not actually fit. Re-run with the default threshold before using any of "
          f"these results.\n")
    elif not cal.overreach_check_ran:
        a("## One check could not be performed\n")
        a("The reference panel used in this run contained only the reference group, so the "
          "safeguard that confirms the similarity threshold does not reach into other "
          "ancestry groups had nothing to compare against and was not performed. The "
          "released percentiles below rest on the reference group's own spread alone.\n")
    a("## What this means\n")
    a("- A **released** result can be read normally, with the usual caveats of any risk score.\n"
      "- A **withheld** result is not a borderline or a low number. It means the comparison "
      "group does not fit this person, so no percentile can be honestly quoted.\n"
      "- A withheld percentile is **not evidence of low risk**. Risk may be high, low or "
      "average; this test simply cannot say which. Clinical assessment, family history and "
      "non-genetic risk factors remain valid and should be used.\n")

    a("## What was checked, and why\n")
    a("| Check | The question it answers | Why it matters |")
    a("|---|---|---|")
    a("| Does the score apply | Is this trait relevant to this person at all? | "
      "Some scores are only meaningful in one sex. |")
    a(f"| Enough of the score measured | Were enough of the score's genetic markers actually "
      f"read? | Missing markers pull the total down and look like lower risk. |")
    a("| Is the score fragile | Does one marker dominate the total? | "
      "A score resting on a few markers swings sharply between populations. |")
    a(f"| Ancestry established | Were at least {min_markers} ancestry markers available? | "
      "Without them the person cannot be compared to any group. |")
    a("| Ancestry close enough | Is this person similar to the group the score was built in? | "
      "Outside that group the percentile stops being interpretable. |\n")

    if lds:
        worst = max(lds.values(), key=lambda l: l.clustered_weight_share)
        if worst.clustered_weight_share > 0.30:
            # Prefer a small, legible cluster for the worked example: a pair explains
            # the idea better than an eight-variant block.
            candidates = [(l, c) for l in lds.values() for c in l.clusters
                          if 2 <= len(c["rsids"]) <= 3]
            if candidates:
                worst, top = max(candidates, key=lambda t: t[1]["weight_sum"])
            else:
                top = next((c for c in worst.clusters if len(c["rsids"]) > 1), None)
            a("## One further caution about how these scores are built\n")
            a("A score is meant to add up many independent pieces of genetic evidence. Some of "
              "the markers in these scores sit in the same stretch of DNA, so they are inherited "
              "together and largely repeat the same information rather than adding new "
              "information.\n")
            if top:
                a(f"In the {worst.pgs_id} score, {', '.join(top['rsids'])} lie within "
                  f"{top['span_kb']:g} thousand DNA letters of each other, so they behave as "
                  f"one signal rather than {len(top['rsids'])} separate ones.\n")
            a(f"That matters here because how strongly such markers travel together differs "
              f"between ancestral groups. A pair that acts as one signal in the group the score "
              f"was built in may act differently in someone else, which is a second reason a "
              f"percentile can mislead even when everything else checks out.\n")
    a("## Results\n")
    a("| Person | Outcome | Scores released | Scores withheld |")
    a("|---|---|---|---|")
    for r in results:
        d, sc = r["decision"], r["scores"]
        rel = sum(1 for x in sc if x["percentile"] is not None)
        a(f"| {d['sample_id']} | {_verdict_plain(d['verdict'])} | {rel} | {len(sc) - rel} |")
    a("")

    for r in results:
        d, sc = r["decision"], r["scores"]
        a(f"### {d['sample_id']}\n")
        a(f"**Outcome:** {_verdict_plain(d['verdict'])}\n")
        a(f"**In plain terms:** {_plain_reason(d, cal)}\n")
        a(f"**What would change this:** {d['remedy']}\n")
        a("| Trait | Percentile | Status |")
        a("|---|---|---|")
        for x in sc:
            if x["percentile"] is not None:
                caveats = x.get("caveats") or []
                if any("integrity was not verified" in c.lower() for c in caveats):
                    status = "Released — score file not checked (see note below)"
                elif any("genotype-dependent" in c.lower() for c in caveats):
                    status = "Released — marker coverage not checked for this person (see note below)"
                elif caveats:
                    status = "Released, with caution (see the full report)"
                else:
                    status = "Released"
                pct = f"{x['percentile']:.0f}th"
            else:
                status = _plain_withheld(x)
                pct = "withheld"
            a(f"| {x['trait']} | {pct} | {status} |")
        a("")
        if any(x["percentile"] is None for x in sc):
            a("> A withheld percentile is **not evidence of low risk**.\n")
        fig = f"figures/individual_{_safe_id(d['sample_id'])}.png"
        if fig in figures:
            a(f"![{d['sample_id']}]({fig})\n")

    if any("integrity was not verified" in c.lower()
           for r in results for x in r["scores"] for c in x.get("caveats") or []):
        a("## A note on results marked 'score file not checked'\n")
        a("One of the checks listed above, whether the score's own definition file is "
          "internally sound (no marker counted twice, nothing missing), could not be "
          "performed in this run because the score definition files were not made "
          "available to the tool. The percentiles are still released, but they rest on "
          "files this review never inspected. To close that gap, re-run the review with "
          "the score definition files included.\n")
    if any("genotype-dependent" in c.lower()
           for r in results for x in r["scores"] for c in x.get("caveats") or []):
        a("## A note on results marked 'marker coverage not checked for this person'\n")
        a("Whether enough of a score's markers were actually read can only be checked "
          "against a person's own genotype file. In this run a genotype file was bound to "
          "one person only; for everyone else that check was not performed and their "
          "released percentiles rest on the declared marker count alone. To close that gap, "
          "run the review once per person with their own genotype file.\n")
    a("## Limitations you should know before using this\n")
    if demo_panel:
        a("- The ancestry comparison uses a small demonstration reference panel. It is not a "
          "clinical-grade ancestry test.")
    else:
        a(f"- The ancestry comparison uses a reference panel of n={cal.n} "
          f"{_pop_label(cal.reference_population)} individuals supplied to this run. Whether "
          f"that panel suits this person is not something the tool can verify.")
    if build_unverified:
        a("- The genome build of the scoring files was not checked against the laboratory "
          "data, because the build of that data was not stated to the tool. Genetic "
          "positions do not mean the same thing between builds, so if the two disagree the "
          "percentiles are wrong rather than merely uncertain, with nothing on the surface "
          "to show it. Confirm with the laboratory which build its file uses.")
    a("- People of mixed ancestry sit between the reference groups. This tool judges them by "
      "distance alone, which is not a validated approach for them.\n"
      "- A released percentile is a position in a distribution, not a probability of disease "
      "and not a diagnosis.\n"
      "- The tool cannot detect an error in the underlying laboratory data.\n")

    a("---\n")
    a(f"*{DISCLAIMER}*")
    (outdir / "report_clinician.md").write_text("\n".join(L))


def _plain_reason(d: dict[str, Any], cal: Calibration) -> str:
    if d["verdict"] == "REPORT":
        return ("This person closely resembles the group the scores were built in, so the "
                "percentiles can be compared meaningfully.")
    if d["verdict"] == "REFUSE_DISTANT":
        return ("This person's genetic background sits well outside the group these scores "
                "were built in. The scores can still be added up, but the resulting position "
                "on the scale would not mean what it appears to mean.")
    cause = d.get("cause")
    if cause == "inflated_markers":
        return ("The number of ancestry markers declared for this person is higher than the "
                "number of markers actually read in their genotype file, so the declaration "
                "cannot be trusted and no comparison was attempted.")
    if cause == "no_coordinates":
        return ("No ancestry coordinates were supplied for this person, so there was nothing "
                "to compare against the reference group; no comparison was attempted.")
    if cause == "distance_not_finite":
        return ("The ancestry comparison for this person produced no usable number, so no "
                "comparison was attempted.")
    return ("Too few ancestry markers were available to establish which group this person "
            "should be compared against, so no comparison was attempted at all.")


def _plain_withheld(x: dict[str, Any]) -> str:
    reasons = x.get("withheld_reasons") or []
    joined = " ".join(reasons).lower()
    if "no sex was recorded" in joined:
        return "Withheld: this score is sex-specific and no sex was recorded for this person"
    if "absent or unreadable" in joined:
        return "Withheld: the score's trait could not be read, so it is unclear whether it applies"
    if "not applicable" in joined or "does not apply" in joined:
        return "Withheld: trait does not apply to this person"
    if "curated demonstration panel" in joined:
        return ("Withheld: this is a ClawBio demonstration panel with approximate weights, "
                "not a published score, and its percentile is not measured against a real group")
    if "does not declare a reference_population" in joined:
        return "Withheld: the score does not state which group its percentile was computed against"
    if "estimated from allele frequencies" in joined:
        return ("Withheld: the score's comparison group was estimated from allele frequencies, "
                "not measured in a real group of people")
    if "never inspected" in joined:
        return "Withheld: the score's definition file was not available for checking"
    if "illustrative weights" in joined:
        return ("Withheld: the score file says its weights are not the published ones, "
                "so the percentile has no clinical meaning")
    if "more than one scored variant" in joined:
        return ("Withheld: the score file lists the same position in the genome more "
                "than once, so the sum cannot be trusted")
    if "effect weight was genotyped" in joined or "weight coverage" in joined:
        return "Withheld: too little of the score was measured"
    if "score integrity" in joined:
        return "Withheld: the score file failed an integrity check (see the full report)"
    if "ancestry gate" in joined:
        return "Withheld: ancestry comparison does not hold"
    if "reference mismatch" in joined:
        return "Withheld: score built in a different group"
    return "Withheld"


def _write_technical_report(outdir: Path, cal: Calibration, results: list[dict[str, Any]],
                            audits: dict[str, ScoreAudit],
                            shifts_by_sample: dict[str, dict[str, AFShift]],
                            figures: list[str], args_line: str, min_markers: int,
                            af_population: str | None,
                            lds: dict[str, LDAudit] | None = None,
                            genotype_sample_id: str | None = None,
                            curated_ids: set[str] | None = None,
                            af_rows: int | None = None) -> None:
    L: list[str] = []
    a = L.append
    a("# PRS abstention gate — technical report\n")
    a(f"**Skill** prs-abstain v{__version__}  |  **Generated** "
      f"{datetime.now(timezone.utc).isoformat(timespec='seconds')}\n")

    a("## 1. Mechanism\n")
    pop_label = _pop_label(cal.reference_population)
    if curated_ids:
        a(f"For the curated scores in this run ({', '.join(sorted(curated_ids))}) the "
          f"reference mean satisfies\n")
        a("```\nmean_ref  =  Sum_i  2 * AF_ref(i) * w(i)\n```\n")
        a(f"to within rounding. The percentile is therefore not merely *derived from* a "
          f"{pop_label} cohort; its centre **is** a {pop_label} allele-frequency calculation. "
          f"Re-centring on a population with frequencies AF_pop moves the mean by\n")
    else:
        a("No curated score is present in this run, so the identity mean_ref = Sum(2 * AF * w) "
          "is not asserted for the supplied files: their allele-frequency column may be the "
          "source-GWAS frequency rather than the reference cohort's. Re-centring is still "
          "computed against the file's frequencies, in raw units only, as\n")
    a("```\ndelta_mean  =  Sum_i  2 * (AF_pop(i) - AF_ref(i)) * w(i)\n"
      "shift_sd    =  delta_mean / sd_ref\n```\n")
    a("This sum decomposes per variant, so the percentile error is attributable to specific "
      "SNPs rather than asserted at the level of the whole score. That decomposition is the "
      "justification for auditing SNP by SNP rather than stopping at a distance threshold.\n")

    a("## 2. Calibration\n")
    a(f"- Reference population: {cal.reference_population} (n={cal.n})")
    a(f"- PCs used: {', '.join(cal.pcs_used)}; distance metric: Euclidean")
    a(f"- Within-reference distance: mean {cal.mean:.4f}, sd {cal.sd:.4f}, max {cal.within_max:.4f}")
    a(f"- Threshold: {cal.threshold:.4f} = mean + {cal.k_sd:g} x sd")
    if cal.nearest_other is not None:
        a(f"- Nearest non-reference individual: {cal.nearest_other:.4f}")
    else:
        a(f"- Nearest non-reference individual: not available. The panel contains only "
          f"{cal.reference_population}, so the threshold-overreach check could not run; "
          f"recorded as `overreach_check: not_run` in result.json. The threshold rests on "
          f"within-reference spread alone.")
    a(f"- Marker minimum: {min_markers} (Kosoy et al. 2009)")
    if cal.threshold_exceeds_nearest_other:
        a("\n**THRESHOLD OVERREACH**: the threshold exceeds the nearest non-reference "
          "individual. Any REPORT verdict below is uncalibrated.")
    a("")

    a("## 3. Per-score integrity\n")
    if genotype_sample_id:
        a(f"Genotype-dependent checks (weight coverage, strand ambiguity, marker cap) were "
          f"computed from the genotype bound to **{genotype_sample_id}** and gate that "
          f"individual only; every other individual took the no-genotype path, with the "
          f"skipped checks recorded as caveats.\n")
    a("`effective_n` is the inverse Herfindahl index of |weight|, i.e. the number of equally "
      "weighted variants that would produce the same concentration. Low values mark scores "
      "whose percentile is hostage to a handful of allele frequencies.\n")
    a("| PGS | variants | matched | weight coverage | weight at risk | top1 share | effective_n | palindromic |")
    a("|---|---|---|---|---|---|---|---|")
    for pid, au in sorted(audits.items()):
        a(f"| {pid} | {au.n_total} | {au.n_matched} | {au.weight_coverage:.1%} | "
          f"{au.weight_at_risk:.4f} | {au.top1_share:.1%} | {au.effective_n:.1f} | "
          f"{au.palindromic_n} ({au.palindromic_share:.0%}) |")
    a("")

    if shifts_by_sample and any(shifts_by_sample.values()):
        a(f"## 4. Allele-frequency re-centring ({af_population})\n")
        for sid, shifts in shifts_by_sample.items():
            if not shifts:
                continue
            a(f"### {sid}\n")
            a("| PGS | variants with AF | AF coverage | delta_mean | shift (sd) | top driver |")
            a("|---|---|---|---|---|---|")
            for pid, sh in sorted(shifts.items()):
                top = sh.per_variant[0] if sh.per_variant else None
                drv = (f"{top['rsid']} ({top['delta_mean']:+.4f})" if top else "n/a")
                a(f"| {pid} | {sh.n_variants_with_af} | {sh.coverage:.0%} | {sh.shift_raw:+.4f} | "
                  f"{('n/a (sd underivable)' if sh.shift_sd is None else format(sh.shift_sd, '+.3f'))} | {drv} |")
            for pid, sh in sorted(shifts.items()):
                # Printed whether or not the sd was derivable: the sign of a quantified
                # shift is exactly what an unverified table orientation reverses.
                if sh.sd_note:
                    a(f"- {pid}: {sh.sd_note}")
            a("")
            a("### Top per-variant contributions to the shift\n")
            for pid, sh in sorted(shifts.items()):
                a(f"**{pid}** — five largest contributors\n")
                a("| rsID | weight | AF ref | AF pop | dAF | contribution to mean |")
                a("|---|---|---|---|---|---|")
                for v in sh.per_variant[:5]:
                    a(f"| {v['rsid']} | {v['weight']:+.4f} | {v['af_reference']:.3f} | "
                      f"{v['af_population']:.3f} | {v['af_delta']:+.3f} | {v['delta_mean']:+.5f} |")
                a("")
    else:
        a("## 4. Allele-frequency re-centring\n")
        if af_rows:
            a(f"An allele-frequency table was supplied ({af_rows} rsid rows) but no scored "
              f"variant had a usable {af_population or 'target-population'} frequency, so the "
              f"percentile shift could not be quantified. Check the population code and the "
              f"rsid overlap with the scoring files. This is a gap in the assessment, not "
              f"evidence that the shift is small.\n")
        else:
            a("No population allele-frequency table supplied, so the percentile shift could not "
              "be quantified. This is a gap in the assessment, not evidence that the shift is "
              "small. Supply `--population-af` with gnomAD or 1000 Genomes frequencies.\n")

    if lds:
        a("## 4b. Linkage disequilibrium\n")
        a("Most GWAS associations are carried by tag variants rather than causal ones. A tag "
          "predicts the causal allele only through the correlation (r^2) between them, and that "
          "correlation is a property of the population it was measured in. LD blocks are shorter "
          "in African-ancestry genomes than in European ones, so a tag chosen in a European "
          "cohort commonly tags the causal variant more weakly elsewhere. The effect is "
          "attenuation: the transferred weight overstates the true effect, and the direction of "
          "the error is not random.\n")
        a("Measuring r^2 needs a haplotype reference panel, which this skill does not bundle. "
          "What it can measure without one is physical clustering, which is a lower bound on the "
          "problem: variants close together are correlated, so an effective-n computed as if "
          "they were independent is too high.\n")
        a("| PGS | variants | correlated groups | clustered weight | effective_n (independent) | effective_n (grouped) | duplicate positions |")
        a("|---|---|---|---|---|---|---|")
        for pid, ld in sorted(lds.items()):
            a(f"| {pid} | {ld.n_variants} | {ld.n_clusters_multi} | "
              f"{ld.clustered_weight_share:.0%} | {ld.effective_n_independent:.1f} | "
              f"{ld.effective_n_ld:.1f} | {len(ld.duplicate_positions)} |")
        a("")
        unplaced = {pid: ld.n_unplaced for pid, ld in sorted(lds.items()) if ld.n_unplaced}
        if unplaced:
            detail = "; ".join(f"{pid}: {n}" for pid, n in unplaced.items())
            a(f"Variants without a parsable chromosome/position could not be placed and are "
              f"excluded from the columns above ({detail}). The clustered-weight share is "
              f"therefore a statement about the placed variants only.\n")
        for pid, ld in sorted(lds.items()):
            multi = [c for c in ld.clusters if len(c["rsids"]) > 1][:3]
            if not multi:
                continue
            a(f"**{pid}** — largest correlated groups (window {ld.window_kb:g} kb)\n")
            a("| chr | span (kb) | variants | summed \\|weight\\| |")
            a("|---|---|---|---|")
            for c in multi:
                a(f"| {c['chr']} | {c['span_kb']:g} | {', '.join(c['rsids'])} | {c['weight_sum']:.4f} |")
            a("")
        dups = [(pid, ld) for pid, ld in sorted(lds.items()) if ld.duplicate_positions]
        if dups:
            a("### Data integrity: duplicated genomic positions\n")
            a("Two scored variants at one coordinate is a coordinate error or a locus counted "
              "twice. Either way the sum is wrong, so these scores are blocked rather than "
              "warned about.\n")
            a("| PGS | position | variants |")
            a("|---|---|---|")
            for pid, ld in dups:
                for d in ld.duplicate_positions:
                    a(f"| {pid} | chr{d['chr']}:{d['pos']} | {', '.join(d['rsids'])} |")
            a("")
    a("## 5. Decisions\n")
    a("| Individual | verdict | distance | threshold | markers | released | withheld |")
    a("|---|---|---|---|---|---|---|")
    for r in results:
        d, sc = r["decision"], r["scores"]
        rel = sum(1 for x in sc if x["percentile"] is not None)
        dist = "n/a" if d["distance"] is None else f"{d['distance']:.4f}"
        a(f"| {d['sample_id']} | {d['verdict']} | {dist} | {cal.threshold:.4f} | "
          f"{d['n_markers_shared']} | {rel} | {len(sc)-rel} |")
    a("")
    for r in results:
        d, sc = r["decision"], r["scores"]
        a(f"### {d['sample_id']}\n")
        a(f"{d['reason']}\n")
        # The full notes go below the table, never truncated: a table cell
        # cut mid-sentence loses the operative clause, and an untruncated
        # cell breaks the PDF page. The cell carries a short status only.
        a("| PGS | trait | raw | percentile | weight cov | eff_n | shift sd | status |")
        a("|---|---|---|---|---|---|---|---|")
        for x in sc:
            pct = "WITHHELD" if x["percentile"] is None else f"{x['percentile']:.1f}"
            wc = "n/a" if x["weight_coverage"] is None else f"{x['weight_coverage']:.0%}"
            en = "n/a" if x["effective_n"] is None else f"{x['effective_n']:.0f}"
            sh = "n/a" if x["af_shift_sd"] is None else f"{x['af_shift_sd']:+.2f}"
            status = ("released" if x["percentile"] is not None else "withheld")
            if x["caveats"]:
                status += f", {len(x['caveats'])} caveat(s)"
            raw = "n/a" if x["raw_score"] is None else f"{x['raw_score']:.4f}"
            a(f"| {x['pgs_id']} | {x['trait']} | {raw} | {pct} | {wc} | "
              f"{en} | {sh} | {status} |")
        a("")
        for x in sc:
            a(f"- **{x['pgs_id']}**: {x['note']}")
        a("")

    a("## 6. Known limitations\n")
    for item in KNOWN_LIMITATIONS:
        a(f"- {item}")
    a("")
    a("## 7. Reproducibility\n")
    a(f"```bash\n{args_line}\n```\n")
    a("---\n")
    a(f"*{DISCLAIMER}*")
    (outdir / "report_technical.md").write_text("\n".join(L))


KNOWN_LIMITATIONS = [
    "Ancestry is taken as supplied PC coordinates. The skill does not verify that the "
    "coordinates came from a panel appropriate to the individual, and a projection computed "
    "against an unsuitable panel will be confidently wrong.",
    "n_markers_shared is declared in the individuals CSV. When a genotype file is supplied, "
    "declarations above the number of valid calls fail closed, but that is an upper bound "
    "only: the reference panel carries no marker list, so the true AIM overlap cannot be "
    "computed. A --genotype file binds to exactly one sample_id (--genotype-sample-id, or the "
    "sole row of the individuals CSV) and never gates anyone else. An inflated declaration at "
    "or below the call count still passes.",
    "Scores attach to individuals only through a sample_id join. Results without sample_id "
    "are accepted for exactly one individual and refused otherwise; the join trusts the "
    "identifiers as declared - a mislabelled sample_id in the results file is undetectable "
    "here.",
    "Sex-specificity is detected by keyword match over the free-text trait. An absent or "
    "unreadable trait fails closed, but a sex-specific trait phrased outside the keyword "
    "list is treated as not sex-specific.",
    "Distance is Euclidean in unscaled PC space. If the reference cluster is elongated, "
    "Mahalanobis distance would be the correct metric; Euclidean over-refuses along the "
    "narrow axis and under-refuses along the broad one.",
    "Admixed individuals are the principal unhandled case. A single centroid and a single "
    "radius cannot express partial membership; the bundled demo panel contains no admixed "
    "samples, and a real panel must be checked for them before its threshold is trusted.",
    "The threshold is a policy choice placed inside an empirically empty gap. Real cohorts "
    "populate that gap and the clean separation will not reproduce.",
    "Allele-frequency re-centring requires an external population AF source. The bundled "
    "demo AF table is synthetic and must never be used for interpretation.",
    "Linkage disequilibrium is approximated by physical distance, not measured. Real r^2 "
    "requires a haplotype reference panel. Physical clustering is a lower bound: it finds "
    "correlated variants that are close together and misses correlated variants that are far "
    "apart, so the reported effective_n remains an overestimate.",
    "LD-driven attenuation of effect sizes is described but not corrected for. Quantifying it "
    "would require per-population r^2 between each tag and its causal variant, which is "
    "unknown for most GWAS loci.",
    "Strand-ambiguous (A/T, C/G) variants are counted and reported but not resolved. "
    "Resolving them requires strand-aware allele frequencies.",
    "Genome build is checked against --genotype-build and refuses on mismatch. Without that "
    "argument the build cannot be verified, and the unverified state is disclosed in both "
    "reports rather than assumed correct.",
    "The reference sd, when derivable, is |(raw - Sum(2*AF*w)) / z| from the individual's own "
    "results record, and only for scores whose reference mean is known to be that sum "
    "(curated panels, or percentiles centred on the allele-frequency expectation). It is "
    "assumed to hold in the target population; in general it does not, so shift_sd is a "
    "first-order estimate.",
    "Absolute risk is not computed. A percentile is a position in a distribution, not a "
    "probability, and calibration to absolute risk requires population incidence data.",
]



def _write_pdfs(outdir: Path, results: list[dict[str, Any]]) -> list[str]:
    """Render both reports to PDF. Absence of reportlab is not an error."""
    try:
        sys.path.insert(0, str(SKILL_DIR))
        from pdf_report import markdown_to_pdf
    except Exception as exc:  # pragma: no cover
        print(f"PDF rendering unavailable ({exc}); markdown reports were still written.",
              file=sys.stderr)
        return []

    stamp = datetime.now(timezone.utc).strftime("%d %B %Y, %H:%M UTC")
    n = len(results)
    jobs = [
        ("report_clinician", "Polygenic score review",
         f"Summary for clinicians  |  {n} individuals  |  {stamp}"),
        ("report_technical", "PRS abstention gate: technical report",
         f"prs-abstain v{__version__}  |  {n} individuals  |  {stamp}"),
    ]
    written: list[str] = []
    for stem, title, subtitle in jobs:
        md = outdir / f"{stem}.md"
        if not md.exists():
            continue
        try:
            if markdown_to_pdf(md, outdir / f"{stem}.pdf", title, subtitle,
                               figures_dir=outdir / "figures"):
                written.append(f"{stem}.pdf")
        except Exception as exc:  # pragma: no cover
            print(f"Could not render {stem}.pdf: {exc}", file=sys.stderr)
    return written


# ── CLI ───────────────────────────────────────────────────────────────────────

def main(argv: Sequence[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Gate PRS percentiles on ancestry transferability.")
    p.add_argument("--reference-panel", type=Path, help="CSV: sample_id, population, PC1..PCn")
    p.add_argument("--individuals", type=Path, help="CSV: sample_id, PC1..PCn, n_markers_shared")
    p.add_argument("--prs-results", type=Path, help="gwas-prs prs_results.json")
    p.add_argument("--output", type=Path, required=True, help="Output directory")
    p.add_argument("--ref-pop", default="EUR", help="Reference population to gate against")
    p.add_argument("--k-sd", type=float, default=3.0, help="Threshold = mean + k*sd (default 3.0)")
    p.add_argument("--min-markers", type=int, default=DEFAULT_MIN_MARKERS,
                   help=f"Minimum shared markers (default {DEFAULT_MIN_MARKERS}, above the "
                        f"24-AIM subset validated in Kosoy 2009)")
    p.add_argument("--allow-threshold-overreach", action="store_true",
                   help="Proceed even when the threshold exceeds the nearest non-reference "
                        "individual. Without this flag, overreach is a hard error: a radius "
                        "that admits other populations is no longer an abstention rule.")
    p.add_argument("--pcs", default=",".join(DEFAULT_PCS), help="Comma-separated PC columns")
    p.add_argument("--scores", type=Path, help="Directory of PGS Catalog scoring files")
    p.add_argument("--genotype", type=Path, help="23andMe/AncestryDNA genotype file")
    p.add_argument("--genotype-sample-id", type=str, default=None,
                   help="sample_id (from the individuals CSV) the --genotype file belongs to. "
                        "Required when the CSV has more than one row: a genotype describes one "
                        "person and never gates anyone else.")
    p.add_argument("--genotype-build", type=str, default=None,
                   help="Genome build of the genotype file (e.g. GRCh37). When given, it is "
                        "checked against each score's declared build and a mismatch refuses; "
                        "when omitted, the unverified build is disclosed in both reports.")
    p.add_argument("--population-af", type=Path, help="TSV: rsid, population, effect_allele_frequency")
    p.add_argument("--af-population", default="AFR", help="Population column to re-centre on")
    p.add_argument("--min-weight-coverage", type=float, default=0.90,
                   help="Minimum fraction of a score's total |weight| that must be genotyped")
    p.add_argument("--ld-window-kb", type=float, default=250.0,
                   help="Group score variants within this distance as potentially correlated")
    p.add_argument("--min-effective-n", type=float, default=10.0,
                   help="Warn below this effective number of independent contributions")
    p.add_argument("--demo", action="store_true", help="Run on bundled synthetic demo data")
    p.add_argument("--no-figures", action="store_true")
    p.add_argument("--no-pdf", action="store_true", help="Skip PDF rendering of the two reports")
    args = p.parse_args(argv)

    if args.demo:
        # Defaults, not overrides: an explicitly supplied path wins, so
        # "--demo --scores mydir" no longer silently discards mydir.
        args.reference_panel = args.reference_panel or EXAMPLES / "demo_reference_pcs.csv"
        args.individuals = args.individuals or EXAMPLES / "demo_query_individuals.csv"
        args.prs_results = args.prs_results or EXAMPLES / "demo_prs_results.json"
        args.scores = args.scores or EXAMPLES / "scores"
        args.genotype = args.genotype or EXAMPLES / "demo_genotype.txt"
        args.genotype_sample_id = args.genotype_sample_id or "DEMO_PATIENT"
        args.population_af = args.population_af or EXAMPLES / "demo_population_af.tsv"
    missing = [n for n, v in [("--reference-panel", args.reference_panel),
                              ("--individuals", args.individuals),
                              ("--prs-results", args.prs_results)] if v is None]
    if missing:
        p.error(f"missing required arguments {missing} (or use --demo)")

    if args.min_markers < 1:
        p.error(f"--min-markers {args.min_markers} disables the marker gate entirely; "
                f"the minimum is 1")
    if args.min_markers < 24:
        print(f"WARNING: --min-markers {args.min_markers} is below the 24-AIM subset "
              f"validated in Kosoy et al. 2009; continental assignment below that floor "
              f"is unvalidated.", file=sys.stderr)

    pcs = tuple(c.strip() for c in args.pcs.split(",") if c.strip())
    outdir = Path(args.output)
    if outdir.exists() and any(outdir.iterdir()):
        print(f"Warning: {outdir} is not empty; existing files may be overwritten.", file=sys.stderr)

    try:
        panel = load_reference_panel(args.reference_panel, pcs)
        cal = calibrate(panel, ref_pop=args.ref_pop, k_sd=args.k_sd, pcs=pcs)
    except CalibrationError as exc:
        print(f"Calibration failed: {exc}", file=sys.stderr)
        return 2
    if not cal.overreach_check_ran:
        print(f"WARNING: the reference panel contains only {cal.reference_population}; the "
              f"threshold-overreach check cannot run and is recorded as not performed in "
              f"result.json and both reports.", file=sys.stderr)
    if cal.threshold_exceeds_nearest_other and not args.allow_threshold_overreach:
        print(f"Calibration failed: threshold {cal.threshold:.2f} (k={cal.k_sd:g}) exceeds "
              f"the nearest non-{cal.reference_population} individual at "
              f"{cal.nearest_other:.2f}, so the gate would admit other populations and is no "
              f"longer an abstention rule. Lower --k-sd, or pass --allow-threshold-overreach "
              f"to proceed with the overreach warning on every surface.", file=sys.stderr)
        return 2
    individuals = load_query_individuals(args.individuals, pcs)
    ids = [i.sample_id for i in individuals]
    # Figures are written under a filename-safe id; two ids that collapse to
    # the same safe form would overwrite each other's figure, and the second
    # report would embed the first person's plot.
    distinct = sorted(set(ids))
    safe_ids = [_safe_id(x) for x in distinct]
    collisions = sorted({x for x in safe_ids if safe_ids.count(x) > 1})
    if collisions:
        print(f"sample_id values collide after filename sanitisation ({', '.join(collisions)}); "
              f"their figures would overwrite each other. Rename them to differ in "
              f"letters, digits, '.', '_' or '-'.", file=sys.stderr)
        return 2
    dups = sorted({x for x in ids if ids.count(x) > 1})
    if dups:
        print(f"Duplicate sample_id row(s) in the individuals CSV: {', '.join(dups)}. "
              f"Two declared persons under one identifier would receive each other's "
              f"scores and figures; refusing.", file=sys.stderr)
        return 2
    try:
        scores = load_prs_results(args.prs_results)
    except (ValueError, json.JSONDecodeError) as exc:
        print(f"Cannot load PRS results: {exc}", file=sys.stderr)
        return 2

    score_defs = {}
    if args.scores:
        try:
            score_defs = load_score_definitions(args.scores)
        except ValueError as exc:
            print(f"Cannot load score definitions: {exc}", file=sys.stderr)
            return 2
        if not score_defs:
            # Fails closed: --scores was supplied, so the user expects the
            # integrity tier to run. Releasing percentiles with a caveat that
            # claims no files were supplied would be both permissive and false.
            print(f"No usable scoring files found in {args.scores}; refusing to "
                  f"release percentiles whose integrity tier was requested but "
                  f"could not run.", file=sys.stderr)
            return 2

    # Genome build. Coordinates do not correspond between builds, so a build
    # mismatch is a wrong answer, not a noisy one, and it is silent. Refuse
    # where the caller told us enough to know; disclose everywhere else.
    build_mismatch, build_unverified = build_check(score_defs, args.genotype_build)
    if build_mismatch:
        print(f"Genome build mismatch: {'; '.join(build_mismatch)}. Variant coordinates "
              f"do not correspond between builds, so these scores cannot be applied to "
              f"this genotype. Supply matching files, or correct --genotype-build.",
              file=sys.stderr)
        return 2
    if build_unverified:
        print(f"WARNING: genome build unverified for {len(build_unverified)} score(s): "
              f"{'; '.join(build_unverified[:3])}"
              f"{' ...' if len(build_unverified) > 3 else ''}. Pass --genotype-build to "
              f"have this checked; it is disclosed in both reports as unverified.",
              file=sys.stderr)
    try:
        genotype = load_genotype(args.genotype) if args.genotype else {}
    except ValueError as exc:
        print(f"Cannot load genotype file: {exc}", file=sys.stderr)
        return 2
    af_table = load_population_af(args.population_af) if args.population_af else {}

    # Round-9 review: one --genotype was applied to every queried individual,
    # so EUR_001's weight coverage and marker cap could come from
    # DEMO_PATIENT's DNA. A genotype binds to exactly one sample_id; the
    # other individuals take the no-genotype path (skipped checks recorded).
    bound_id: str | None = None
    if genotype:
        ids = [i.sample_id for i in individuals]
        if args.genotype_sample_id is not None:
            if args.genotype_sample_id not in ids:
                print(f"--genotype-sample-id {args.genotype_sample_id} is not in the "
                      f"individuals CSV ({', '.join(ids)}); the genotype cannot be bound "
                      f"to anyone. Refusing rather than guessing.", file=sys.stderr)
                return 2
            bound_id = args.genotype_sample_id
        elif len(individuals) == 1:
            bound_id = ids[0]
        else:
            print(f"--genotype describes one person, but the individuals CSV has "
                  f"{len(individuals)} rows. Weight coverage and the marker cap would gate "
                  f"every row on one genotype - the same cross-attribution this skill "
                  f"refuses for scores. Pass --genotype-sample-id to bind it to one "
                  f"individual.", file=sys.stderr)
            return 2

    audits: dict[str, ScoreAudit] = {}
    integrity_nogt: dict[str, IntegrityVerdict] = {}
    lds: dict[str, LDAudit] = {}
    integrity: dict[str, IntegrityVerdict] = {}
    shifts_by_sample: dict[str, dict[str, AFShift]] = {}
    # Round-9 sweep: an rsid whose effect allele differs between the supplied
    # scores cannot be re-centred from an allele-less frequency table.
    seen_alleles: dict[str, set[str]] = {}
    for sdef in score_defs.values():
        for v in sdef.variants:
            seen_alleles.setdefault(v["rsid"], set()).add(v["effect_allele"])
    ambiguous_rsids = {r for r, al in seen_alleles.items() if len(al) > 1}
    for pid, sdef in score_defs.items():
        lds[pid] = ld_audit(sdef, window_kb=args.ld_window_kb)
        if genotype:
            audits[pid] = audit_score(sdef, genotype)
        # File-level integrity always runs; without a genotype the verdict
        # records which checks were skipped instead of skipping the tier.
        integrity[pid] = integrity_verdict(
            audits.get(pid), min_weight_coverage=args.min_weight_coverage,
            min_effective_n=args.min_effective_n, ld=lds[pid], score=sdef)
        integrity_nogt[pid] = integrity_verdict(
            None, min_weight_coverage=args.min_weight_coverage,
            min_effective_n=args.min_effective_n, ld=lds[pid], score=sdef)

    # A genotype file bounds every credible marker declaration: no individual
    # can share more markers with the panel than there are valid calls.
    genotype_call_cap = (sum(1 for g in genotype.values()
                             if g and any(c in "ACGT" for c in g.upper()))
                         if genotype else None)

    # Round-5 review: one results file was silently gated against every
    # individual. Scores attach to a person only through an explicit
    # sample_id join; without one, more than one individual is a refusal -
    # cross-attribution is the exact failure this skill exists to prevent.
    keyed = [s_ for s_ in scores if "sample_id" in s_ and s_["sample_id"] is not None]
    scores_by_sample: dict[str, list[dict[str, Any]]] = {}
    if keyed and len(keyed) != len(scores):
        print("PRS results mix records with and without sample_id; the unkeyed records "
              "cannot be attributed to anyone. Refusing rather than guessing.",
              file=sys.stderr)
        return 2
    if keyed:
        for s_ in scores:
            scores_by_sample.setdefault(str(s_["sample_id"]).strip(), []).append(s_)
        unmatched = [i.sample_id for i in individuals if i.sample_id not in scores_by_sample]
        if unmatched:
            print(f"No PRS results carry sample_id for {', '.join(unmatched)}: attribution "
                  f"is impossible for them. Refusing rather than cross-attributing another "
                  f"individual's scores.", file=sys.stderr)
            return 2
    elif len(individuals) > 1:
        print(f"The PRS results file carries no sample_id and the individuals CSV has "
              f"{len(individuals)} rows. gwas-prs output describes one genotype; gating it "
              f"against several people would attach the same numbers to all of them - the "
              f"exact cross-attribution this skill exists to prevent. Add sample_id to each "
              f"results record, or gate one individual per run.", file=sys.stderr)
        return 2

    results, pairs = [], []
    for ind in individuals:
        is_bound = bound_id is not None and ind.sample_id == bound_id
        dec = decide(ind, cal, min_markers=args.min_markers,
                     max_credible_markers=genotype_call_cap if is_bound else None)
        # No fallback to the whole results list: an unmatched individual was
        # refused above, and a silent default here would be cross-attribution.
        ind_scores = scores_by_sample[ind.sample_id] if keyed else scores
        # Round-9 sweep: the sd derivation used whichever record of a score
        # came last in the file, then applied it to everyone. Each individual
        # now derives it from their own record only.
        ind_shifts: dict[str, AFShift] = {}
        if af_table:
            for pid, sdef in score_defs.items():
                rec = next((r for r in ind_scores if score_id(r) == pid), None)
                if rec is None:
                    continue
                sd_ref, sd_note = reference_sd(sdef, rec)
                sh = af_shift(sdef, af_table, sd=sd_ref, population=args.af_population,
                              min_weight_coverage=args.min_weight_coverage,
                              ambiguous_rsids=ambiguous_rsids)
                if sh is not None:
                    sh.sd_note = (sh.sd_note + " " + sd_note).strip() if sh.sd_note else sd_note
                    ind_shifts[pid] = sh
        shifts_by_sample[ind.sample_id] = ind_shifts
        gated = gate_scores(ind_scores, dec, cal, sex=ind.sex,
                            audits=audits if is_bound else None,
                            integrity=integrity if is_bound else integrity_nogt,
                            shifts=ind_shifts)
        results.append({"decision": dec.__dict__, "scores": gated})
        pairs.append((ind, dec))

    # Every refusal above returns before this point, so a refused run leaves no
    # partial output tree behind.
    (outdir / "tables").mkdir(parents=True, exist_ok=True)
    (outdir / "reproducibility").mkdir(parents=True, exist_ok=True)

    figures = [] if args.no_figures else _write_figures(outdir, panel, cal, pairs,
                                                        min_markers=args.min_markers)

    with (outdir / "tables" / "decisions.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "verdict", "distance", "threshold", "n_markers_shared", "reason"])
        for r in results:
            d = r["decision"]
            w.writerow([d["sample_id"], d["verdict"], d["distance"], d["threshold"],
                        d["n_markers_shared"], d["reason"]])
    with (outdir / "tables" / "gated_scores.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample_id", "pgs_id", "trait", "raw_score", "percentile", "note"])
        for r in results:
            for s in r["scores"]:
                w.writerow([r["decision"]["sample_id"], s["pgs_id"], s["trait"],
                            s["raw_score"], s["percentile"], s["note"]])

    # The report shows the script relative to the repo root, so its reproducibility
    # line does not change with where the repo is checked out. commands.sh below
    # still records the exact cwd and absolute path.
    cmd = "python " + " ".join([str(Path(__file__).resolve().relative_to(SKILL_DIR.parents[1])),
                                *(argv or sys.argv[1:])])
    write_commands_sh(outdir,
        "set -euo pipefail\n# Recorded from cwd: relative arguments resolve from here.\n"
        f"cd {shlex.quote(str(Path.cwd()))}\n"
        + shlex.join(["python", str(Path(__file__).resolve()), *(argv or sys.argv[1:])]))
    write_environment_yml(outdir, "prs-abstain", pip_deps=[],
                          conda_deps=["matplotlib", "reportlab>=4.0", "pillow"],
                          channels=["conda-forge", "nodefaults"])
    json.dump(
        {
            "skill": "prs-abstain",
            "version": __version__,
            "generated": datetime.now(timezone.utc).isoformat(),
            "calibration": {
                "reference_population": cal.reference_population,
                "pcs_used": list(cal.pcs_used),
                "centroid": cal.centroid,
                "n": cal.n,
                "mean": round(cal.mean, 4),
                "sd": round(cal.sd, 4),
                "k_sd": cal.k_sd,
                "threshold": round(cal.threshold, 4),
                "within_max": round(cal.within_max, 4),
                "nearest_other": round(cal.nearest_other, 4) if cal.nearest_other is not None else None,
                "threshold_exceeds_nearest_other": cal.threshold_exceeds_nearest_other,
                "overreach_check": ("ran" if cal.overreach_check_ran
                                    else "not_run: single-population reference panel"),
                "min_markers": args.min_markers,
            },
            "decisions": results and [{**r["decision"], "scores": r["scores"]} for r in results],
            "figures": figures,
            "disclaimer": DISCLAIMER,
        },
        (outdir / "result.json").open("w"), indent=2,
    )
    _write_report(outdir, cal, results, figures, cmd, args.min_markers)
    _write_clinician_report(outdir, cal, results, figures, args.min_markers, lds,
                            demo_panel=(Path(args.reference_panel).resolve()
                                        == (EXAMPLES / "demo_reference_pcs.csv").resolve()),
                            build_unverified=build_unverified)
    any_shift = any(shifts_by_sample.values())
    _write_technical_report(outdir, cal, results, audits, shifts_by_sample, figures, cmd,
                            args.min_markers, args.af_population if (af_table or any_shift) else None,
                            lds, genotype_sample_id=bound_id,
                            curated_ids={pid for pid, sd_ in score_defs.items() if sd_.curated},
                            af_rows=len(af_table) if af_table else None)
    if audits:
        with (outdir / "tables" / "variant_audit.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sample_id", "pgs_id", "n_total", "n_matched", "weight_coverage",
                        "weight_at_risk", "top1_share", "effective_n", "palindromic_n"])
            for pid, au in sorted(audits.items()):
                w.writerow([bound_id, pid, au.n_total, au.n_matched, au.weight_coverage,
                            au.weight_at_risk, au.top1_share, au.effective_n, au.palindromic_n])
    if any_shift:
        with (outdir / "tables" / "af_shift_per_variant.csv").open("w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["sample_id", "pgs_id", "rsid", "weight", "af_reference", "af_population",
                        "af_delta", "delta_mean"])
            for sid, shs in shifts_by_sample.items():
              for pid, sh in sorted(shs.items()):
                for v in sh.per_variant:
                    w.writerow([sid, pid, v["rsid"], v["weight"], v["af_reference"],
                                v["af_population"], v["af_delta"], v["delta_mean"]])

    pdfs = [] if args.no_pdf else _write_pdfs(outdir, results)

    # Name this run's outputs explicitly so leftovers from an earlier run are not certified.
    tables = ["decisions.csv", "gated_scores.csv"]
    tables += ["variant_audit.csv"] if audits else []
    tables += ["af_shift_per_variant.csv"] if any_shift else []
    write_checksums(
        [outdir / f for f in ["report.md", "report_clinician.md", "report_technical.md",
                              "result.json", *figures, *pdfs,
                              *(f"tables/{t}" for t in tables),
                              "reproducibility/commands.sh", "reproducibility/environment.yml"]],
        outdir, anchor=outdir)

    print(f"\nThreshold {cal.threshold:.2f} ({cal.reference_population}, n={cal.n}, "
          f"mean {cal.mean:.2f} + {cal.k_sd:g}sd)")
    if cal.threshold_exceeds_nearest_other:
        print(f"  WARNING: THRESHOLD OVERREACH - threshold {cal.threshold:.2f} exceeds the "
              f"nearest non-{cal.reference_population} individual at {cal.nearest_other:.2f}. "
              f"k={cal.k_sd:g} is too permissive to be an abstention rule.", file=sys.stderr)
    for r in results:
        d = r["decision"]
        dist = "n/a" if d["distance"] is None else f"{d['distance']:.2f}"
        print(f"  {d['sample_id']:<15} {d['verdict']:<24} distance {dist}")
    print(f"\nReports: {outdir / 'report_clinician.md'}")
    print(f"         {outdir / 'report_technical.md'}")
    for f in pdfs:
        print(f"         {outdir / f}")
    print(f"\n{DISCLAIMER}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
