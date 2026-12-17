"""Tests for reading the files, pairing the variants, and the run as a whole.

The arithmetic is tested in `test_coloc_abf_math.py`. What is tested here is
everything around it: the column aliases, which variant a row belongs to, what
happens to a row that cannot be used, the two demos, the output contract, and
the reproducibility bundle.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest
from inline_snapshot import snapshot

SKILL_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(SKILL_DIR))

import coloc_abf_region_run as skill  # noqa: E402
from clawbio.common import demo_runner  # noqa: E402
from coloc_abf_math import ColocError  # noqa: E402

SCRIPT = SKILL_DIR / "coloc_abf_region_run.py"

HEADER = "variant_id\tchromosome\tposition\tref\talt\tbeta\tse\tp_value\teaf\tn"


def _write_tsv(path: Path, rows: list[str], header: str = HEADER) -> Path:
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


def _row(vid, pos, ref, alt, beta, se, eaf=0.3, n=10_000, chrom="1"):
    return f"{vid}\t{chrom}\t{pos}\t{ref}\t{alt}\t{beta}\t{se}\t0.1\t{eaf}\t{n}"


# ---------------------------------------------------------------------------
# Reading a file
# ---------------------------------------------------------------------------

class TestLoading:

    def test_reads_the_canonical_columns(self, tmp_path):
        path = _write_tsv(tmp_path / "a.tsv", [
            _row("rs1", 100, "A", "G", 0.1, 0.02),
            _row("rs2", 200, "C", "T", -0.2, 0.03),
        ])
        rows = skill.load_regional_sumstats(path)
        assert [r.variant_id for r in rows] == ["rs1", "rs2"]
        assert rows[0].beta == pytest.approx(0.1)
        assert rows[1].se == pytest.approx(0.03)
        assert rows[0].n == pytest.approx(10_000)

    def test_reads_common_column_aliases(self, tmp_path):
        """A file straight out of a region fetch or a harmoniser, unrewritten."""
        path = tmp_path / "aliased.tsv"
        path.write_text(
            "SNP\tCHR\tBP\tA2\tA1\tBETA\tSE\tP\tFREQ\tN\n"
            "rs1\t1\t100\tA\tG\t0.1\t0.02\t0.4\t0.31\t9000\n",
            encoding="utf-8",
        )
        rows = skill.load_regional_sumstats(path)
        assert rows[0].variant_id == "rs1"
        assert (rows[0].ref, rows[0].alt) == ("A", "G")
        assert rows[0].eaf == pytest.approx(0.31)
        assert rows[0].p_value == pytest.approx(0.4)

    def test_reads_a_region_fetch_variants_tsv_unrewritten(self, tmp_path):
        """The file gwas-catalog-, eqtl-catalogue- and ukb-ppp-region-fetch write
        (`_write_canonical_tsv`): comment lines above the header, position_bp, and
        the effect allele as allele_b."""
        path = tmp_path / "variants.tsv"
        path.write_text(
            "# locuscompare-schema-version: 1.0\n"
            "# source: eqtl_catalogue\n"
            "# dataset_id: QTD000001\n"
            "variant_id\tchromosome\tposition_bp\tallele_a\tallele_b\tbeta\tse\tp\tmaf\tstudy_id\n"
            "chr1_100_A_G\t1\t100\tA\tG\t0.1\t0.02\t0.4\t0.31\tQTD000001\n"
            "chr1_200_C_T\t1\tnot-a-number\tC\tT\t0.1\t0.02\t0.4\t0.31\tQTD000001\n",
            encoding="utf-8",
        )
        with pytest.raises(skill.ColocInputError, match="line 6: bad position"):
            skill.load_regional_sumstats(path)
        path.write_text("".join(path.read_text().splitlines(keepends=True)[:5]))
        rows = skill.load_regional_sumstats(path)
        assert [(r.variant_id, r.position, r.ref, r.alt) for r in rows] == [
            ("chr1_100_A_G", 100, "A", "G")]
        assert rows[0].eaf == pytest.approx(0.31)

    def test_a_header_that_starts_with_a_hash_is_the_header(self, tmp_path):
        path = tmp_path / "hash_header.tsv"
        path.write_text(
            "#variant_id\tchromosome\tposition\tref\talt\tbeta\tse\n"
            "rs1\t1\t100\tA\tG\t0.1\t0.02\n",
            encoding="utf-8",
        )
        assert [r.variant_id for r in skill.load_regional_sumstats(path)] == ["rs1"]

    def test_reads_a_comma_separated_file(self, tmp_path):
        path = tmp_path / "a.csv"
        path.write_text(
            "variant_id,chromosome,position,ref,alt,beta,se\n"
            "rs1,1,100,A,G,0.1,0.02\n",
            encoding="utf-8",
        )
        assert len(skill.load_regional_sumstats(path)) == 1

    def test_a_missing_required_column_names_what_is_missing(self, tmp_path):
        path = tmp_path / "a.tsv"
        path.write_text("variant_id\tchromosome\tposition\tbeta\tse\nrs1\t1\t1\t0.1\t0.02\n",
                        encoding="utf-8")
        with pytest.raises(skill.ColocInputError, match=r"ref.*alt|alt.*ref"):
            skill.load_regional_sumstats(path)

    def test_na_and_empty_values_become_none(self, tmp_path):
        path = _write_tsv(tmp_path / "a.tsv", [
            _row("rs1", 100, "A", "G", "NA", 0.02),
            _row("rs2", 200, "C", "T", 0.1, ""),
        ])
        rows = skill.load_regional_sumstats(path)
        assert rows[0].beta is None
        assert rows[1].se is None

    @pytest.mark.parametrize("position", ["100.9", "inf", "-inf", "nan", "1e400"])
    def test_a_fractional_or_non_finite_position_is_an_input_error(self, tmp_path, position):
        """int(float(position)) truncated 100.9 to 100, pairing it with the other
        file's variant at 100, and 'inf' raised an uncaught OverflowError."""
        path = _write_tsv(tmp_path / "a.tsv", [
            _row("rs1", position, "A", "G", 0.1, 0.02),
            _row("rs2", 200, "C", "T", 0.1, 0.02)])
        with pytest.raises(skill.ColocInputError, match="line 2: bad position: must be a "
                                                        "finite whole number"):
            skill.load_regional_sumstats(path)

    def test_a_whole_number_written_with_a_decimal_point_is_read(self, tmp_path):
        path = _write_tsv(tmp_path / "a.tsv", [_row("rs1", "100.0", "A", "G", 0.1, 0.02)])
        assert skill.load_regional_sumstats(path)[0].position == 100

    @pytest.mark.parametrize("n", ["inf", "-inf"])
    def test_a_non_finite_n_is_an_input_error(self, tmp_path, n):
        path = _write_tsv(tmp_path / "a.tsv", [_row("rs1", 100, "A", "G", 0.1, 0.02, n=n)])
        with pytest.raises(skill.ColocInputError, match="bad n: must be a finite number"):
            skill.load_regional_sumstats(path)

    def test_a_fractional_effective_n_is_kept(self, tmp_path):
        """An effective N may be fractional, and R accepts it."""
        path = _write_tsv(tmp_path / "a.tsv", [_row("rs1", 100, "A", "G", 0.1, 0.02,
                                                    n=15234.6)])
        assert skill.load_regional_sumstats(path)[0].n == 15234.6

    def test_a_missing_file_says_so(self, tmp_path):
        with pytest.raises(skill.ColocInputError, match="not found"):
            skill.load_regional_sumstats(tmp_path / "absent.tsv")


# ---------------------------------------------------------------------------
# Which variant a row belongs to
# ---------------------------------------------------------------------------

class TestVariantIdentity:

    def test_one_variant_written_in_either_allele_order_is_one_variant(self):
        forward = skill.SumstatRow("rs1", "1", 100, "A", "G", 0.1, 0.02, None, None, None)
        reverse = skill.SumstatRow("rs1", "chr1", 100, "G", "A", -0.1, 0.02, None, None, None)
        assert forward.identity == reverse.identity

    def test_two_alleles_at_one_position_are_two_variants(self):
        a = skill.SumstatRow("rs1", "1", 100, "A", "G", 0.1, 0.02, None, None, None)
        b = skill.SumstatRow("rs1", "1", 100, "A", "T", 0.1, 0.02, None, None, None)
        assert a.identity != b.identity

    def test_a_chr_prefix_does_not_make_a_different_variant(self):
        a = skill.SumstatRow("rs1", "1", 100, "A", "G", 0.1, 0.02, None, None, None)
        b = skill.SumstatRow("rs1", "CHR1", 100, "A", "G", 0.1, 0.02, None, None, None)
        assert a.identity == b.identity

    def test_lower_case_alleles_are_the_same_variant(self):
        a = skill.SumstatRow("rs1", "1", 100, "A", "G", 0.1, 0.02, None, None, None)
        b = skill.SumstatRow("rs1", "1", 100, "a", "g", 0.1, 0.02, None, None, None)
        assert a.identity == b.identity


# ---------------------------------------------------------------------------
# Pairing, and what happens to a row that cannot be used
# ---------------------------------------------------------------------------

class TestPairing:

    @staticmethod
    def _rows(spec):
        return [skill.SumstatRow(*s) for s in spec]

    def test_pairs_on_the_variant_not_on_the_identifier(self):
        """Two files naming the same variant differently still pair.

        One carries an rsID and the alleles one way round; the other carries a
        positional identifier and the alleles the other way round.
        """
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs2", "1", 200, "C", "T", 0.2, 0.02, None, 0.3, 500),
        ])
        right = self._rows([
            ("1_100_G_A", "chr1", 100, "G", "A", -0.1, 0.03, None, 0.3, 500),
            ("1_200_C_T", "chr1", 200, "C", "T", 0.2, 0.03, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, right)
        assert len(paired.keys) == 2
        assert paired.excluded == []
        # The identifiers come back in the first trait's terms.
        assert paired.display_ids == ["rs1", "rs2"]

    def test_a_variant_in_only_one_trait_is_recorded_not_dropped_silently(self):
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_only_left", "1", 300, "A", "G", 0.1, 0.02, None, 0.3, 500),
        ])
        right = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_only_right", "1", 400, "A", "G", 0.1, 0.02, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, right)
        assert paired.keys == ["1_100_A_G"]
        reasons = {e["variant_id"]: e["reason"] for e in paired.excluded}
        assert reasons == {
            "rs_only_left": skill.EXCLUDED_NOT_SHARED,
            "rs_only_right": skill.EXCLUDED_NOT_SHARED,
        }

    @pytest.mark.parametrize("beta,se,reason", [
        (None, 0.02, skill.EXCLUDED_MISSING_STATS),
        (0.1, None, skill.EXCLUDED_MISSING_STATS),
        (0.1, 0.0, skill.EXCLUDED_INVALID_SE),
        (0.1, -0.02, skill.EXCLUDED_INVALID_SE),
        (float("nan"), 0.02, skill.EXCLUDED_INVALID_SE),
    ])
    def test_an_unusable_row_is_recorded_with_its_reason(self, beta, se, reason):
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_bad", "1", 200, "A", "G", beta, se, None, 0.3, 500),
        ])
        right = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_bad", "1", 200, "A", "G", 0.1, 0.02, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, right)
        by_variant = {(e["trait"], e["variant_id"]): e["reason"] for e in paired.excluded}
        assert by_variant[("trait1", "rs_bad")] == reason

    def test_a_row_with_no_alleles_is_recorded(self):
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_noalleles", "1", 200, "", "", 0.1, 0.02, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, left[:1])
        assert any(e["reason"] == skill.EXCLUDED_MISSING_ALLELES
                   for e in paired.excluded)

    @pytest.mark.parametrize("token", [".", "NA", "na", "NULL", "nan", ""])
    def test_a_missing_allele_does_not_establish_a_shared_variant(self, tmp_path, token):
        """Two rows at one position with ref A and alt '.' were paired as one variant
        (PP.H4 0.9999999986 in the review). A real variant keeps the run alive."""
        path = _write_tsv(tmp_path / "a.tsv", [
            _row("v1", 100, "A", token, 0.18, 0.025),
            _row("v2", 200, "A", "G", 0.0, 0.025)])
        rows = skill.load_regional_sumstats(path)
        run = skill.run_pair(rows, rows, trait1_type="quant", trait2_type="quant",
                             label1="a", label2="b", sdY1=1.0, sdY2=1.0)
        assert run["paired"].keys == ["1_200_A_G"]
        assert [(e["variant_id"], e["reason"]) for e in run["paired"].excluded] == [
            ("v1", skill.EXCLUDED_MISSING_ALLELES)] * 2

    @pytest.mark.parametrize("token", [".", "NA"])
    def test_a_missing_value_identifier_is_never_reported_as_the_lead(self, token):
        """An identifier written '.' names no variant, so the lead is reported by key."""
        rows = self._rows([(token, "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500)])
        assert skill.pair_region(rows, rows).display_ids == ["1_100_A_G"]

    def test_a_duplicated_row_is_dropped_and_recorded(self):
        """One variant written twice with the same numbers is a duplicated row."""
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs1_again", "1", 100, "G", "A", 0.1, 0.02, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, left[:1])
        assert paired.keys == ["1_100_A_G"]
        assert [e["reason"] for e in paired.excluded
                if e["trait"] == "trait1"] == [skill.EXCLUDED_DUPLICATE_ROW]

    def test_two_rows_for_one_variant_that_disagree_stop_the_run(self):
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs1_other", "1", 100, "A", "G", 0.9, 0.05, None, 0.3, 500),
        ])
        with pytest.raises(ColocError, match="cannot choose"):
            skill.pair_region(left, left[:1])

    @pytest.mark.parametrize("second", [{"eaf": 0.4}, {"n": 2000}, {"se": 0.03}])
    def test_copies_of_one_variant_that_disagree_on_any_field_used_stop_the_run(
            self, second):
        """Two copies with equal beta and se but a different frequency were one row,
        and which copy won depended on the row order (PP.H4 0.519082 or 0.514354 in
        the review)."""
        import dataclasses
        first = skill.SumstatRow("v2", "1", 200, "A", "G", 0.0, 0.025, None, 0.2, 1000)
        left = [skill.SumstatRow("v1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 1000),
                first, dataclasses.replace(first, **second)]
        with pytest.raises(ColocError, match="cannot choose"):
            skill.pair_region(left, left[:1])

    @pytest.mark.parametrize("second", [{"eaf": 0.4}, {"n": 2000}])
    def test_disagreeing_copies_of_an_excluded_row_stop_only_an_sdy_estimate(self, second):
        """A row with a missing allele is excluded, not paired, so its copies do not stop
        the pairing; the sdY estimate still reads them, and there they must agree."""
        import dataclasses
        first = skill.SumstatRow("v2", "1", 200, "A", ".", 0.0, 0.025, None, 0.2, 1000)
        left = [skill.SumstatRow("v1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 1000),
                skill.SumstatRow("v3", "1", 300, "A", "G", 0.0, 0.02, None, 0.3, 1000),
                first, dataclasses.replace(first, **second)]
        right = left[:2]
        kw = dict(trait1_type="quant", trait2_type="quant", label1="a", label2="b", sdY2=1.0)
        assert skill.run_pair(left, right, sdY1=1.0, **kw)["result"].n_snps == 2
        with pytest.raises(ColocError, match="cannot choose"):
            skill.run_pair(left, right, n1=1000, **kw)

    def test_rows_with_a_missing_allele_and_different_ids_still_run(self):
        """The review of this fix: rs1 and rs2 at 1:100 with an empty alternate allele
        and different betas used to be excluded and the run went ahead (R accepts the
        same data); the conflict check must not stop it."""
        left = [skill.SumstatRow("rs1", "1", 100, "A", "", 0.1, 0.02, None, 0.3, 1000),
                skill.SumstatRow("rs2", "1", 100, "A", "", 0.2, 0.03, None, 0.3, 1000),
                skill.SumstatRow("s2", "1", 200, "A", "G", 0.18, 0.025, None, 0.3, 1000)]
        right = [left[2]]
        run = skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                             label1="a", label2="b", sdY1=1.0, sdY2=1.0)
        assert run["result"].n_snps == 1

    def test_exact_copies_collapse_whichever_comes_first(self):
        import dataclasses
        a = skill.SumstatRow("v2", "1", 200, "A", "G", 0.0, 0.025, None, 0.2, 1000)
        b = dataclasses.replace(a, variant_id="v2_again")
        left = [skill.SumstatRow("v1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 1000)]
        right = [left[0], dataclasses.replace(a, beta=0.0)]
        kw = dict(trait1_type="quant", trait2_type="quant", label1="a", label2="b",
                  sdY2=1.0, n1=1000)
        pp = [skill.run_pair(left + order, right, **kw)["result"].pp
              for order in ([a, b], [b, a])]
        assert pp[0] == pp[1]

    def test_kept_and_excluded_account_for_every_row_read(self):
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs2", "1", 200, "C", "T", 0.2, 0.02, None, 0.3, 500),
            ("rs_bad", "1", 300, "A", "G", None, 0.02, None, 0.3, 500),
            ("rs_left_only", "1", 400, "A", "G", 0.1, 0.02, None, 0.3, 500),
        ])
        right = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.03, None, 0.3, 500),
            ("rs2", "1", 200, "C", "T", 0.2, 0.03, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, right)
        for trait, n_read in (("trait1", 4), ("trait2", 2)):
            n_excluded = sum(1 for e in paired.excluded if e["trait"] == trait)
            assert len(paired.keys) + n_excluded == n_read

    def test_two_traits_with_one_label_and_an_excluded_row_still_run(self, tmp_path):
        """Accounting grouped by label merged the two traits' exclusions when the
        labels matched, and the run stopped on a pairing-accounting error."""
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs_left_only", "1", 300, "A", "G", 0.1, 0.02, None, 0.3, 500),
        ])
        right = left[:1]
        run = skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                             label1="LDL", label2="LDL", sdY1=1.0, sdY2=1.0)
        assert [(e["side"], e["trait"], e["variant_id"]) for e in run["paired"].excluded] == [
            ("trait1", "LDL", "rs_left_only")]
        skill.write_outputs(run, tmp_path, "test")
        with (tmp_path / "tables" / "excluded_variants.tsv").open(newline="") as fh:
            table = list(csv.DictReader(fh, delimiter="\t"))
        assert [(r["side"], r["variant_id"]) for r in table] == [("trait1", "rs_left_only")]

    def test_a_multi_allelic_site_under_one_rsid_is_two_variants_and_keeps_pairing(self):
        """One rsID, two alleles: the alleles decide, and the key is reported.

        Pairing by identifier alone would match the wrong allele here; pairing by
        alleles gives two variants, so the reported identifier falls back to the
        positional key, which names exactly one of them.
        """
        left = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.02, None, 0.3, 500),
            ("rs1", "1", 100, "A", "T", 0.8, 0.02, None, 0.3, 500),
        ])
        right = self._rows([
            ("rs1", "1", 100, "A", "G", 0.1, 0.03, None, 0.3, 500),
            ("rs1", "1", 100, "A", "T", 0.8, 0.03, None, 0.3, 500),
        ])
        paired = skill.pair_region(left, right)
        assert sorted(paired.keys) == ["1_100_A_G", "1_100_A_T"]
        assert sorted(paired.display_ids) == ["1_100_A_G", "1_100_A_T"]


# ---------------------------------------------------------------------------
# One run, end to end
# ---------------------------------------------------------------------------

class TestRunPair:

    @staticmethod
    def _pair(peak_left=100, peak_right=100, n=120):
        """Two traits over one window, each peaking at the index given."""
        import math
        left, right = [], []
        for i in range(n):
            pos = 100_000 + 500 * i
            z_l = 9.0 * math.exp(-abs(i - peak_left) / 6.0)
            z_r = 8.0 * math.exp(-abs(i - peak_right) / 6.0)
            left.append(skill.SumstatRow(f"rs{i}", "1", pos, "A", "G",
                                         z_l * 0.03, 0.03, None, 0.3, 500))
            right.append(skill.SumstatRow(f"rs{i}", "1", pos, "A", "G",
                                          z_r * 0.02, 0.02, None, 0.3, 250_000))
        return left, right

    def test_a_shared_signal_comes_out_as_h4(self):
        left, right = self._pair(100, 100)
        run = skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                             label1="expression", label2="a trait",
                             sdY1=1.0, sdY2=1.0)
        assert run["result"].h4 > 0.9
        assert run["lead_display_id"] == "rs100"
        assert run["sensitivity"].robust

    def test_distinct_signals_come_out_as_h3_with_a_caveat(self):
        left, right = self._pair(40, 100)
        run = skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                             label1="expression", label2="a trait",
                             sdY1=1.0, sdY2=1.0)
        assert run["result"].h3 > 0.9
        assert any("different causal variants" in c for c in run["caveats"])

    def test_the_result_does_not_depend_on_which_allele_was_reported(self):
        """The end-to-end form of the property in test_coloc_abf_math.py.

        Flipping the effect allele of every row in one file, as a file reporting
        the other allele would, leaves the posteriors unchanged.
        """
        import dataclasses
        left, right = self._pair(100, 100)
        flipped = [
            dataclasses.replace(r, ref=r.alt, alt=r.ref, beta=-r.beta, eaf=1 - r.eaf)
            for r in right
        ]
        kwargs = dict(trait1_type="quant", trait2_type="quant",
                      label1="expression", label2="a trait", sdY1=1.0, sdY2=1.0)
        a = skill.run_pair(left, right, **kwargs)["result"].pp
        b = skill.run_pair(left, flipped, **kwargs)["result"].pp
        assert a == b

    def test_estimating_sdy_is_flagged_in_the_caveats(self):
        left, right = self._pair(100, 100)
        run = skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                             label1="expression", label2="a trait",
                             sdY2=1.0, n1=500)
        assert run["result"].sdy_estimated["trait1"] is True
        assert any("sdY was estimated" in c for c in run["caveats"])

    def test_a_quantitative_trait_with_no_sdy_and_no_frequency_says_what_is_missing(self):
        import dataclasses
        left, right = self._pair(100, 100)
        left = [dataclasses.replace(r, eaf=None) for r in left]
        with pytest.raises(ColocError, match="allele frequency"):
            skill.run_pair(left, right, trait1_type="quant", trait2_type="quant",
                           label1="expression", label2="a trait", sdY2=1.0, n1=500)


_UNEQUAL = Path(__file__).parent / "fixtures" / "unequal_sets_sdy"
_UNEQUAL_R = json.loads((_UNEQUAL / "r_reference.json").read_text())


class TestSdyFromTheWholeFile:
    """An unsupplied sdY is estimated from each whole file, before the two traits
    are paired, as R coloc does; the numbers come from a real R run
    (capture_r_reference_unequal_sets.R), not from a fixture that supplies sdY."""

    def test_sdy_and_posteriors_match_r_on_unequal_variant_sets(self, tmp_path):
        run = skill.run_from_config(_UNEQUAL / "config.yaml", tmp_path, "test")
        result = run["result"]
        assert result.n_snps == _UNEQUAL_R["nsnps"]
        assert result.sdy_estimated == {"trait1": True, "trait2": True}
        for side in ("trait1", "trait2"):
            assert result.sdy_used[side] == pytest.approx(_UNEQUAL_R["sdY"][side], rel=1e-9)
        for h, v in _UNEQUAL_R["pp"].items():
            assert result.pp[h] == pytest.approx(v, rel=1e-6, abs=1e-12), h

    def test_the_review_three_variant_example_matches_r(self, tmp_path):
        """Trait 1 has three variants and no sdY, trait 2 two of them and sdY 1.
        Estimating over the two shared rows gave sdY 0.409878 and PP.H4 0.517234."""
        t1 = _write_tsv(tmp_path / "t1.tsv", [
            _row(f"s{p}", p, "A", "G", b, s, eaf=0.3, n=1000)
            for p, b, s in ((1, 0.056, 0.02), (2, 0, 0.02), (3, 0, 0.005))])
        t2 = _write_tsv(tmp_path / "t2.tsv", [
            _row(f"s{p}", p, "A", "G", b, 0.025) for p, b in ((1, 0.18), (2, 0))])
        run = skill.run_pair(skill.load_regional_sumstats(t1), skill.load_regional_sumstats(t2),
                             trait1_type="quant", trait2_type="quant",
                             label1="trait 1", label2="trait 2", sdY2=1.0)
        ref = _UNEQUAL_R["review_example"]
        assert run["result"].sdy_used["trait1"] == pytest.approx(ref["sdY_trait1"], rel=1e-9)
        assert run["result"].pp["PP.H4"] == pytest.approx(ref["PP.H4"], rel=1e-6)

    @pytest.mark.parametrize("eaf", ["NA", "0", "1", "1.2"])
    def test_a_bad_frequency_anywhere_in_the_file_refuses_the_estimate(self, tmp_path, eaf):
        """R refuses the whole dataset ('MAF contains missing values', 'MAF should be
        a numeric, strictly >0 & <1'), even on a row the other trait does not share."""
        t1 = _write_tsv(tmp_path / "t1.tsv", [
            _row("s1", 1, "A", "G", 0.056, 0.02, n=1000),
            _row("s2", 2, "A", "G", 0, 0.02, n=1000),
            _row("s3", 3, "A", "G", 0, 0.005, eaf=eaf, n=1000)])
        t2 = _write_tsv(tmp_path / "t2.tsv", [
            _row(f"s{p}", p, "A", "G", b, 0.025) for p, b in ((1, 0.18), (2, 0))])
        with pytest.raises(ColocError, match="allele frequency strictly between 0 and 1"):
            skill.run_pair(skill.load_regional_sumstats(t1), skill.load_regional_sumstats(t2),
                           trait1_type="quant", trait2_type="quant",
                           label1="trait 1", label2="trait 2", sdY2=1.0)


# ---------------------------------------------------------------------------
# The demos
# ---------------------------------------------------------------------------

class TestDemos:

    def test_both_demos_are_listed(self):
        assert set(skill.available_demos()) == {
            "sort1_eqtl_x_ldl_gwas", "distinct_signals_negative"}

    def test_the_shared_demo_colocalises_robustly(self, tmp_path):
        assert skill.main(["--demo", "--output", str(tmp_path)]) == 0
        payload = json.loads((tmp_path / "result.json").read_text())
        assert payload["posteriors"]["PP.H4"] > 0.9
        assert payload["sensitivity"]["robust"] is True
        assert payload["n_shared_variants"] == 200
        assert payload["excluded_variants"]["total"] == 0

    def test_the_distinct_demo_does_not_colocalise(self, tmp_path):
        assert skill.main(["--demo", "distinct_signals_negative",
                           "--output", str(tmp_path)]) == 0
        payload = json.loads((tmp_path / "result.json").read_text())
        assert payload["posteriors"]["PP.H3"] > 0.9
        assert payload["sensitivity"]["shared_signal_at_default_p12"] is False

    def test_an_unknown_demo_name_exits_non_zero(self, tmp_path):
        assert skill.main(["--demo", "nope", "--output", str(tmp_path)]) == 2

    def test_list_demos_prints_them(self, capsys):
        assert skill.main(["--list-demos"]) == 0
        printed = capsys.readouterr().out
        assert "sort1_eqtl_x_ldl_gwas" in printed
        assert "distinct_signals_negative" in printed

    def test_the_demo_data_is_reproducible(self, tmp_path):
        """Regenerating the committed tables must reproduce them byte for byte.

        This is what makes the committed demo data auditable rather than
        something that has to be taken on trust.
        """
        import importlib.util
        maker = SKILL_DIR / "examples" / "make_demo_data.py"
        spec = importlib.util.spec_from_file_location("coloc_abf_make_demo_data", maker)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for regenerated in module.write_demo_data(tmp_path):
            committed = SKILL_DIR / "examples" / "sumstats" / regenerated.name
            assert regenerated.read_bytes() == committed.read_bytes(), (
                f"{regenerated.name} differs from the committed copy; re-run "
                "examples/make_demo_data.py and commit the result"
            )


# ---------------------------------------------------------------------------
# The CLI
# ---------------------------------------------------------------------------

class TestCli:

    def test_the_script_runs_as_a_subprocess(self, tmp_path):
        done = subprocess.run(
            [sys.executable, str(SCRIPT), "--demo", "--output", str(tmp_path)],
            capture_output=True, text=True,
        )
        assert done.returncode == 0, done.stderr
        assert "PP.H4=" in done.stdout

    def test_a_config_with_no_trait_block_exits_two(self, tmp_path):
        config = tmp_path / "bad.yaml"
        config.write_text("trait1: {sumstats: a.tsv, trait_type: quant}\n", encoding="utf-8")
        assert skill.main(["--input", str(config), "--output", str(tmp_path / "out")]) == 2

    def test_a_config_with_a_bad_trait_type_exits_two(self, tmp_path):
        config = tmp_path / "bad.yaml"
        config.write_text(
            "trait1: {sumstats: a.tsv, trait_type: continuous}\n"
            "trait2: {sumstats: b.tsv, trait_type: quant}\n", encoding="utf-8")
        assert skill.main(["--input", str(config), "--output", str(tmp_path / "out")]) == 2

    def test_a_json_config_is_accepted(self, tmp_path):
        demo_data = SKILL_DIR / "examples" / "sumstats"
        config = tmp_path / "config.json"
        config.write_text(json.dumps({
            "trait1": {"sumstats": str(demo_data / "synthetic_eqtl_shared.tsv"),
                       "trait_type": "quant", "sdY": 1.0, "label": "expression"},
            "trait2": {"sumstats": str(demo_data / "synthetic_gwas_shared.tsv"),
                       "trait_type": "quant", "sdY": 1.0, "label": "a trait"},
        }), encoding="utf-8")
        out = tmp_path / "out"
        assert skill.main(["--input", str(config), "--output", str(out)]) == 0
        assert json.loads((out / "result.json").read_text())["posteriors"]["PP.H4"] > 0.9

    def test_the_rule_can_be_set_from_the_config(self, tmp_path):
        demo_data = SKILL_DIR / "examples" / "sumstats"
        config = tmp_path / "config.json"
        config.write_text(json.dumps({
            "trait1": {"sumstats": str(demo_data / "synthetic_eqtl_shared.tsv"),
                       "trait_type": "quant", "sdY": 1.0},
            "trait2": {"sumstats": str(demo_data / "synthetic_gwas_shared.tsv"),
                       "trait_type": "quant", "sdY": 1.0},
            "rule_h4_min": 0.999,
        }), encoding="utf-8")
        out = tmp_path / "out"
        assert skill.main(["--input", str(config), "--output", str(out)]) == 0
        payload = json.loads((out / "result.json").read_text())
        assert payload["sensitivity"]["rule"] == "PP.H4 >= 0.999"

    @pytest.mark.parametrize("position", ["100.9", "inf"])
    def test_a_malformed_position_stops_the_run_rather_than_pairing(self, tmp_path,
                                                                    position, capsys):
        """100.9 used to be paired with the other file's variant at 100."""
        _write_tsv(tmp_path / "t1.tsv", [_row("rs1", position, "A", "G", 0.18, 0.025),
                                         _row("rs2", 200, "C", "T", 0.0, 0.025)])
        _write_tsv(tmp_path / "t2.tsv", [_row("rs1", 100, "A", "G", 0.18, 0.025),
                                         _row("rs2", 200, "C", "T", 0.0, 0.025)])
        config = tmp_path / "c.json"
        config.write_text(json.dumps({
            "trait1": {"sumstats": "t1.tsv", "trait_type": "quant", "sdY": 1.0},
            "trait2": {"sumstats": "t2.tsv", "trait_type": "quant", "sdY": 1.0},
        }), encoding="utf-8")
        assert skill.main(["--input", str(config), "--output", str(tmp_path / "o")]) == 2
        assert "bad position" in capsys.readouterr().err
        assert not (tmp_path / "o" / "result.json").exists()

    @pytest.mark.parametrize("replay_from", ["data", "elsewhere", "checkout"])
    def test_the_replay_command_reproduces_a_run_started_outside_the_checkout(
            self, tmp_path, replay_from):
        """Run the script by absolute path from a data directory with relative
        paths, then run the written commands.sh from the data directory, from an
        unrelated directory and from the checkout. The replay used to name the
        script relative to the checkout and the inputs relative to the data
        directory, so no directory satisfied both."""
        import os
        import shutil
        data = tmp_path / "data"
        data.mkdir()
        demo = SKILL_DIR / "examples"
        shutil.copytree(demo / "sumstats", data / "sumstats")
        shutil.copy(demo / "sort1_eqtl_x_ldl_gwas.yaml", data / "config.yaml")
        # This interpreter under both names a replay may call, so a failure is
        # about paths, not about which interpreter is installed.
        bin_dir = tmp_path / "bin"
        bin_dir.mkdir()
        for name in ("python", "python3"):
            shim = bin_dir / name
            shim.write_text(f'#!/bin/sh\nexec "{sys.executable}" "$@"\n', encoding="utf-8")
            shim.chmod(0o755)
        env = {**os.environ, "PYTHON": sys.executable,
               "PATH": f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}",
               # commands.sh does not record the checkout path; outside one it reads this.
               "CLAWBIO_ROOT": str(SKILL_DIR.parents[1])}
        first = subprocess.run(
            [sys.executable, str(SCRIPT), "--input", "config.yaml", "--output", "out"],
            cwd=data, capture_output=True, text=True, env=env)
        assert first.returncode == 0, first.stderr
        original = tmp_path / "original"
        shutil.copytree(data / "out", original)
        # Replay from a moved copy holding only its reproducibility bundle, so every
        # output found afterwards was written by the replay.
        moved = tmp_path / "moved"
        shutil.copytree(data / "out" / "reproducibility", moved / "reproducibility")
        shutil.rmtree(data / "out")

        cwd = {"data": data, "elsewhere": tmp_path / "elsewhere",
               "checkout": SKILL_DIR.parents[1]}[replay_from]
        cwd.mkdir(exist_ok=True)
        replay = subprocess.run(["bash", str(moved / "reproducibility" / "commands.sh")],
                                cwd=cwd, capture_output=True, text=True, env=env)
        assert replay.returncode == 0, replay.stderr
        # commands.sh writes into the output directory it sits in.
        for table in ("posteriors.tsv", "sensitivity_p12.tsv", "excluded_variants.tsv"):
            assert (moved / "tables" / table).read_bytes() == \
                (original / "tables" / table).read_bytes(), table
        replayed, first_result = (json.loads((d / "result.json").read_text())
                                  for d in (moved, original))
        replayed.pop("generated_utc")
        first_result.pop("generated_utc")
        assert replayed == first_result
        assert not (data / "out").exists()

    def test_neither_input_nor_demo_is_an_argument_error(self):
        with pytest.raises(SystemExit):
            skill.main(["--output", "/tmp/whatever"])


# ---------------------------------------------------------------------------
# The output contract
# ---------------------------------------------------------------------------

def _parse_output_contract(skill_md: Path) -> list[str]:
    """Extract the files promised in the SKILL.md '## Output Structure' tree.

    Returns output-relative paths. Directory lines, and any entry whose inline
    comment contains 'optional', are skipped.
    """
    if not skill_md.exists():
        return []
    match = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```",
                      skill_md.read_text(), re.S)
    if not match:
        return []
    files: list[str] = []
    parents: dict[int, str] = {}
    for raw in match.group(1).splitlines():
        if not raw.strip():
            continue
        parts = re.split(r"\s+#", raw, maxsplit=1)
        entry, comment = parts[0], (parts[1] if len(parts) > 1 else "")
        prefix, name = re.match(r"^([\s│├└─]*)(.*)$", entry).groups()
        name = name.strip()
        if not name:
            continue
        depth = len(prefix) // 4
        if depth == 0:
            continue
        if name.endswith("/"):
            parents[depth] = name.rstrip("/")
            for deeper in [k for k in parents if k > depth]:
                del parents[deeper]
            continue
        if "optional" in comment.lower():
            continue
        rel = "/".join(parents[d] for d in sorted(parents) if d < depth)
        files.append(f"{rel}/{name}" if rel else name)
    return files


class TestOutputContract:
    """Every artifact promised in SKILL.md must actually be written."""

    def test_documented_outputs_are_produced(self, tmp_path):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md has no parseable '## Output Structure' section"
        assert skill.main(["--demo", "--output", str(tmp_path)]) == 0
        missing = [p for p in promised if not (tmp_path / p).exists()]
        assert not missing, (
            "SKILL.md promises outputs the skill did not write: " + ", ".join(missing)
        )

    def test_the_report_holds_no_absolute_output_path(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        assert str(tmp_path) not in (tmp_path / "report.md").read_text()

    def test_the_report_carries_the_disclaimer(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        assert skill.DISCLAIMER in (tmp_path / "report.md").read_text()

    def test_two_runs_give_the_same_result_apart_from_the_timestamp(self, tmp_path):
        a, b = tmp_path / "a", tmp_path / "b"
        skill.main(["--demo", "--output", str(a)])
        skill.main(["--demo", "--output", str(b)])
        first = json.loads((a / "result.json").read_text())
        second = json.loads((b / "result.json").read_text())
        first.pop("generated_utc")
        second.pop("generated_utc")
        assert first == second

    def test_the_checksums_match_the_files_they_name(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        lines = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()
        assert lines
        for line in lines:
            digest, label = line.split("  ", 1)
            target = tmp_path / label
            assert target.exists(), f"checksums name a file that is not there: {label}"
            assert hashlib.sha256(target.read_bytes()).hexdigest() == digest

    def test_the_tables_are_readable_and_complete(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        with (tmp_path / "tables" / "posteriors.tsv").open(newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert [r["hypothesis"] for r in rows] == [
            "PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"]
        with (tmp_path / "tables" / "sensitivity_p12.tsv").open(newline="") as fh:
            sweep = list(csv.DictReader(fh, delimiter="\t"))
        assert len(sweep) >= 9
        assert all(r["rule_passes"] in ("yes", "no") for r in sweep)

    def test_the_excluded_table_has_a_header_even_when_nothing_was_excluded(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        text = (tmp_path / "tables" / "excluded_variants.tsv").read_text()
        assert text.splitlines()[0].split("\t") == [
            "side", "trait", "variant_id", "chromosome", "position", "ref", "alt", "reason"]

    def test_every_excluded_row_reaches_the_table(self, tmp_path):
        """A dropped variant is a row with a reason, not a number in a log."""
        data = tmp_path / "inputs"
        data.mkdir()
        left = _write_tsv(data / "left.tsv", [
            _row("rs1", 100, "A", "G", 0.1, 0.02),
            _row("rs_left_only", 300, "A", "G", 0.1, 0.02),
            _row("rs_bad", 400, "A", "G", "NA", 0.02),
        ])
        right = _write_tsv(data / "right.tsv", [
            _row("rs1", 100, "A", "G", 0.1, 0.02),
            _row("rs_right_only", 500, "A", "G", 0.1, 0.02),
        ])
        config = tmp_path / "config.json"
        config.write_text(json.dumps({
            "trait1": {"sumstats": left.name, "trait_type": "quant", "sdY": 1.0},
            "trait2": {"sumstats": right.name, "trait_type": "quant", "sdY": 1.0},
        }), encoding="utf-8")
        (data / "config.json").write_text(config.read_text(), encoding="utf-8")
        out = tmp_path / "out"
        assert skill.main(["--input", str(data / "config.json"), "--output", str(out)]) == 0
        with (out / "tables" / "excluded_variants.tsv").open(newline="") as fh:
            excluded = list(csv.DictReader(fh, delimiter="\t"))
        assert len(excluded) == 3
        assert {r["reason"] for r in excluded} == {
            skill.EXCLUDED_NOT_SHARED, skill.EXCLUDED_MISSING_STATS}
        payload = json.loads((out / "result.json").read_text())
        assert payload["excluded_variants"]["total"] == 3
        assert sum(payload["excluded_variants"]["by_reason"].values()) == 3


# ---------------------------------------------------------------------------
# Large regions: each file's own count reaches the prior adjustment
# ---------------------------------------------------------------------------

_LARGE = json.loads(
    (Path(__file__).parent / "fixtures" / "coloc_abf_large_region_r_reference.json").read_text())


def _closed_form_rows(trait: str, n: int, start: int) -> list[str]:
    """The closed-form signal of capture_r_reference_large_region.R as file rows."""
    import numpy as np
    g = _LARGE["generator"][trait]
    i = np.arange(start, start + n)
    z = 0.9 * np.sin(g["a"] * i + g["ph"]) + 0.6 * np.cos(g["b"] * i)
    for pos, zl in g["leads"]:
        z[i == pos] = zl
    return [_row(f"1_{1000000 + k}_A_G", 1000000 + k, "A", "G", repr(0.01 * zk), 0.01)
            for k, zk in zip(i.tolist(), z.tolist())]


def _run_large(tmp_path: Path, name: str, rows1=None, rows2=None) -> dict:
    cf = _LARGE["configs"][name]
    _write_tsv(tmp_path / "t1.tsv", rows1 or _closed_form_rows("trait1", cf["n1"], cf["start1"]))
    _write_tsv(tmp_path / "t2.tsv", rows2 or _closed_form_rows("trait2", cf["n2"], cf["start2"]))
    config = tmp_path / "run.json"
    config.write_text(json.dumps({
        "trait1": {"sumstats": "t1.tsv", "trait_type": "quant", "sdY": 1.0},
        "trait2": {"sumstats": "t2.tsv", "trait_type": "quant", "sdY": 1.0},
        "priors": {"p1": 1e-4, "p2": 1e-4, "p12": cf["p12"]},
    }), encoding="utf-8")
    return skill.run_from_config(config, tmp_path / "out", "test")


class TestLargeRegion:

    def test_unequal_files_are_each_counted_whole_and_match_r(self, tmp_path):
        """Config B from files: 10,500 rows against 9,999, so 9,999 shared. The runner
        pairs the files before building the datasets; R lowers p1 because the first
        file is 10,500 rows, which counting the shared rows would miss."""
        run = _run_large(tmp_path, "B")
        ref = _LARGE["r_reference"]["B"]
        for k in ("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"):
            assert run["result"].pp[k] == pytest.approx(ref[k], rel=1e-9), k
        assert run["result"].priors_adjusted == ("p1",)
        assert run["sensitivity"].h4_at_default == pytest.approx(ref["PP.H4"], rel=1e-9)
        payload = json.loads((tmp_path / "out" / "result.json").read_text())
        assert payload["traits"]["trait1"]["variants_counted"] == 10_500
        assert payload["traits"]["trait2"]["variants_counted"] == 9_999
        assert payload["priors"] == {"p1": 1e-4, "p2": 1e-4, "p12": 1e-5}
        assert payload["priors_effective"]["p1"] == pytest.approx(ref["p1"], rel=1e-12)
        assert payload["priors_adjusted"] == ["p1"]

    def test_the_report_and_headline_say_which_priors_were_used(self, tmp_path):
        run = _run_large(tmp_path, "A")
        md = (tmp_path / "out" / "report.md").read_text()
        assert ("These posteriors use priors lowered for a large region, as R coloc "
                "does: p1 = 8.33e-05 (requested 0.0001), p2 = 8.33e-05 "
                "(requested 0.0001)") in md
        assert "1 of 9 p12 grid points (0.0001) is above coloc's cap of 8.33e-05" in md
        assert "priors lowered for a large region: p1, p2" in skill.headline(run)
        with (tmp_path / "out" / "tables" / "sensitivity_p12.tsv").open(newline="") as fh:
            top = list(csv.DictReader(fh, delimiter="\t"))[-1]
        assert (top["p12"], top["p12_used"]) == ("0.0001", "8.33264e-05")

    def test_a_small_region_report_says_nothing_about_lowered_priors(self, tmp_path):
        skill.main(["--demo", "--output", str(tmp_path)])
        md = (tmp_path / "report.md").read_text()
        assert "lowered" not in md and "cap of" not in md


class TestFileCount:
    """What each file contributes to the prior adjustment: R counts the rows it is
    handed and merges none, so every row with a beta and an se counts, whatever
    their values, and only an exact copy (same id, position and alleles) collapses."""

    def test_the_count_follows_the_rows_not_the_identifier(self):
        def row(vid, pos, ref, alt, beta=0.1, se=0.02, chrom="1"):
            return skill.SumstatRow(vid, chrom, pos, ref, alt, beta, se, None, None, None)
        rows = [row("1_10_A_G", 10, "A", "G"),
                row("1_10_A_G", 10, "A", "G"),                # exact copy: once
                row("1_10_A_G", 10, "a", "g", chrom="chr1"),  # same row, other spelling
                row("rs1", 0, "C", "A"), row("rs2", 0, "C", "A"),  # two ids, one position
                row(".", 12, "A", "G"), row(".", 13, "A", "G"),    # one placeholder, two positions
                row("1_14_C_A", 14, "C", "A", se=0.0),        # zero se: R counts it
                row("1_15_C_G", 15, "C", "G", beta=None),     # no beta: not counted
                row("1_16_C_G", 16, "C", "G", se=float("nan"))]  # no se: not counted
        assert skill.variants_in_file(rows) == 6

    def test_a_beta_written_minus_nan_is_read_as_missing(self, tmp_path):
        """PLINK and C printf write a missing value as '-nan', which parses to NaN."""
        path = _write_tsv(tmp_path / "a.tsv", [
            _row("rs1", 100, "A", "G", "-nan", 0.02),
            _row("rs2", 200, "C", "T", 0.1, "nan"),
        ])
        rows = skill.load_regional_sumstats(path)
        assert rows[0].beta is None and rows[1].se is None
        paired = skill.pair_region(rows, rows)
        assert {e["reason"] for e in paired.excluded} == {skill.EXCLUDED_MISSING_STATS}


# ---------------------------------------------------------------------------
# The demo's outputs
# ---------------------------------------------------------------------------

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    """Rounded to six significant digits: the last digits can differ by platform."""
    assert demo_runner.demo_outputs("coloc-abf-region-run", tmp_path, float_digits=6) == snapshot({'report.md': """\
# Colocalisation: SORT1 expression (synthetic eQTL) vs LDL cholesterol (synthetic GWAS)

**Generated**: <TIMESTAMP>
**Method**: coloc.abf, one causal variant per trait (Giambartolomei 2014; Wakefield 2009)
**Shared variants**: 200 (200 read for SORT1 expression (synthetic eQTL), 200 for LDL cholesterol (synthetic GWAS))

## Posteriors

| Hypothesis | Posterior |
|---|---|
| H0: neither trait is associated in this region | 0.0000 |
| H1: only SORT1 expression (synthetic eQTL) is associated | 0.0000 |
| H2: only LDL cholesterol (synthetic GWAS) is associated | 0.0000 |
| H3: both are associated, at different causal variants | 0.0097 |
| H4: both are associated, at one shared causal variant | 0.9903 |

- Candidate shared variant: `1_109300000_A_C` (holds 1.000 of the shared-variant evidence)
- 95% of that evidence sits on 1 variant(s)

## Prior sensitivity

A single PP.H4 depends on `p12`, the prior that one variant is causal for both traits, so the posteriors are recomputed across a range of it (Wallace 2020).

- Rule swept: PP.H4 >= 0.5, over p12 from 1e-06 to 1e-04
- Verdict: **robust (the H4 call holds across p12 1e-06 to 1e-04)**
- The rule holds for p12 between 1e-06 and 1e-04
- See `figures/sensitivity_p12.png` and `tables/sensitivity_p12.tsv`

## Priors used

- Requested: p1 = 0.0001, p2 = 0.0001, p12 = 1e-05
- Prior effect SD: 0.15 for SORT1 expression (synthetic eQTL), 0.15 for LDL cholesterol (synthetic GWAS)
- sdY for SORT1 expression (synthetic eQTL): 1 (supplied)
- sdY for LDL cholesterol (synthetic GWAS): 1 (supplied)

## What this does not say

- 95% of the shared-variant evidence sits on 1 variant(s), so the posteriors hinge on that row's effect and standard error. One mis-imputed or mis-aligned row at the peak would move the answer.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "coloc-abf-region-run",
  "skill_version": "0.1.1",
  "generated_utc": "<TIMESTAMP>",
  "method": "coloc.abf: single causal variant per trait, Wakefield approximate Bayes factors combined as in Giambartolomei 2014",
  "traits": {
    "trait1": {
      "label": "SORT1 expression (synthetic eQTL)",
      "trait_type": "quant",
      "variants_read": 200,
      "variants_counted": 200,
      "sdY": 1.0,
      "sdY_estimated": false
    },
    "trait2": {
      "label": "LDL cholesterol (synthetic GWAS)",
      "trait_type": "quant",
      "variants_read": 200,
      "variants_counted": 200,
      "sdY": 1.0,
      "sdY_estimated": false
    }
  },
  "priors": {
    "p1": 0.0001,
    "p2": 0.0001,
    "p12": 1e-05
  },
  "priors_effective": {
    "p1": 0.0001,
    "p2": 0.0001,
    "p12": 1e-05
  },
  "priors_adjusted": [],
  "prior_sd": {
    "trait1": 0.15,
    "trait2": 0.15
  },
  "posteriors": {
    "PP.H0": 1.23327e-33,
    "PP.H1": 6.52889e-17,
    "PP.H2": 2.01008e-19,
    "PP.H3": 0.00965095,
    "PP.H4": 0.990349
  },
  "n_shared_variants": 200,
  "n_colocalising_variants": 1,
  "lead_variant": "1_109300000_A_C",
  "lead_variant_key": "1_109300000_A_C",
  "lead_variant_h4_share": 1,
  "sensitivity": {
    "rule": "PP.H4 >= 0.5",
    "verdict": "robust (the H4 call holds across p12 1e-06 to 1e-04)",
    "shared_signal_at_default_p12": true,
    "prior_driven": false,
    "robust": true,
    "passing_p12_range": [
      1e-06,
      0.0001
    ],
    "p12_cap": null,
    "p12_cap_note": null,
    "points": [
      {
        "p12": 1e-06,
        "p12_used": 1e-06,
        "PP.H3": 0.0887967,
        "PP.H4": 0.911203,
        "rule_passes": true
      },
      {
        "p12": 1.77828e-06,
        "p12_used": 1.77828e-06,
        "PP.H3": 0.0519531,
        "PP.H4": 0.948047,
        "rule_passes": true
      },
      {
        "p12": 3.16228e-06,
        "p12_used": 3.16228e-06,
        "PP.H3": 0.0298951,
        "PP.H4": 0.970105,
        "rule_passes": true
      },
      {
        "p12": 5.62341e-06,
        "p12_used": 5.62341e-06,
        "PP.H3": 0.0170341,
        "PP.H4": 0.982966,
        "rule_passes": true
      },
      {
        "p12": 1e-05,
        "p12_used": 1e-05,
        "PP.H3": 0.00965095,
        "PP.H4": 0.990349,
        "rule_passes": true
      },
      {
        "p12": 1.77828e-05,
        "p12_used": 1.77828e-05,
        "PP.H3": 0.00545015,
        "PP.H4": 0.99455,
        "rule_passes": true
      },
      {
        "p12": 3.16228e-05,
        "p12_used": 3.16228e-05,
        "PP.H3": 0.00307217,
        "PP.H4": 0.996928,
        "rule_passes": true
      },
      {
        "p12": 5.62341e-05,
        "p12_used": 5.62341e-05,
        "PP.H3": 0.00172993,
        "PP.H4": 0.99827,
        "rule_passes": true
      },
      {
        "p12": 0.0001,
        "p12_used": 0.0001,
        "PP.H3": 0.000973551,
        "PP.H4": 0.999026,
        "rule_passes": true
      }
    ]
  },
  "excluded_variants": {
    "total": 0,
    "by_reason": {}
  },
  "caveats": [
    "95% of the shared-variant evidence sits on 1 variant(s), so the posteriors hinge on that row's effect and standard error. One mis-imputed or mis-aligned row at the peak would move the answer."
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}
""", 'tables/excluded_variants.tsv': 'side\ttrait\tvariant_id\tchromosome\tposition\tref\talt\treason\n', 'tables/posteriors.tsv': """\
hypothesis	posterior	meaning
PP.H0	1.23327e-33	H0: neither trait is associated in this region
PP.H1	6.52889e-17	H1: only SORT1 expression (synthetic eQTL) is associated
PP.H2	2.01008e-19	H2: only LDL cholesterol (synthetic GWAS) is associated
PP.H3	0.00965095	H3: both are associated, at different causal variants
PP.H4	0.990349	H4: both are associated, at one shared causal variant
""", 'tables/sensitivity_p12.tsv': """\
p12	p12_used	PP.H3	PP.H4	rule_passes
1e-06	1e-06	0.0887967	0.911203	yes
1.77828e-06	1.77828e-06	0.0519531	0.948047	yes
3.16228e-06	3.16228e-06	0.0298951	0.970105	yes
5.62341e-06	5.62341e-06	0.0170341	0.982966	yes
1e-05	1e-05	0.00965095	0.990349	yes
1.77828e-05	1.77828e-05	0.00545015	0.99455	yes
3.16228e-05	3.16228e-05	0.00307217	0.996928	yes
5.62341e-05	5.62341e-05	0.00172993	0.99827	yes
0.0001	0.0001	0.000973551	0.999026	yes
"""})
