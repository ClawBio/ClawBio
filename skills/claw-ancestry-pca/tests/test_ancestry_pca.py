"""Tests for the claw-ancestry-pca skill."""

from __future__ import annotations

import json
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from inline_snapshot import snapshot
from clawbio.common import demo_runner

_PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent.parent
_SKILL_DIR = Path(__file__).resolve().parent.parent

# Add both project root (for clawbio.common) and skill dir (for ancestry_pca)
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))
sys.path.insert(0, str(_SKILL_DIR))

from ancestry_pca import (
    compute_pca,
    generate_report,
    load_population_map,
    run_analysis,
    run_summary,
)

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

DEMO_VCF = _PROJECT_ROOT / "examples" / "demo_populations.vcf"
DEMO_POP_MAP = _PROJECT_ROOT / "examples" / "demo_population_map.csv"


@pytest.fixture
def small_geno_matrix():
    """Deterministic 10-sample, 20-variant genotype matrix."""
    rng = np.random.RandomState(42)
    mat = rng.choice([0, 1, 2], size=(10, 20))
    return mat


@pytest.fixture
def geno_with_missing():
    """Genotype matrix with some missing values (-1)."""
    rng = np.random.RandomState(42)
    mat = rng.choice([0, 1, 2], size=(10, 20))
    # Sprinkle missing
    mat[0, 0] = -1
    mat[3, 5] = -1
    mat[7, 15] = -1
    return mat


@pytest.fixture
def pop_map_csv(tmp_path):
    """Create a temporary population map CSV."""
    csv_path = tmp_path / "pop_map.csv"
    csv_path.write_text(
        "sample_id,population\n"
        "S1,AFR\nS2,AFR\nS3,EUR\nS4,EUR\nS5,EAS\n"
    )
    return csv_path


@pytest.fixture
def pop_map_tsv(tmp_path):
    """Create a temporary population map TSV."""
    tsv_path = tmp_path / "pop_map.tsv"
    tsv_path.write_text(
        "sample_id\tpopulation\n"
        "S1\tAFR\nS2\tAFR\nS3\tEUR\nS4\tEUR\nS5\tEAS\n"
    )
    return tsv_path


# ---------------------------------------------------------------------------
# Population map parsing
# ---------------------------------------------------------------------------


class TestLoadPopulationMap:
    def test_csv_parsing(self, pop_map_csv):
        samples = ["S1", "S2", "S3", "S4", "S5"]
        result = load_population_map(pop_map_csv, samples)
        assert result["S1"] == "AFR"
        assert result["S3"] == "EUR"
        assert result["S5"] == "EAS"
        assert len(result) == 5

    def test_tsv_parsing(self, pop_map_tsv):
        samples = ["S1", "S2", "S3", "S4", "S5"]
        result = load_population_map(pop_map_tsv, samples)
        assert result["S1"] == "AFR"
        assert result["S5"] == "EAS"

    def test_infer_from_prefix(self):
        samples = ["AFR_001", "EUR_002", "EAS_003", "XYZ_004"]
        result = load_population_map(None, samples)
        assert result["AFR_001"] == "AFR"
        assert result["EUR_002"] == "EUR"
        assert result["EAS_003"] == "EAS"
        assert result["XYZ_004"] == "XYZ"

    def test_missing_file_infers(self):
        samples = ["POP_A", "POP_B"]
        result = load_population_map(Path("/nonexistent.csv"), samples)
        # Falls back to prefix inference
        assert result["POP_A"] == "POP"
        assert result["POP_B"] == "POP"

    def test_flexible_column_names(self, tmp_path):
        csv_path = tmp_path / "flex.csv"
        csv_path.write_text(
            "iid,ancestry\nSAM1,AFR\nSAM2,EUR\n"
        )
        result = load_population_map(csv_path, ["SAM1", "SAM2"])
        assert result["SAM1"] == "AFR"
        assert result["SAM2"] == "EUR"


# ---------------------------------------------------------------------------
# PCA computation
# ---------------------------------------------------------------------------


class TestComputePCA:
    def test_basic_shape(self, small_geno_matrix):
        coords, var = compute_pca(small_geno_matrix, n_components=5)
        assert coords.shape == (10, 5)
        assert len(var) == 5

    def test_deterministic(self, small_geno_matrix):
        c1, v1 = compute_pca(small_geno_matrix, n_components=3)
        c2, v2 = compute_pca(small_geno_matrix, n_components=3)
        np.testing.assert_array_almost_equal(np.abs(c1), np.abs(c2))
        np.testing.assert_array_almost_equal(v1, v2)

    def test_variance_sums_to_one_or_less(self, small_geno_matrix):
        _, var = compute_pca(small_geno_matrix, n_components=9)
        assert var.sum() <= 1.0 + 1e-6

    def test_variance_decreasing(self, small_geno_matrix):
        _, var = compute_pca(small_geno_matrix, n_components=5)
        for i in range(len(var) - 1):
            assert var[i] >= var[i + 1] - 1e-10

    def test_missing_data_handling(self, geno_with_missing):
        coords, var = compute_pca(geno_with_missing, n_components=3)
        assert coords.shape[0] == 10
        assert not np.isnan(coords).any()

    def test_component_clamping(self, small_geno_matrix):
        # Request more components than samples-1
        coords, var = compute_pca(small_geno_matrix, n_components=50)
        assert coords.shape[1] <= small_geno_matrix.shape[0] - 1

    def test_all_missing_column(self):
        mat = np.array([[0, -1], [1, -1], [2, -1]])
        coords, var = compute_pca(mat, n_components=1)
        assert coords.shape == (3, 1)
        assert not np.isnan(coords).any()

    def test_single_component(self, small_geno_matrix):
        coords, var = compute_pca(small_geno_matrix, n_components=1)
        assert coords.shape[1] == 1
        assert len(var) == 1


# ---------------------------------------------------------------------------
# Report generation
# ---------------------------------------------------------------------------


class TestReportGeneration:
    def test_report_has_header(self, tmp_path):
        var = np.array([0.5, 0.2, 0.1])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=50,
            n_variants=500,
            n_components=3,
            explained_var=var,
            pop_counts={"AFR": 20, "EUR": 30},
            output_dir=tmp_path,
            figures_generated=False,
        )
        assert "Ancestry Decomposition PCA" in report
        assert "claw-ancestry-pca" in report

    def test_report_has_disclaimer(self, tmp_path):
        var = np.array([0.5, 0.2])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=10,
            n_variants=100,
            n_components=2,
            explained_var=var,
            pop_counts={"AFR": 5, "EUR": 5},
            output_dir=tmp_path,
            figures_generated=False,
        )
        assert "not a medical device" in report

    def test_report_has_variance_table(self, tmp_path):
        var = np.array([0.4, 0.3, 0.1])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=10,
            n_variants=100,
            n_components=3,
            explained_var=var,
            pop_counts={"AFR": 5, "EUR": 5},
            output_dir=tmp_path,
            figures_generated=False,
        )
        assert "PC1" in report
        assert "Variance Explained" in report

    def test_report_has_population_table(self, tmp_path):
        var = np.array([0.5])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=10,
            n_variants=100,
            n_components=1,
            explained_var=var,
            pop_counts={"AFR": 5, "EAS": 3, "EUR": 2},
            output_dir=tmp_path,
            figures_generated=False,
        )
        assert "AFR" in report
        assert "EAS" in report
        assert "EUR" in report

    def test_report_figure_section_when_generated(self, tmp_path):
        var = np.array([0.5])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=10,
            n_variants=100,
            n_components=1,
            explained_var=var,
            pop_counts={"AFR": 5, "EUR": 5},
            output_dir=tmp_path,
            figures_generated=True,
        )
        assert "pca_composite.png" in report

    def test_report_references(self, tmp_path):
        var = np.array([0.5])
        report = generate_report(
            input_path=Path("test.vcf"),
            pop_map_path=None,
            n_samples=10,
            n_variants=100,
            n_components=1,
            explained_var=var,
            pop_counts={"EUR": 10},
            output_dir=tmp_path,
            figures_generated=False,
        )
        assert "Mallick" in report
        assert "ClawBio" in report


# ---------------------------------------------------------------------------
# CSV output
# ---------------------------------------------------------------------------


class TestCSVOutput:
    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_coordinates_csv_written(self, tmp_path):
        run_analysis(DEMO_VCF, DEMO_POP_MAP, tmp_path, n_components=3, no_figures=True)
        csv_path = tmp_path / "tables" / "pc_coordinates.csv"
        assert csv_path.exists()
        df = pd.read_csv(csv_path)
        assert "sample_id" in df.columns
        assert "population" in df.columns
        assert "PC1" in df.columns

    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_variance_csv_written(self, tmp_path):
        run_analysis(DEMO_VCF, DEMO_POP_MAP, tmp_path, n_components=3, no_figures=True)
        csv_path = tmp_path / "tables" / "variance_explained.csv"
        assert csv_path.exists()
        df = pd.read_csv(csv_path)
        assert "component" in df.columns
        assert "variance_explained" in df.columns
        assert "cumulative" in df.columns


# ---------------------------------------------------------------------------
# Demo mode (end-to-end)
# ---------------------------------------------------------------------------


class TestDemoMode:
    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_demo_full_report(self, tmp_path):
        result = run_analysis(
            DEMO_VCF, DEMO_POP_MAP, tmp_path,
            n_components=5, no_figures=True,
        )
        assert result["n_samples"] == 50
        assert result["n_variants"] > 0
        assert result["n_components"] <= 5
        assert len(result["explained_var"]) > 0
        assert (tmp_path / "report.md").exists()
        assert (tmp_path / "result.json").exists()

    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_demo_result_json(self, tmp_path):
        run_analysis(DEMO_VCF, DEMO_POP_MAP, tmp_path, n_components=3, no_figures=True)
        result_json = json.loads((tmp_path / "result.json").read_text())
        assert result_json["skill"] == "claw-ancestry-pca"
        assert "summary" in result_json
        assert "n_samples" in result_json["summary"]

    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_demo_summary_mode(self):
        text = run_summary(DEMO_VCF, DEMO_POP_MAP, n_components=3)
        assert "ANCESTRY DECOMPOSITION PCA" in text
        assert "PC1" in text
        assert "Samples: 50" in text

    @pytest.mark.skipif(
        not DEMO_VCF.exists(), reason="Demo VCF not available"
    )
    def test_demo_populations_detected(self, tmp_path):
        result = run_analysis(
            DEMO_VCF, DEMO_POP_MAP, tmp_path,
            n_components=3, no_figures=True,
        )
        pops = set(result["pop_counts"].keys())
        assert "AFR" in pops
        assert "EUR" in pops


# ---------------------------------------------------------------------------
# Reproducibility bundle
# ---------------------------------------------------------------------------


@pytest.mark.skipif(not DEMO_VCF.exists(), reason="Demo VCF not available")
def test_demo_writes_verifiable_repro_bundle(tmp_path):
    import hashlib
    import subprocess

    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, str(_SKILL_DIR / "ancestry_pca.py"),
         "--demo", "--output", str(out), "--no-figures"],
        check=True, cwd=_PROJECT_ROOT, capture_output=True,
    )
    repro = out / "reproducibility"
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / name).exists(), name

    cmd = (repro / "commands.sh").read_text()
    assert "python skills/claw-ancestry-pca/ancestry_pca.py" in cmd
    assert "--demo" in cmd
    assert str(_PROJECT_ROOT) not in cmd

    lines = (repro / "checksums.sha256").read_text().splitlines()
    labels = {line.split("  ", 1)[1] for line in lines}
    assert {"report.md", "result.json", "reproducibility/environment.yml",
            "tables/pc_coordinates.csv"} <= labels
    for line in lines:
        digest, label = line.split("  ", 1)
        assert hashlib.sha256((out / label).read_bytes()).hexdigest() == digest, label


# ── Demo output snapshot ──────────────────────────────────────────────────────
# Pins demo numbers to 9 significant digits, ignoring platform roundoff.
# Update these expectations only for intended numerical changes.

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    # BLAS/SVD roundoff moves coordinates by up to 3e-12 across platforms.
    # Pin 9 significant digits; retain the original numerical baseline.
    assert demo_runner.demo_outputs("claw-ancestry-pca", tmp_path, float_digits=9) == snapshot({'report.md': """\
# Ancestry Decomposition PCA

**Date**: <TIMESTAMP> UTC
**Skill**: claw-ancestry-pca
**Version**: \n\
**Samples**: 50
**Populations**: 5
**Variants analysed**: 500
**Components computed**: 10
**Input files**:
- `demo_populations.vcf`: `f847bb32a384508cd062bda6caac0979297dbef3fe14d7e645c2b21f1f9f7c68`
- `demo_population_map.csv`: `38e694611ada17aa7d4d48013b7e35e3eec294a80192dff5455514a665080152`

---
## Variance Explained

| Component | Variance | Cumulative |
|-----------|----------|------------|
| PC1 | 7.61% | 7.61% |
| PC2 | 4.87% | 12.48% |
| PC3 | 3.82% | 16.30% |
| PC4 | 3.70% | 20.00% |
| PC5 | 3.00% | 23.00% |
| PC6 | 2.97% | 25.97% |
| PC7 | 2.80% | 28.77% |
| PC8 | 2.78% | 31.56% |
| PC9 | 2.62% | 34.17% |
| PC10 | 2.59% | 36.76% |

## Population Composition

| Population | Count | Proportion |
|------------|-------|------------|
| AFR | 8 | 16.0% |
| AMR | 5 | 10.0% |
| EAS | 7 | 14.0% |
| EUR | 22 | 44.0% |
| SAS | 8 | 16.0% |

## PCA Plots

![PCA Composite](figures/pca_composite.png)

**Panel A** (PC1 vs PC2): Main axis of population structure.
**Panel B** (PC2 vs PC3): Finer population differentiation.
**Panel C** (PC1 vs PC3): Third axis of variation.
**Panel D** (Scree plot): Variance explained per component.

## Interpretation

- **PC1** typically captures the largest axis of global differentiation
- **PC2** separates major continental groups
- **PC3** often reveals finer substructure within continental groups
- Examine the scree plot to assess how many PCs carry meaningful signal

## Methods

- **Tool**: ClawBio Ancestry PCA v0.1.0
- **PCA**: scikit-learn PCA on mean-imputed genotype matrix (0/1/2 encoding)
- **Missing data**: Per-variant mean imputation
- **Input format**: VCF with biallelic SNPs

## References

- Mallick, S. et al. (2016). The Simons Genome Diversity Project. Nature, 538, 201-206.
- Corpas, M. (2026). ClawBio. https://github.com/ClawBio/ClawBio

## Reproducibility

```bash
python skills/claw-ancestry-pca/ancestry_pca.py \\
    --input demo_populations.vcf --pop-map demo_population_map.csv --output demo_output
```

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "claw-ancestry-pca",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:f847bb32a384508cd062bda6caac0979297dbef3fe14d7e645c2b21f1f9f7c68",
  "datasets": [],
  "summary": {
    "n_samples": 50,
    "n_variants": 500,
    "n_populations": 5,
    "n_components": 10,
    "pc1_variance": 7.61,
    "pc2_variance": 4.87
  },
  "data": {
    "population_counts": {
      "AFR": 8,
      "AMR": 5,
      "EAS": 7,
      "EUR": 22,
      "SAS": 8
    },
    "variance_explained": [
      0.076102,
      0.048713,
      0.038195,
      0.036982,
      0.030041,
      0.029709,
      0.027982,
      0.02784,
      0.026182,
      0.025866
    ]
  }
}\
""", 'tables/pc_coordinates.csv': """\
sample_id,population,PC1,PC2,PC3,PC4,PC5,PC6,PC7,PC8,PC9,PC10
AFR_001,AFR,6.5885841,-2.40325814,-2.20684748,3.18660984,2.04543377,3.86351288,1.70341231,1.55172241,4.6978535,2.12591585
AFR_002,AFR,5.50007458,-1.32390014,-1.71522826,2.74916665,4.40587649,0.207972731,-5.31048496,0.416204294,-2.2677663,-2.17486195
AFR_003,AFR,6.62248188,-2.21936514,1.08630133,4.28598857,1.69190064,-2.52055227,0.11362742,1.55304101,0.237236592,2.83732079
AFR_004,AFR,6.75290604,-1.8842529,1.85680625,3.52139364,-0.104040683,-2.44070607,-1.59201313,5.01088354,4.02765786,1.52657666
AFR_005,AFR,7.06436821,-2.7485964,-0.569695694,1.19003919,-0.737632316,1.34241764,3.03210104,-0.688602751,-3.45437933,-1.10861147
AFR_006,AFR,7.36129099,-1.18790657,1.24138144,3.27118392,-2.85377207,5.44134041,-1.17198545,-2.33851862,-3.37376715,-0.1542552
AFR_007,AFR,5.5094133,-2.03552836,1.32885693,3.13954123,-0.799862037,-2.95647623,5.67554348,-3.58051624,1.65213975,1.35515432
AFR_008,AFR,5.30418254,-2.17211679,1.45078953,3.79707373,-3.01521666,-2.62643604,-2.51117774,-2.45260746,-0.579952445,-4.47703435
AMR_001,AMR,1.99229994,2.46649061,6.06235066,-3.76818903,-1.56922835,1.6480844,-0.425103078,1.72305752,0.0682928187,4.21535025
AMR_002,AMR,2.02504814,0.689841563,6.25656356,-4.92842502,-1.09150429,-0.72268259,0.78494254,1.23525055,0.404624063,-1.54521203
AMR_003,AMR,2.01574483,0.801000602,5.2597379,-2.39210736,5.65212522,4.25641815,-1.73004927,-1.35798822,3.92684313,-1.29948908
AMR_004,AMR,0.419188001,1.27779059,6.15044794,-3.86332865,2.03136748,-0.965689695,-3.17840107,1.28547313,-0.899359674,1.3460227
AMR_005,AMR,2.08348246,0.643264681,4.54603771,-3.0465944,-3.97719788,1.40694309,2.39315208,-1.98088854,0.638899549,-1.76847506
EAS_001,EAS,-2.46506261,5.82504873,0.940938421,1.84157707,0.467255927,2.83010462,-3.21034623,0.782919397,-0.746482571,-0.6174407
EAS_002,EAS,-2.01284315,5.71653202,2.32368947,2.79820631,-0.447214692,3.38902958,3.14368538,-0.174409921,-1.43747717,-1.58463708
EAS_003,EAS,-2.3194838,6.24831478,0.611945069,2.2708824,0.567817027,-2.36723431,-0.010756611,-0.102060709,0.495567869,-1.66925973
EAS_004,EAS,-1.61521453,4.9479175,-0.503379054,1.77516465,1.21806498,-0.596366537,-0.512164418,0.628691905,-0.690474101,-1.61062241
EAS_005,EAS,-1.96194955,5.4576458,-1.53187563,3.64936496,-1.89941763,-0.00907161234,1.49035521,3.18104023,-0.516042619,1.04638825
EAS_006,EAS,-2.17844524,6.95853565,1.26394349,3.54737811,-0.0536101887,-1.3143214,0.892097244,-0.152890219,-1.74627896,-0.317533006
EAS_007,EAS,-3.20035223,6.05914814,-0.243691229,2.94896699,2.0983299,-3.0414522,2.52066327,-0.873414783,2.79855295,2.55540043
EUR_001,EUR,-3.00501979,-2.38517409,-2.00222406,0.345164199,2.87478015,2.34485356,0.431785153,-1.2470269,0.160599778,2.96625239
EUR_002,EUR,-2.9508429,-3.32265999,0.532408231,-0.566660248,-1.84278565,-0.211753953,1.07334076,-1.59346499,2.48580088,-1.46686602
EUR_003,EUR,-3.66255939,-3.36743068,0.985851792,0.847732987,-1.0969964,2.66636031,-0.944676388,-0.0401098828,-1.20566145,-2.92739565
EUR_004,EUR,-2.62064195,-0.883942309,1.51765823,0.572334275,0.260830186,1.38674239,-1.86721895,-4.97389428,0.23279753,0.823809758
EUR_005,EUR,-4.1716007,-2.46164501,-1.69334349,-1.11970565,1.48960444,-0.582946859,-3.11301,0.150502284,3.8722636,1.72256113
EUR_006,EUR,-2.50749129,-1.36406699,-0.608885073,0.744400404,-3.51975925,1.08357746,1.592046,2.51709491,0.696855578,0.536623257
EUR_007,EUR,-3.36261348,-1.70154913,1.05942114,-1.60719994,-2.27610942,-4.60825032,-0.801730099,1.77569952,1.96132986,-2.96781758
EUR_008,EUR,-4.13271493,-1.70210961,-1.02397948,2.24721157,-0.688358707,-0.00923995294,1.62572059,1.6765264,0.561012722,0.572311724
EUR_009,EUR,-2.29320622,-2.22527972,-1.91306809,-0.124789307,0.955972296,1.85374423,1.39496865,3.77063239,0.0603563097,-3.33874044
EUR_010,EUR,-2.26011188,-2.54380331,0.303200399,1.00369665,-1.55840324,-1.13066333,-2.46821514,-3.62993249,-1.49058334,3.91083055
EUR_011,EUR,-4.16769364,-1.69175021,-0.255523046,-0.801638734,1.26334284,1.78325846,0.31898403,-1.32974493,-3.19204395,0.223551048
EUR_012,EUR,-3.02743297,-0.0448966821,-0.531359236,0.337793418,-5.34600581,0.780509386,-4.64797646,0.796949652,2.81002303,1.72586177
EUR_013,EUR,-2.98759034,-2.97668131,-1.57524218,0.518968936,-1.65527915,-1.58347586,-0.536636653,-1.74118259,2.56346903,-1.19761928
EUR_014,EUR,-3.76863594,-4.00861601,0.526255388,-0.985259602,2.10704428,-0.928506345,4.18244389,4.33038315,-1.65596003,-1.18454345
EUR_015,EUR,-2.05046115,-0.469905691,-0.0190350253,0.569986032,2.01540543,0.520243913,-0.527835927,-1.48287145,-0.157110345,-2.72883115
EUR_016,EUR,-4.48867098,-1.03004123,-1.2833273,-0.649493682,-0.488327706,0.0877047174,0.185033253,-4.97841391,-0.501111832,3.62247931
EUR_017,EUR,-2.74622194,-3.17853622,1.91750948,-0.46571754,1.73484734,-2.45509506,1.93913847,-0.594166342,-2.36245749,-0.0772810161
EUR_018,EUR,-3.41814753,-1.12149388,-1.91934864,-0.105240205,-1.74679716,-0.259066568,-3.90712032,0.0942652345,-0.229870646,1.36907187
EUR_019,EUR,-2.56482468,-2.15646928,-2.14144986,-2.45047877,-0.956291094,4.90520545,3.5150268,1.16698733,-0.549888306,-0.217486531
EUR_020,EUR,-2.62378666,-2.86556668,-1.06788474,1.83463744,1.97654465,0.310470041,-2.94129134,4.35577405,-3.13943526,-0.428106209
EUR_021,EUR,-2.45664425,-1.99687604,2.12308668,-0.40748573,2.18439184,0.613107503,1.5553041,1.09105816,1.0025901,1.29228112
EUR_022,EUR,-3.21940154,-1.9058672,-0.00292460785,1.17743821,1.35805225,-4.22565677,1.43630378,-2.02591834,-1.93814248,-1.12446056
SAS_001,SAS,2.85781864,1.23513034,-4.70814018,-4.97207717,-0.880625002,0.00573121677,0.217559121,2.02461693,1.69741418,-3.0151847
SAS_002,SAS,3.50751028,0.112346098,0.196361774,-4.74725764,2.03917442,-4.56226247,-0.171750824,-0.720256948,-1.52213468,-1.60545312
SAS_003,SAS,2.69236983,2.10458789,-3.44996069,-3.42728342,1.62628963,-0.0657831291,0.0140732376,1.51025496,-5.20547708,3.65888831
SAS_004,SAS,2.01570648,2.71109949,-3.05021279,-1.95077905,-4.42872285,1.1318273,0.410073728,-0.064892632,1.32681259,-0.874365768
SAS_005,SAS,3.98263341,0.309241608,-1.62059773,-2.93050444,-3.16050649,-3.43265716,-0.638946706,1.22154005,-3.93924504,2.98349101
SAS_006,SAS,3.11943509,3.15707168,-5.07343051,-1.97527302,3.25757919,-0.455203472,-0.492791141,-3.84850703,1.6228138,-3.87419775
SAS_007,SAS,2.7448188,1.68260533,-3.29475882,-3.84775288,3.23214126,-0.0961958677,2.02285179,-1.62653472,1.8269892,2.59133389
SAS_008,SAS,4.08030771,2.97567263,-5.53612993,-3.0386599,-2.36050693,0.30858662,-0.952551429,-0.251754113,0.972305967,0.348304904
""", 'tables/variance_explained.csv': """\
component,variance_explained,cumulative
PC1,0.0761024102,0.0761024102
PC2,0.0487131496,0.12481556
PC3,0.0381948305,0.16301039
PC4,0.0369824225,0.199992813
PC5,0.0300408446,0.230033657
PC6,0.0297086746,0.259742332
PC7,0.0279815397,0.287723872
PC8,0.0278399017,0.315563773
PC9,0.0261821449,0.341745918
PC10,0.0258659555,0.367611874
"""})
