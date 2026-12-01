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
# Pins demo numbers to 10 significant digits, ignoring platform roundoff.
# Update these expectations only for intended numerical changes.

@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    # BLAS/SVD roundoff moves coordinates by up to 3e-12 across platforms.
    # Pin 10 significant digits; retain the original numerical baseline.
    assert demo_runner.demo_outputs("claw-ancestry-pca", tmp_path, float_digits=10) == snapshot({'report.md': """\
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
  "datasets": {},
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
AFR_001,AFR,6.588584104,-2.403258136,-2.206847479,3.186609838,2.045433766,3.86351288,1.703412307,1.551722407,4.697853496,2.125915854
AFR_002,AFR,5.500074577,-1.323900139,-1.715228256,2.74916665,4.40587649,0.207972731,-5.310484959,0.4162042937,-2.267766299,-2.174861948
AFR_003,AFR,6.622481882,-2.219365141,1.086301328,4.285988572,1.691900639,-2.520552275,0.1136274205,1.553041015,0.2372365922,2.837320791
AFR_004,AFR,6.752906044,-1.884252903,1.856806245,3.52139364,-0.1040406834,-2.440706075,-1.592013131,5.010883539,4.027657861,1.526576655
AFR_005,AFR,7.064368214,-2.748596396,-0.5696956941,1.190039187,-0.7376323162,1.342417639,3.03210104,-0.688602751,-3.454379333,-1.108611474
AFR_006,AFR,7.361290988,-1.18790657,1.241381442,3.271183924,-2.853772068,5.441340411,-1.171985451,-2.338518623,-3.373767147,-0.1542551996
AFR_007,AFR,5.509413303,-2.035528363,1.328856932,3.139541226,-0.7998620374,-2.956476228,5.675543484,-3.580516243,1.652139751,1.355154323
AFR_008,AFR,5.304182543,-2.172116795,1.450789529,3.797073731,-3.015216655,-2.626436036,-2.51117774,-2.452607455,-0.5799524448,-4.477034351
AMR_001,AMR,1.99229994,2.466490613,6.062350664,-3.768189033,-1.56922835,1.648084398,-0.4251030779,1.72305752,0.06829281867,4.21535025
AMR_002,AMR,2.02504814,0.6898415632,6.256563558,-4.928425017,-1.091504288,-0.7226825901,0.7849425396,1.235250548,0.4046240634,-1.545212028
AMR_003,AMR,2.015744827,0.8010006023,5.259737902,-2.392107356,5.652125215,4.256418147,-1.73004927,-1.357988215,3.926843133,-1.299489083
AMR_004,AMR,0.4191880015,1.27779059,6.150447939,-3.863328646,2.031367476,-0.9656896948,-3.178401065,1.285473132,-0.8993596737,1.346022699
AMR_005,AMR,2.083482458,0.6432646812,4.546037712,-3.046594396,-3.977197878,1.406943093,2.39315208,-1.980888539,0.6388995488,-1.768475055
EAS_001,EAS,-2.465062607,5.825048735,0.9409384212,1.841577067,0.4672559271,2.830104623,-3.210346226,0.7829193967,-0.7464825706,-0.6174407004
EAS_002,EAS,-2.012843149,5.716532023,2.323689469,2.798206308,-0.4472146918,3.38902958,3.143685377,-0.1744099215,-1.437477172,-1.584637083
EAS_003,EAS,-2.319483798,6.248314783,0.6119450686,2.270882404,0.5678170274,-2.367234312,-0.01075661096,-0.1020607087,0.4955678689,-1.669259735
EAS_004,EAS,-1.615214529,4.9479175,-0.5033790538,1.775164653,1.218064981,-0.5963665366,-0.5121644176,0.6286919052,-0.6904741007,-1.610622407
EAS_005,EAS,-1.961949555,5.457645798,-1.531875628,3.649364957,-1.899417634,-0.00907161234,1.490355209,3.18104023,-0.5160426188,1.04638825
EAS_006,EAS,-2.17844524,6.958535652,1.263943494,3.54737811,-0.05361018865,-1.314321403,0.8920972442,-0.1528902191,-1.746278961,-0.3175330056
EAS_007,EAS,-3.20035223,6.059148135,-0.2436912287,2.948966991,2.098329899,-3.041452197,2.520663268,-0.8734147834,2.798552952,2.555400435
EUR_001,EUR,-3.005019793,-2.385174092,-2.002224063,0.3451641992,2.874780151,2.344853558,0.4317851529,-1.247026896,0.1605997784,2.966252387
EUR_002,EUR,-2.950842896,-3.322659993,0.5324082307,-0.5666602475,-1.842785654,-0.2117539527,1.073340761,-1.593464993,2.48580088,-1.466866019
EUR_003,EUR,-3.662559393,-3.367430683,0.9858517924,0.8477329866,-1.096996395,2.666360308,-0.9446763881,-0.04010988279,-1.205661453,-2.927395652
EUR_004,EUR,-2.620641953,-0.883942309,1.517658233,0.5723342754,0.2608301861,1.38674239,-1.867218946,-4.973894276,0.2327975305,0.8238097581
EUR_005,EUR,-4.171600699,-2.461645015,-1.693343488,-1.119705655,1.489604444,-0.582946859,-3.113009998,0.1505022839,3.8722636,1.72256113
EUR_006,EUR,-2.507491285,-1.36406699,-0.6088850728,0.7444004037,-3.519759246,1.083577464,1.592045997,2.517094908,0.6968555784,0.536623257
EUR_007,EUR,-3.362613483,-1.701549132,1.059421143,-1.607199938,-2.276109416,-4.608250317,-0.8017300987,1.775699521,1.96132986,-2.967817585
EUR_008,EUR,-4.13271493,-1.702109606,-1.02397948,2.247211569,-0.6883587072,-0.009239952941,1.625720594,1.676526396,0.5610127217,0.5723117243
EUR_009,EUR,-2.293206222,-2.225279721,-1.913068087,-0.1247893072,0.9559722962,1.853744233,1.394968651,3.77063239,0.06035630974,-3.338740441
EUR_010,EUR,-2.260111878,-2.543803307,0.3032003992,1.003696648,-1.558403242,-1.130663327,-2.468215138,-3.62993249,-1.490583336,3.910830549
EUR_011,EUR,-4.167693641,-1.691750207,-0.2555230459,-0.8016387337,1.263342836,1.783258465,0.3189840305,-1.329744931,-3.19204395,0.2235510479
EUR_012,EUR,-3.027432973,-0.04489668211,-0.5313592363,0.3377934182,-5.346005808,0.7805093861,-4.647976463,0.7969496525,2.81002303,1.725861773
EUR_013,EUR,-2.987590335,-2.976681315,-1.575242181,0.5189689359,-1.655279152,-1.583475858,-0.5366366532,-1.741182589,2.563469032,-1.197619279
EUR_014,EUR,-3.768635938,-4.008616014,0.5262553884,-0.9852596016,2.107044285,-0.928506345,4.182443886,4.330383147,-1.65596003,-1.184543451
EUR_015,EUR,-2.050461147,-0.469905691,-0.01903502534,0.5699860315,2.015405427,0.5202439132,-0.5278359265,-1.48287145,-0.157110345,-2.728831146
EUR_016,EUR,-4.488670979,-1.03004123,-1.283327297,-0.6494936818,-0.4883277057,0.08770471741,0.1850332534,-4.978413911,-0.5011118319,3.622479307
EUR_017,EUR,-2.746221939,-3.178536221,1.917509484,-0.4657175399,1.734847341,-2.455095059,1.939138468,-0.5941663418,-2.362457486,-0.07728101605
EUR_018,EUR,-3.418147532,-1.121493882,-1.919348643,-0.105240205,-1.746797162,-0.2590665685,-3.907120319,0.09426523451,-0.2298706462,1.369071874
EUR_019,EUR,-2.564824675,-2.156469282,-2.141449856,-2.450478766,-0.9562910936,4.905205446,3.515026803,1.166987331,-0.5498883057,-0.2174865315
EUR_020,EUR,-2.623786657,-2.865566679,-1.067884745,1.834637442,1.976544655,0.310470041,-2.941291337,4.355774048,-3.139435256,-0.4281062086
EUR_021,EUR,-2.456644245,-1.99687604,2.123086676,-0.4074857305,2.184391845,0.6131075029,1.555304103,1.091058164,1.002590095,1.292281119
EUR_022,EUR,-3.219401541,-1.905867201,-0.002924607852,1.177438215,1.358052254,-4.22565677,1.436303777,-2.025918343,-1.938142478,-1.124460556
SAS_001,SAS,2.857818637,1.235130336,-4.708140184,-4.972077175,-0.8806250022,0.005731216771,0.2175591208,2.024616928,1.697414176,-3.015184698
SAS_002,SAS,3.507510275,0.1123460976,0.1963617739,-4.747257639,2.039174424,-4.562262466,-0.1717508244,-0.7202569484,-1.522134676,-1.605453123
SAS_003,SAS,2.692369833,2.104587889,-3.449960693,-3.42728342,1.626289633,-0.06578312915,0.01407323762,1.510254963,-5.20547708,3.658888307
SAS_004,SAS,2.015706479,2.711099489,-3.050212794,-1.950779052,-4.428722847,1.131827302,0.4100737276,-0.06489263197,1.326812595,-0.8743657685
SAS_005,SAS,3.982633406,0.3092416083,-1.620597729,-2.930504442,-3.16050649,-3.432657162,-0.6389467061,1.221540046,-3.939245043,2.983491008
SAS_006,SAS,3.119435085,3.157071685,-5.073430512,-1.975273022,3.257579188,-0.455203472,-0.4927911414,-3.848507025,1.622813797,-3.874197747
SAS_007,SAS,2.744818799,1.682605326,-3.294758815,-3.847752884,3.232141255,-0.09619586766,2.022851785,-1.626534718,1.826989202,2.59133389
SAS_008,SAS,4.080307709,2.975672629,-5.53612993,-3.038659895,-2.36050693,0.3085866202,-0.9525514294,-0.2517541128,0.9723059673,0.3483049042
""", 'tables/variance_explained.csv': """\
component,variance_explained,cumulative
PC1,0.07610241022,0.07610241022
PC2,0.04871314961,0.1248155598
PC3,0.0381948305,0.1630103903
PC4,0.03698242246,0.1999928128
PC5,0.03004084456,0.2300336573
PC6,0.02970867464,0.259742332
PC7,0.02798153971,0.2877238717
PC8,0.02783990168,0.3155637734
PC9,0.0261821449,0.3417459183
PC10,0.02586595552,0.3676118738
"""})
