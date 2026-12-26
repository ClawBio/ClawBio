"""Check registration, evidence, PDF extraction and offline replay."""
import hashlib
import html
import importlib.util
import io
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot
from PIL import Image, ImageDraw

from clawbio.common import demo_runner

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL))
import figure_forensics as ff

SCRIPT = SKILL / "figure_forensics.py"


def noise(h=160, w=200, seed=0):
    """Synthetic texture below the white pixel threshold."""
    return np.random.default_rng(seed).integers(0, 250, (h, w)).astype(np.uint8)

def box(y, x, h, w):
    return [x, y, x + w, y + h]  # x0, y0, x1, y1


def test_non_image_is_rejected(tmp_path):
    bad = tmp_path / "bad.png"
    bad.write_text("not an image")
    with pytest.raises(ValueError):
        ff.load_grey(bad)


needs_cv2 = pytest.mark.skipif(importlib.util.find_spec("cv2") is None,
                               reason="needs opencv (uv sync --extra figure-forensics)")


def tissue(h=200, w=200, seed=0):
    """Stained-section-like texture: blobs a few pixels across, which survive resizing (pixel noise does not)."""
    from scipy import ndimage
    t = ndimage.gaussian_filter(np.random.default_rng(seed).normal(size=(h, w)), 3)
    return np.clip(120 + t / t.std() * 45, 0, 249).astype(np.uint8)


def page_with_labels(h=600, w=800):
    """Page white, panel titles and a bar chart: what every figure of one paper shares honestly."""
    im = Image.new("L", (w, h), 255)
    d = ImageDraw.Draw(im)
    for x, label in ((40, "Control"), (300, "Drug A"), (560, "Drug B")):
        d.text((x, 10), label, fill=0)
        d.text((x, 520), "Week 4   P < 0.001", fill=0)
    for i, top in enumerate((480, 430, 470, 400, 450)):  # bars and axis
        d.rectangle((60 + i * 40, top, 80 + i * 40, 500), outline=0)
    d.line((50, 500, 300, 500), fill=0)
    return np.asarray(im).copy()


def figure(panels):
    """A figure page holding (texture, (y, x)) panels."""
    fig = page_with_labels()
    for tex, (y, x) in panels:
        fig[y:y + tex.shape[0], x:x + tex.shape[1]] = tex
    return fig


def resized(a, scale):
    return np.asarray(Image.fromarray(a).resize((round(a.shape[1] * scale), round(a.shape[0] * scale)), Image.LANCZOS))


def overlaps_box(found, want, slack=16):
    return all(abs(f - w) <= slack for f, w in zip(found, want))


@needs_cv2
@pytest.mark.parametrize("mirror", [False, True])
def test_panel_reused_in_another_figure_at_a_new_size_and_colour_is_found(mirror):
    """Known answer by construction: panel P sits at (40, 40) in fig1; fig2 shows P enlarged 1.03x,
    recoloured (x0.85 + 20) and, if asked, mirrored left-right, at (60, 420)."""
    p = tissue(seed=1)
    copy = np.clip(resized(p, 1.03) * 0.85 + 20, 0, 249).astype(np.uint8)
    copy = copy[:, ::-1] if mirror else copy
    figs = {"fig1.png": figure([(p, (40, 40)), (tissue(seed=2), (40, 300))]),
            "fig2.png": figure([(tissue(seed=3), (60, 40)), (copy, (60, 420))])}
    found = ff.shared_regions(figs)
    assert len(found) == 1
    f = found[0]
    assert (f["image_a"], f["image_b"], f["mirrored"]) == ("fig1.png", "fig2.png", mirror)
    assert overlaps_box(f["region_a"], box(40, 40, 200, 200))
    assert overlaps_box(f["region_b"], box(60, 420, *copy.shape))
    assert f["scale"] == pytest.approx(1.03, abs=0.02)


@needs_cv2
@pytest.mark.parametrize("mirror", [False, True])
def test_pair_view_lines_the_copy_up_on_the_original(mirror):
    """Align B to the exact region in A used for fluorescence overlay checks."""
    p = tissue(seed=1)
    copy = resized(p, 1.03)[:, ::-1] if mirror else resized(p, 1.03)
    figs = {"fig1.png": figure([(p, (40, 40))]), "fig2.png": figure([(copy, (60, 420))])}
    (f,) = ff.shared_regions(figs)
    crop, aligned = ff.pair_views(figs["fig1.png"], figs["fig2.png"], f)
    x, y, right, bottom = f["region_a"]
    assert crop.shape == aligned.shape == (bottom - y, right - x)

    def corr(x, y):  # Shared white margins would inflate the correlation.
        keep = (x < 250) & (y < 250)
        return np.corrcoef(x[keep], y[keep])[0, 1]

    assert corr(crop, aligned) > 0.9
    other = ff.pair_views(figs["fig1.png"], figure([(tissue(seed=9), (60, 420))]), f)[1]
    assert corr(crop, other) < 0.3


@needs_cv2
def test_colour_pair_view_keeps_its_colour():
    p = tissue(seed=1)
    grey = {"fig1.png": figure([(p, (40, 40))]), "fig2.png": figure([(resized(p, 1.03), (60, 420))])}
    (f,) = ff.shared_regions(grey)
    colour = {k: np.stack([v, v // 2, 255 - v], axis=-1).astype(np.uint8) for k, v in grey.items()}
    crop, aligned = ff.pair_views(colour["fig1.png"], colour["fig2.png"], f)
    assert crop.shape == aligned.shape and aligned.ndim == 3
    for c in range(3):
        x, y = crop[..., c].astype(float).ravel(), aligned[..., c].astype(float).ravel()
        keep = (x < 250) & (y < 250) & (x > 5) & (y > 5)  # tissue in both, not page white
        assert np.corrcoef(x[keep], y[keep])[0, 1] > 0.9


@needs_cv2
def test_overlapping_fields_of_one_section_are_found():
    """Two panels cut from one larger section, overlapping by 100 px: shown as different samples."""
    section = tissue(300, 200, seed=4)
    figs = {"a.png": figure([(section[:200], (40, 40))]), "b.png": figure([(section[100:], (60, 420))])}
    (f,) = ff.shared_regions(figs)
    assert overlaps_box(f["region_a"], box(140, 40, 100, 200), slack=24)
    assert overlaps_box(f["region_b"], box(60, 420, 100, 200), slack=24)


@needs_cv2
def test_resized_copy_within_one_figure_is_found():
    p = tissue(seed=5)
    (f,) = ff.shared_regions({"fig.png": figure([(p, (40, 40)), (resized(p, 1.1), (40, 400))])})
    assert f["image_a"] == f["image_b"] == "fig.png"
    assert {tuple(f["region_a"][:2]), tuple(f["region_b"][:2])} != {(40, 40)}


@needs_cv2
def test_figures_sharing_only_labels_charts_and_scale_bars_are_not_matched():
    figs = {f"fig{i}.png": figure([(tissue(seed=10 + 2 * i), (40, 40)), (tissue(seed=11 + 2 * i), (40, 300))])
            for i in range(3)}
    assert ff.shared_regions(figs) == []


@needs_cv2
@pytest.mark.slow
@settings(deadline=None, max_examples=15)
@given(seed=st.integers(0, 10_000))
def test_independent_panels_are_never_matched_and_order_does_not_matter(seed):
    p = tissue(seed=seed)
    figs = {"x.png": figure([(p, (40, 40)), (tissue(seed=seed + 1), (40, 300))]),
            "y.png": figure([(tissue(seed=seed + 2), (60, 40)), (resized(p, 0.95), (60, 420))]),
            "z.png": figure([(tissue(seed=seed + 3), (40, 40))])}
    found = ff.shared_regions(figs)
    assert [(f["image_a"], f["image_b"]) for f in found] == [("x.png", "y.png")]
    assert ff.shared_regions(dict(reversed(figs.items()))) == found


def paper_folder(root):
    """A paper's figures: one panel reused, resized, in a second figure; an independent third image; a non-image."""
    figs = root / "figs"
    figs.mkdir()
    p = tissue(seed=1)
    Image.fromarray(figure([(p, (40, 40))])).save(figs / "one.png")
    Image.fromarray(figure([(tissue(seed=3), (60, 40)), (resized(p, 1.03), (60, 420))])).save(figs / "two.png")
    Image.fromarray(noise(seed=11)).save(figs / "three.png")
    (figs / "notes.txt").write_text("not an image", encoding="utf-8")
    return figs


def identity_pair():
    return {"region_a": [20, 20, 100, 100], "region_b": [20, 20, 100, 100],
            "matrix": [[1, 0, 0], [0, 1, 0]], "inliers": 33, "angle": 0, "scale": 1, "mirrored": False}


@given(seed=st.integers(0, 10000), axis=st.sampled_from([0, 1]), shift=st.sampled_from([-20, 20]))
@settings(max_examples=10, deadline=None)
def test_channel_controls_detect_displacement(seed, axis, shift):
    """A 20 px displacement must give a perfect shifted control in either direction."""
    a = np.random.default_rng(seed).integers(0, 200, (120, 120, 3), dtype=np.uint8)
    a[:, :, 2] = 0
    b = np.roll(a, shift, axis=axis)
    metrics = ff.channel_metrics(a, b, identity_pair())
    assert metrics["green"]["control"] == pytest.approx(1)
    assert metrics["blue"]["r"] is None and metrics["blue"]["control"] is None
    assert ff.channel_metrics(a, a, identity_pair())["red"]["r"] == pytest.approx(1)


@settings(max_examples=10, deadline=None)
@given(n=st.integers(2, 1599))
def test_sparse_alignment_cannot_supply_pearson_evidence(n):
    """An 80 by 80 region needs at least 1600 usable pairs, even for identical inputs."""
    a = np.full((120, 120), 255, dtype=np.uint8)
    a[20:100, 20:100].flat[:n] = np.arange(n) % 200
    rgb = np.repeat(a[..., None], 3, axis=2)
    match = dict(identity_pair(), inliers=120, detector="blue")
    metrics = ff.channel_metrics(rgb, rgb, match)
    assert metrics["blue"]["r"] is None
    assert metrics["blue"]["valid"] == n
    assert ff.grey_correlation(a, a, match) is None
    assert ff.review_group(rgb, rgb, match, metrics, False) != "priority"


@pytest.mark.parametrize("side, count", [(24, 256), (80, 1600)])
def test_pearson_support_boundary(side, count):
    img = np.full((120, 120), 250, dtype=np.uint8)
    box = [20, 20, 20 + side, 20 + side]
    fit = dict(identity_pair(), region_a=box, region_b=box)
    crop = img[20:20 + side, 20:20 + side]
    crop.flat[:count] = np.arange(count) % 200
    assert ff.grey_correlation(img, img, fit) == pytest.approx(1)
    crop.flat[count - 1] = 250
    assert ff.grey_correlation(img, img, fit) is None


def test_each_shift_needs_enough_valid_pixels():
    a = np.repeat(noise(120, 120)[..., None], 3, axis=2)
    b = a.copy()
    b[:, 55:] = 255
    match = identity_pair()
    metrics = ff.channel_metrics(a, b, match)
    red = metrics["red"]
    assert red["r"] == pytest.approx(1)
    assert red["control"] is None
    assert (red["valid"], red["min_shift_valid"], red["total"]) == (2800, 1200, 6400)
    assert ff.review_group(a, b, match, metrics, False) != "priority"


@pytest.mark.parametrize("vertical", [False, True])
@pytest.mark.parametrize("dark_ink", [False, True])
def test_repeated_text_cannot_promote_independent_fields(vertical, dark_ink):
    label = Image.new("L", (80, 80))
    ImageDraw.Draw(label).text((5, 5), "SAMPLE", fill=230, font_size=16)
    ink = np.asarray(label.rotate(90) if vertical else label)
    rng = np.random.default_rng(7)
    a, b = rng.integers(0, 12, (2, 120, 120), dtype=np.uint8)
    for image in (a, b):
        image[20:100, 20:100] += ink
        if dark_ink:
            image[:] = 245 - image
    fit = identity_pair()
    assert np.corrcoef(a.flatten(), b.flatten())[0, 1] > .9
    rgb = [np.repeat(x[..., None], 3, axis=2) for x in (a, b)]
    metrics = ff.channel_metrics(*rgb, fit)
    assert abs(metrics["red"]["r"]) < .1
    assert metrics["red"]["valid"] < 6400
    assert abs(ff.grey_correlation(a, b, fit)) < .1
    assert ff.review_group(*rgb, fit, metrics, False) == "review"
    assert ff.channel_metrics(rgb[0], rgb[0], fit)["red"]["r"] == pytest.approx(1)
    np.testing.assert_array_equal(rgb[0][..., 0], a)


@pytest.mark.parametrize("colour", [(230, 210, 0), (0, 210, 230), (230, 0, 210)])
def test_coloured_labels_do_not_promote_independent_fields(colour):
    label = Image.new("RGB", (120, 120))
    ImageDraw.Draw(label).text((24, 45), "SAMPLE", fill=colour, font_size=16)
    fields = np.random.default_rng(7).integers(0, 12, (2, 120, 120, 3), dtype=np.uint8)
    a, b = fields + np.asarray(label)
    fit = identity_pair()
    metrics = ff.channel_metrics(a, b, fit)
    assert ff.review_group(a, b, fit, metrics, False) == "review"
    assert ff.review_group(a, a, fit, ff.channel_metrics(a, a, fit), False) == "priority"


def test_coloured_letter_edges_on_dark_background():
    label = Image.new("RGB", (220, 80), (72, 72, 72))
    ImageDraw.Draw(label).text((15, 10), "SAMPLE", fill=(240, 40, 40),
                               stroke_width=1, stroke_fill=(145, 65, 65), font_size=34)
    masked = ff._mask_labels(np.asarray(label))
    assert np.isnan(masked[30, 50]).all()
    assert np.isfinite(masked[70]).all()


def test_shifted_label_and_isolated_bright_features():
    img = noise(120, 120) // 8
    img[30:40, 32:42] = 230
    img[60:70, 70:80] = 230
    label = Image.new("L", (120, 120))
    ImageDraw.Draw(label).text((25, 38), "LABEL", fill=215, font_size=16)
    rgb = np.repeat(img[..., None], 3, axis=2)
    other = rgb + np.asarray(label)[..., None]
    fit = identity_pair()
    assert ff.channel_metrics(rgb, rgb, fit)["green"]["valid"] == 6400
    for a, b in ((rgb, other), (other, rgb)):
        green = ff.channel_metrics(a, b, fit)["green"]
        assert green["r"] == pytest.approx(1)
        assert green["min_shift_valid"] < 6400
        assert abs(green["control"]) < .1


@given(spacing=st.integers(12, 18))
@settings(max_examples=6, deadline=None)
@pytest.mark.parametrize("dark_ink", [False, True])
def test_round_objects_in_a_row_are_not_letters(spacing, dark_ink):
    img = np.zeros((120, 120, 3), dtype=np.uint8)
    y, x = np.ogrid[:120, :120]
    for center in (60 - spacing, 60, 60 + spacing):
        img[(y - 60)**2 + (x - center)**2 <= 25] = 220
    if dark_ink:
        img = 230 - img
    metrics = ff.channel_metrics(img, img, identity_pair())
    assert metrics["red"]["valid"] == 6400
    assert metrics["red"]["r"] == pytest.approx(1)


def test_rank_uses_shifted_control_and_keeps_uncertain_pairs():
    """Synthetic microscopy with two independent channels and a dark background."""
    img = np.random.default_rng(2).integers(0, 130, (120, 120, 3), dtype=np.uint8)
    h = identity_pair()
    metrics = ff.channel_metrics(img, img, h)
    assert ff.review_group(img, img, h, metrics, False) == "priority"
    assert ff.review_group(img, img, h, metrics, True) == "illustration"
    for c in metrics.values():
        c["control"] = 0.99
    assert ff.review_group(img, img, h, metrics, False) == "review"
    flat = np.zeros_like(img)
    assert ff.review_group(flat, flat, h, ff.channel_metrics(flat, flat, h), False) == "review"


def test_chart_layout_is_excluded_only_for_two_different_charts(tmp_path, monkeypatch):
    def chart(heights):
        im = np.full((120, 120, 3), 245, dtype=np.uint8)
        im[97:99, 10:110] = 0
        for x, height in zip(range(22, 100, 16), heights):
            im[97-height:97, x:x+10] = (210, 30, 20)
        return im

    a, b = chart([20, 70, 16, 60, 34]), chart([66, 16, 60, 18, 55])
    h = dict(identity_pair(), image_a="a.png", image_b="b.png")
    assert ff.review_group(a, a, h, ff.channel_metrics(a, a, h), False) != "chart"
    other = np.random.default_rng(2).integers(0, 150, a.shape, dtype=np.uint8)
    assert ff.review_group(a, other, h, ff.channel_metrics(a, other, h), False) != "chart"
    for name, im in [("a.png", a), ("b.png", b)]:
        Image.fromarray(im).save(tmp_path / name)
    monkeypatch.setattr(ff, "has_cv2", lambda: True)
    monkeypatch.setattr(ff, "shared_regions", lambda _: [h])
    out = tmp_path / "out"
    ff.write_report(tmp_path, out)
    assert "### Match 1" not in (out / "report.md").read_text()
    data = json.loads((out / "result.json").read_text())
    assert data["data"]["shown_twice"][0]["review_group"] == "chart"
    assert "bar chart" in (out / "report.md").read_text()


@needs_cv2
def test_report_links_to_originals_and_json(tmp_path):
    out = tmp_path / "out"
    ff.write_report(paper_folder(tmp_path), out)
    result = json.loads((out / "result.json").read_text())
    page = (out / "report.md").read_text()
    assert not (out / "report.html").exists()
    assert "<details" not in page
    assert "report.html" not in page and "[result.json](result.json)" in page
    assert result["summary"]["displayed"] == 1
    assert "### Match 1" in page and "Rotation" in page and "Scale" in page
    for name in ("one.png", "two.png"):
        assert f"[{name}](../figs/{name})" in page
    assert "shared control" in page and "not a medical device" in page
    assert "dark lettering on light backgrounds" in page and "Shifted control" in page
    assert "Aligned r" in page and "Minimum shifted pairs" in page
    assert str(tmp_path) not in page
    assert "result.json" in (out / "reproducibility/checksums.sha256").read_text()


@needs_cv2
def test_blue_only_match_is_detected_and_identified(tmp_path):
    """Only the blue texture is shared. Other channels are independent."""
    for i in (0, 1):
        rgb = np.stack([tissue(seed=2*i+1), tissue(seed=2*i+2), tissue(seed=9)], axis=2)
        Image.fromarray(rgb).save(tmp_path / f"{i}.png")
    out = tmp_path / "review"
    result = ff.write_report(tmp_path, out)
    assert result["displayed"] == 1
    assert "Blue channel only" in (out / "report.md").read_text()
    assert any(m["detector"] == "blue" for m in result["shown_twice"])


def test_no_opencv_does_not_produce_a_clean_report(tmp_path, monkeypatch):
    monkeypatch.setattr(ff, "has_cv2", lambda: False)
    with pytest.raises(ValueError, match="OpenCV"):
        ff.write_report(paper_folder(tmp_path), tmp_path / "out")


def pdf_bytes(*pages):
    buf = io.BytesIO()
    first, *rest = [Image.fromarray(p).convert("RGB") for p in pages]
    first.save(buf, format="PDF", save_all=True, append_images=rest)
    return buf.getvalue()


def fake_pmc(monkeypatch, open_access=True, corrupt=False, manuscript=False, missing_md5=False):
    """Stand-in for NCBI's ID converter and the PMC Article Datasets bucket. Shapes follow the real
    responses read 2026-12-20: idconv `records[].pmcid`; the S3 ListObjectsV2 XML of `metadata/<PMCID>.`;
    and metadata/<PMCID>.<version>.json with pdf_url and media_urls as s3:// links carrying ?md5=. An author
    manuscript's metadata (also read 2026-12-20) has is_manuscript true, license_code TDM, and no pdf_url or
    media_urls: only XML and text."""
    p = tissue(seed=1)
    article = pdf_bytes(figure([(p, (40, 40))]), figure([(tissue(seed=2), (40, 40))]))
    supp = pdf_bytes(figure([(tissue(seed=3), (60, 40)), (resized(p, 1.03), (60, 420))]))
    md5 = lambda b: hashlib.md5(b).hexdigest()
    meta = {"pmcid": "PMC1000001", "version": 2, "doi": "10.1234/example.5678", "title": "An example article",
            "is_pmc_openaccess": True, "license_code": "CC BY",
            "pdf_url": f"s3://pmc-oa-opendata/PMC1000001.2/PMC1000001.2.pdf?md5={md5(article)}",
            "media_urls": [f"s3://pmc-oa-opendata/PMC1000001.2/ex_MOESM1_ESM.pdf?md5={md5(supp)}",
                           "s3://pmc-oa-opendata/PMC1000001.2/ex_MOESM2_ESM.xlsx?md5=0"]}
    if missing_md5:
        meta["pdf_url"] = meta["pdf_url"].split("?")[0]
    if manuscript:
        meta = {"pmcid": "PMC1000001", "version": 2, "doi": "10.1234/example.5678", "title": "An example article",
                "is_pmc_openaccess": False, "is_manuscript": True, "license_code": "TDM",
                "xml_url": "s3://pmc-oa-opendata/PMC1000001.2/PMC1000001.2.xml?md5=0",
                "text_url": "s3://pmc-oa-opendata/PMC1000001.2/PMC1000001.2.txt?md5=0"}
    keys = "".join(f"<Contents><Key>metadata/PMC1000001.{v}.json</Key></Contents>" for v in (1, 2)) if open_access else ""
    oa = "https://pmc-oa-opendata.s3.amazonaws.com"
    served = {
        "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids=10.1234%2Fexample.5678&format=json&tool=clawbio":
            json.dumps({"status": "ok", "records": [{"doi": "10.1234/example.5678", "pmcid": "PMC1000001"}]}).encode(),
        "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?ids=30000001&format=json&tool=clawbio":
            json.dumps({"status": "ok", "records": [{"pmid": 30000001, "pmcid": "PMC1000001"}]}).encode(),
        f"{oa}/?list-type=2&prefix=metadata/PMC1000001.": f"<ListBucketResult>{keys}</ListBucketResult>".encode(),
        f"{oa}/metadata/PMC1000001.2.json": json.dumps(meta).encode(),
        f"{oa}/PMC1000001.2/PMC1000001.2.pdf": article,
        f"{oa}/PMC1000001.2/ex_MOESM1_ESM.pdf": supp[:-10] if corrupt else supp,
    }
    asked = []

    def download(url):
        asked.append(url)
        return served[url]

    monkeypatch.setattr(ff, "_download", download)
    return asked


@pytest.mark.parametrize("given", ["10.1234/example.5678", "https://doi.org/10.1234/example.5678", "PMC1000001",
                                   "https://pmc.ncbi.nlm.nih.gov/articles/PMC1000001/", "30000001",
                                   "https://pubmed.ncbi.nlm.nih.gov/30000001/"])
@needs_cv2
def test_paper_identifier_is_resolved_and_its_pdf_figures_screened(tmp_path, monkeypatch, given):
    pytest.importorskip("pypdfium2")
    asked = fake_pmc(monkeypatch)
    out = tmp_path / "out"
    assert ff.main(["--input", given, "--output", str(out)]) == 0
    assert not any(u.endswith(".xlsx") for u in asked)  # only PDFs are fetched
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    paper = result["data"]["paper"]
    assert (paper["pmcid"], paper["doi"], paper["license"]) == ("PMC1000001", "10.1234/example.5678", "CC BY")
    names = [i["file"] for i in result["data"]["images"]]
    assert names == ["article_p1_1.png", "article_p2_1.png", "ex_MOESM1_ESM_p1_1.png"]
    assert [(s["image_a"], s["image_b"]) for s in result["data"]["shown_twice"]] == [
        ("article_p1_1.png", "ex_MOESM1_ESM_p1_1.png")]
    page = (out / "report.md").read_text(encoding="utf-8")
    assert "(paper/article_p1_1.png)" in page
    assert "(paper/pages/article_p1.jpg)" in page
    assert "(paper/pages/ex_MOESM1_ESM_p1.jpg)" in page
    assert "An example article" in page and "10.1234/example.5678" in page
    assert "pypdfium2>=5" in (out / "reproducibility" / "environment.yml").read_text()
    assert given in (out / "reproducibility" / "commands.sh").read_text()


def test_paper_outside_the_open_access_subset_is_rejected(tmp_path, monkeypatch, capsys):
    fake_pmc(monkeypatch, open_access=False)
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path / "out")]) == 2
    assert "open-access" in capsys.readouterr().err


def test_author_manuscript_without_a_pdf_is_rejected_plainly(tmp_path, monkeypatch, capsys):
    """Seen live: a PMC author manuscript has no PDF or figure files in the open data, and the run hit KeyError."""
    fake_pmc(monkeypatch, manuscript=True)
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path / "out")]) == 2
    err = capsys.readouterr().err
    assert err.startswith("Error:") and "author manuscript" in err and "no PDF" in err


def test_demo_preserves_interrupted_review(tmp_path):
    paper = tmp_path / "paper"
    paper.mkdir()
    (paper / "private.png").write_bytes(b"private")
    assert ff.main(["--demo", "--output", str(tmp_path)]) == 2
    assert list(tmp_path.iterdir()) == [paper]
    assert (paper / "private.png").read_bytes() == b"private"


def test_pmc_replay_protects_previous_version(tmp_path, monkeypatch, capsys):
    asked = fake_pmc(monkeypatch)
    paper = {"identifier": "PMC1000001", "pmcid": "PMC1000001", "version": 1}
    result = tmp_path / "result.json"
    original = json.dumps({"data": {"paper": paper}})
    result.write_text(original)
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path)]) == 2
    assert "version" in capsys.readouterr().err
    assert result.read_text() == original
    assert not any(url.endswith(".pdf") for url in asked)


def test_missing_checksum_is_rejected(tmp_path, monkeypatch, capsys):
    asked = fake_pmc(monkeypatch, missing_md5=True)
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path)]) == 2
    assert "md5" in capsys.readouterr().err
    assert not any(url.endswith(".pdf") for url in asked)


def test_corrupted_download_is_rejected(tmp_path, monkeypatch, capsys):
    fake_pmc(monkeypatch, corrupt=True)
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path / "out")]) == 2
    assert "md5" in capsys.readouterr().err


@pytest.mark.parametrize("given", ["https://example.org/paper", "not a paper"])
def test_unsupported_input_is_rejected(tmp_path, monkeypatch, capsys, given):
    fake_pmc(monkeypatch)
    assert ff.main(["--input", given, "--output", str(tmp_path / "out")]) == 2
    assert capsys.readouterr().err.startswith("Error:")


def pdf_with_images(placed, clips=None):
    """A one-page PDF drawing each (grey uint8 image, (x, y, w, h)) in order; raw streams, no filters."""
    objs = ["<< /Type /Catalog /Pages 2 0 R >>", "<< /Type /Pages /Kids [3 0 R] /Count 1 >>", None, None]
    names = " ".join(f"/Im{n} {6 + n} 0 R" for n in range(len(placed)))
    objs[2] = f"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 600 800] /Contents 4 0 R /Resources << /XObject << {names} >> >> >>"
    draw = "".join(f"q {clips[n] if clips else ''} {w} 0 0 {h} {x} {y} cm /Im{n} Do Q\n" for n, (_, (x, y, w, h)) in enumerate(placed))
    objs[3] = f"<< /Length {len(draw)} >>\nstream\n{draw}endstream".encode()
    objs.append("<< >>")  # unused object 5 keeps image numbers simple
    for img, _ in placed:
        h, w = img.shape
        objs.append(f"<< /Type /XObject /Subtype /Image /Width {w} /Height {h} /ColorSpace /DeviceGray "
                    f"/BitsPerComponent 8 /Length {img.size} >>\nstream\n".encode() + img.tobytes() + b"\nendstream")
    out, offsets = bytearray(b"%PDF-1.4\n"), []
    for n, o in enumerate(objs, start=1):
        offsets.append(len(out))
        out += f"{n} 0 obj\n".encode() + (o if isinstance(o, bytes) else o.encode()) + b"\nendobj\n"
    xref = len(out)
    out += f"xref\n0 {len(objs) + 1}\n0000000000 65535 f \n".encode()
    out += b"".join(f"{o:010d} 00000 n \n".encode() for o in offsets)
    out += f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    return bytes(out)


@settings(max_examples=10, deadline=None)
@given(x=st.integers(0, 400), y=st.integers(0, 600))
def test_pdfium_extracts_native_pixels_and_page_box_without_pypdf(x, y):
    pytest.importorskip("pypdfium2")
    pixels = noise(200, 320)
    pdf = pdf_with_images([(pixels, (x, y, 160, 100))])
    with pytest.MonkeyPatch.context() as patch:
        patch.setitem(sys.modules, "pypdf", None)
        (_, image, where), = ff.pdf_figures(pdf, "article")
    assert where == {"page": 1, "box": [x, y, x + 160, y + 100]}
    np.testing.assert_array_equal(np.asarray(image.convert("L")), pixels)


@settings(max_examples=8, deadline=None)
@given(width=st.integers(1, 100))
def test_pdf_clipped_copy_does_not_hide_visible_or_repeated_panels(width):
    pytest.importorskip("pypdfium2")
    img = noise(200, 200)
    left = (img, (50, 100, 100, 100))
    right = (img, (300, 100, 100, 100))
    pdf = pdf_with_images(
        [left, left, (img, (80, 100, 100, 100)), right],
        clips=["", "", "0 300 400 100 re W n", f"300 100 {width} 100 re W n"],
    )
    assert [where["box"] for _, _, where in ff.pdf_figures(pdf, "article")] == [
        [50, 100, 150, 200], [300, 100, 400, 200],
    ]


@pytest.mark.parametrize("width, count", [(10, 2), (90, 2), (91, 1)])
def test_clipped_strip_does_not_hide_the_underlying_image(width, count):
    pytest.importorskip("pypdfium2")
    box = (50, 100, 100, 100)
    pdf = pdf_with_images([(noise(200, 200, seed=i), box) for i in range(2)],
                          clips=["", f"50 100 {width} 100 re W n"])
    assert len(ff.pdf_figures(pdf, "article")) == count


def test_pdf_image_hidden_under_a_later_one_is_not_a_figure():
    """Publishers stack a bare panel under the same panel with scale bars; a reader sees only the top one."""
    pytest.importorskip("pypdfium2")
    bare, top, beside = tissue(240, 320, seed=1), tissue(242, 322, seed=1), tissue(240, 320, seed=2)
    pdf = pdf_with_images([(bare, (50, 400, 320, 240)), (top, (50, 400, 321, 241)), (beside, (50, 100, 320, 240))])
    got = ff.pdf_figures(pdf, "article")
    assert [name for name, _, _ in got] == ["article_p1_1.png", "article_p1_2.png"]
    assert [im.size for _, im, _ in got] == [(322, 242), (320, 240)]


def test_printed_page_keeps_image_coordinates(tmp_path):
    pytest.importorskip("pypdfium2")
    img = tissue(240, 320, seed=3)
    pdf = pdf_with_images([(img, (100, 300, 320, 240))])  # 1 point per image pixel on a 600 x 800 pt page
    ff.save_figures(pdf, ff.pdf_figures(pdf, "article"), tmp_path)
    where = json.loads((tmp_path / "figures.json").read_text())["article_p1_1.png"]
    # 2 px per point; the image's top is 300 + 240 = 540 pt up, so (800 - 540) * 2 = 520 px down
    assert where == {"page": 1, "page_image": "pages/article_p1.jpg", "box": [200, 520, 840, 1000]}
    assert (tmp_path / where["page_image"]).is_file()


@pytest.mark.parametrize("heading", ["Flow chart", "A flowchart", "Flow-chart"])
def test_flow_chart_caption_excludes_only_standalone_diagrams(heading):
    diagram = f"Figure 2. {heading} of sample selection."
    assert ff.caption_context(diagram)["schematic"]
    assert not ff.caption_context(diagram + " (B) Tissue staining.")["schematic"]
    assert not ff.caption_context(diagram + " Representative micrographs.")["schematic"]
    assert not ff.caption_context("Fig. 3. Blood flow changes.")["schematic"]


@given(number=st.integers(1, 500), space=st.sampled_from([" ", "  ", "\t"]))
def test_caption_context_only_groups_explicit_schematics(number, space):
    label = f"Figure {number}{space}| "
    diagram = label + "Schematic diagram of key pathways."
    mixed = label + "Treatment effects. (a) Schematic drawing. (b) Cell images."
    assert ff.caption_context(diagram)["schematic"]
    assert not ff.caption_context(mixed)["schematic"]
    assert not ff.caption_context(diagram + " (b) Microscopy.")["schematic"]
    assert ff.caption_context(diagram + "\n" + mixed) is None
    assert ff.caption_context("See " + diagram) is None
    assert ff.caption_context("") is None


@needs_cv2
@pytest.mark.parametrize("both", [True, False])
def test_caption_context_preserves_matches_and_escapes_html(tmp_path, both):
    folder = paper_folder(tmp_path)
    caption = "Figure 1 | Schematic diagram of <cells>. ![x](https://example.org/p.png)"
    context = {"caption": caption, "schematic": True, "page": 1}
    index = {name: {"context": context} for name in (["one.png", "two.png"] if both else ["one.png"])}
    (folder / "figures.json").write_text(json.dumps(index))
    out = tmp_path / "out"
    result = ff.write_report(folder, out)
    page = (out / "report.md").read_text()
    assert len(result["shown_twice"]) == 1
    assert "<cells>" not in page and "![x](" not in page
    assert ("Schematic diagram of &lt;cells&gt;" in page) is not both
    assert ("### Match 1" in page) is not both
    assert ("[one.png]" in page) is not both
    assert (result["shown_twice"][0]["review_group"] == "illustration") is both


@needs_cv2
def test_local_pdf_offline_and_replay(tmp_path, monkeypatch):
    """A draft must never reach the identifier resolver, even when the file name contains spaces."""
    pytest.importorskip("pypdfium2")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(ff, "_download", lambda url: pytest.fail("Local PDF requested a download"))
    monkeypatch.setattr(ff, "_parse_identifier", lambda text: pytest.fail("Local PDF reached the resolver"))
    pdf = tmp_path / "Author's draft $1.PDF"
    pdf.write_bytes(pdf_bytes(noise(210, 220), noise(210, 220, seed=1)))
    out = tmp_path / "review"
    assert ff.main(["--input", pdf.name, "--output", str(out)]) == 0
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["images"] == 2
    assert result["data"]["paper"] == {"source": "local_pdf", "identifier": pdf.name,
                                      "sha256": hashlib.sha256(pdf.read_bytes()).hexdigest()}
    assert (out / "paper/pages/article_p2.jpg").is_file()
    for name in ("report.md", "result.json"):
        text = (out / name).read_text()
        assert pdf.name in html.unescape(text) and str(tmp_path) not in text
    monkeypatch.setenv("PYTHON", sys.executable)
    monkeypatch.setenv("CLAWBIO_ROOT", str(SKILL.parents[1]))
    # An earlier extraction also saved a hidden copy.
    stale = out / "paper/article_p1_2.png"
    stale.write_bytes((out / "paper/article_p1_1.png").read_bytes())
    subprocess.run(["bash", str(out / "reproducibility/commands.sh")], check=True, cwd=out)
    assert json.loads((out / "result.json").read_text())["summary"]["images"] == 2
    assert json.loads((out / "result.json").read_text())["data"] == result["data"]
    pdf.write_bytes(pdf_bytes(noise(210, 220, seed=2)))
    assert ff.main(["--input", pdf.name, "--output", str(out)]) == 2
    assert json.loads((out / "result.json").read_text())["data"] == result["data"]


@needs_cv2
def test_public_paper_cannot_reuse_a_private_review_folder(tmp_path, monkeypatch, capsys):
    out = tmp_path / "review"
    (out / "paper").mkdir(parents=True)
    (out / "result.json").write_text(json.dumps({"data": {"paper": {"source": "local_pdf"}}}))
    monkeypatch.setattr(ff, "_download", lambda url: pytest.fail("Check the folder before any request"))
    assert ff.main(["--input", "PMC1000001", "--output", str(out)]) == 2
    assert "new output folder" in capsys.readouterr().err


@needs_cv2
def test_runner_resolves_relative_pdf_from_callers_directory(tmp_path, monkeypatch):
    pytest.importorskip("pypdfium2")
    from clawbio import cli

    monkeypatch.chdir(tmp_path)
    Path("draft.pdf").write_bytes(pdf_bytes(noise(200, 210)))
    result = cli.run_skill("figure-forensics", input_path="draft.pdf", output_dir=str(tmp_path / "out"))
    assert result["success"], result["stderr"]
    assert (tmp_path / "out/report.md").is_file()


@pytest.mark.parametrize("case", ["missing", "invalid", "empty"])
def test_local_pdf_errors_stay_offline(tmp_path, monkeypatch, capsys, case):
    pytest.importorskip("pypdfium2")
    monkeypatch.setattr(ff, "_download", lambda url: pytest.fail("Unexpected network access"))
    pdf = tmp_path / "draft.pdf"
    if case == "invalid":
        pdf.write_bytes(b"not a PDF")
    elif case == "empty":
        pdf.write_bytes(pdf_bytes(noise(100, 100)))
    assert ff.main(["--input", str(pdf), "--output", str(tmp_path / "out")]) == 2
    error = capsys.readouterr().err
    assert {"missing": "draft.pdf", "invalid": "Cannot read", "empty": "no figure images"}[case] in error
    assert not (tmp_path / "out/report.md").exists()


def test_paper_with_no_figure_images_is_rejected(tmp_path):
    (tmp_path / "notes.txt").write_text("x", encoding="utf-8")
    with pytest.raises(ValueError, match="no figure images"):
        ff.write_report(tmp_path, tmp_path / "out")


@pytest.mark.parametrize("given", ["figure.png", "figs/"])
def test_an_image_or_folder_is_not_an_input(tmp_path, monkeypatch, capsys, given):
    """The CLI takes a paper only: its figures come from the paper's own PDFs."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "figs").mkdir()
    Image.fromarray(tissue()).save(tmp_path / "figure.png")
    assert ff.main(["--input", given, "--output", str(tmp_path / "out")]) == 2
    assert "DOI, PMID or PMCID" in capsys.readouterr().err


def run_demo(out):
    subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)], check=True)
    return out



@needs_cv2
def test_demo_finds_rotated_field(tmp_path):
    result = json.loads((run_demo(tmp_path / "out") / "result.json").read_text())
    assert result["summary"]["displayed"] == 1
    assert abs(result["data"]["shown_twice"][0]["angle"]) == pytest.approx(90, abs=0.5)


@needs_cv2
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("figure-forensics", tmp_path) == snapshot({'report.md': """\
# Figure Forensics

demo (synthetic figures)

1 image checked. 1 match to review.

All measurements and transforms are in [result.json](result.json).

Check the labels and legends for a shared control, another magnification or a merged view. A match alone does not establish an error.

### Match 1 · synthetic_tissue.png

- A [synthetic_tissue.png](demo/synthetic_tissue.png) · pixels [229, 12, 436, 220]
- B [synthetic_tissue.png](demo/synthetic_tissue.png) · pixels [9, 13, 216, 220]

Rotation 90.0° · Scale 1.0× · Mirrored no · Matched points 761

## Channel correlations

| # | Channel | Aligned r | Shifted control | Valid pairs | Minimum shifted pairs |
|---|---|---|---|---|---|
| 1 | Red | 0.982 | 0.028 | 41359 / 43056 | 37283 |
| 1 | Green | 0.980 | 0.032 | 41408 / 43056 | 37328 |
| 1 | Blue | 0.976 | 0.033 | 41412 / 43056 | 37332 |

## How matches were selected

Check both legends for a shared control, a common source image or adjacent tissue fields. A shifted control tests pixel agreement only.
Two channels must reach r ≥ 0.80 and exceed their shifted controls by 0.40. Alternatively, one channel and greyscale must reach r ≥ 0.90 with at least 100 matched points and a channel gain of 0.50 over the shifted control. These criteria are provisional. Greyscale images repeat one measurement across channels.
A blue-only match needs 30 points, blue r ≥ 0.90 and a lead of 0.50 over its shifted control. The blue component of a published image may contain several signals.
Measurements exclude likely bright lettering on dark backgrounds and dark lettering on light backgrounds in both images. Shifted control is the largest absolute correlation after a 20 px shift left, right, up or down. Each Pearson correlation needs variation in both images and at least 256 valid pixel pairs covering at least 25% of the region. Both values must be below 250. N/A means insufficient data or variation.

---

## Disclaimer

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "figure-forensics",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "",
  "datasets": [],
  "summary": {
    "images": 1,
    "displayed": 1,
    "shown_twice": 1
  },
  "data": {
    "folder": "demo",
    "paper": null,
    "shown_twice": [
      {
        "image_a": "synthetic_tissue.png",
        "region_a": [
          229,
          12,
          436,
          220
        ],
        "image_b": "synthetic_tissue.png",
        "region_b": [
          9,
          13,
          216,
          220
        ],
        "inliers": 761,
        "scale": 1.0,
        "angle": 90.0,
        "mirrored": false,
        "matrix": [
          [
            -0.0,
            -1.0,
            227.5003
          ],
          [
            1.0,
            -0.0,
            -215.9919
          ]
        ],
        "detector": "grey",
        "channels": {
          "red": {
            "r": 0.9817310494018984,
            "control": 0.02806037418434498,
            "valid": 41359,
            "total": 43056,
            "min_shift_valid": 37283
          },
          "green": {
            "r": 0.9798652160083244,
            "control": 0.03238588482085424,
            "valid": 41408,
            "total": 43056,
            "min_shift_valid": 37328
          },
          "blue": {
            "r": 0.9764785264508098,
            "control": 0.03270346637566867,
            "valid": 41412,
            "total": 43056,
            "min_shift_valid": 37332
          }
        },
        "review_group": "priority",
        "heading": "Match 1 \\u00b7 synthetic_tissue.png"
      }
    ],
    "images": [
      {
        "file": "synthetic_tissue.png",
        "sha256": "188dd2e1997c8b2534a1894c4cac28e81bccae8a0f2328e464cc6ee96ff1d124"
      }
    ]
  }
}\
""", 'tables/shown_twice.tsv': """\
n	image_a	a_x0	a_y0	a_x1	a_y1	image_b	b_x0	b_y0	b_x1	b_y1	matched_points	scale	mirrored
1	synthetic_tissue.png	229	12	436	220	synthetic_tissue.png	9	13	216	220	761	1.0	False
"""})


@needs_cv2
@pytest.mark.slow
def test_rerun_is_byte_identical_and_checksums_verify(tmp_path):
    a, b = run_demo(tmp_path / "a"), run_demo(tmp_path / "b")
    for rel in ("report.md", "tables/shown_twice.tsv"):
        assert (a / rel).read_bytes() == (b / rel).read_bytes()
    for line in (a / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, rel = line.split("  ")
        assert hashlib.sha256((a / rel).read_bytes()).hexdigest() == digest


def test_reverse_pair_is_preserved_once_in_report(tmp_path, monkeypatch):
    """Two fits to the same panels in opposite directions represent one comparison."""
    img = np.random.default_rng(5).integers(0, 190, (120, 240, 3), dtype=np.uint8)
    img[:, 120:] = img[:, :120]
    Image.fromarray(img).save(tmp_path / "a.png")
    first = dict(identity_pair(), image_a="a.png", image_b="a.png",
                 region_b=[140, 20, 220, 100], matrix=[[1, 0, 120], [0, 1, 0]])
    second = dict(first, region_a=[140, 21, 220, 100], region_b=first["region_a"],
                  matrix=[[1, 0, -120], [0, 1, 0]])
    monkeypatch.setattr(ff, "has_cv2", lambda: True)
    nested = dict(second, region_a=[150, 30, 210, 90], region_b=[30, 30, 90, 90],
                  mirrored=True, matrix=[[-1, 0, 240], [0, 1, 0]])
    monkeypatch.setattr(ff, "shared_regions", lambda _: [first, second, nested])
    out = tmp_path / "out"
    ff.write_report(tmp_path, out)
    assert (out / "report.md").read_text().count("### Match ") == 1
    assert "duplicate_of" not in json.loads((out / "result.json").read_text())["data"]["shown_twice"][2]
    assert json.loads((out / "result.json").read_text())["data"]["shown_twice"][1]["duplicate_of"] == 1


def test_mixed_layout_with_strong_shifted_controls():
    """Repeated black and white bands survive horizontal shifts even with different detail."""
    a, b = np.random.default_rng(5).integers(0, 30, (2, 120, 120, 3), dtype=np.uint8)
    for img in (a, b):
        img[:60] += 216
    h = identity_pair()
    assert ff.review_group(a, b, h, ff.channel_metrics(a, b, h), False) == "layout"


def test_weak_alignment_stays_in_raw_results_only(tmp_path, monkeypatch):
    img = np.random.default_rng(5).integers(0, 180, (120, 240, 3), dtype=np.uint8)
    Image.fromarray(img).save(tmp_path / "model.png")
    h = dict(identity_pair(), image_a="model.png", image_b="model.png", inliers=60,
             region_b=[140, 20, 220, 100], matrix=[[1, 0, 120], [0, 1, 0]])
    metrics = {c: {"r": r, "control": control} for c, r, control in
               [("red", .79, .10), ("green", .75, .10), ("blue", .60, .10)]}
    monkeypatch.setattr(ff, "has_cv2", lambda: True)
    monkeypatch.setattr(ff, "shared_regions", lambda _: [h])
    monkeypatch.setattr(ff, "channel_metrics", lambda *_: metrics)
    out = tmp_path / "out"
    ff.write_report(tmp_path, out, paper={"title": "Draft", "doi": "example", "pmcid": "test",
                                                 "identifier": "test"})
    page = (out / "report.md").read_text()
    assert "### Match 1" not in page and "[model.png]" not in page
    assert "No alignment met" in page
    assert json.loads((out / "result.json").read_text())["data"]["shown_twice"][0]["channels"] == metrics


@pytest.mark.parametrize("width", [127, 128, 129, 256])
def test_pdf_keeps_small_histology_panels(width):
    pytest.importorskip("pypdfium2")
    pdf = pdf_with_images([(noise(200, width), (50, 50, 100, 100))])
    assert bool(ff.pdf_figures(pdf, "article")) == (width >= 128)


def test_mirrored_pdf_placement_has_no_misleading_box():
    pytest.importorskip("pypdfium2")
    pdf = pdf_with_images([(noise(210, 210), (300, 50, -200, 200))])
    assert ff.pdf_figures(pdf, "article")[0][2]["box"] is None


def test_partial_local_review_cannot_be_mixed_with_pmc(tmp_path, monkeypatch):
    folder = tmp_path / "paper"
    folder.mkdir()
    Image.fromarray(noise(210, 210)).save(folder / "private.png")
    monkeypatch.setattr(ff, "_download", lambda url: pytest.fail("Check output folder first"))
    assert ff.main(["--input", "PMC1000001", "--output", str(tmp_path)]) == 2


def test_white_border_and_shared_control_note(tmp_path, monkeypatch):
    img = np.random.default_rng(5).integers(0, 175, (120, 120, 3), dtype=np.uint8)
    img[20:90, 20:23] = img[30:100, 97:100] = 255
    h = dict(identity_pair(), image_a="a.png", image_b="b.png")
    for name in ("a.png", "b.png"):
        Image.fromarray(img).save(tmp_path / name)
    monkeypatch.setattr(ff, "has_cv2", lambda: True)
    monkeypatch.setattr(ff, "shared_regions", lambda _: [h])
    out = tmp_path / "out"
    ff.write_report(tmp_path, out)
    assert "shared control" in (out / "report.md").read_text()
    assert h["review_group"] == "margin"


def test_supported_single_channel_needs_intensity_agreement():
    img = np.random.default_rng(5).integers(0, 180, (120, 120, 3), dtype=np.uint8)
    h = dict(identity_pair(), inliers=100)
    metrics = {c: {"r": r, "control": control} for c, r, control in
               [("red", .50, .10), ("green", .95, .20), ("blue", .50, .10)]}
    assert ff.review_group(img, img, h, metrics, False) == "priority"
    assert h["grey_r"] == pytest.approx(1)
    assert ff.review_group(img, img[::-1], h, metrics, False) == "review"
    assert abs(h["grey_r"]) < .1


def test_reverse_candidate_with_better_evidence_survives(tmp_path, monkeypatch):
    img = np.random.default_rng(5).integers(0, 190, (120, 240, 3), dtype=np.uint8)
    img[:, 120:] = img[:, :120]
    Image.fromarray(img).save(tmp_path / "a.png")
    first = dict(identity_pair(), image_a="a.png", image_b="a.png",
                 region_b=[140, 20, 220, 100], matrix=[[1, 0, 120], [0, 1, 0]])
    second = dict(first, angle=-0.0, region_a=first["region_b"], region_b=first["region_a"],
                  matrix=[[1, 0, -120], [0, 1, 0]])
    monkeypatch.setattr(ff, "has_cv2", lambda: True)
    monkeypatch.setattr(ff, "shared_regions", lambda _: [first, second])
    monkeypatch.setattr(ff, "channel_metrics", lambda a, b, h: {
        k: {"r": .95, "control": .85 if h is first else .1} for k in ("red", "green", "blue")})
    out = tmp_path / "out"
    ff.write_report(tmp_path, out)
    assert "### Match 2" in (out / "report.md").read_text()
    assert "Rotation 0.0°" in (out / "report.md").read_text()
    assert first["duplicate_of"] == 2


@needs_cv2
@pytest.mark.parametrize("seed", [1, 2, 3, 4, 5, 8])
def test_reverse_fit_reports_final_transform(seed):
    """Registration maps displayed a to b, including when the fit was inverted."""
    a = tissue(160, 160, seed=seed)
    img = figure([(a, (30, 30)), (np.rot90(resized(a, 1.2)), (42, 270))])
    hits = ff.shared_regions({"a": img})
    assert hits
    for hit in hits:
        m = np.asarray(hit["matrix"])
        assert hit["scale"] == pytest.approx(np.linalg.norm(m[:, 0]), abs=.001)
        assert hit["angle"] == pytest.approx(np.degrees(np.arctan2(m[1, 0], m[0, 0])), abs=.1)


def _context_pair():
    return dict(identity_pair(), image_a="a", image_b="a", region_b=[140, 20, 220, 100],
                matrix=[[1, 0, 120], [0, 1, 0]])


def test_expected_views_require_support_and_protect_different_labels():
    img = np.random.default_rng(5).integers(0, 160, (120, 240, 3), dtype=np.uint8)
    img[:, 120:] = img[:, :120]
    img[:, :120, 2] = 0
    h = _context_pair()
    h["channels"] = ff.channel_metrics(img, img, h)
    meta = {"page_image": "article_p1.jpg", "box": [0, 0, 240, 120], "cues": ["channels"]}
    assert ff.expected_view(img, img, h, meta, meta) == "channels"
    assert not ff.expected_view(img, img, h, meta, dict(meta, page_image="other_p1.jpg"))
    assert not ff.expected_view(img, img, dict(h, mirrored=True), meta, meta)
    assert not ff.expected_view(img, img, dict(h, angle=180), meta, meta)
    assert not ff.expected_view(img, img, h, {}, {})
    meta["labels"] = [[60, 14, "2 h"], [180, 14, "8 h"]]
    assert not ff.expected_view(img, img, h, meta, meta)
    assert h["different_labels"] == ["2 h", "8 h"]


@given(scale=st.sampled_from([0.5, 1.8, 2.0]), turn=st.sampled_from([90, 180, -90]))
def test_magnification_needs_axis_caption_and_no_rotation(scale, turn):
    img = np.repeat(noise(120, 240)[:, :, None], 3, axis=2)
    meta = {"page_image": "page", "box": [0, 0, 240, 120], "cues": ["magnification"]}
    h = dict(_context_pair(), scale=scale)
    assert ff.expected_view(img, img, h, meta, meta) == "magnification"
    assert not ff.expected_view(img, img, dict(h, angle=turn), meta, meta)
    assert not ff.expected_view(img, img, dict(h, region_b=[140, 140, 220, 220]), meta, meta)
    assert not ff.expected_view(img, img, h, dict(meta, cues=[]), dict(meta, cues=[]))


def test_local_drawing_evidence_required_in_mixed_figure():
    meta = {"cues": ["drawing"], "box": [0, 0, 240, 120], "page_image": "page"}
    img = np.repeat(noise(120, 240)[:, :, None], 3, axis=2)
    assert not ff.expected_view(img, img, _context_pair(), meta, meta)
    img[:] = [233, 228, 190]
    img[30:70, :, :] = [80, 110, 201]
    assert ff.expected_view(img, img, _context_pair(), meta, meta) == "illustration"


def test_caption_cues_are_local():
    assert "magnification" in ff.figure_cues("Fig. 2 | Cells. Panels show different magnifications.")
    assert "channels" in ff.figure_cues("Figure 3. DAPI and merged images.")
    assert "drawing" in ff.figure_cues("Fig. 1 Schematic of the device.")
    assert not ff.figure_cues("The text mentions higher magnification and a schematic.")


def test_row_headings_above_panels_and_long_legends():
    img = np.zeros((200, 200, 3), dtype=np.uint8)
    a = {"box": [200, 100, 400, 300], "labels": [[120, 80, "2 h"], [120, 330, "8 h"]]}
    b = dict(a, box=[200, 350, 400, 550])
    h = dict(identity_pair(), angle=180, region_a=[10, 10, 190, 190], region_b=[10, 10, 190, 190])
    assert not ff.expected_view(img, img, h, a, b)
    assert h["different_labels"] == ["2 h", "8 h"]
    assert "magnification" in ff.figure_cues("Fig. 5 | Title.\n" + "description\n"*11 + "Boxed areas are enlarged.")
    assert "channels" in ff.figure_cues("GT335 DAPI\nFig. 4 Cells.")
    assert not ff.figure_cues("Fig. 15). A schematic is discussed elsewhere.")


def test_channel_hint_without_colour_change_preserves_histology():
    """Equal RGB differences can be exposure shifts. A DAPI caption alone is insufficient."""
    img = np.repeat(noise(120, 240)[:, :, None], 3, axis=2)
    img[:, 120:] = img[:, :120] // 2
    h = _context_pair()
    h["channels"] = ff.channel_metrics(img, img, h)
    meta = {"page_image": "page", "box": [0, 0, 240, 120], "cues": ["channels"]}
    assert not ff.expected_view(img, img, h, meta, meta)


@needs_cv2
def test_report_location_and_multiple_matches(tmp_path):
    """Three copies on separate pages give three distinct pairwise comparisons."""
    images = {}
    for i in range(1, 4):
        name = f"image{i}.png"
        Image.fromarray(tissue(seed=512)).save(tmp_path / name)
        images[name] = {"page": i, "context": {"page": i, "caption": f"Fig. {i}. Tissue.", "schematic": False}}
    (tmp_path / "figures.json").write_text(json.dumps(images))
    out = tmp_path / "review"
    ff.write_report(tmp_path, out)
    page = (out / "report.md").read_text()
    assert page.count("### Match ") == 3
    assert "Fig. 1 (p. 1) and Fig. 2 (p. 2)" in page


@needs_cv2
def test_colour_and_blue_show_one_pair(tmp_path):
    panel = tissue(seed=28)
    rgb = np.stack([panel // 3, panel // 2, panel], axis=2)
    for n in (1, 2):
        Image.fromarray(rgb).save(tmp_path / f"{n}.png")
    result = ff.write_report(tmp_path, tmp_path / "out")
    assert result["displayed"] == 1
    assert {m["detector"] for m in result["shown_twice"]} == {"grey", "blue"}


def test_caption_does_not_stop_at_species_initial():
    text = "Fig. 3. Clearance of E. coli in mice. (a) Tissue sections."
    assert ff.caption_context(text)["caption"] == "Fig. 3. Clearance of E. coli in mice."


@needs_cv2
def test_threefold_inset_is_detected_but_not_flagged(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    a = tissue(450, 450)
    Image.fromarray(np.hstack([a, resized(a[10:160, 10:160], 3)])).save(src / "f.png")
    cues = ff.figure_cues("Fig. 7 Sample. Panel B enlarges the inset.")
    meta = {"page_image": "p.jpg", "box": [0, 0, 900, 450], "cues": cues}
    (src / "figures.json").write_text(json.dumps({"f.png": meta}))
    out = tmp_path / "out"
    ff.write_report(src, out)
    results = json.loads((out / "result.json").read_text())
    assert results["summary"]["displayed"] == 0
    assert any(m["review_group"] == "magnification" and max(m["scale"], 1/m["scale"]) == pytest.approx(3, abs=.05)
               for m in results["data"]["shown_twice"])


@settings(deadline=None, max_examples=6)
@given(factor=st.integers(2, 4), seed=st.integers(0, 12))
def test_measurement_uses_lower_resolution_in_either_direction(factor, seed):
    """Block-averaged random pixels have little agreement with an unfiltered centre sample."""
    hi = noise(96*factor, 96*factor, seed)
    lo = hi.reshape(96, factor, 96, factor).mean((1, 3)).round().astype(np.uint8)
    offset = (factor-1)/2
    small, large = [8, 8, 88, 88], [8*factor, 8*factor, 88*factor, 88*factor]
    fwd = {"region_a": small, "region_b": large, "matrix": [[factor, 0, offset], [0, factor, offset]]}
    rev = {"region_a": large, "region_b": small, "matrix": [[1/factor, 0, -offset/factor], [0, 1/factor, -offset/factor]]}
    a, b = (np.repeat(im[..., None], 3, axis=2) for im in (lo, hi))
    m = ff.channel_metrics(a, b, fwd)["green"]
    assert m["r"] > .70
    assert m == pytest.approx(ff.channel_metrics(b, a, rev)["green"])
    assert ff.grey_correlation(hi, lo, rev) == pytest.approx(m["r"])
    assert ff.grey_correlation(lo, hi, fwd) == pytest.approx(m["r"])


def test_four_corner_marks_identify_an_enlargement():
    img = np.repeat(noise(150, 150)[:, :, None], 3, axis=2)
    h = dict(_context_pair(), image_a="detail", image_b="field", scale=1/3,
             region_a=[0, 0, 150, 150], region_b=[40, 20, 90, 70])
    left = {"page_image": "p.jpg", "box": [160, 0, 310, 150]}
    right = {"page_image": "p.jpg", "box": [0, 0, 150, 150]}
    corners = [[38, 18, 53, 33], [77, 18, 92, 33], [38, 57, 53, 72], [77, 57, 92, 72]]
    assert not ff.expected_view(img, img, h, left, dict(right, brackets=corners[:3]))
    marked = dict(right, brackets=corners)
    assert ff.expected_view(img, img, h, left, marked) == "magnification"
    # Rounding to page pixels can move an edge just beyond a quarter-width.
    assert ff.expected_view(img, img, dict(h, region_b=[40, 20, 81, 70]), left, marked) == "magnification"
    assert not ff.expected_view(img, img, dict(h, angle=90), left, marked)
    assert not ff.expected_view(img, img, dict(h, region_b=[5, 80, 55, 130]), left, marked)
    assert not ff.expected_view(img, img, h, dict(left, labels=[[230, 0, "WT"]]),
                                dict(marked, labels=[[65, 12, "KO"]]))


def test_adjacent_detail_requires_large_coverage_and_shared_axis():
    img = np.repeat(noise(240, 500)[:, :, None], 3, axis=2)
    meta = {"box": [0, 0, 500, 240], "page_image": "p.jpg"}
    h = dict(_context_pair(), scale=3, region_a=[70, 152, 130, 212], region_b=[190, 40, 370, 220])
    assert ff.expected_view(img, img, h, meta, meta) == "magnification"
    for change in ({"image_b": "other"}, {"scale": 2}, {"angle": 5}, {"mirrored": True},
                   {"region_b": [190, 160, 250, 220]}, {"region_b": [190, 0, 370, 140]}):
        assert not ff.expected_view(img, img, dict(h, **change), meta, meta)


@needs_cv2
@pytest.mark.parametrize("vertical", [False, True])
def test_panel_retry_and_explanation(tmp_path, monkeypatch, vertical):
    """Two independent repeated fields separated by a white gutter, with different offsets."""
    left, right = noise(200, 240), noise(200, 240, 1)
    gap = np.full((200, 10), 255, np.uint8)
    strip = np.hstack([left, gap, right, gap, left, gap, np.roll(right, 12, axis=1)])
    if vertical:
        strip = strip.T
    Image.fromarray(strip).save(tmp_path / "strip.png")
    parent = {"image_a": "strip.png", "image_b": "strip.png", "detector": "grey", "inliers": 60,
              "region_a": [0, 0, 380, 200], "region_b": [500, 0, 880, 200],
              "matrix": [[1, 0, 500], [0, 1, 0]], "scale": 1, "angle": 0, "mirrored": False}
    if vertical:
        parent.update(region_a=[0, 0, 200, 380], region_b=[0, 500, 200, 880],
                      matrix=[[1, 0, 0], [0, 1, 500]])
    monkeypatch.setattr(ff, "_matches", lambda _: [parent])
    out = tmp_path / "out"
    rows = ff.write_report(tmp_path, out)["shown_twice"]
    assert parent["review_group"] == "review"
    page = (out / "report.md").read_text()
    assert "Excluded matches" in page
    assert "0 of 3 channels passed" in page
    assert sorted(round(m["matrix"][int(vertical)][2]) for m in rows
                  if m["review_group"] == "priority") == [500, 512]


@given(st.integers(0, 30), st.integers(0, 30))
def test_no_panel_split_without_internal_gutter(left, right):
    image = np.pad(noise(), ((0, 0), (left, right)), constant_values=255)
    assert not ff._panel_boxes(image, [0, 0, image.shape[1], 160], False)


def test_panel_retry_with_blue_fields_and_channel_cue_keeps_overlay_out_of_report():
    """A component can match the merged view even in all three compressed channels."""
    img = np.zeros((120, 240, 3), dtype=np.uint8)
    img[:, :120, 2] = noise(120, 120)
    img[:, 120:] = img[:, :120]
    img[:, 120:, 1] = noise(120, 120, 1) // 12
    h = dict(_context_pair(), panel_of=1)
    h["channels"] = ff.channel_metrics(img, img, h)
    meta = {"page_image": "page", "box": [0, 0, 240, 120], "cues": ["channels"]}
    assert ff.expected_view(img, img, h, meta, meta) == "channels"
    assert not ff.expected_view(img, img, h, meta, dict(meta, cues=[]))
    meta["labels"] = [[60, 14, "2 h"], [180, 14, "8 h"]]
    assert not ff.expected_view(img, img, h, meta, meta)


@given(st.integers(1, 12).filter(lambda n: n != 9))
def test_caption_after_pdf_control_character(n):
    assert "channels" in ff.figure_cues("body" + chr(n) + "Fig. 2. Multicolour immunofluorescence")
    assert not ff.figure_cues("body text mentions Fig. 2. Multicolour immunofluorescence")


@pytest.mark.parametrize("scale, x, y", [(1, 120, 20), (1, 120, 120), (2, 120, 20), (2, 300, 25)])
def test_sparse_channel_overlay(scale, x, y):
    """Synthetic field with known extra signal only in the merged panel."""
    field = np.zeros((80, 80, 3), dtype=np.uint8)
    field[..., 2] = noise(80, 80) // 3
    field[..., 1] = noise(80, 80, 2) // 6
    merge = field.copy()
    merge[30:46, 30:46, 0] = 160
    img = np.zeros((240, x + 180, 3), dtype=np.uint8)
    img[20:100, 20:100] = field
    img[y:y+80*scale, x:x+80*scale] = merge.repeat(scale, 0).repeat(scale, 1)
    h = dict(_context_pair(), scale=scale, region_b=box(y, x, 80*scale, 80*scale),
             matrix=[[scale, 0, x-20*scale], [0, scale, y-20*scale]])
    h["channels"] = ff.channel_metrics(img, img, h)
    meta = {"page_image": "page", "box": [0, 0, img.shape[1], 240], "cues": ["channels"]}
    assert ff.expected_view(img, img, h, meta, meta) == "channels"
    assert not ff.expected_view(img, img, h, meta, dict(meta, cues=[]))
    for change in ({"image_b": "other"}, {"mirrored": True}, {"angle": 90}):
        assert not ff.expected_view(img, img, dict(h, **change), meta, meta)
    meta["labels"] = [[60, 14, "WT"], [x+40*scale, y-6, "KO"]]
    assert not ff.expected_view(img, img, h, meta, meta)


@pytest.mark.parametrize("gain", [1, 2])
def test_dark_repeat_or_exposure_change_is_not_a_merge(gain):
    field = np.zeros((120, 120, 3), dtype=np.uint8)
    field[..., 2] = noise(120, 120) // 4
    field[25:45, 25:45, 0] = 35
    img = np.hstack([field, field*gain])
    h = _context_pair()
    h["channels"] = ff.channel_metrics(img, img, h)
    meta = {"page_image": "page", "box": [0, 0, 240, 120], "cues": ["channels"]}
    assert not ff.expected_view(img, img, h, meta, meta)


def fluorescence_grid(dx, dy, mode="overlap"):
    """Independent synthetic fields with the same broad bands and a known crop offset."""
    rng = np.random.default_rng(172)
    y, x = np.indices((260, 260))
    def field():
        return (30 + 25*np.sin(y/11) + rng.integers(0, 50, x.shape)).astype(np.uint8)
    a = field()
    panels = [a[:160, :160], field()[:160, :160], field()[:160, :160]]
    if mode == "overlap":
        panels[1] = a[dy:dy+160, dx:dx+160]
    elif mode == "ambiguous":
        panels[1], panels[2] = a[dy:dy+160, dx:dx+160], a[30:190, 10:170]
    elif mode == "overlay":
        panels[1] = panels[0]
    grid = np.full((180, 520, 3), 255, np.uint8)
    for i, panel in enumerate(panels):
        crop = grid[10:170, 10+i*170:170+i*170]
        crop[:] = 0
        crop[..., 2] = panel
    if mode == "overlay":
        grid[50:100, 200:250, 1] = 180
    return grid


@needs_cv2
@settings(max_examples=5, deadline=None)
@given(dx=st.integers(30, 60), dy=st.integers(20, 56))
def test_blue_detail_translation(dx, dy):
    """The fixture's second field starts 170 px right and samples (dx, dy) further in."""
    match, = ff._detail_matches("grid.png", fluorescence_grid(dx, dy))
    np.testing.assert_array_equal(match["matrix"], [[1, 0, 170-dx], [0, 1, -dy]])
    assert np.subtract(match["region_b"], match["region_a"]).tolist() == [170-dx, -dy]*2


@needs_cv2
@pytest.mark.parametrize("mode", ["independent", "overlay", "ambiguous"])
def test_blue_detail_negatives(mode):
    assert not list(ff._detail_matches("grid.png", fluorescence_grid(48, 35, mode)))


@needs_cv2
def test_blue_detail_report(tmp_path, monkeypatch):
    """A translated field must be reported without claiming a RANSAC fit."""
    folder = tmp_path / "paper"
    folder.mkdir()
    Image.fromarray(fluorescence_grid(48, 35)).save(folder / "grid.png")
    (folder / "figures.json").write_text(json.dumps({"grid.png": {"cues": ["channels"]}}))
    monkeypatch.setattr(ff, "shared_regions", lambda *_: [])
    ff.write_report(folder, tmp_path)
    assert "Blue detail" in (tmp_path / "report.md").read_text()
    monkeypatch.setattr(ff, "_detail_control", lambda *_: 1.0)
    ff.write_report(folder, tmp_path)
    page = (tmp_path / "report.md").read_text()
    assert "Blue detail" in page and "0.50" in page
    assert "of 3 channels passed" not in page


@needs_cv2
def test_layered_blue_field_uses_detail_controls():
    """Smooth bands survive horizontal shifts. Independent speckles within them do not."""
    grid = fluorescence_grid(45, 30)
    y, x = np.indices((200, 210))
    layer = 58 + 44*np.sin(y/12) + np.random.default_rng(83).integers(0, 32, x.shape)
    grid[10:170, 10:170, 2] = layer[:160, :160]
    grid[10:170, 180:340, 2] = layer[30:190, 45:205]
    match, = ff._detail_matches("grid.png", grid)
    metrics = ff.channel_metrics(grid, grid, match)
    assert metrics["blue"]["control"] > .5
    assert match["detail_control"] < .2
    assert ff.review_group(grid, grid, match, metrics, False) == "priority"


@needs_cv2
def test_periodic_blue_detail_fails_shift_control():
    """A periodic texture repeats after 20 px even if the unfiltered score looks good."""
    tile = noise(20, 20).astype(np.float32)
    field = np.tile(tile, (5, 5))
    assert ff._detail_control(field, field) == pytest.approx(1)
    match = dict(identity_pair(), detector="blue_detail", detail_r=1., detail_control=1.)
    rgb = np.repeat(field[..., None], 3, axis=2)
    metrics = {k: {"r": .95, "control": .1} for k in ("red", "green", "blue")}
    assert ff.review_group(rgb, rgb, match, metrics, False) == "review"


@needs_cv2
def test_unmeasurable_detail_shifts_stay_missing():
    a = np.zeros((80, 80), dtype=np.float32)
    a[:10] = 80
    assert ff._detail_control(a, a) is None
    match = dict(identity_pair(), detector="blue_detail", detail_r=1., detail_control=None)
    metrics = {k: {"r": .95, "control": .1} for k in ("red", "green", "blue")}
    rgb = np.zeros((120, 120, 3), dtype=np.uint8)
    assert ff.review_group(rgb, rgb, match, metrics, False) == "review"


@needs_cv2
def test_unmeasurable_corners_do_not_count_as_baseline():
    """A central cross supplies detail only between the four corner templates."""
    grid = fluorescence_grid(42, 30)
    grid[:, 350:] = 255
    grid[10:171, 350:511] = (0, 0, 60)
    grid[100, 350:511, 2] = 94
    grid[10:171, 430, 2] = 94
    # Put the low-texture field first so its corners supply the templates.
    grid = np.roll(grid, 180, axis=1)
    assert not list(ff._detail_matches("grid.png", grid))


@needs_cv2
def test_centred_copy_does_not_hide_distinct_translation():
    grid = fluorescence_grid(45, 30)
    copy = grid[:, :170].copy()
    copy[80:85, 80:85, 0] = 170
    match, = ff._detail_matches("grid.png", np.hstack((grid, copy)))
    assert match["matrix"] == [[1, 0, 125], [0, 1, -30]]
