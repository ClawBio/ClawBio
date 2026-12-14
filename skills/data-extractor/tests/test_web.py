"""In-process web tests. No listener or vision API is needed."""

import io
import subprocess
import sys
from pathlib import Path
from unittest.mock import AsyncMock, Mock

import pytest
from hypothesis import given, settings, strategies as st

from clawbio import cli

pytest.importorskip("fastapi")
pytest.importorskip("python_multipart")
pytest.importorskip("httpx2")
uvicorn = pytest.importorskip("uvicorn")

from fastapi.testclient import TestClient
from PIL import Image
from starlette.datastructures import Headers, UploadFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import data_extractor
from data_extractor_core.models import DataSeries, ExtractedData, PlotType
from web import server


@pytest.mark.parametrize("options", [[], ["--host", "0.0.0.0", "--port", "9012"]])
def test_runner_forwards_web_without_input(monkeypatch, tmp_path, options):
    run = Mock(return_value=subprocess.CompletedProcess([], 0, "", ""))
    monkeypatch.setattr(cli.subprocess, "run", run)
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(tmp_path / "audit.jsonl"))
    args = ["--web", *options]
    monkeypatch.setattr(sys, "argv", ["clawbio", "run", "data-extract", "--output", str(tmp_path), *args])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 0
    cmd = run.call_args.args[0]
    assert "--input" not in cmd
    assert cmd[-len(args):] == args


@pytest.mark.parametrize("args", [[], ["--host", "localhost"], ["--web", "stray"]])
def test_runner_rejects_missing_input_or_stray_value(monkeypatch, tmp_path, args):
    run = Mock()
    monkeypatch.setattr(cli.subprocess, "run", run)
    monkeypatch.setenv("CLAWBIO_AUDIT_LOG", str(tmp_path / "audit.jsonl"))
    result = cli.run_skill("data-extract", output_dir=str(tmp_path), extra_args=args)
    assert not result["success"]
    if "--web" not in args:
        assert "No input provided" in result["stderr"]
    run.assert_not_called()


@pytest.mark.parametrize(("options", "host", "port"), [
    ([], "127.0.0.1", 8765),
    (["--host", "0.0.0.0", "--port", "9012"], "0.0.0.0", 9012),
])
def test_web_launch(monkeypatch, options, host, port):
    run = Mock()
    monkeypatch.setattr(uvicorn, "run", run)
    monkeypatch.setattr(sys, "argv", ["data_extractor.py", "--web", *options])
    data_extractor.main()
    run.assert_called_once_with(server.app, host=host, port=port)


def test_launch_keeps_positional_port(monkeypatch):
    run = Mock()
    monkeypatch.setattr(uvicorn, "run", run)
    server.launch(9012)
    run.assert_called_once_with(server.app, host="127.0.0.1", port=9012)


def image_bytes(color="red", size=(2, 2), fmt="PNG"):
    buf = io.BytesIO()
    Image.new("RGB", size, color).save(buf, format=fmt, optimize=True)
    return buf.getvalue()


def upload(client, content):
    return client.post("/api/upload-image", files={"file": ("figure.png", content, "image/png")})


def extract(client, image_id):
    return client.post("/api/extract-image-region", json={"image_id": image_id})


def digitize(fig):
    result = ExtractedData(
        figure_id=fig.figure_id, plot_type=PlotType.BAR,
        series=[DataSeries(x_values=["A"], y_values=[1.0])],
    )
    return [result], []


@pytest.fixture
def client(monkeypatch):
    monkeypatch.setattr(server, "images_store", {})
    monkeypatch.setattr(server, "digitize_figure", AsyncMock(side_effect=digitize))
    with TestClient(server.app) as client:
        yield client


def test_upload_limits_preserve_existing_record(client, monkeypatch):
    content = image_bytes()
    monkeypatch.setattr(server, "MAX_IMAGES", 1)
    monkeypatch.setattr(server, "MAX_IMAGE_BYTES", len(content))
    monkeypatch.setattr(server, "MAX_IMAGE_PIXELS", 4)
    response = upload(client, content)
    assert response.status_code == 200
    image_id = response.json()["image_id"]
    assert client.get(f"/api/image/{image_id}").content == content

    # Input overflow is rejected even when the bytes cannot be decoded.
    assert upload(client, b"x" * (len(content) + 1)).status_code == 413
    # A 1x1 BMP fits the upload limit but expands when saved as PNG.
    bmp = image_bytes(size=(1, 1), fmt="BMP")
    monkeypatch.setattr(server, "MAX_IMAGE_BYTES", len(bmp))
    assert upload(client, bmp).status_code == 413
    assert client.get(f"/api/image/{image_id}").content == content


def test_upload_reads_only_one_byte_past_limit(client, monkeypatch):
    monkeypatch.setattr(server, "MAX_IMAGE_BYTES", 10)
    read = AsyncMock(return_value=b"x" * 11)
    monkeypatch.setattr(UploadFile, "read", read)
    assert upload(client, b"x" * 100).status_code == 413
    read.assert_awaited_once_with(11)


@settings(max_examples=12, deadline=None)
@given(width=st.integers(1, 8), height=st.integers(1, 8))
def test_pixel_limit_before_eviction(width, height):
    with pytest.MonkeyPatch.context() as patch, TestClient(server.app) as client:
        patch.setattr(server, "images_store", {})
        patch.setattr(server, "MAX_IMAGES", 1)
        patch.setattr(server, "MAX_IMAGE_PIXELS", width * height)
        first = upload(client, image_bytes(size=(width, height)))
        assert first.status_code == 200
        assert upload(client, image_bytes(size=(width + 1, height))).status_code == 413
        assert client.get("/api/image/" + first.json()["image_id"]).status_code == 200


def edit(client, image_id, **changes):
    request = dict(image_id=image_id, result_index=0, series_index=0,
                   point_index=0, field="y_values", value=7)
    return client.patch("/api/edit-cell", json={**request, **changes})


def test_duplicate_preserves_results_and_fifo_eviction(client, monkeypatch):
    monkeypatch.setattr(server, "MAX_IMAGES", 2)
    first = upload(client, image_bytes()).json()["image_id"]
    figure = extract(client, first).json()[0]["figure_id"]
    second = upload(client, image_bytes("blue")).json()["image_id"]
    assert upload(client, image_bytes()).json()["image_id"] == first
    assert edit(client, first).status_code == 200
    assert client.get(f"/api/figure-image/{figure}").status_code == 200

    third = upload(client, image_bytes("green")).json()["image_id"]
    assert list(server.images_store) == [second, third]
    assert client.get(f"/api/image/{first}").status_code == 404
    assert client.get(f"/api/figure-image/{figure}").status_code == 404
    assert edit(client, first).status_code == 404


@pytest.mark.parametrize("limit", ["MAX_FIGURES", "MAX_RESULTS"])
def test_capacity_keeps_indices_and_skips_digitization(client, monkeypatch, limit):
    monkeypatch.setattr(server, limit, 2)
    image_id = upload(client, image_bytes()).json()["image_id"]
    assert extract(client, image_id).status_code == 200
    assert edit(client, image_id).status_code == 200
    assert extract(client, image_id).status_code == 200
    assert extract(client, image_id).status_code == 409
    assert server.digitize_figure.await_count == 2
    record = server.images_store[image_id]
    assert len(record.figures) == 2
    assert [r.series[0].y_values for r in record.results] == [[7], [1]]


@pytest.mark.parametrize("overflow", ["panels", "results", "failure"])
def test_failed_or_oversized_batch_is_atomic(client, monkeypatch, overflow):
    monkeypatch.setattr(server, "MAX_FIGURES", 1)
    monkeypatch.setattr(server, "MAX_RESULTS", 1)
    image_id = upload(client, image_bytes()).json()["image_id"]

    def batch(fig):
        if overflow == "failure":
            raise RuntimeError("failed")
        results, _ = digitize(fig)
        return (results, [fig]) if overflow == "panels" else (results * 2, [])

    server.digitize_figure.side_effect = batch
    assert extract(client, image_id).status_code == (500 if overflow == "failure" else 409)
    record = server.images_store[image_id]
    assert not record.figures and not record.results


def test_capacity_rechecked_after_digitization(client, monkeypatch):
    monkeypatch.setattr(server, "MAX_RESULTS", 1)
    image_id = upload(client, image_bytes()).json()["image_id"]

    async def finish_another_request_first(fig):
        server.digitize_figure.side_effect = digitize
        await server.extract_image_region(server.ImageRegionRequest(image_id=image_id))
        return digitize(fig)

    server.digitize_figure.side_effect = finish_another_request_first
    assert extract(client, image_id).status_code == 409
    record = server.images_store[image_id]
    assert len(record.figures) == len(record.results) == 1


def test_eviction_and_reupload_during_extraction(client, monkeypatch):
    monkeypatch.setattr(server, "MAX_IMAGES", 1)
    image_id = upload(client, image_bytes()).json()["image_id"]

    async def replace_image(fig):
        for color in ("blue", "red"):
            file = UploadFile(io.BytesIO(image_bytes(color)), headers=Headers({"content-type": "image/png"}))
            await server.upload_image(file)
        return digitize(fig)

    server.digitize_figure.side_effect = replace_image
    assert extract(client, image_id).status_code == 404
    record = server.images_store[image_id]
    assert not record.figures and not record.results


@pytest.mark.parametrize("index", ["result_index", "series_index", "point_index"])
@pytest.mark.parametrize("value", [-1, 1])
def test_edit_bounds(client, index, value):
    image_id = upload(client, image_bytes()).json()["image_id"]
    assert extract(client, image_id).status_code == 200
    assert edit(client, image_id, **{index: value}).status_code == 404
    assert edit(client, image_id, field="name").status_code == 400
    series = server.images_store[image_id].results[0].series[0]
    assert series.y_values == [1]
    assert edit(client, image_id).status_code == 200
    assert series.y_values == [7]
