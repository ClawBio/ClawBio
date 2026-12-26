"""Find overlapping microscopy fields in a PDF or open-access PMC paper."""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import re
import shlex
import sys
from itertools import chain, combinations
from pathlib import Path
from urllib.parse import quote

import numpy as np
from PIL import Image, UnidentifiedImageError
from scipy import ndimage

_ROOT = Path(__file__).resolve().parents[2]
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import (
    generate_report_footer,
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

SKILL_DIR = Path(__file__).resolve().parent
DEMO = SKILL_DIR / "demo" / "synthetic_tissue.png"


def load_grey(path: Path | str) -> np.ndarray:
    try:
        with Image.open(path) as im:
            return np.asarray(im.convert("L"))
    except (UnidentifiedImageError, OSError) as exc:
        raise ValueError(f"{Path(path).name}: not a readable image") from exc


def _sift(g: np.ndarray) -> tuple[np.ndarray, np.ndarray | None]:
    import cv2
    kp, des = cv2.SIFT_create(nfeatures=20000).detectAndCompute(np.ascontiguousarray(g), None)
    return np.float32([k.pt for k in kp]).reshape(-1, 2), des


def _overlap(a: list[int], b: list[int], *, iou=False) -> float:
    """Intersection over the smaller box or over the union."""
    w = min(a[2], b[2]) - max(a[0], b[0])
    h = min(a[3], b[3]) - max(a[1], b[1])
    areas = [(r - x) * (t - y) for x, y, r, t in (a, b)]
    intersection = max(w, 0) * max(h, 0)
    return intersection / max(sum(areas) - intersection if iou else min(areas), 1)


def shared_regions(images: dict[str, np.ndarray], min_inliers: int = 20, ratio: float = 0.75,
                   max_white: float = 0.5, min_side: int = 48, models: int = 8) -> list[dict]:
    """Regions shown twice, across two images or within one, even resized, turned, mirrored left-right
    or recoloured: SIFT keypoints (Lowe 2004), ratio-test matches, then repeated RANSAC similarity fits
    (Fischler & Bolles 1981) so one pair of figures can share several panels. Labels, axes, charts and
    scale bars repeat honestly in every figure of a paper, so a region that is mostly page white, or
    thinner than `min_side`, does not count. Needs OpenCV (the figure-forensics extra)."""
    import cv2
    names = sorted(images)  # output must not depend on input order
    plain = {n: _sift(images[n]) for n in names}
    flipped = {n: _sift(images[n][:, ::-1]) for n in names}
    matcher = cv2.BFMatcher(cv2.NORM_L2)
    found = []
    for i, a in enumerate(names):
        for b in names[i:]:
            ga, gb, same = images[a], images[b], a == b
            for mirror in (False, True):
                (pa_all, da), (pb_all, db) = plain[a], (flipped if mirror else plain)[b]
                if da is None or db is None or len(db) < 3:
                    continue
                pairs = []
                for ms in matcher.knnMatch(da, db, k=3 if same else 2):
                    ms = [m for m in ms if not (same and not mirror and m.trainIdx == m.queryIdx)]
                    if len(ms) >= 2 and ms[0].distance < ratio * ms[1].distance:
                        pairs.append((ms[0].queryIdx, ms[0].trainIdx))
                if len(pairs) < min_inliers:
                    continue
                q, t = np.array(pairs).T
                pa, pb = pa_all[q], pb_all[t]
                for _ in range(models):
                    if len(pa) < min_inliers:
                        break
                    cv2.setRNGSeed(0)  # RANSAC samples at random; a rerun must give the same report
                    m, inl = cv2.estimateAffinePartial2D(pa, pb, method=cv2.RANSAC, ransacReprojThreshold=3.0,
                                                         maxIters=5000)
                    if m is None or inl.sum() < min_inliers:
                        break
                    inl = inl.ravel().astype(bool)
                    xa, xb = pa[inl], pb[inl].copy()
                    pa, pb = pa[~inl], pb[~inl]
                    if mirror:
                        xb[:, 0] = gb.shape[1] - 1 - xb[:, 0]
                    ra = [int(v) for v in (*np.floor(xa.min(0)), *np.ceil(xa.max(0)) + 1)]
                    rb = [int(v) for v in (*np.floor(xb.min(0)), *np.ceil(xb.max(0)) + 1)]
                    scale = float(np.hypot(m[0, 0], m[1, 0]))
                    white = max(float((g[r[1]:r[3], r[0]:r[2]] >= 250).mean()) for g, r in ((ga, ra), (gb, rb)))
                    if (not 0.25 <= scale <= 4 or min(ra[2] - ra[0], ra[3] - ra[1], rb[2] - rb[0], rb[3] - rb[1]) < min_side
                            or white > max_white or (same and _overlap(ra, rb) > 0)):
                        continue
                    mat = m.astype(np.float64)  # maps a's pixels to (mirrored) b's
                    if mirror:
                        mat[0] = [-mat[0, 0], -mat[0, 1], gb.shape[1] - 1 - mat[0, 2]]
                    if same and (ra[1], ra[0]) > (rb[1], rb[0]):
                        ra, rb, mat = rb, ra, cv2.invertAffineTransform(mat)
                    if any(f["image_a"] == a and f["image_b"] == b and _overlap(f["region_a"], ra) > 0.5
                           and _overlap(f["region_b"], rb) > 0.5 for f in found):
                        continue  # a weaker fit to a copy already found
                    scale = float(np.hypot(mat[0, 0], mat[1, 0]))
                    angle = np.arctan2(mat[1, 0], -mat[0, 0] if mirror else mat[0, 0])
                    found.append({"image_a": a, "region_a": ra, "image_b": b, "region_b": rb,
                                  "inliers": int(inl.sum()), "scale": round(scale, 3),
                                  "angle": round(float(np.degrees(angle)), 1),
                                  "mirrored": mirror, "matrix": np.round(mat, 4).tolist()})
    return sorted(found, key=lambda f: (-f["inliers"], f["image_a"], f["image_b"], f["region_a"]))


def pair_views(img_a: np.ndarray, img_b: np.ndarray, shared: dict) -> tuple[np.ndarray, np.ndarray]:
    """Sample B on the pixel grid of region A for fluorescence overlay checks."""
    x0, y0, x1, y1 = shared["region_a"]
    ay, ax = np.mgrid[y0:y1, x0:x1].astype(np.float64)
    m = np.asarray(shared["matrix"])
    bx, by = (m[i, 0] * ax + m[i, 1] * ay + m[i, 2] for i in (0, 1))
    planes = [img_b] if img_b.ndim == 2 else [img_b[..., c] for c in range(img_b.shape[2])]
    aligned = [ndimage.map_coordinates(q.astype(np.float64), [by, bx], order=1, cval=255) for q in planes]
    aligned = aligned[0] if img_b.ndim == 2 else np.stack(aligned, axis=-1)
    return img_a[y0:y1, x0:x1], np.clip(np.round(aligned), 0, 255).astype(np.uint8)


def _mask_labels(image):
    """Exclude high-contrast lettering from measurements only."""
    high = image if image.ndim == 2 else image.max(axis=2)
    low = image if image.ndim == 2 else image.min(axis=2)
    result = image
    for ink, background in ((high >= 180, low < 90), (high < 90, low >= 180)):
        for vertical in (False, True):
            plane = ink.T if vertical else ink
            joined = ndimage.maximum_filter1d(plane, size=11, axis=1)
            groups, _ = ndimage.label(joined)
            for rows, cols in ndimage.find_objects(groups):
                h, w = rows.stop - rows.start, cols.stop - cols.start
                if not (6 <= h <= 80 and w >= 2 * h + 8):
                    continue
                # Require several separate, similarly tall strokes along one baseline.
                patch = plane[rows, cols]
                letters, _ = ndimage.label(patch, structure=np.ones((3, 3)))
                strokes = [box for box in ndimage.find_objects(letters)
                           if box[0].stop - box[0].start >= h / 2]
                if len(strokes) < 3 or sum(patch[box].mean() < .65 for box in strokes) < 2:
                    continue
                y, x = (cols, rows) if vertical else (rows, cols)
                if background[y, x].mean() < .5:
                    continue
                if result is image:
                    result = image.astype(np.float32)
                pad = max(3, h // 4)
                result[max(0, y.start-pad):y.stop+pad, max(0, x.start-pad):x.stop+pad] = np.nan
    return result


def _measurement_grid(a, b, shared):
    """Sample on the coarser pixel grid. Keep the reported transform in A-to-B order."""
    a, b = _mask_labels(a), _mask_labels(b)
    m = np.asarray(shared["matrix"], dtype=float)
    scale = float(np.linalg.norm(m[:, 0]))
    reverse = scale < 1
    if reverse:
        a, b = b, a
        m = np.linalg.inv(np.vstack([m, [0, 0, 1]]))[:2]
        scale = 1 / scale
    x0, y0, x1, y1 = shared["region_b" if reverse else "region_a"]
    y, x = np.mgrid[y0:y1, x0:x1].astype(float)
    bx, by = (u * x + v * y + t for u, v, t in m)
    # Low-pass the finer image before decimation, never across colour channels.
    sigma = (scale - 1) / 2
    if sigma >= 0.125:
        b = ndimage.gaussian_filter(b.astype(float), sigma, axes=(0, 1))
    return a[y0:y1, x0:x1], b, bx, by


def _supported(u, v, total):
    """Provisional coverage guard, not a count of independent observations."""
    return len(u) >= max(256, total / 4) and np.ptp(u) > 0 and np.ptp(v) > 0


def channel_metrics(a, b, shared):
    """Compare aligned channels with shifts of 20 pixels on the finer grid."""
    a, b, bx, by = _measurement_grid(a, b, shared)
    metrics = {}
    for i, name in enumerate(("red", "green", "blue")):
        left = a[..., i]

        def correlation(dx, dy, left=left, i=i):
            right = ndimage.map_coordinates(b[..., i], [by + dy, bx + dx], output=float,
                                            order=1, cval=255)
            keep = (left < 250) & (right < 250)
            u, v = left[keep], right[keep]
            r = float(np.corrcoef(u, v)[0, 1]) if _supported(u, v, left.size) else None
            return r, len(u)

        r, valid = correlation(0, 0)
        shifts = [correlation(dx, dy) for dx, dy in ((0, -20), (0, 20), (-20, 0), (20, 0))]
        values, counts = zip(*shifts)
        metrics[name] = {"r": r, "control": None if None in values else max(map(abs, values)),
                         "valid": valid, "total": left.size, "min_shift_valid": min(counts)}
    return metrics


def _bar_chart(img, region):
    """Look for four filled colour bars that end on a common baseline."""
    x, y, right, bottom = region
    crop = img[max(0, y-16):bottom+16, max(0, x-16):right+16]
    if (crop.min(axis=2) > 240).mean() < 0.25:
        return False
    labels, _ = ndimage.label(np.ptp(crop, axis=2) > 80)
    ends = []
    for i, (rows, cols) in enumerate(ndimage.find_objects(labels), 1):
        if (rows.stop - rows.start >= 8 and cols.stop - cols.start >= 5
                and (labels[rows, cols] == i).mean() >= 0.9):
            ends.append(rows.stop)
    return any(sum(abs(y - end) <= 2 for y in ends) >= 4 for end in ends)


def figure_cues(text):
    """Only use figure legends or short standalone panel labels as supporting evidence."""
    text = re.sub(r"[\x00-\x08\x0b\x0c]", "\n", text)
    lines = re.findall(r"(?im)^[ \t]*fig(?:ure|\.)[ \t]+S?\d+(?=[ \t|.:–—-])[^\n]*(?:\n(?!\s*Fig(?:ure|\.)\s)\S[^\n]*){0,16}", text)
    lines += re.findall(r"(?im)^[ \t]*(?:enlarged|merged?|(?:[\w-]+[ \t]+){0,3}DAPI|inset|zoom)[ \t]*\r?$", text)
    body = " ".join(" ".join(lines).split()).lower()
    patterns = {
        "inset": r"\binsets?\b",
        "magnification": r"\b(?:enlarg\w*|(?:higher|different|high) magnifications?|zoom\w*|insets?)\b",
        "channels": r"\b(?:merged?|dapi|channels?|counterstain\w*|immunostain\w*|immunofluorescence)\b",
        "drawing": r"\b(?:schem\w*|diagram\w*|illustration\w*)\b",
    }
    return [k for k, pattern in patterns.items() if re.search(pattern, body)]


def _panel_labels(textpage, height):
    """Locate short experimental labels in the text layer, in printed page pixels."""
    labels = []
    pattern = r"(?i)\b(?:\d+(?:\.\d+)?[ \t]*(?:h|hr|hours?|min|days?|weeks?|months?)|control|ctrl|vehicle|treated|untreated|scramble|sham|WT|KO)\b"
    text = textpage.get_text_range()
    if len(text) != textpage.count_chars():
        return labels
    for m in re.finditer(pattern, text):
        start_of_line = text.rfind("\n", 0, m.start()) + 1
        if len(text[start_of_line:start_of_line+48].partition("\n")[0].strip()) > 45:
            continue
        start = textpage.get_charbox(m.start())
        end = textpage.get_charbox(m.end()-1)
        labels.append([round((start[0]+end[2])*PAGE_SCALE/2),
                       round((height-start[1])*PAGE_SCALE), m.group()])
    return labels


def _bracketed(meta, x, y, w, h):
    """Four separate PDF corner marks must frame the small matched field."""
    marks = meta.get("brackets", ())
    if len(marks) < 4:
        return False
    return all(any(abs(mark[2*i] - (x + (i-.5)*w)) <= .25*w + 1
                   and abs(mark[2*j+1] - (y + (j-.5)*h)) <= .25*h + 1
                   and mark[2]-mark[0] < .5*w and mark[3]-mark[1] < .5*h
                   for mark in marks)
               for i in (0, 1) for j in (0, 1))


def _sparse_overlay(a, b, match, crops):
    """Look for extra fluorescence on a dark field with a shared spatial signal."""
    if any(np.median(im.max(axis=2)) >= 90 for im in crops):
        return False
    stable = {i for i, name in enumerate(("red", "green", "blue"))
              if (c := match["channels"][name])["r"] is not None and c["control"] is not None
              and c["r"] >= .90 and c["r"] - c["control"] >= .40}
    if not stable:
        return False
    left, right = pair_views(a, b, match)
    valid = (left.min(axis=2, keepdims=True) < 90) & (right.min(axis=2, keepdims=True) < 90)
    for base, merged in ((left, right), (right, left)):
        # Ignore white annotations and require a local gain with little reverse loss.
        delta = merged.astype(np.int16) - base
        added = ((base < 40) & (delta > 40) & valid).mean((0, 1))
        lost = ((merged < 40) & (delta < -40) & valid).mean((0, 1))
        for i in range(3):
            if added[i] > .012 and added[i] > 4 * lost[i] and any(
                    j != i and added[j] < .012 for j in stable):
                return True
    return False


def expected_view(a, b, match, left, right):
    """Context can demote a priority fit, never promote an unverified alignment."""
    def position(im, region, meta):
        x, y, r, t = region
        l, top, u, v = meta["box"]
        sx, sy = (u-l)/im.shape[1], (v-top)/im.shape[0]
        cx, cy = l+(x+r)*sx/2, top+(y+t)*sy/2
        # Look just above this field. Ambiguous labels do not establish a condition.
        labels = {label for px, py, label in meta.get("labels", [])
                  if abs(px-cx) <= (r-x)*sx*(1.25 if label[0].isdigit() else 0.5)
                  and 0 <= top+y*sy-py <= 40}
        return cx, cy, (r-x)*sx, (t-y)*sy, next(iter(labels)) if len(labels) == 1 else None

    if not left.get("box") or not right.get("box"):
        return None
    x, y, w, h, label = position(a, match["region_a"], left)
    u, v, width, height, other = position(b, match["region_b"], right)
    if label and other and label.casefold() != other.casefold():
        match["different_labels"] = [label, other]
        return None
    if match["mirrored"] or abs(match["angle"]) > 2:
        return None
    cues = set(left.get("cues", ())) & set(right.get("cues", ()))
    crops = [im[j:t, i:r] for im, (i,j,r,t) in ((a, match["region_a"]), (b, match["region_b"]))]
    def drawing(im):
        # Large, nearly constant, light coloured fills. Dark microscopy backgrounds do not count.
        flat = np.ptp(np.stack([im[:-2,:-2], im[2:,:-2], im[:-2,2:]]), axis=0).max(2) <= 3
        return (flat & (im[:-2,:-2].mean(2) > 100)).mean() > 0.30
    if "drawing" in cues and all(drawing(im) for im in crops):
        return "illustration"
    if not left.get("page_image") or left["page_image"] != right.get("page_image"):
        return None
    zoom = max(match["scale"], 1/match["scale"])
    same_image = match["image_a"] == match["image_b"]
    if zoom > 2:
        field = (left, x, y, w, h) if w*h < width*height else (right, u, v, width, height)
        if _bracketed(*field):
            return "magnification"
        # A full-height or full-width detail next to its source in a composite figure.
        l, top, r, bottom = left["box"]
        side_by_side = max(h, height) >= (bottom-top)/2 and abs(y-v) <= max(h, height)/2
        stacked = max(w, width) >= (r-l)/2 and abs(x-u) <= max(w, width)/2
        if same_image and (side_by_side or stacked):
            return "magnification"
    # A component and a merge may occupy adjacent diagonal cells in a panel grid.
    aligned = abs(x-u) <= .5*min(w,width) or abs(y-v) <= .5*min(h,height)
    dx, dy = abs(x-u)/max(w, width), abs(y-v)/max(h, height)
    if (same_image and "channels" in cues and zoom <= 2 and (min(dx, dy) <= .5 or max(dx, dy) <= 1.5)
            and _sparse_overlay(a, b, match, crops)):
        return "channels"
    # A boxed inset can sit at a corner of a larger field, off its centre line.
    inset = "inset" in cues and same_image
    if not inset and not aligned:
        return None
    if "magnification" in cues and zoom >= 1.4:
        return "magnification"
    if "channels" in cues and .95 <= match["scale"] <= 1.05 and match["image_a"] == match["image_b"]:
        # A blue component and its merge can still agree across RGB after compression.
        if "panel_of" in match and all(_blue_rich(im) for im in crops):
            return "channels"
        means = [im.mean((0,1)) for im in crops]
        corr = [c["r"] for c in match["channels"].values()]
        if any(r is not None and r >= .85 for r in corr) and any(
                (r is None or r < .8) and abs(m-n) >= 15 for r,m,n in zip(corr,*means)):
            return "channels"
    return None


def _panel_boxes(plane, region, vertical):
    """Extend partial panels to the next white gutter along a row or column."""
    x, y, r, t = region
    if vertical:
        plane, x, y, r, t = plane.T, y, x, t, r
    white = (plane[y:t] >= 245).mean(axis=0) >= 0.95
    edges = np.flatnonzero(np.diff(np.r_[0, white, 0])).reshape(-1, 2)
    gaps = [(l, h) for l, h in edges.tolist() if h - l >= 3]
    boxes = []
    for left, right in zip([0] + [h for _, h in gaps], [l for l, _ in gaps] + [len(white)]):
        if min(right, r) - max(left, x) < 48:
            continue
        # Keep labels and frames near the edges out of the second feature search.
        dx, dy = (right - left) // 10, (t - y) // 10
        box = [left + dx, y + dy, right - dx, t - dy]
        boxes.append([box[1], box[0], box[3], box[2]] if vertical else box)
    return boxes if len(boxes) > 1 else []


def _panel_matches(a, b, parent):
    """Retry corresponding panels in a translated strip, once per original fit."""
    if parent["mirrored"] or abs(parent["angle"]) > 5 or abs(parent["scale"] - 1) > 0.05:
        return
    planes = [im[:, :, 2] if parent["detector"] == "blue" else np.asarray(Image.fromarray(im).convert("L"))
              for im in (a, b)]
    same = parent["image_a"] == parent["image_b"]
    for vertical in (False, True):
        left, right = [_panel_boxes(im, parent["region_" + k], vertical) for im, k in zip(planes, "ab")]
        if not left or len(left) != len(right):
            continue
        for ra, rb in zip(left, right):
            if same and _overlap(ra, rb):
                continue
            crops = {k: im[y:t, x:r] for k, im, (x, y, r, t) in zip("ab", planes, (ra, rb))}
            for m in shared_regions(crops):
                if m["image_a"] == m["image_b"] or m["mirrored"]:
                    continue
                # Convert the crop transform and both boxes to embedded-image coordinates.
                matrix = np.array(m["matrix"])
                matrix[:, 2] += rb[:2] - matrix[:, :2] @ ra[:2]
                for k, box in zip("ab", (ra, rb)):
                    m["image_" + k] = parent["image_" + k]
                    key = "region_" + k
                    m[key] = (np.array(m[key]) + box[:2] * 2).tolist()
                yield dict(m, matrix=matrix.round(4).tolist(), detector=parent["detector"])


def _passing_channels(metrics):
    return sum(c["r"] >= 0.8 and c["r"] - c["control"] >= 0.4
               for c in metrics.values() if None not in c.values())


def review_group(a, b, shared, metrics, schematic):
    """Provisional display rules. Keep all detections in the raw output."""
    if schematic:
        return "illustration"
    pairs = [(c["r"], c["control"]) for c in metrics.values() if None not in c.values()]
    regions = [(a, shared["region_a"]), (b, shared["region_b"])]
    crops = [im[y:t, x:r] for im, (x, y, r, t) in regions]
    if (len(pairs) == 3 and sum(abs(r) < 0.75 for r, _ in pairs) >= 2
            and all(abs(r) < 0.75 or abs(r) - c <= 0.1 for r, c in pairs)
            and all(_bar_chart(*v) for v in regions)):
        return "chart"
    if (len(pairs) == 3 and all(c >= 0.6 and abs(r - c) <= 0.1 for r, c in pairs)
            and all((im.mean(axis=2) > 220).mean() > 0.2 and (im.max(axis=2) < 50).mean() > 0.2 for im in crops)):
        return "layout"
    def white_edge(im):
        # A rectangular photograph may have a blank frame around it.
        white = im.min(axis=2) >= 250
        bounds = ndimage.find_objects((~white).astype(np.uint8))
        if not bounds:
            return True
        mask = white[bounds[0]]
        return np.concatenate([mask[0], mask[-1], mask[:, 0], mask[:, -1]]).mean() >= 0.30

    if all(white_edge(im) for im in crops):
        return "margin"
    if shared.get("detector") == "blue_detail":
        blue = metrics["blue"]
        if (blue["r"] is not None and blue["control"] is not None
                and blue["r"] >= .90 and blue["r"] > blue["control"]
                and shared["detail_control"] is not None
                and shared["detail_r"] - shared["detail_control"] >= .50):
            return "priority"
        return "review"
    if _passing_channels(metrics) >= 2:
        return "priority"
    if shared["inliers"] >= 100 and any(r >= 0.90 and r - c >= 0.50 for r, c in pairs):
        grey = [np.asarray(Image.fromarray(im).convert("L")) for im in (a, b)]
        grey_r = grey_correlation(*grey, shared)
        shared["grey_r"] = grey_r
        if grey_r is not None and grey_r >= 0.90:
            return "priority"
    blue = metrics.get("blue", {})
    if (shared.get("detector") == "blue" and shared["inliers"] >= 30
            and blue.get("r") is not None and blue.get("control") is not None
            and blue["r"] >= 0.90 and blue["r"] - blue["control"] >= 0.50):
        shared["blue_only"] = True
        return "priority"
    return "review"


def _channel_rows(metrics):
    def fmt(v):
        return "N/A" if v is None else f"{v:.3f}"
    for name, values in metrics.items():
        valid = f"{values['valid']} / {values['total']}" if "total" in values else "N/A"
        yield name.title(), fmt(values["r"]), fmt(values["control"]), valid, values.get("min_shift_valid", "N/A")


CONTROL_NOTE = ("Measurements exclude likely bright lettering on dark backgrounds and dark lettering on light backgrounds in both images. "
                "Shifted control is the largest absolute correlation after a 20 px shift left, right, up or down. "
                "Each Pearson correlation needs variation in both images and at least 256 valid pixel pairs covering "
                "at least 25% of the region. Both values must be below 250. N/A means insufficient data or variation.")


def grey_correlation(grey_a, grey_b, shared) -> float | None:
    """Check greyscale agreement for the single-channel exception."""
    left, b, bx, by = _measurement_grid(grey_a, grey_b, shared)
    right = ndimage.map_coordinates(b, [by, bx], output=float, order=1, cval=255)
    keep = (left < 250) & (right < 250)
    u, v = left[keep], right[keep]
    return float(np.corrcoef(u, v)[0, 1]) if _supported(u, v, keep.size) else None


IMAGE_TYPES = {".png", ".jpg", ".jpeg", ".tif", ".tiff"}
REVIEW_NOTE = "Check the labels and legends for a shared control, another magnification or a merged view. A match alone does not establish an error."
NO_MATCHES = ("No alignment met the report criteria. The check can miss regions less than 48 pixels wide or high. "
              "Image compression can also hide matches.")

def has_cv2() -> bool:
    import importlib.util
    return importlib.util.find_spec("cv2") is not None



def _blue_rich(rgb):
    return (rgb[:, :, 2].astype(np.int16) > rgb[:, :, :2].max(axis=2).astype(np.int16) + 40).mean() > 0.012


def _detail_summary(match):
    control = match["detail_control"]
    shifted = "unavailable" if control is None else f"{control:.3f}"
    return (f"Blue detail r = {match['detail_r']:.3f}, shifted control = {shifted}, "
            f"next pair r = {match['runner_up']:.3f}")


def _detail_control(a, b):
    """Shift within the matched tiles so controls cannot sample neighbouring panels."""
    scores = []
    for left, right in ((a, b), (a.T, b.T)):
        for x, y in ((left[20:], right[:-20]), (left[:-20], right[20:])):
            if x.std() == 0 or y.std() == 0:
                return None
            scores.append(abs(float(np.corrcoef(x.ravel(), y.ravel())[0, 1])))
    return max(scores)


def _detail_matches(name, rgb):
    """Find a distinctive translation between blue fluorescence panels separated by light gutters."""
    import cv2

    stats = cv2.connectedComponentsWithStats((rgb.min(2) < 200).astype(np.uint8))[2]
    fields = []
    for x, y, w, h, area in sorted(stats[1:].tolist(), key=lambda row: (row[1], row[0])):
        if min(w, h) < 128 or max(w, h) > 1024 or area < .95*w*h:
            continue
        # Trim frames and headings. Suppress detail around bright lettering.
        x, y = x+6, y+h//6
        crop = rgb[y:y+h-h//6-6, x:x+w-12]
        if not _blue_rich(crop) or np.median(crop.max(2)) >= 90:
            continue
        blue = crop[..., 2].astype(np.float32)
        if (crop[..., :2].max(2) > blue+40).mean() > .005:
            continue
        detail = blue - cv2.GaussianBlur(blue, (0, 0), 2)
        detail[cv2.dilate(crop.min(2), np.ones((9, 9), np.uint8)) > 120] = 0
        if detail.std() < 3:
            continue
        fields.append((x, y, detail))

    # Bound the quadratic search. Collapse near-centred copies (e.g. DAPI and merge).
    if not 3 <= len(fields) <= 36:
        return
    scores = []
    copies = set()
    for (i, (x, y, a)), (j, (u, v, b)) in combinations(enumerate(fields), 2):
        if i in copies or j in copies or max(abs(np.subtract(a.shape, b.shape))) > 6:
            continue
        h, w = np.minimum(a.shape, b.shape).tolist()

        def search(left, top, a=a, b=b, h=h, w=w):
            tile = a[top:top+h//2, left:left+w//2]
            if tile.std() < 3:
                return None
            response = cv2.matchTemplate(b, tile, cv2.TM_CCOEFF_NORMED)
            _, peak, _, (px, py) = cv2.minMaxLoc(response)
            if b[py:py+h//2, px:px+w//2].std() < 3:
                return None
            return peak, left, top, px, py

        centre = search(w//4, h//4)
        if centre and centre[0] >= .65 and abs(centre[3]-w//4) <= 8 and abs(centre[4]-h//4) <= 8:
            copies.add(j)
            continue
        corners = [search(l, t) for l in (0, a.shape[1]-w//2) for t in (0, a.shape[0]-h//2)]
        best = max((c for c in corners if c is not None), default=None)
        if best is None:
            continue
        peak, l, t, p, q = best
        ra = [x+l, y+t, x+l+w//2, y+t+h//2]
        rb = [u+p, v+q, u+p+w//2, v+q+h//2]
        scores.append((peak, i, j, max(abs(l-p)/w, abs(t-q)/h), ra, rb))

    ranked = sorted((s for s in scores if not copies.intersection(s[1:3])), reverse=True)
    if len(ranked) < 3:
        return
    peak, i, j, shift, ra, rb = ranked[0]
    other = ranked[1][0]
    if peak < .70 or peak-other < .25 or shift < .15:
        return

    def tile(index, box):
        x, y, detail = fields[index]
        l, t, r, b = box
        return detail[t-y:b-y, l-x:r-x]

    yield {"image_a": name, "image_b": name, "region_a": ra, "region_b": rb, "detector": "blue_detail",
           "detail_control": _detail_control(tile(i, ra), tile(j, rb)),
           "detail_r": peak, "runner_up": other, "inliers": 0, "mirrored": False, "scale": 1., "angle": 0.,
           "matrix": [[1, 0, rb[0]-ra[0]], [0, 1, rb[1]-ra[1]]]}


def _new_details(paths, where, shared):
    for path in paths:
        if "channels" not in where.get(path.name, {}).get("cues", ()):
            continue
        with Image.open(path) as image:
            for m in _detail_matches(path.name, np.asarray(image.convert("RGB"))):
                if any(s["image_a"] == s["image_b"] == path.name and s["review_group"] == "priority"
                       and any(_overlap(m["region_a"], s[a]) > .5 and _overlap(m["region_b"], s[b]) > .5
                               for a, b in (("region_a", "region_b"), ("region_b", "region_a")))
                       for s in shared):
                    continue
                shared.append(m)
                yield m


def _matches(paths):
    """Search greyscale and, for blue-rich images, the blue component separately."""
    if not has_cv2():
        raise ValueError("OpenCV is required. Run uv sync --extra figure-forensics.")
    grey = {p.name: load_grey(p) for p in paths}
    matches = shared_regions(grey)
    for m in matches:
        m["detector"] = "grey"
    del grey
    blue = {}
    for path in paths:
        with Image.open(path) as im:
            rgb = np.asarray(im.convert("RGB"))
        if _blue_rich(rgb):
            blue[path.name] = rgb[:, :, 2].copy()
    if blue:
        for m in shared_regions(blue):
            matches.append(dict(m, detector="blue"))
    return matches


def _report_text(value: str) -> str:
    """Keep manuscript text from creating Markdown links or remote images."""
    return html.escape(value).replace("[", "&#91;").replace("]", "&#93;")


def write_report(folder: Path, out: Path, paper: dict | None = None,
                 *, local_pdf: Path | None = None) -> dict:
    index = folder / "figures.json"
    where = json.loads(index.read_text(encoding="utf-8")) if index.exists() else {}
    paths = sorted(p for p in folder.iterdir() if p.is_file() and p.suffix.lower() in IMAGE_TYPES
                   and (not paper or not index.exists() or p.name in where))
    if not paths:
        raise ValueError("no figure images found in the paper's PDFs")

    shared = _matches(paths)
    version = skill_version(__file__)
    label = "demo (synthetic figures)"
    if local_pdf:
        label = f"Local PDF — {local_pdf.name}"
    elif paper:
        label = f"{paper['title']} (doi:{paper['doi']}, {paper['pmcid']})"

    (out / "tables").mkdir(parents=True, exist_ok=True)
    numbers = []
    omitted = {"duplicate": "repeat fits", "magnification": "likely magnified views", "channels": "likely channel overlays",
               "reverse": "reverse comparisons", "chart": "bar chart layouts",
               "layout": "repeated layouts", "illustration": "likely illustrations",
               "review": "below threshold", "margin": "white margins"}
    # Exhaust SIFT and its panel retries before appending detail matches, keeping existing IDs stable.
    for n, s in enumerate(chain(shared, _new_details(paths, where, shared)), start=1):
        colour = [np.asarray(Image.open(folder / s[k]).convert("RGB")) for k in ("image_a", "image_b")]
        s["channels"] = channel_metrics(*colour, s)
        contexts = [where.get(s[k], {}).get("context") for k in ("image_a", "image_b")]
        group = review_group(*colour, s, s["channels"], all(c and c["schematic"] for c in contexts))
        if group == "priority":
            group = expected_view(*colour, s, *(where.get(s[k], {}) for k in ("image_a", "image_b"))) or group
        # Keep the first qualifying fit for each pair of regions, including reverse fits.
        for prev, other in enumerate(shared[:n-1], 1):
            if (other["review_group"] in {"reverse", "duplicate"}
                    or (s["image_a"], s["image_b"], s["mirrored"]) !=
                       (other["image_a"], other["image_b"], other["mirrored"])):
                continue
            reverse = (s["image_a"] == s["image_b"] and
                       _overlap(s["region_a"], other["region_b"], iou=True) > 0.9 and
                       _overlap(s["region_b"], other["region_a"], iou=True) > 0.9)
            if reverse:
                reason = "reverse"
            elif all(_overlap(s[k], other[k], iou=True) > 0.6 for k in ("region_a", "region_b")):
                reason = "duplicate"
            else:
                continue
            if group == "priority" and other["review_group"] != "priority":
                other.update(duplicate_of=n, review_group=reason)
            else:
                s["duplicate_of"] = prev
                group = reason
            break
        if group == "review" and "panel_of" not in s and s["detector"] != "blue_detail":
            shared.extend(dict(m, panel_of=n) for m in _panel_matches(*colour, s))
        s["review_group"] = group
        if group != "priority":
            continue
        numbers.append(n)

    def order(n):
        match = shared[n-1]
        pages = tuple(where.get(match[key], {}).get("page", 0) for key in ("image_a", "image_b"))
        return not match.get("different_labels"), pages, -match["inliers"]

    numbers.sort(key=order)
    sections = []
    src = folder.resolve().relative_to(out.resolve(), walk_up=True).as_posix()
    for n in numbers:
        s = shared[n-1]
        links = []
        hints = []
        locations = []
        for key in ("image_a", "image_b"):
            meta = where.get(s[key], {})
            context = meta.get("context", {})
            fig = re.match(r"(?i)(?:supplementary )?fig(?:ure|\.)\s+S?\d+", context.get("caption", ""))
            page = meta.get("page")
            loc = f"PDF page {page}" if page else s[key]
            if fig and context.get("page") == page:
                loc = f"{fig.group()} (p. {page})"
            locations.append(loc)
            name = s[key]
            link = f"[{_report_text(name)}]({quote(f'{src}/{name}')})"
            if meta.get("page_image"):
                link += f" ([PDF page {page}]({quote(src + '/' + meta['page_image'])}))"
            links.append(link)
            if context:
                hints.append(f"Nearby caption on PDF page {context['page']} — {context['caption']}")
        s["heading"] = f"Match {n} · " + " and ".join(dict.fromkeys(locations))
        if s.get("different_labels"):
            s["heading"] += " · " + " / ".join(s["different_labels"])
        sections += ["### " + _report_text(s["heading"]), ""]
        for side, link in zip("ab", links):
            sections.append(f"- {side.upper()} {link} · pixels {s['region_' + side]}")
        sections += ["", (f"Rotation {s['angle']:z.1f}° · Scale {s['scale']}× · "
                          f"Mirrored {'yes' if s['mirrored'] else 'no'} · Matched points {s['inliers'] or 'n/a'}"), ""]
        if s.get("blue_only"):
            sections += ["Blue channel only.", ""]
        if "detail_r" in s:
            sections += [_detail_summary(s), ""]
        for hint in dict.fromkeys(hints):
            sections += [_report_text(hint), ""]

    notes = []
    if shared:
        notes.append("Check both legends for a shared control, a common source image or adjacent tissue fields. "
                     "A shifted control tests pixel agreement only.")
        notes.append("Two channels must reach r ≥ 0.80 and exceed their shifted controls by 0.40. "
                     "Alternatively, one channel and greyscale must reach r ≥ 0.90 with at least 100 matched points "
                     "and a channel gain of 0.50 over the shifted control. These criteria are provisional. "
                     "Greyscale images repeat one measurement across channels.")
        notes.append("A blue-only match needs 30 points, blue r ≥ 0.90 and a lead of 0.50 over its shifted control. "
                     "The blue component of a published image may contain several signals.")
        if any("detail_r" in m for m in shared):
            notes.append("Blue detail uses translation instead of SIFT point counts. It compares high-pass filtered blue panels. "
                         "The best patch needs r ≥ 0.70 and a lead of 0.25 over the next pair. "
                         "Detail must exceed its 20 px shifted controls by 0.50. "
                         "Unfiltered blue needs r ≥ 0.90 and must beat its shifted controls.")
        notes.append(CONTROL_NOTE)
        counts = {label: sum(s["review_group"] == key for s in shared) for key, label in omitted.items()}
        if any(counts.values()):
            notes.append("See result.json for excluded alignments (" +
                         ", ".join(f"{label} {v}" for label, v in counts.items() if v) + ").")
    count = len(numbers)
    overview = f"{len(paths)} {'image' if len(paths) == 1 else 'images'} checked. {count} {'match' if count == 1 else 'matches'} to review."
    exclusions = []
    for n, s in enumerate(shared, 1):
        group = s["review_group"]
        if group == "priority":
            continue
        reason = omitted[group]
        if group == "review" and s.get("detector") == "blue_detail":
            reason = _detail_summary(s) + ". "
            control = s["detail_control"]
            if control is None or s["detail_r"] - control < .50:
                reason += "Blue detail needs a gain ≥ 0.50 over the shifted control."
            else:
                reason += "Unfiltered blue needs r ≥ 0.90 and must exceed its shifted control."
        elif group == "review":
            reason = (f"{_passing_channels(s['channels'])} of 3 channels passed. "
                      "Two need r ≥ 0.80 and a gain ≥ 0.40. No single-channel exception applied.")
        if "duplicate_of" in s:
            reason += f" (match {s['duplicate_of']})"
        location = " and ".join(dict.fromkeys([s["image_a"], s["image_b"]]))
        exclusions.append(f"- Match {n} ({_report_text(location)}) — {reason}")

    lines = ["# Figure Forensics", "", _report_text(label), "", overview, "",
             "All measurements and transforms are in [result.json](result.json).", "", REVIEW_NOTE, ""]
    if numbers:
        lines += sections
        lines += ["## Channel correlations", "",
                  "| # | Channel | Aligned r | Shifted control | Valid pairs | Minimum shifted pairs |",
                  "|---|---|---|---|---|---|"]
        for n in numbers:
            for row in _channel_rows(shared[n-1]["channels"]):
                lines.append(f"| {n} | " + " | ".join(map(str, row)) + " |")
    else:
        lines.append(NO_MATCHES)
    if exclusions:
        lines += ["", f"## Excluded matches ({len(exclusions)})", "", *exclusions]
    if notes:
        lines += ["", "## How matches were selected", "", *notes]
    write_text_lf(out / "report.md", "\n".join(lines) + "\n" + generate_report_footer())

    srows = ["n\timage_a\ta_x0\ta_y0\ta_x1\ta_y1\timage_b\tb_x0\tb_y0\tb_x1\tb_y1\tmatched_points\tscale\tmirrored"]
    srows += ["\t".join(map(str, [n, s["image_a"], *s["region_a"], s["image_b"], *s["region_b"], s["inliers"],
                                  s["scale"], s["mirrored"]])) for n, s in enumerate(shared, start=1)]
    write_text_lf(out / "tables" / "shown_twice.tsv", "\n".join(srows) + "\n")

    write_result_json(out, "figure-forensics", version,
                      summary={"images": len(paths), "displayed": len(numbers), "shown_twice": len(shared)},
                      data={"folder": folder.name, "paper": paper, "shown_twice": shared,
                            "images": [{"file": p.name, "sha256": sha256_file(p)} for p in paths]})
    args = ["--demo"]
    if local_pdf:
        args = ["--input", shlex.quote(str(local_pdf.absolute()))]
    elif paper:
        args = ["--input", shlex.quote(paper["identifier"])]
    write_portable_commands_sh(
        out, ReproCommand(script_path=Path("skills/figure-forensics/figure_forensics.py"),
                          args=[*args, "--output", ReproPath(out, anchor="output_dir")]), repo_root=_ROOT)
    write_environment_yml(out, env_name="clawbio-figure-forensics",
                          pip_deps=["numpy", "pillow", "scipy", "opencv-python-headless", "pypdfium2>=5"])
    write_checksums([out / "report.md", out / "result.json", out / "tables" / "shown_twice.tsv",
                     *paths, index, *sorted({folder / m["page_image"] for m in where.values() if "page_image" in m})],
                    out, anchor=out)
    return {"images": len(paths), "shown_twice": shared, "displayed": len(numbers)}


PMC_OA = "https://pmc-oa-opendata.s3.amazonaws.com"  # PMC Article Datasets, open-access subset
IDCONV = "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/"
MIN_PDF_IMAGE = 128  # Minimum length of the shorter side in pixels.


def _download(url: str) -> bytes:
    import urllib.request
    req = urllib.request.Request(url, headers={"User-Agent": "ClawBio figure-forensics"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def _parse_identifier(text: str) -> tuple[str, str]:
    """article-data-fetcher's parser: DOI, doi.org URL, PMID, PMCID or a PMC article URL."""
    import importlib.util
    path = SKILL_DIR.parent / "article-data-fetcher" / "article_data_fetcher.py"
    spec = importlib.util.spec_from_file_location("article_data_fetcher", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.parse_identifier(text)


def _clipped_bounds(obj):
    """Check in the enclosing form's coordinates, before applying its page transform."""
    import ctypes

    from pypdfium2 import raw

    bounds = obj.get_bounds()
    clip = raw.FPDFPageObj_GetClipPath(obj)
    if not clip:
        return bounds
    for index in range(raw.FPDFClipPath_CountPaths(clip)):
        points = []
        for n in range(raw.FPDFClipPath_CountPathSegments(clip, index)):
            segment = raw.FPDFClipPath_GetPathSegment(clip, index, n)
            x, y = ctypes.c_float(), ctypes.c_float()
            if not segment or not raw.FPDFPathSegment_GetPoint(segment, x, y):
                return bounds
            points.append((x.value, y.value))
        if points:
            xs, ys = zip(*points)
            x0, y0, x1, y1 = bounds
            bounds = max(x0, min(xs)), max(y0, min(ys)), min(x1, max(xs)), min(y1, max(ys))
            if bounds[0] >= bounds[2] or bounds[1] >= bounds[3]:
                return None
    return bounds


def _covers(earlier, later):
    x0, y0, x1, y1 = earlier
    width = max(0, min(x1, later[2]) - max(x0, later[0]))
    height = max(0, min(y1, later[3]) - max(y0, later[1]))
    return width * height > 0.9 * (x1 - x0) * (y1 - y0)


def pdf_figures(data: bytes, stem: str) -> list[tuple[str, Image.Image, dict]]:
    """Native pixels in drawing order, with placement in points from the visible page's lower left."""
    import pypdfium2 as pdfium

    found = []
    with pdfium.PdfDocument(data) as doc:
        for pno, page in enumerate(doc, start=1):
            left, bottom, _, _ = page.get_bbox()
            drawn = []
            for obj in page.get_objects(filter=[pdfium.raw.FPDF_PAGEOBJ_IMAGE]):
                visible = _clipped_bounds(obj)
                if visible is None:
                    continue
                matrix = obj.get_matrix()
                form = obj.container
                while form is not None:
                    visible = form.get_matrix().on_rect(*visible)
                    matrix = matrix.multiply(form.get_matrix())
                    form = form.container
                upright = (not page.get_rotation() and not matrix.b and not matrix.c
                           and matrix.a > 0 and matrix.d > 0)
                drawn.append((obj, matrix.on_rect(0, 0, 1, 1), upright, visible))

            n = 0
            for i, (obj, box, upright, visible) in enumerate(drawn):
                if min(obj.get_px_size()) < MIN_PDF_IMAGE:
                    continue
                x0, y0, x1, y1 = box
                # Publishers sometimes cover a bare panel with its labelled version.
                if any(_covers(visible, later) for _, _, _, later in drawn[i + 1:]):
                    continue
                pixels = obj.get_bitmap().to_pil().convert("RGB")
                bounds = [round(v, 2) for v in (x0 - left, y0 - bottom, x1 - left, y1 - bottom)]
                n += 1
                found.append((f"{stem}_p{pno}_{n}.png", pixels, {"page": pno, "box": bounds if upright else None}))
            page.close()
    return found


PAGE_SCALE = 2  # rendered page pixels per PDF point (144 dpi): printed labels stay legible


def caption_context(text: str) -> dict | None:
    """Use one explicit figure heading. Do not infer the figure from a reference in prose."""
    headings = list(re.finditer(r"(?im)^[ \t]*(?:supplementary[ \t]+)?fig(?:ure|\.)[ \t]+S?\d+[ \t]*[|.:–—-][ \t]+", text))
    if len(headings) != 1:
        return None
    heading = headings[0]
    body = " ".join(text[heading.end():].split())
    if not body:
        return None
    title = re.split(r"(?<!\b[A-Z]\.)(?<=\.)\s", body, maxsplit=1)[0]
    caption = " ".join(text[heading.start():heading.end()].split()) + " " + title
    # A schematic in one panel does not make the other panels illustrations.
    mixed = re.search(r"(?i)\([a-z](?:[–, -][a-z])*\)|\b(?:panels?|micrographs?|microscopy|blots?)\b", body)
    return {"caption": caption if len(caption) <= 180 else caption[:177] + "...",
            "schematic": bool(re.match(r"(?i)(?:a |an )?(?:schematic|flow[ -]?chart)\b", title) and not mixed)}


def save_figures(data: bytes, figures: list[tuple[str, Image.Image, dict]], dest: Path,
                 index: dict | None = None) -> None:
    """Save native images and record page previews and pixel bounds for upright placements."""
    import pypdfium2 as pdfium

    dest.mkdir(parents=True, exist_ok=True)
    for name, img, _ in figures:
        img.save(dest / name)
    index_path = dest / "figures.json"
    if index is None:
        index = {}
    by_page: dict[int, list] = {}
    for name, _, where in figures:
        index[name] = {"page": where["page"]}
        if where["box"]:
            by_page.setdefault(where["page"], []).append((name, where["box"]))
    doc = pdfium.PdfDocument(data)
    for pno, placed in by_page.items():
        page = doc[pno - 1]
        rel = f"pages/{placed[0][0].rsplit('_p', 1)[0]}_p{pno}.jpg"
        (dest / "pages").mkdir(exist_ok=True)
        page.render(scale=PAGE_SCALE).to_pil().convert("RGB").save(dest / rel, quality=85)
        h = page.get_height()
        boxes = [[round(PAGE_SCALE * b[0]), round(PAGE_SCALE * (h - b[3])), round(PAGE_SCALE * b[2]),
                  round(PAGE_SCALE * (h - b[1]))] for _, b in placed]
        textpage = page.get_textpage()
        text = textpage.get_text_bounded()
        context = caption_context(text)
        cues = figure_cues(text)
        labels = _panel_labels(textpage, h)
        # Printed L-shaped marks can be separate from the embedded microscopy image.
        brackets = []
        for obj in page.get_objects(filter=[pdfium.raw.FPDF_PAGEOBJ_PATH]):
            if pdfium.raw.FPDFPath_CountSegments(obj) != 3:
                continue
            x, y, u, v = obj.get_bounds()
            if u > x and .8*(u-x) <= v-y <= 1.25*(u-x):
                brackets.append([round(PAGE_SCALE*t) for t in (x, h-v, u, h-y)])
        if context:
            context["page"] = pno
        elif pno < len(doc) and pno + 1 not in by_page:
            # Some journals put the legend on a separate page. Show it only as a hint.
            next_page = doc[pno]
            hint = caption_context(next_page.get_textpage().get_text_bounded())
            if hint:
                context = {**hint, "page": pno + 1, "schematic": False}
            next_page.close()
        for (name, _), b in zip(placed, boxes):
            index[name] = {"page": pno, "page_image": rel, "box": b}
            if len(brackets) >= 4:
                marks = [r for r in brackets if b[0] <= r[0] and r[2] <= b[2] and b[1] <= r[1] and r[3] <= b[3]]
                if len(marks) >= 4:
                    index[name]["brackets"] = marks
            if cues:
                index[name]["cues"] = cues
            if labels:
                index[name]["labels"] = labels
            if context:
                index[name]["context"] = context
        page.close()
    doc.close()
    index_path.write_text(json.dumps(index, indent=1, sort_keys=True), encoding="utf-8")


def fetch_paper(identifier: str, dest: Path, previous: dict | None = None) -> dict:
    """Resolve a paper to PMC's open-access package, download its article and supplementary PDFs (md5-checked),
    and save every embedded image as <pdf>_p<page>_<n>.png in dest. Returns the paper's metadata."""
    usage = f"{identifier}: give the paper as a DOI, PMID or PMCID, or a doi.org, PubMed or PMC link"
    try:
        kind, value = _parse_identifier(identifier)
    except ValueError:
        raise ValueError(usage) from None
    if kind == "url" and (m := re.fullmatch(r"https?://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/?", value.strip())):
        kind, value = "pmid", m.group(1)
    if kind in ("doi", "pmid"):
        conv = json.loads(_download(f"{IDCONV}?ids={quote(value, safe='')}&format=json&tool=clawbio"))
        pmcid = next((r.get("pmcid") for r in conv.get("records", []) if r.get("pmcid")), None)
        if not pmcid:
            raise ValueError(f"{value}: not in PubMed Central, so its figures cannot be fetched")
    elif kind == "pmcid":
        pmcid = value
    else:
        raise ValueError(usage)
    listing = _download(f"{PMC_OA}/?list-type=2&prefix=metadata/{pmcid}.").decode()
    versions = [int(v) for v in re.findall(rf"<Key>metadata/{pmcid}\.(\d+)\.json</Key>", listing)]
    if not versions:
        raise ValueError(f"{pmcid} is not in PMC's open-access subset, so its figures cannot be fetched")
    version = max(versions)
    if previous and (previous.get("pmcid") != pmcid or previous.get("version") != version):
        raise ValueError("The PMC record or version changed. Select a new output folder.")
    meta = json.loads(_download(f"{PMC_OA}/metadata/{pmcid}.{version}.json"))
    if not meta.get("pdf_url"):
        what = "an author manuscript" if meta.get("is_manuscript") else "a record"
        raise ValueError(f"{pmcid} is {what} with no PDF or figure files in PMC's open data "
                         f"(licence {meta.get('license_code')}), so its figures cannot be fetched")
    pdfs = [(meta["pdf_url"], "article")] + [(u, None) for u in meta.get("media_urls", [])]
    dest.mkdir(parents=True, exist_ok=True)
    index = {}
    for s3, stem in pdfs:
        key, _, query = s3.removeprefix("s3://pmc-oa-opendata/").partition("?")
        if not key.lower().endswith(".pdf"):
            continue
        want = dict(p.split("=", 1) for p in query.split("&") if "=" in p).get("md5")
        if not want:
            raise ValueError(f"{Path(key).name}: PMC supplied no md5 checksum")
        data = _download(f"{PMC_OA}/{key}")
        if hashlib.md5(data).hexdigest() != want:
            raise ValueError(f"{Path(key).name}: md5 does not match PMC's; download corrupted, run again")
        save_figures(data, pdf_figures(data, stem or Path(key).stem), dest, index)
    return {"identifier": identifier, "pmcid": pmcid, "doi": meta.get("doi"), "title": meta.get("title"),
            "license": meta.get("license_code"), "version": version}


def read_local_pdf(path: Path, folder: Path, previous: dict | None) -> dict:
    """Extract one manuscript without contacting PMC or copying the PDF into the report."""
    if not path.is_file():
        raise ValueError(f"Cannot find the PDF file {path.name}.")
    try:
        import pypdfium2 as pdfium
    except ImportError as exc:
        raise ValueError("Install PDF support with uv sync --extra figure-forensics.") from exc
    data = path.read_bytes()
    paper = {"source": "local_pdf", "identifier": path.name, "sha256": hashlib.sha256(data).hexdigest()}
    if previous != paper and folder.exists() and any(folder.iterdir()):
        raise ValueError("The output folder contains other figures. Select a new output folder.")
    try:
        figures = pdf_figures(data, "article")
        if not figures:
            raise ValueError(f"The PDF contains no figure images of at least {MIN_PDF_IMAGE} pixels on each side.")
        save_figures(data, figures, folder)
    except pdfium.PdfiumError as exc:
        raise ValueError(f"Cannot read {path.name}. Check that the PDF opens without a password.") from exc
    return paper


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--input", help="local PDF file, DOI, PMID, PMCID, or a doi.org, PubMed or PMC link (open-access PMC papers)")
    source.add_argument("--demo", action="store_true", help="screen the bundled synthetic microscopy example (offline)")
    parser.add_argument("--output", type=Path, required=True, help="output directory")
    args = parser.parse_args(argv)
    local_pdf = None
    try:
        result = args.output / "result.json"
        previous = json.loads(result.read_text()).get("data", {}).get("paper") if result.is_file() else None
        if args.input and args.input.lower().endswith(".pdf") and "://" not in args.input:
            local_pdf = Path(args.input).expanduser()
        if not local_pdf and previous and previous.get("source") == "local_pdf":
            raise ValueError("This folder contains a local PDF review. Select a new output folder.")
        if args.demo:
            paper_folder = args.output / "paper"
            if paper_folder.is_dir() and any(paper_folder.iterdir()):
                raise ValueError("The output folder contains other figures. Select a new output folder.")
            paper, folder = None, args.output / "demo"
            folder.mkdir(parents=True, exist_ok=True)
            (folder / DEMO.name).write_bytes(DEMO.read_bytes())
        else:
            folder = args.output / "paper"
            if local_pdf:
                paper = read_local_pdf(local_pdf, folder, previous)
            else:
                if folder.exists() and any(folder.iterdir()) and (not previous or previous.get("identifier") != args.input):
                    raise ValueError("The output folder contains other figures. Select a new output folder.")
                paper = fetch_paper(args.input, folder, previous)
        r = write_report(folder, args.output, paper, local_pdf=local_pdf)
    except (ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    print(f"Images checked: {r['images']}. Matches to review: {r['displayed']}. "
          f"Report: {args.output / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
