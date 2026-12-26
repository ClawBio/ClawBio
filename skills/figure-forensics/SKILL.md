---
name: figure-forensics
description: Find overlapping microscopy fields within and across figures in a local PDF or open-access PMC paper. Review original images, page locations and alignment measurements.
license: MIT
metadata:
  version: "0.1.0"
  author: "@camlloyd"
  domain: research-integrity
  tags:
    - image-forensics
    - microscopy
    - research-integrity
    - duplication
  inputs:
    - name: input
      type: file_or_identifier
      format:
        - pdf
        - doi
        - pmid
        - pmcid
        - url
      description: A local manuscript PDF or an identifier for an open-access PMC article.
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Selected overlaps with links to extracted figures and available PDF page previews.
    - name: result
      type: file
      format:
        - json
      description: All candidate alignments, boxes, transformations and channel measurements.
  dependencies:
    python: ">=3.12"
    packages:
      - numpy
      - pillow
      - scipy
      - opencv-python-headless
      - pypdfium2
  demo_data:
    - path: demo/synthetic_tissue.png
      description: Two synthetic fields with a quarter turn between them.
  endpoints:
    cli: python skills/figure-forensics/figure_forensics.py --input {input} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🔍"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    trigger_keywords:
      - check manuscript PDF before submission
      - image duplication
      - overlapping micrographs
      - check histology images
      - same panel reused across figures
      - repeated fluorescence fields
---

# Figure Forensics

## Trigger

Fire when the user asks to check a paper for repeated microscopy panels or overlapping fields.

Do NOT fire when the user wants to extract plot values, check blot splices, search across a collection of papers or determine intent.

## Scope

Check one manuscript for overlapping image regions, including fields that have been cropped, rotated, mirrored or resized. The detector examines embedded raster images. It cannot reliably classify the specimen, stain or treatment.

## Input Formats

Local PDF, DOI, PMID, PMCID, DOI URL or NCBI article URL. A local PDF stays offline. Public retrieval requires a PMC package with accessible PDFs.

## CLI Reference

```bash
uv run --extra figure-forensics python clawbio.py run figure-forensics --demo --output example-review
uv run --extra figure-forensics python clawbio.py run figure-forensics --input draft.pdf --output review-v1 --timeout 1200
uv run --extra figure-forensics python clawbio.py run figure-forensics --input "${PMCID:?Set PMCID to an open-access article identifier}" --output review-pmc --timeout 1200
```

## Workflow

1. **Extract** (prescriptive). Use PDFium to extract native images with both dimensions at least 128 pixels. Skip images entirely outside their own clipping bounds before checking whether a later image covers more than 90% of a panel. Identical stacked copies count once. Use clipping bounds for coverage and match native pixels for retained images. A partially clipped image can contain pixels outside its visible area. Replays scan only images from the current extraction. Render page context where placement permits. For PMC articles, verify the downloaded PDFs against the package checksums. Stop if a PDF checksum is missing or a replay resolves to a different PMC record or version.
2. **Match** (prescriptive). Compare SIFT features within and between greyscale images, including mirrored views. Repeat on blue planes when more than 1.2% of the image has blue more than 40 levels above both red and green. This is a colour heuristic, not stain identification.
3. **Register** (prescriptive). Use a 0.75 descriptor ratio and RANSAC similarity transforms with 3 px tolerance. Try up to eight fits per orientation. Require at least 20 inliers, scale 0.25–4, both sides at least 48 px and at most 50% white. Exclude intersecting boxes within a single image.
4. **Measure** (prescriptive). Measure on the coarser native grid. Before resampling, mask likely horizontal or vertical lettering of either contrast polarity in each image for aligned, shifted and greyscale measurements. On dark backgrounds, detect bright strokes that reach 180 in any channel. On light backgrounds, detect dark strokes below 90 in all channels. Keep the original pixels for feature detection and display. Before downsampling, apply a Gaussian filter on spatial axes with sigma (scale ratio − 1)/2 in finer pixels, skipping kernels with zero radius. Keep the transform in A-to-B order. Record Pearson correlation for each aligned RGB channel excluding intensities of 250 or more in either sample. Compare with the largest absolute correlation after shifting the finer image (B at equal scale) 20 px in each cardinal direction. Each aligned or shifted correlation requires variation in both images and at least 256 valid pixel pairs covering at least 25% of the comparison grid. These are provisional coverage thresholds. A channel with any undefined control cannot qualify. Record the aligned count, total grid size and smallest shifted count per channel.
5. **Select** (prescriptive). Require two channels with r ≥ 0.80 and at least 0.40 above control, or at least 100 inliers with greyscale and one channel at r ≥ 0.90 and that channel at least 0.50 above control. Record the greyscale correlation in `grey_r` when evaluated. A dedicated blue fit can also qualify with 30 inliers, blue r ≥ 0.90 and a 0.50 margin. Label that exception explicitly. These are provisional display thresholds. For below-threshold fits within 5° and 5% of a translation, retry corresponding panels once, excluding mirrored fits. Look for rows or columns with matching panel counts and white gaps at least 3 pixels wide (95% of pixels at least 245). Require 48 pixels of overlap along the split axis. Search the inner 80% of each panel strip and score the resulting fits in the original image with the same thresholds. Record the parent match ID in `panel_of`. For aligned retries within the same image, a channel cue and two blue-rich fields suggest a component and merged view. Different recognised labels take precedence.
6. **Check sparse overlays** (prescriptive). Use fluorescence or channel cues from the legend or panel labels. Treat PDF control characters that separate the legend from the body as line breaks. Within one image, check dark fields (median of the brightest RGB component per pixel below 90) in the same row, column or neighbouring grid cells, up to a twofold difference in scale and 2° rotation. Skip mirrored fits and recognised differences in experimental labels. Compare aligned crops in both directions. Count gains over 40 levels from below 40, ignoring pixels with all three components at least 90 in either crop. A likely overlay adds signal in one channel over more than 1.2% of the crop and more than four times the reverse fraction. A different channel must have less than 1.2% added signal, r ≥ 0.90 and a margin ≥ 0.40 over its shifted control. These provisional rules supplement the existing same-size overlay checks. Keep excluded fits in result.json as channels.
7. **Check blue detail** (prescriptive). For figures with channel cues, look for 3–36 dark blue-rich rectangles with light gutters, 128–1024 px per side. Trim borders and the top sixth. Suppress bright lettering and subtract a Gaussian blur (σ = 2 px) from blue. Compare fields within 6 px of the same dimensions. Skip near-centred copies (central patch r ≥ 0.65 within 8 px) to reduce component and merge matches. Search for translations of each corner patch (half width and height) by normalised cross-correlation. Require at least three pair scores. Keep only the best pair if its displacement is at least 15% along either axis, detail r ≥ 0.70 and its lead over the runner-up is ≥ 0.25. Require detail r to exceed the largest absolute detail correlation after a 20 px shift within the matched tiles in each cardinal direction by ≥ 0.50. An undefined shift cannot qualify. Require unfiltered blue r ≥ 0.90 and above its own shifted controls. Apply the same context checks. These provisional criteria can miss multiple overlaps. A blue detail fit has no SIFT points. See `detail_r`, `detail_control` and `runner_up` in result.json.
8. **Report** (prescriptive). Keep all candidate fits in result.json. Group reverse and duplicate fits. Use explicit schematic or flow chart captions, white margins, layouts, channel and magnification cues to reduce noise. Keep likely enlarged views in result.json as magnification. An explicit inset cue can explain an off-axis enlargement within one figure image. Above a twofold scale difference, four PDF corner marks around the smaller region or an adjacent detail spanning at least half the same embedded image’s height or width can also suggest a magnified view. Different recognised condition labels take precedence. Sort selected matches by differing nearby labels, then page and inlier count. Match IDs refer to raw rows.
9. **Review** (flexible). Open report.md. Follow the image and page links to verify panel labels. Check the legend and methods for a shared control, a magnified view or a merged channel. Review exclusions and consult result.json for the coordinates, transforms and channel measurements.

## Example Output

The offline synthetic example produces one selected pair.

```text
1 image checked. 1 match to review.
```

## Output Structure

```text
report.md                       Selected matches with links to images and pages
result.json                     Raw candidates and review groups
tables/shown_twice.tsv          Boxes in embedded image coordinates
paper/                          Extracted images, page views and locations for PDF runs
demo/                           Synthetic input for demo runs
reproducibility/
  commands.sh
  environment.yml
  checksums.sha256
```

## Dependencies

Install the figure-forensics extra. OpenCV is required for matching. PDFium is required for PDF runs.

## Gotchas

- Lettering detection uses brightness and shape, not OCR. It can miss dim or isolated labels and exclude tissue that resembles lettering. Check the original crops.
- A likely overlay can also be a repeated field with altered staining. Check excluded matches when labels are missing or ambiguous.
- A shared field can be intentional. A shifted control tests spatial agreement only. RGB channels are correlated.
- Single-colour fields, pale sections, heavy compression, skew and small crops can be missed. A negative report cannot establish originality.
- An unlabelled comparison of different samples can resemble an inset. Inspect magnification matches in result.json when this matters. A page may contain several figures. A nearby caption or PDF text label is a hint. Verify it against the printed page. Transforms use embedded pixel coordinates, which may differ from printed orientation.
- The matrix in result.json maps A to B in embedded image pixels. Boxes use [left, top, right, bottom] from the top left, excluding the right and bottom edges. Rotation is in degrees, positive clockwise for unmirrored images. Use the replay script to repeat detection.

## Safety

Keep draft reports private. They contain manuscript images. Within the bundle, only the replay script records the full local input path. The CLI can also record paths in `~/.clawbio/audit.jsonl`. Leave `CLAWBIO_OTLP_ENDPOINT` unset for private reviews and set `OPENINFERENCE_HIDE_INPUTS=true` and `OPENINFERENCE_HIDE_OUTPUTS=true` to redact paths. Use a fresh output folder for each revision.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

## Agent Boundary

The script detects and measures alignments. The agent explains the evidence and its limits. Check the experimental context before interpreting a shared region.

## Chaining Partners

Use lit-synthesizer to check how the authors describe controls and repeated views. Use data-extractor for plot values.

## Maintenance

Review annually and after OpenCV or PDFium updates. Recheck known alignments and independent negatives before changing thresholds. Reconsider the detector if benchmarks show systematic misses.

## Citations

- Lowe DG (2004). Distinctive Image Features from Scale-Invariant Keypoints. International Journal of Computer Vision 60, 91–110.
- Fischler MA, Bolles RC (1981). Random Sample Consensus. Communications of the ACM 24, 381–395.
