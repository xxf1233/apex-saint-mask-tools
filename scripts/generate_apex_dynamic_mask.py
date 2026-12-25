#!/usr/bin/env python3
"""Create scan-specific Bruker/SAINT dynamic mask SFRM files from diffraction images.

The detector-arc rule used for the a previously tested high-pressure dataset is the default:
  1. Make a per-pixel temporal median over every frame in one scan.
  2. Estimate the slowly varying background with a Gaussian filter.
  3. Find pixels that are both >1.42x background and >35 ADU above it.
  4. Keep 4-neighbour-connected components of at least 40 pixels.
  5. Dilate each retained component by four pixels.
  6. Combine the added arc mask with that scan's existing APEX mask.

Input images and existing APEX masks are read only. Generated SFRM files are
written to a separate output directory. The normal mode writes one identical
dynamic mask for each frame in its scan, matching the APEX/SAINT naming scheme.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from pathlib import Path

import fabio
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import binary_dilation, gaussian_filter, label


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build per-scan APEX/SAINT dynamic SFRM masks from detector images."
    )
    parser.add_argument("--input-dir", type=Path, required=True,
                        help="Folder containing raw SFRM diffraction frames.")
    parser.add_argument("--template-dir", type=Path, required=True,
                        help="Folder containing the existing APEX masks, one per scan.")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="New folder for dynamic masks, previews and the CSV summary.")
    parser.add_argument("--prefix", required=True,
                        help="Filename prefix before scan and frame numbers, for example sample.")
    parser.add_argument("--runs", type=int, default=None,
                        help="Number of scans. If omitted, detect it from the input files.")
    parser.add_argument("--frames-per-run", type=int, default=None,
                        help="Frames per scan. If omitted, detect it from the first scan.")
    parser.add_argument("--sigma", type=float, default=13.0,
                        help="Gaussian background width in detector pixels. Default: 13.")
    parser.add_argument("--relative-threshold", type=float, default=1.42,
                        help="Required median/background ratio. Default: 1.42.")
    parser.add_argument("--absolute-threshold-adu", type=float, default=35.0,
                        help="Required median-background difference in ADU. Default: 35.")
    parser.add_argument("--min-component-pixels", type=int, default=40,
                        help="Minimum connected-component area. Default: 40.")
    parser.add_argument("--dilation-pixels", type=int, default=4,
                        help="Binary dilation iterations. Default: 4.")
    parser.add_argument("--output-frames-per-run", type=int, default=None,
                        help="Write only the first N mask files per scan. For a short test only.")
    parser.add_argument("--overwrite", action="store_true",
                        help="Allow replacing files already present in output-dir.")
    parser.add_argument("--no-preview", action="store_true",
                        help="Skip writing the per-scan PNG previews.")
    return parser.parse_args()


def discover_layout(input_dir: Path, prefix: str) -> tuple[int, int]:
    """Find scan count and frame count from names like prefix_01_0001.sfrm."""
    pattern = re.compile(rf"^{re.escape(prefix)}_(\d+)_(\d+)\.sfrm$", re.IGNORECASE)
    frames: dict[int, set[int]] = {}
    for path in input_dir.iterdir():
        match = pattern.match(path.name)
        if match:
            scan, frame = map(int, match.groups())
            frames.setdefault(scan, set()).add(frame)
    if not frames:
        raise FileNotFoundError(
            f"No files matching {prefix}_<scan>_<frame>.sfrm in {input_dir}"
        )
    scans = sorted(frames)
    first_scan_frames = sorted(frames[scans[0]])
    if scans != list(range(1, scans[-1] + 1)):
        raise ValueError(f"Scan numbers are not consecutive from 1: {scans}")
    expected_frames = list(range(1, first_scan_frames[-1] + 1))
    if first_scan_frames != expected_frames:
        raise ValueError(f"Scan {scans[0]} has missing frame numbers")
    for scan in scans:
        current = sorted(frames[scan])
        if current != expected_frames:
            raise ValueError(f"Scan {scan} does not have the same complete frame range")
    return len(scans), len(expected_frames)


def read_frame(path: Path) -> np.ndarray:
    if not path.is_file():
        raise FileNotFoundError(path)
    data = fabio.open(str(path)).data
    if data.ndim != 2:
        raise ValueError(f"Expected a 2D detector image, got {data.shape} in {path}")
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite pixels found in {path}")
    return np.asarray(data)


def detect_arc_mask(stack: np.ndarray, args: argparse.Namespace) -> tuple[np.ndarray, np.ndarray, int]:
    median = np.median(stack, axis=0)
    background = gaussian_filter(median, sigma=args.sigma)
    candidates = (
        (median > args.relative_threshold * background)
        & ((median - background) > args.absolute_threshold_adu)
    )
    labels, component_count = label(candidates)
    component_sizes = np.bincount(labels.ravel())
    retained = candidates & (component_sizes[labels] >= args.min_component_pixels)
    if args.dilation_pixels:
        retained = binary_dilation(retained, iterations=args.dilation_pixels)
    return median, retained, int(component_count)


def write_preview(path: Path, median: np.ndarray, extra_mask: np.ndarray,
                  template_active: np.ndarray) -> None:
    lo, hi = np.percentile(median, (1.0, 99.8))
    if hi <= lo:
        hi = lo + 1.0
    gray = np.clip((median - lo) * (255.0 / (hi - lo)), 0, 255).astype(np.uint8)
    rgb = np.repeat(gray[:, :, None], 3, axis=2)
    # Existing inactive template pixels are dimmed. New arc exclusions are red.
    rgb[~template_active] = (35, 35, 35)
    rgb[extra_mask] = (235, 45, 45)
    image = Image.fromarray(rgb, mode="RGB")
    image.save(path)


def write_contact_sheet(paths: list[Path], output_path: Path) -> None:
    if not paths:
        return
    thumb_width = 384
    thumb_height = 512
    label_height = 28
    columns = 2
    rows = (len(paths) + columns - 1) // columns
    sheet = Image.new("RGB", (columns * thumb_width, rows * (thumb_height + label_height)), "white")
    draw = ImageDraw.Draw(sheet)
    for index, path in enumerate(paths):
        image = Image.open(path).convert("RGB")
        image.thumbnail((thumb_width, thumb_height), Image.Resampling.LANCZOS)
        x = (index % columns) * thumb_width
        y = (index // columns) * (thumb_height + label_height)
        draw.text((x + 8, y + 6), path.stem.replace("preview_", ""), fill="black")
        sheet.paste(image, (x, y + label_height))
    sheet.save(output_path)


def main() -> int:
    args = parse_args()
    input_dir = args.input_dir.expanduser().resolve()
    template_dir = args.template_dir.expanduser().resolve()
    output_dir = args.output_dir.expanduser().resolve()
    if not input_dir.is_dir():
        raise NotADirectoryError(input_dir)
    if not template_dir.is_dir():
        raise NotADirectoryError(template_dir)

    detected_runs, detected_frames = discover_layout(input_dir, args.prefix)
    runs = args.runs or detected_runs
    frames_per_run = args.frames_per_run or detected_frames
    output_frames = args.output_frames_per_run or frames_per_run
    if runs > detected_runs or frames_per_run > detected_frames:
        raise ValueError("Requested run/frame count exceeds files found in input-dir")
    if output_frames > frames_per_run:
        raise ValueError("output-frames-per-run cannot exceed frames-per-run")
    if args.sigma <= 0 or args.relative_threshold <= 0:
        raise ValueError("sigma and relative-threshold must be positive")

    output_dir.mkdir(parents=True, exist_ok=True)
    output_paths = [
        output_dir / f"{args.prefix}_dm_{scan:02d}_{frame:04d}.sfrm"
        for scan in range(1, runs + 1)
        for frame in range(1, output_frames + 1)
    ]
    summary_path = output_dir / "mask_summary.csv"
    preview_paths = [output_dir / f"preview_run_{scan:02d}.png" for scan in range(1, runs + 1)]
    existing = [path for path in [*output_paths, summary_path, *preview_paths] if path.exists()]
    if existing and not args.overwrite:
        raise FileExistsError(
            "Output already contains generated files. Choose a new output-dir or use --overwrite."
        )

    rows: list[dict[str, object]] = []
    for scan in range(1, runs + 1):
        first = read_frame(input_dir / f"{args.prefix}_{scan:02d}_0001.sfrm")
        stack = np.empty((frames_per_run, *first.shape), dtype=np.float32)
        stack[0] = first
        for frame in range(2, frames_per_run + 1):
            image = read_frame(input_dir / f"{args.prefix}_{scan:02d}_{frame:04d}.sfrm")
            if image.shape != first.shape:
                raise ValueError(
                    f"Scan {scan} contains different detector image sizes: "
                    f"{first.shape} and {image.shape}"
                )
            stack[frame - 1] = image
        median, extra_mask, component_count = detect_arc_mask(stack, args)
        del first, stack

        template_path = template_dir / f"{args.prefix}_am_{scan:02d}_0001.sfrm"
        template = fabio.open(str(template_path))
        template_data = np.asarray(template.data)
        if template_data.shape != extra_mask.shape:
            raise ValueError(
                f"Template size {template_data.shape} differs from detector image "
                f"{extra_mask.shape} for scan {scan}: {template_path}"
            )
        template_active = template_data != 0
        final_active = template_active & ~extra_mask
        template.data = final_active.astype(np.uint8)
        first_output = output_dir / f"{args.prefix}_dm_{scan:02d}_0001.sfrm"
        template.write(str(first_output))
        round_trip = read_frame(first_output)
        if not np.array_equal(round_trip, final_active):
            raise IOError(f"SFRM read-back mismatch for {first_output}")
        for frame in range(2, output_frames + 1):
            shutil.copyfile(
                first_output,
                output_dir / f"{args.prefix}_dm_{scan:02d}_{frame:04d}.sfrm",
            )

        if not args.no_preview:
            write_preview(preview_paths[scan - 1], median, extra_mask, template_active)

        rows.append({
            "scan": scan,
            "input_frames_used": frames_per_run,
            "mask_frames_written": output_frames,
            "detector_rows": extra_mask.shape[0],
            "detector_columns": extra_mask.shape[1],
            "components_before_area_filter": component_count,
            "extra_mask_pixels": int(extra_mask.sum()),
            "extra_mask_percent": 100.0 * float(extra_mask.mean()),
            "template_inactive_pixels": int((~template_active).sum()),
            "total_inactive_pixels": int((~final_active).sum()),
            "template_file": str(template_path),
        })
        print(
            f"Scan {scan:02d}: added {int(extra_mask.sum())} pixels "
            f"({100.0 * float(extra_mask.mean()):.4f}%), "
            f"wrote {output_frames} mask frame(s)",
            flush=True,
        )

    with summary_path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    if not args.no_preview:
        write_contact_sheet(preview_paths, output_dir / "previews_contact_sheet.png")

    print(f"Finished. Dynamic SFRM masks and summary are in {output_dir}")
    if output_frames < frames_per_run:
        print("This run wrote a shortened example sequence, not a complete APEX scan.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
