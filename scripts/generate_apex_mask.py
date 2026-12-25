#!/usr/bin/env python3
"""Generate one Bruker SFRM active mask with the ._am extension for APEX/SAINT.

Input names must follow PREFIX_RUN_FRAME.sfrm, for example
sample_01_0001.sfrm. The script discovers every run and every available frame,
so run and frame counts can vary between data sets and between runs.

For each run, it takes a temporal median detector image, identifies persistent
bright arc pixels by local intensity and connected area, and expands those
regions slightly. It combines all detected arcs and the existing per-run SAINT
baseline masks into one static detector-coordinate mask. The output is a Bruker
SFRM ACTIVE MASK image written with a ._am filename, which can be selected in
APEX's "Use Pre-Existing Static Mask from File" option.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import fabio
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import binary_dilation, gaussian_filter, label


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Read Bruker SFRM scans and write one static APEX/SAINT ._am mask."
    )
    parser.add_argument("--input-dir", type=Path, required=True,
                        help="Folder containing the raw SFRM diffraction images.")
    parser.add_argument("--template-dir", type=Path, required=True,
                        help="Folder containing SAINT's initial per-run active masks.")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="New folder for the ._am mask, previews and CSV summary.")
    parser.add_argument("--prefix", required=True,
                        help="Filename prefix before run and frame numbers, for example sample.")
    parser.add_argument("--output-name", default=None,
                        help="Output filename. Default: PREFIX_arc_static._am.")
    parser.add_argument("--sigma", type=float, default=13.0,
                        help="Gaussian background width in detector pixels. Default: 13.")
    parser.add_argument("--relative-threshold", type=float, default=1.42,
                        help="Required median/background ratio. Default: 1.42.")
    parser.add_argument("--absolute-threshold-adu", type=float, default=35.0,
                        help="Required median-background difference in ADU. Default: 35.")
    parser.add_argument("--min-component-pixels", type=int, default=40,
                        help="Minimum connected-component area. Default: 40.")
    parser.add_argument("--dilation-pixels", type=int, default=4,
                        help="Number of binary dilation iterations. Default: 4.")
    parser.add_argument("--overwrite", action="store_true",
                        help="Allow replacing generated files already in output-dir.")
    parser.add_argument("--no-preview", action="store_true",
                        help="Skip PNG previews.")
    return parser.parse_args()


def discover_runs(input_dir: Path, prefix: str) -> dict[int, list[Path]]:
    pattern = re.compile(rf"^{re.escape(prefix)}_(\d+)_(\d+)\.sfrm$", re.IGNORECASE)
    found: dict[int, dict[int, Path]] = {}
    for path in input_dir.iterdir():
        match = pattern.match(path.name)
        if match:
            run_number, frame_number = map(int, match.groups())
            if frame_number in found.setdefault(run_number, {}):
                raise ValueError(f"Duplicate run/frame number in input directory: {path.name}")
            found[run_number][frame_number] = path
    if not found:
        raise FileNotFoundError(
            f"No files matching {prefix}_<run>_<frame>.sfrm in {input_dir}"
        )
    runs: dict[int, list[Path]] = {}
    for run_number, frame_map in sorted(found.items()):
        frame_numbers = sorted(frame_map)
        expected = list(range(frame_numbers[0], frame_numbers[-1] + 1))
        if frame_numbers != expected:
            missing = sorted(set(expected) - set(frame_numbers))
            raise ValueError(f"Run {run_number} has missing frame numbers {missing}")
        runs[run_number] = [frame_map[frame_number] for frame_number in frame_numbers]
    return runs


def read_detector_image(path: Path) -> np.ndarray:
    data = fabio.open(str(path)).data
    if data.ndim != 2:
        raise ValueError(f"Expected a 2D image, got {data.shape} in {path}")
    if not np.isfinite(data).all():
        raise ValueError(f"Non-finite pixels found in {path}")
    return np.asarray(data)


def detect_persistent_arcs(stack: np.ndarray, args: argparse.Namespace
                           ) -> tuple[np.ndarray, np.ndarray, int]:
    median_image = np.median(stack, axis=0)
    background = gaussian_filter(median_image, sigma=args.sigma)
    candidate_pixels = (
        (median_image > args.relative_threshold * background)
        & ((median_image - background) > args.absolute_threshold_adu)
    )
    labels, component_count = label(candidate_pixels)
    areas = np.bincount(labels.ravel())
    keep = candidate_pixels & (areas[labels] >= args.min_component_pixels)
    if args.dilation_pixels:
        keep = binary_dilation(keep, iterations=args.dilation_pixels)
    return median_image, keep, int(component_count)


def read_baseline_mask(template_dir: Path, prefix: str, run_number: int,
                       expected_shape: tuple[int, int]) -> tuple[object, np.ndarray, Path]:
    template_path = template_dir / f"{prefix}_am_{run_number:02d}_0001.sfrm"
    if not template_path.is_file():
        raise FileNotFoundError(
            f"Missing initial SAINT mask for run {run_number}: {template_path}"
        )
    image = fabio.open(str(template_path))
    if image.data.shape != expected_shape:
        raise ValueError(
            f"Baseline mask size {image.data.shape} differs from detector size "
            f"{expected_shape}: {template_path}"
        )
    return image, image.data != 0, template_path


def write_preview(path: Path, median_image: np.ndarray, arc_mask: np.ndarray,
                  base_active: np.ndarray) -> None:
    low, high = np.percentile(median_image, (1.0, 99.8))
    if high <= low:
        high = low + 1.0
    gray = np.clip((median_image - low) * (255.0 / (high - low)), 0, 255).astype(np.uint8)
    rgb = np.repeat(gray[:, :, None], 3, axis=2)
    rgb[~base_active] = (35, 35, 35)
    rgb[arc_mask] = (235, 45, 45)
    Image.fromarray(rgb, mode="RGB").save(path)


def write_contact_sheet(paths: list[Path], output_path: Path) -> None:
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
        draw.text((x + 8, y + 6), path.stem.replace("preview_run_", "Run "), fill="black")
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
    if args.sigma <= 0 or args.relative_threshold <= 0:
        raise ValueError("sigma and relative-threshold must be positive")

    runs = discover_runs(input_dir, args.prefix)
    output_name = args.output_name or f"{args.prefix}_arc_static._am"
    if not output_name.lower().endswith("._am"):
        raise ValueError("output-name must end with ._am so APEX recognises the active-mask file")
    output_dir.mkdir(parents=True, exist_ok=True)
    mask_path = output_dir / output_name
    summary_path = output_dir / "mask_summary.csv"
    combined_summary_path = output_dir / "combined_mask_summary.txt"
    preview_paths = [output_dir / f"preview_run_{run:02d}.png" for run in runs]
    contact_path = output_dir / "previews_contact_sheet.png"
    existing = [p for p in [mask_path, summary_path, combined_summary_path,
                            *preview_paths, contact_path,
                            output_dir / "preview_combined_static_mask.png"] if p.exists()]
    if existing and not args.overwrite:
        raise FileExistsError(
            "Output already contains generated files. Choose a new output-dir or use --overwrite."
        )

    baseline_masks: list[np.ndarray] = []
    arc_masks: list[np.ndarray] = []
    representative_median = None
    rows: list[dict[str, object]] = []
    output_image = None
    output_header_source = None

    for run_number, frame_paths in runs.items():
        first_frame = read_detector_image(frame_paths[0])
        stack = np.empty((len(frame_paths), *first_frame.shape), dtype=np.float32)
        stack[0] = first_frame
        for frame_index, frame_path in enumerate(frame_paths[1:], start=1):
            image = read_detector_image(frame_path)
            if image.shape != first_frame.shape:
                raise ValueError(
                    f"Run {run_number} has detector image sizes {first_frame.shape} "
                    f"and {image.shape} in {frame_path}"
                )
            stack[frame_index] = image

        median_image, arc_mask, component_count = detect_persistent_arcs(stack, args)
        base_image, base_active, base_path = read_baseline_mask(
            template_dir, args.prefix, run_number, arc_mask.shape
        )
        if output_image is None:
            output_image = base_image
            output_header_source = base_path

        baseline_masks.append(base_active)
        arc_masks.append(arc_mask)
        if representative_median is None:
            representative_median = median_image
        if not args.no_preview:
            preview_path = output_dir / f"preview_run_{run_number:02d}.png"
            write_preview(preview_path, median_image, arc_mask, base_active)

        rows.append({
            "run": run_number,
            "input_frames": len(frame_paths),
            "detector_rows": arc_mask.shape[0],
            "detector_columns": arc_mask.shape[1],
            "components_before_area_filter": component_count,
            "added_arc_pixels": int(arc_mask.sum()),
            "added_arc_percent": 100.0 * float(arc_mask.mean()),
            "baseline_inactive_pixels": int((~base_active).sum()),
            "baseline_mask_file": str(base_path),
        })
        print(
            f"Run {run_number:02d}: read {len(frame_paths)} frames, "
            f"detected {int(arc_mask.sum())} persistent arc pixels "
            f"({100.0 * float(arc_mask.mean()):.4f}%)",
            flush=True,
        )

    if output_image is None or output_header_source is None or representative_median is None:
        raise RuntimeError("No scans were processed")

    # One static mask must be valid for every run, so combine the per-run
    # detector exclusions and baseline masks by intersection of active pixels.
    union_arc_mask = np.logical_or.reduce(arc_masks)
    common_baseline_active = np.logical_and.reduce(baseline_masks)
    final_active = common_baseline_active & ~union_arc_mask

    output_image.data = final_active.astype(np.uint8)
    output_image.header["TYPE"] = "ACTIVE MASK"
    # SFRM header fields have a fixed 72-character value width. Keep this
    # field to a basename so longer Windows paths cannot wrap and corrupt the
    # subsequent header records.
    output_image.header["FILENAM"] = mask_path.name
    output_image.write(str(mask_path))
    saved = fabio.open(str(mask_path)).data
    if saved.shape != final_active.shape or not np.array_equal(saved != 0, final_active):
        raise IOError(f"Read-back verification failed for {mask_path}")

    with summary_path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    combined_summary_path.write_text(
        f"Static mask file: {mask_path}\n"
        f"Detector size: {final_active.shape[0]} rows x {final_active.shape[1]} columns\n"
        f"Active pixels: {int(final_active.sum())}\n"
        f"Inactive pixels: {int((~final_active).sum())}\n"
        f"Inactive area: {100.0 * float((~final_active).mean()):.8f}%\n",
        encoding="utf-8",
    )

    if not args.no_preview:
        write_preview(
            output_dir / "preview_combined_static_mask.png",
            representative_median, union_arc_mask, common_baseline_active,
        )
        write_contact_sheet(preview_paths, contact_path)

    print(f"Wrote one Bruker ACTIVE MASK ._am file: {mask_path}")
    print(
        f"Combined mask: {int((~final_active).sum())} inactive pixels "
        f"({100.0 * float((~final_active).mean()):.4f}%)"
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
