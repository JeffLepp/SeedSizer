from skimage.io             import imread
from skimage.filters        import threshold_otsu
from skimage.measure        import label, regionprops
from skimage.transform      import rescale
from skimage.measure        import regionprops_table
from skimage.morphology     import remove_small_objects
from pathlib                import Path
from scipy                  import ndimage as ndi
from skimage.feature        import peak_local_max
from skimage.segmentation   import watershed

import matplotlib.pyplot as plt
import imageio.v3 as iio
import seaborn as sns
import pandas as pd
import numpy as np
import tifffile
import openpyxl
import contextlib
import io
import re
import sys
import os
import gc
import queue
import threading
import time

import tkinter as tk
from tkinter import ttk
from tkinter import filedialog
from tkinter import messagebox

from PIL import Image, ImageTk, ImageDraw
Image.MAX_IMAGE_PIXELS = None  # disable Pillow’s decompression bomb limit - don't bomb yourself :P
import warnings
warnings.filterwarnings("ignore", category=UserWarning)

import importlib.metadata
try:
    importlib.metadata.version("imageio")
except importlib.metadata.PackageNotFoundError:
    import imageio
    imageio.__version__ = "3.0.0"  # dummy fallback for frozen apps


PPI = 1200                                                                      # Pixels per inch
PP_SQMM = (PPI / 25.4) ** 2                                                     # Pixels per square millimeter
PX_PER_MM = PPI / 25.4                                                          # pixels per millimeter
FILTER = 0.1                                                                    # This is basically used saying we won't accept anything < .1 mm^2 in size
MINSIZE = .5                                                                    # This is the minimum size of a seed we want to consider, in this case 50% of the median area   

MIN_SEED_AREA_MM2 = 0.12                                                        # Absolute lower bound; keeps dust from defining "median seed"
MIN_REFERENCE_SEED_AREA_MM2 = 0.20                                              # Floor used for clump estimates when scans are noisy
MAX_SINGLE_SEED_AREA_MM2 = 6.0
MAX_CLUMP_AREA_MM2 = 200.0
MAX_SINGLE_ASPECT_RATIO = 5.5
MAX_CLUMP_ASPECT_RATIO = 9.0
MIN_SOLIDITY = 0.45
CLUMP_FACTOR = 1.9
DEFAULT_CLUMP_MODE = "hybrid"
CLUMP_MODES = {"area", "hybrid", "watershed"}
START_LOGO_PATH = Path(__file__).resolve().parent / "Assets" / "seedsizer_logo_banner.png"
START_LOGO_DEFAULT_WIDTH = 672
START_LOGO_DEFAULT_HEIGHT = 273

DEGENERATE_FG = 0.15                                                            # >15% of the bed being seed is physically impossible for one layer
FALLBACK_THRESHOLD = 50.0                                                       # fallback for Otsu-degenerate scans; keeps dim seed bodies intact
EMPTY_FOREGROUND_FG = 0.00001
LOW_CONTRAST_GRAY = 18.0
NOISY_BACKGROUND_MAD = 6.0
THRESHOLD_DISAGREE_RATIO = 5.0
MIN_PLAUSIBLE_DPI = 300
MAX_PLAUSIBLE_DPI = 2400
MAX_DPI_AXIS_MISMATCH = 0.02
METADATA_DPI_WARNING = 0.02

OVERLAY_MAX_SIDE = 1800
TESTER_PREVIEW_MAX_SIDE = 3200
TESTER_MAX_RENDER_SIDE = 4096
OVERLAY_COLORS = {
    "single": (46, 204, 113, 110),
    "clump": (255, 193, 7, 135),
    "rejected": (231, 76, 60, 115),
    "single_outline": (0, 128, 72, 255),
    "clump_outline": (176, 112, 0, 255),
    "rejected_outline": (150, 28, 20, 255),
}

#################################################################################################################################################################################################
#
# Though to make this more user friendly, I made adjustable parameters above to match your image requirements. 
#
#       PPI is the pixels per inch, which is 1200 for the .tif images used to develope this.
#       PP_SQMM is the pixels per square millimeter, which is calculated from PPI, you shouldn't have to change this even if your PPI is different. If you want metric distance, change the equation accordingly.
#       FILTER is the minimum size of a object (in my case a seed) you want to even accept. This is used such that it removed objects smaller than a 1/10 mm^2.
#       MINSIZE is the minimum size of a object you want to include in calculations. This is used such that it removed objects smaller than 4/10 the median size of all objects.
#
#################################################################################################################################################################################################


def _as_grayscale_float(raw_image):
    if raw_image.dtype == np.uint16:    # thresholds below are in 0-255 units
        raw_image = raw_image.astype(np.float32) * np.float32(255.0 / 65535.0)
    if raw_image.ndim == 2:
        return raw_image.astype(np.float32)

    if raw_image.ndim == 3:
        channels_last = raw_image.shape[2]
        if channels_last in (3, 4):                     # RGB / RGBA: average colour, drop alpha
            return np.mean(raw_image[:, :, :3], axis=2).astype(np.float32)
        if channels_last == 2:                          # gray + alpha: the gray channel only
            return raw_image[:, :, 0].astype(np.float32)
        if channels_last == 1:
            return raw_image[:, :, 0].astype(np.float32)
        if raw_image.shape[0] in (3, 4) and channels_last > 4:   # planar (C, H, W)
            return np.mean(raw_image[:3], axis=0).astype(np.float32)

    # Multi-page stacks and other layouts used to be averaged over the wrong
    # axis without any warning; refuse them so the error is visible.
    raise ValueError(
        f"Unsupported image layout {raw_image.shape}; expected one grayscale or RGB page."
    )


def _quality_note(parts):
    return " ".join(part for part in parts if part)


def _robust_median_mad(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return 0.0, 0.0
    median = float(np.median(values))
    mad = float(np.median(np.abs(values - median))) * 1.4826
    return median, mad


def _foreground_fraction(grayscale_image, threshold_value):
    return float((grayscale_image > threshold_value).mean())


def _threshold_decision(grayscale_image):
    sample = grayscale_image[::4, ::4]
    finite = sample[np.isfinite(sample)]
    if finite.size == 0:
        return {
            "threshold": FALLBACK_THRESHOLD,
            "otsu_threshold": FALLBACK_THRESHOLD,
            "otsu_foreground": 0.0,
            "fallback_foreground": 0.0,
            "category": "empty scan",
            "used_fallback": True,
            "note": f"Threshold check: image contained no finite pixel values; used fixed threshold {FALLBACK_THRESHOLD:.0f}.",
        }

    otsu_threshold = float(threshold_otsu(grayscale_image))
    otsu_foreground = _foreground_fraction(grayscale_image, otsu_threshold)
    fallback_foreground = _foreground_fraction(grayscale_image, FALLBACK_THRESHOLD)
    median, mad = _robust_median_mad(finite)
    p95, p99, p999 = (float(v) for v in np.percentile(finite, [95, 99, 99.9]))
    contrast = p999 - median

    category = "normal"
    notes = []
    if fallback_foreground <= EMPTY_FOREGROUND_FG and p999 <= FALLBACK_THRESHOLD:
        category = "empty scan"
        notes.append("almost no seed-bright pixels were present")
    elif otsu_foreground > DEGENERATE_FG:
        if contrast < LOW_CONTRAST_GRAY:
            category = "low contrast scan"
            notes.append("foreground contrast was low")
        elif mad >= NOISY_BACKGROUND_MAD:
            category = "noisy background"
            notes.append("background noise was high")
        else:
            category = "too much foreground"
            notes.append("Otsu marked too much of the bed as foreground")

    otsu_too_much_foreground = otsu_foreground > DEGENERATE_FG
    fallback_is_helpful = (
        fallback_foreground > EMPTY_FOREGROUND_FG
        and fallback_foreground <= DEGENERATE_FG
        and fallback_foreground <= otsu_foreground * 0.75
    )
    fixed_is_much_smaller = (
        otsu_too_much_foreground
        and fallback_foreground > EMPTY_FOREGROUND_FG
        and otsu_foreground / fallback_foreground >= THRESHOLD_DISAGREE_RATIO
    )
    if fixed_is_much_smaller:
        notes.append("Otsu and fixed-threshold foreground disagreed strongly")

    used_fallback = category == "empty scan" or (otsu_too_much_foreground and fallback_is_helpful)
    threshold_value = FALLBACK_THRESHOLD if used_fallback else otsu_threshold
    if used_fallback:
        lead = (
            f"Threshold check: {category}; used fixed threshold {FALLBACK_THRESHOLD:.0f} "
            f"instead of Otsu {otsu_threshold:.1f}."
        )
    elif otsu_too_much_foreground:
        lead = (
            f"Threshold check: {category}; kept Otsu threshold {otsu_threshold:.1f} "
            f"because fixed threshold {FALLBACK_THRESHOLD:.0f} did not reduce foreground."
        )
    else:
        lead = f"Threshold check: Otsu threshold {otsu_threshold:.1f} accepted."

    if notes:
        lead += " " + ". ".join(notes) + "."
    lead += (
        f" Foreground: Otsu {otsu_foreground:.2%}, fixed {fallback_foreground:.2%}; "
        f"background median {median:.1f}, MAD {mad:.1f}, p99.9 {p999:.1f}."
    )

    return {
        "threshold": float(threshold_value),
        "otsu_threshold": float(otsu_threshold),
        "otsu_foreground": float(otsu_foreground),
        "fallback_foreground": float(fallback_foreground),
        "median": float(median),
        "mad": float(mad),
        "p95": float(p95),
        "p99": float(p99),
        "p999": float(p999),
        "category": category,
        "used_fallback": bool(used_fallback),
        "note": lead if used_fallback or category != "normal" else "",
    }


def _ratio_to_float(value):
    if value is None:
        return None
    if isinstance(value, (tuple, list)) and len(value) == 2:
        den = float(value[1])
        return None if den == 0 else float(value[0]) / den
    if hasattr(value, "numerator") and hasattr(value, "denominator"):
        den = float(value.denominator)
        return None if den == 0 else float(value.numerator) / den
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _resolution_unit_to_inches(unit):
    if unit is None:
        return 1.0
    text = str(unit).lower()
    if "centimeter" in text or text in {"3", "resolutionunit.centimeter"}:
        return 2.54
    if "inch" in text or text in {"2", "resolutionunit.inch"}:
        return 1.0
    return None


def _read_metadata_dpi(path):
    """Return (x_dpi, y_dpi, source, error). error is a short message when the
    metadata could not be read at all, so the calibration note can say so."""
    errors = []
    suffix = path.suffix.lower()
    if suffix in {".tif", ".tiff"}:
        try:
            with tifffile.TiffFile(path) as tif:
                tags = tif.pages[0].tags
                x = _ratio_to_float(tags["XResolution"].value if "XResolution" in tags else None)
                y = _ratio_to_float(tags["YResolution"].value if "YResolution" in tags else None)
                unit = _resolution_unit_to_inches(tags["ResolutionUnit"].value if "ResolutionUnit" in tags else None)
                if x and y and unit:
                    return x * unit, y * unit, "TIFF metadata", None
        except Exception as exc:
            errors.append(f"TIFF tags unreadable ({type(exc).__name__})")

    try:
        with Image.open(path) as img:
            dpi = img.info.get("dpi")
            if dpi and len(dpi) >= 2:
                x = _ratio_to_float(dpi[0])
                y = _ratio_to_float(dpi[1])
                if x and y:
                    return x, y, "image metadata", None
    except Exception as exc:
        errors.append(f"image header unreadable ({type(exc).__name__})")

    return None, None, None, "; ".join(errors) or None


def _format_dpi(value):
    return f"{float(value):.0f}" if abs(float(value) - round(float(value))) < 0.05 else f"{float(value):.1f}"


def _calibration_from_settings(path, calibration=None):
    calibration = calibration or {}
    mode = calibration.get("mode", "auto")
    notes = []
    default_dpi = float(calibration.get("default_dpi", PPI) or PPI)
    if not (MIN_PLAUSIBLE_DPI <= default_dpi <= MAX_PLAUSIBLE_DPI):
        notes.append(f"Default DPI {_format_dpi(default_dpi)} looks implausible; using {_format_dpi(PPI)}.")
        default_dpi = float(PPI)
    manual_dpi = float(calibration.get("manual_dpi", default_dpi) or default_dpi)
    ppi = default_dpi
    mode_label = mode

    metadata_x, metadata_y, metadata_source, metadata_error = _read_metadata_dpi(path)
    if metadata_error:
        notes.append(f"Could not read image DPI metadata: {metadata_error}.")
    metadata_valid = False
    metadata_ppi = None
    if metadata_x and metadata_y:
        metadata_ppi = (metadata_x + metadata_y) / 2.0
        axis_mismatch = abs(metadata_x - metadata_y) / max(metadata_ppi, 1.0)
        metadata_valid = (
            MIN_PLAUSIBLE_DPI <= metadata_ppi <= MAX_PLAUSIBLE_DPI
            and axis_mismatch <= MAX_DPI_AXIS_MISMATCH
        )
        # Say only that the metadata was ignored; which DPI is used instead
        # depends on the mode and is reported below.
        if axis_mismatch > MAX_DPI_AXIS_MISMATCH:
            notes.append(
                f"Image DPI axes disagree ({_format_dpi(metadata_x)} x {_format_dpi(metadata_y)});"
                " metadata ignored."
            )
        elif not (MIN_PLAUSIBLE_DPI <= metadata_ppi <= MAX_PLAUSIBLE_DPI):
            notes.append(
                f"Image DPI metadata looks implausible ({_format_dpi(metadata_ppi)}); metadata ignored."
            )

    if mode == "manual":
        if MIN_PLAUSIBLE_DPI <= manual_dpi <= MAX_PLAUSIBLE_DPI:
            ppi = manual_dpi
            mode_label = "manual"
            if metadata_valid and abs(metadata_ppi - ppi) / ppi > METADATA_DPI_WARNING:
                notes.append(
                    f"Manual DPI {_format_dpi(ppi)} overrides {metadata_source}"
                    f" {_format_dpi(metadata_ppi)}."
                )
        else:
            notes.append(
                f"Manual DPI {_format_dpi(manual_dpi)} looks implausible;"
                f" using {_format_dpi(default_dpi)} DPI default."
            )
    elif mode == "fixed":
        ppi = default_dpi
        mode_label = "fixed"
        if metadata_valid and abs(metadata_ppi - ppi) / ppi > METADATA_DPI_WARNING:
            notes.append(
                f"Image metadata says {_format_dpi(metadata_ppi)} DPI;"
                f" fixed setting uses {_format_dpi(ppi)} DPI."
            )
    else:
        mode_label = "auto"
        if metadata_valid:
            ppi = metadata_ppi
            if abs(ppi - default_dpi) / default_dpi > METADATA_DPI_WARNING:
                notes.append(
                    f"Using {metadata_source} DPI {_format_dpi(ppi)} instead of"
                    f" default {_format_dpi(default_dpi)}."
                )
        elif notes:
            notes.append(f"Using {_format_dpi(default_dpi)} DPI default.")
        else:
            notes.append(
                f"No reliable image DPI metadata found; using {_format_dpi(default_dpi)} DPI default."
            )

    pp_sqmm = (ppi / 25.4) ** 2
    px_per_mm = ppi / 25.4
    return {
        "mode": mode_label,
        "ppi": float(ppi),
        "pp_sqmm": float(pp_sqmm),
        "px_per_mm": float(px_per_mm),
        "note": _quality_note(notes),
    }


def _calibration_columns(calibration_info):
    return {
        "CalibrationMode": calibration_info["mode"],
        "CalibrationPPI": float(calibration_info["ppi"]),
        "CalibrationNote": calibration_info["note"],
    }


def _threshold_columns(threshold_info, clump_mode):
    """Threshold/clump-mode columns, shared by every result row so the CSV
    columns never shift between empty and non-empty scans."""
    threshold_info = threshold_info or {}
    used_fallback = threshold_info.get("used_fallback")
    return {
        "ThresholdMethod": "" if used_fallback is None else ("fixed_fallback" if used_fallback else "otsu"),
        "ThresholdValue": float(threshold_info["threshold"]) if "threshold" in threshold_info else "",
        "ThresholdCategory": threshold_info.get("category", ""),
        "ThresholdOtsuForeground": float(threshold_info["otsu_foreground"]) if "otsu_foreground" in threshold_info else "",
        "ThresholdFallbackForeground": float(threshold_info["fallback_foreground"]) if "fallback_foreground" in threshold_info else "",
        "ClumpMode": clump_mode or "",
    }


def _empty_result(path, processing_note, raw_object_count, rejected_object_count=None, calibration_info=None,
                  threshold_info=None, clump_mode=None):
    if rejected_object_count is None:
        rejected_object_count = raw_object_count
    calibration_info = calibration_info or _calibration_from_settings(path)
    processing_note = _quality_note([processing_note, calibration_info["note"]])

    print(f"Filepath: {path}")
    print("Total number of filtered seeds: 0")
    print(f"Average seed size: unavailable ({processing_note})")
    print()

    return {
        "fileName": path.name,
        "objectNumber": "",
        "Area": "",
        "StdArea": "",
        "Length": "",
        "StdLength": "",
        "Width": "",
        "StdWidth": "",
        "Eccentricity": "",
        "StdEccentricity": "",
        "sscount": 0,
        "AvgSizeOfOneSeed": "",
        "ProcessingNote": processing_note,
        "RawObjectCount": int(raw_object_count),
        "AcceptedObjectCount": 0,
        "RejectedObjectCount": int(rejected_object_count),
        "ReferenceSeedArea": "",
        **_threshold_columns(threshold_info, clump_mode),
        **_calibration_columns(calibration_info),
    }


def _error_result(path, exc, calibration=None, clump_mode=None):
    """Row for a scan that could not be processed. Counts are blank, not 0, so a
    failed scan can't be mistaken for an empty packet."""
    try:
        calibration_info = _calibration_from_settings(path, calibration)
    except Exception:       # the same broken file may fail here too; the row must still be written
        calibration_info = {"mode": "", "ppi": float("nan"), "note": ""}
    with contextlib.redirect_stdout(io.StringIO()):
        row = _empty_result(path, "", 0, calibration_info=calibration_info, clump_mode=clump_mode)
    row.update(sscount="", RawObjectCount="", AcceptedObjectCount="", RejectedObjectCount="",
               ProcessingNote=f"ERROR: scan could not be processed ({type(exc).__name__}: {exc}). Count left blank.")
    return row


def _degenerate_prefix(threshold_info):
    """Keep the fallback visible on the early-exit paths too, so a scan is never
    silently rescued without it showing up in the output."""
    if threshold_info and threshold_info.get("note"):
        return threshold_info["note"] + " "
    return ""


def _diagnostics_payload(path, grayscale_image, labeled_image, df_all, df_filtered, clumps,
                         threshold_value, threshold_info, result):
    accepted_labels = set(df_filtered["label"].astype(int)) if "label" in df_filtered else set()
    clump_labels = set(clumps["label"].astype(int)) if "label" in clumps else set()
    all_labels = set(df_all["label"].astype(int)) if "label" in df_all else set()
    return {
        "path": path,
        "grayscale": grayscale_image,
        "labeled": labeled_image,
        "df_all": df_all.copy(),
        "df_filtered": df_filtered.copy(),
        "clumps": clumps.copy(),
        "accepted_labels": accepted_labels,
        "clump_labels": clump_labels,
        "rejected_labels": all_labels - accepted_labels,
        "threshold": float(threshold_value),
        "otsu_degenerate": bool(threshold_info.get("used_fallback", False)) if threshold_info else False,
        "threshold_info": dict(threshold_info or {}),
        "result": result,
    }


def _clump_count_area(row, reference_seed_area):
    return max(2, int(round(float(row["area_mm2"]) / reference_seed_area)))


def _clump_count_watershed(labeled_image, row, reference_seed_area, pp_sqmm):
    area_estimate = _clump_count_area(row, reference_seed_area)
    try:
        label_id = int(row["label"])
        y0, x0 = int(row["bbox-0"]), int(row["bbox-1"])
        y1, x1 = int(row["bbox-2"]), int(row["bbox-3"])
    except (KeyError, TypeError, ValueError):
        return area_estimate, 0

    mask = labeled_image[y0:y1, x0:x1] == label_id
    if not np.any(mask):
        return area_estimate, 0

    seed_area_px = max(reference_seed_area * pp_sqmm, 1.0)
    seed_radius_px = np.sqrt(seed_area_px / np.pi)
    min_distance = max(6, int(seed_radius_px * 0.55))
    distance = ndi.distance_transform_edt(mask)
    coords = peak_local_max(
        distance,
        labels=mask,
        min_distance=min_distance,
        threshold_abs=max(2.0, seed_radius_px * 0.25),
        exclude_border=False,
        num_peaks=max(2, int(area_estimate * 2.5)),
    )
    if len(coords) < 2:
        return area_estimate, int(len(coords))

    markers = np.zeros(mask.shape, dtype=np.int32)
    for index, (y, x) in enumerate(coords, start=1):
        markers[y, x] = index
    segments = watershed(-distance, markers, mask=mask)
    props = regionprops(segments)
    min_segment_area = seed_area_px * 0.25
    valid_segments = [prop for prop in props if prop.area >= min_segment_area]
    if len(valid_segments) < 2:
        return area_estimate, int(len(valid_segments))
    return int(len(valid_segments)), int(len(valid_segments))


def _apply_clump_counts(clumps, labeled_image, reference_seed_area, pp_sqmm, clump_mode):
    if clump_mode not in CLUMP_MODES:
        clump_mode = DEFAULT_CLUMP_MODE

    if clumps.empty:
        clumps["clump_size_area"] = []
        clumps["clump_size_split"] = []
        clumps["clump_size"] = []
        return clumps

    clumps = clumps.copy()
    area_counts = []
    split_counts = []
    final_counts = []
    for _, row in clumps.iterrows():
        area_count = _clump_count_area(row, reference_seed_area)
        split_count, split_markers = _clump_count_watershed(labeled_image, row, reference_seed_area, pp_sqmm)
        area_counts.append(area_count)
        split_counts.append(split_count if split_markers >= 2 else 0)
        if clump_mode == "watershed":
            final_counts.append(split_count)
        elif clump_mode == "hybrid" and split_markers >= 2 and 0.5 * area_count <= split_count <= 1.8 * area_count:
            final_counts.append(split_count)
        else:
            final_counts.append(area_count)

    clumps["clump_size_area"] = area_counts
    clumps["clump_size_split"] = split_counts
    clumps["clump_size"] = final_counts
    return clumps


def _analyze_scan(filename, calibration=None, include_diagnostics=False, clump_mode=DEFAULT_CLUMP_MODE):
    if clump_mode not in CLUMP_MODES:
        clump_mode = DEFAULT_CLUMP_MODE

    ### Image Manipulation ###

    path = Path(filename).resolve()
    calibration_info = _calibration_from_settings(path, calibration)
    pp_sqmm = calibration_info["pp_sqmm"]
    px_per_mm = calibration_info["px_per_mm"]
    raw_image = iio.imread(path)
    grayscale_image = _as_grayscale_float(raw_image)
    del raw_image
    gc.collect() 

    threshold_info = _threshold_decision(grayscale_image)
    threshold_value = threshold_info["threshold"]

    binary_image = grayscale_image > threshold_value
    binary_clean = remove_small_objects(binary_image, min_size=int(pp_sqmm * FILTER))
    labeled_image = label(binary_clean).astype(np.int32, copy=False)    # int64 -> int32 halves memory; far below 2**31 objects


    ### Image Analysis ###

    binary_seed = regionprops_table(
        labeled_image,
        properties=[
            "label",
            "area",
            "bbox",
            "eccentricity",
            "solidity",
            "major_axis_length",
            "minor_axis_length",
            "centroid",
        ],
    )        
                                                                                        # ^^ Collection of area's of the connected components (collection of adjascent pixels labeled 1, which make up the seed)
    df = pd.DataFrame(binary_seed)                                                      # This turns our dictionary of connected components into a pandas dataframe
    df_all = df.copy()
    raw_object_count = len(df)

    if df.empty:
        result = _empty_result(path, _degenerate_prefix(threshold_info)
                               + "No seed-like objects found after thresholding.", raw_object_count, 0, calibration_info,
                               threshold_info, clump_mode)
        diagnostics = _diagnostics_payload(
            path, grayscale_image, labeled_image, df_all, df, pd.DataFrame(),
            threshold_value, threshold_info, result,
        ) if include_diagnostics else None
        return result, diagnostics

    df["area_mm2"] = df["area"] / pp_sqmm                                               # Convert connected components to mm^2 using the active scan calibration
    df["aspect_ratio"] = df["major_axis_length"] / df["minor_axis_length"]
    df["length_mm"] = df["major_axis_length"] / px_per_mm
    df["width_mm"] = df["minor_axis_length"] / px_per_mm
    df.replace([np.inf, -np.inf], np.nan, inplace=True)
    df.dropna(inplace=True)
    if df.empty:
        result = _empty_result(path, _degenerate_prefix(threshold_info)
                               + "All detected objects had invalid shape measurements.", raw_object_count,
                               calibration_info=calibration_info, threshold_info=threshold_info,
                               clump_mode=clump_mode)
        diagnostics = _diagnostics_payload(
            path, grayscale_image, labeled_image, df_all, df, pd.DataFrame(),
            threshold_value, threshold_info, result,
        ) if include_diagnostics else None
        return result, diagnostics

    ### Statistical Analysis ###

    plausible_single = df[
        (df["area_mm2"].between(MIN_SEED_AREA_MM2, MAX_SINGLE_SEED_AREA_MM2))
        & (df["aspect_ratio"] <= MAX_SINGLE_ASPECT_RATIO)
        & (df["solidity"] >= MIN_SOLIDITY)
    ]
    if plausible_single.empty:
        reference_seed_area = max(float(df["area_mm2"].median()), MIN_REFERENCE_SEED_AREA_MM2)
    else:
        reference_seed_area = max(float(plausible_single["area_mm2"].median()), MIN_REFERENCE_SEED_AREA_MM2)

    min_area_mm2 = max(MIN_SEED_AREA_MM2, MINSIZE * reference_seed_area)
    shape_ok = (
        (df["aspect_ratio"] <= MAX_SINGLE_ASPECT_RATIO)
        & (df["solidity"] >= MIN_SOLIDITY)
    )
    clump_shape_ok = (
        (df["aspect_ratio"] <= MAX_CLUMP_ASPECT_RATIO)
        & (df["solidity"] >= MIN_SOLIDITY * 0.65)
        & (df["area_mm2"] <= MAX_CLUMP_AREA_MM2)
    )
    df_filtered = df[
        (df["area_mm2"] >= min_area_mm2)
        & (shape_ok | ((df["area_mm2"] > CLUMP_FACTOR * reference_seed_area) & clump_shape_ok))
    ]

    clumps = df_filtered[df_filtered["area_mm2"] > CLUMP_FACTOR * reference_seed_area].copy()
    clumps = _apply_clump_counts(clumps, labeled_image, reference_seed_area, pp_sqmm, clump_mode)

    size_clumps = clumps["clump_size"].sum()                                            # Counting number of seeds in clumps
    size_singles = len(df_filtered[df_filtered["area_mm2"] <= CLUMP_FACTOR * reference_seed_area])
    total_size = size_clumps + size_singles                                             # Aggregate seed count                                      
    total_area = df_filtered["area_mm2"].sum()

    single_seed_areas = df_filtered[df_filtered["area_mm2"] <= CLUMP_FACTOR * reference_seed_area]["area_mm2"]
    mean_beta = single_seed_areas.mean()
    quality_notes = []
    if threshold_info["note"]:
        quality_notes.append(threshold_info["note"])
    if clump_mode != "area" and not clumps.empty:
        area_total = int(clumps["clump_size_area"].sum())
        split_total = int(clumps["clump_size_split"].replace(0, np.nan).dropna().sum())
        final_total = int(clumps["clump_size"].sum())
        if abs(final_total - area_total) >= max(3, int(0.05 * max(area_total, 1))):
            quality_notes.append(
                f"Clump splitting adjusted counted clumps to {final_total} seeds "
                f"versus {area_total} by area estimate"
                + (f" and {split_total} by watershed markers." if split_total else ".")
            )
    if pd.isna(mean_beta):
        if df_filtered.empty:
            quality_notes.append("No filtered seed objects found; average single seed size unavailable.")
        else:
            quality_notes.append("No single seed objects found; detected objects may all be clumps.")
    if raw_object_count > 0 and len(df_filtered) / raw_object_count < 0.25:
        quality_notes.append("Most thresholded objects were rejected as dust/artifacts.")
    if len(df_filtered) >= 20 and reference_seed_area <= MIN_REFERENCE_SEED_AREA_MM2 * 1.05:
        quality_notes.append("Reference seed area hit the lower safety bound; inspect scan quality.")
    if total_size >= 50 and total_size > 10 * len(df_filtered):    # correct clumpy packets in tests stay under 6x
        # Real packets are mostly separate seeds; a count driven by a few huge objects means glare, a
        # lifted lid, the wrong DPI or a non-black bed. Flag it; the count itself is unchanged.
        quality_notes.insert(0, f"WARNING: implausible count: {total_size} seeds estimated from only "
                                f"{len(df_filtered)} accepted objects. Check the overlay before using this row.")
    if calibration_info["note"]:
        quality_notes.append(f"Calibration check: {calibration_info['note']}")
    processing_note = _quality_note(quality_notes)

    length_mm = df_filtered["length_mm"]
    width_mm  = df_filtered["width_mm"]

    # --- Requested stats / column names ---
    area_mean = df_filtered["area_mm2"].mean()
    area_std  = df_filtered["area_mm2"].std()

    len_mean  = length_mm.mean()
    len_std   = length_mm.std()

    wid_mean  = width_mm.mean()
    wid_std   = width_mm.std()

    ecc_mean  = df_filtered["eccentricity"].mean()
    ecc_std   = df_filtered["eccentricity"].std()

    ### Output ###
    print(f"Filepath: {path}")
    print(f"Total number of filtered seeds: {total_size}")
    if pd.isna(mean_beta):
        print(f"Average seed size: unavailable ({processing_note})")
    else:
        print(f"Average seed size: {mean_beta:.3f} mm²")
        if processing_note:
            print(f"Processing note: {processing_note}")
    print()

    result = {
        "fileName": path.name,
        "objectNumber": "",             # per-image summary => leave blank; see note below
        "Area": float(area_mean),       # mean area (mm^2)
        "StdArea": float(area_std),     # std dev of area (mm^2)
        "Length": float(len_mean),      # mean major axis (mm)
        "StdLength": float(len_std),    # std dev major axis (mm)
        "Width": float(wid_mean),       # mean minor axis (mm)
        "StdWidth": float(wid_std),     # std dev minor axis (mm)
        "Eccentricity": float(ecc_mean),# mean eccentricity (0-1) - correlates to degree of roundness vs oval
        "StdEccentricity": float(ecc_std),
        "sscount": int(total_size),     # clump-aware seed count
        "AvgSizeOfOneSeed": "" if pd.isna(mean_beta) else float(mean_beta),
        "ProcessingNote": processing_note,
        "RawObjectCount": int(raw_object_count),
        "AcceptedObjectCount": int(len(df_filtered)),
        "RejectedObjectCount": int(raw_object_count - len(df_filtered)),
        "ReferenceSeedArea": float(reference_seed_area),
        **_threshold_columns(threshold_info, clump_mode),
        **_calibration_columns(calibration_info),
    }
    diagnostics = _diagnostics_payload(
        path, grayscale_image, labeled_image, df_all, df_filtered, clumps,
        threshold_value, threshold_info, result,
    ) if include_diagnostics else None
    return result, diagnostics


def Run(filename, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    result, _diagnostics = _analyze_scan(filename, calibration=calibration, include_diagnostics=False, clump_mode=clump_mode)
    return result


def _scale_to_uint8(grayscale_image):
    finite = grayscale_image[np.isfinite(grayscale_image)]
    if finite.size == 0:
        return np.zeros(grayscale_image.shape, dtype=np.uint8)
    low, high = np.percentile(finite, [1, 99])
    if high <= low:
        low, high = float(finite.min()), float(finite.max())
    if high <= low:
        return np.zeros(grayscale_image.shape, dtype=np.uint8)
    scaled = (np.clip(grayscale_image, low, high) - low) * (255.0 / (high - low))
    return scaled.astype(np.uint8)


def _boundary_mask(mask):
    if not np.any(mask):
        return mask
    eroded = ndi.binary_erosion(mask, structure=np.ones((3, 3), dtype=bool), border_value=0)
    return mask ^ eroded


def _make_raw_preview_image(diagnostics, max_side=OVERLAY_MAX_SIDE):
    preview = Image.fromarray(_scale_to_uint8(diagnostics["grayscale"])).convert("RGB")
    preview.thumbnail((max_side, max_side), Image.Resampling.LANCZOS)
    return preview


def _make_overlay_image(diagnostics, max_side=OVERLAY_MAX_SIDE):
    grayscale = diagnostics["grayscale"]
    labeled_image = diagnostics["labeled"]
    accepted_labels = diagnostics["accepted_labels"]
    clump_labels = diagnostics["clump_labels"]
    rejected_labels = diagnostics["rejected_labels"]
    single_labels = accepted_labels - clump_labels

    category = np.zeros(labeled_image.shape, dtype=np.uint8)
    if rejected_labels:
        category[np.isin(labeled_image, list(rejected_labels))] = 3
    if single_labels:
        category[np.isin(labeled_image, list(single_labels))] = 1
    if clump_labels:
        category[np.isin(labeled_image, list(clump_labels))] = 2

    boundary = np.zeros(labeled_image.shape, dtype=np.uint8)
    for value in (1, 2, 3):
        mask = category == value
        if np.any(mask):
            boundary[_boundary_mask(mask)] = value

    original_size = (grayscale.shape[1], grayscale.shape[0])
    bg = _make_raw_preview_image(diagnostics, max_side=max_side)
    display_size = bg.size

    category_img = Image.fromarray(category).resize(display_size, Image.Resampling.NEAREST)
    boundary_img = Image.fromarray(boundary).resize(display_size, Image.Resampling.NEAREST)
    category_small = np.array(category_img)
    boundary_small = np.array(boundary_img)

    overlay = Image.new("RGBA", display_size, (0, 0, 0, 0))
    overlay_pixels = np.array(overlay)
    color_map = {
        1: OVERLAY_COLORS["single"],
        2: OVERLAY_COLORS["clump"],
        3: OVERLAY_COLORS["rejected"],
    }
    outline_map = {
        1: OVERLAY_COLORS["single_outline"],
        2: OVERLAY_COLORS["clump_outline"],
        3: OVERLAY_COLORS["rejected_outline"],
    }
    for value, color in color_map.items():
        overlay_pixels[category_small == value] = color
    for value, color in outline_map.items():
        overlay_pixels[boundary_small == value] = color

    combined = Image.alpha_composite(bg.convert("RGBA"), Image.fromarray(overlay_pixels, mode="RGBA"))
    draw = ImageDraw.Draw(combined)
    scale_x = display_size[0] / max(1, original_size[0])
    scale_y = display_size[1] / max(1, original_size[1])
    clumps = diagnostics["clumps"]
    if not clumps.empty:
        for _, row in clumps.iterrows():
            x = float(row.get("centroid-1", 0)) * scale_x
            y = float(row.get("centroid-0", 0)) * scale_y
            text = str(int(row.get("clump_size", 2)))
            draw.text((x + 4, y + 4), text, fill=(255, 255, 255, 255))

    return combined.convert("RGB")


def CreateOverlay(filename, calibration=None, output_path=None, max_side=OVERLAY_MAX_SIDE, clump_mode=DEFAULT_CLUMP_MODE):
    result, diagnostics = _analyze_scan(filename, calibration=calibration, include_diagnostics=True, clump_mode=clump_mode)
    overlay = _make_overlay_image(diagnostics, max_side=max_side)
    if output_path:
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        overlay.save(output_path)
    return overlay, result


# This is where we cycle through each image in the folder that was passed by the user
def _find_tif_files(folder_path):
    return sorted(
        path for path in folder_path.iterdir()
        if path.is_file() and path.suffix.lower() in {".tif", ".tiff"}
    )


def _safe_filename_part(value):
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("._")
    return safe or "scan"


def _default_output_dir(folder_path):
    return Path(folder_path).parent


def _output_csv_path(folder_path, reserved_paths=None):
    """Save each scan folder's CSV in its parent directory."""
    folder_path = Path(folder_path)
    output_dir = _default_output_dir(folder_path)
    stem = f"{_safe_filename_part(folder_path.name)}_data"

    candidate = output_dir / f"{stem}.csv"
    if reserved_paths is not None:
        index = 2
        while candidate.resolve() in reserved_paths:
            candidate = output_dir / f"{stem}_{index}.csv"
            index += 1
        reserved_paths.add(candidate.resolve())
    return candidate


def _resolve_existing_output(output_csv, on_existing_output=None, reserved_paths=None):
    """Returns (path, overwrite). on_existing_output(path) returns "overwrite" or
    "new"; without one (scripts, tests) a new timestamped file is written."""
    if not output_csv.exists():
        return output_csv, False
    if on_existing_output and on_existing_output(output_csv) == "overwrite":
        return output_csv, True     # replaced when the first new row is written, so a cancel loses nothing
    stamp = time.strftime("%Y%m%d-%H%M%S")
    new_csv, index = output_csv.with_name(f"{output_csv.stem}_{stamp}.csv"), 2
    while new_csv.exists():
        new_csv, index = output_csv.with_name(f"{output_csv.stem}_{stamp}_{index}.csv"), index + 1
    if reserved_paths is not None:
        reserved_paths.add(new_csv.resolve())
    print(f"{output_csv.name} already exists; writing {new_csv.name}", flush=True)
    return new_csv, False


def _ask_existing_output(parent, csv_path, timeout_s=60):
    """Overwrite / new-file prompt with a visible countdown. No answer (the
    operator may be away) or closing it means a new file, so nothing is lost."""
    choice = {"value": "new"}
    previous_grab = parent.grab_current()
    dialog = tk.Toplevel(parent)
    dialog.title("Results file already exists")
    dialog.resizable(False, False)
    dialog.transient(parent.winfo_toplevel())
    body = ttk.Frame(dialog, padding=18)
    body.pack(fill="both", expand=True)
    ttk.Label(body, text="This folder has been processed before", font=("Segoe UI", 12, "bold")).pack(anchor="w")
    ttk.Label(body, text=f"{csv_path.name} already exists in\n{csv_path.parent}", wraplength=440,
              justify="left").pack(anchor="w", pady=(6, 10))
    ttk.Label(body, text="Overwrite it, or save this run to a new file?").pack(anchor="w")
    countdown = ttk.Label(body)
    countdown.pack(anchor="w", pady=(12, 4))
    bar = ttk.Progressbar(body, length=440, maximum=timeout_s)
    bar.pack(fill="x")
    buttons = ttk.Frame(body)
    buttons.pack(fill="x", pady=(14, 0))

    def pick(value):
        choice["value"] = value
        dialog.destroy()

    new_button = ttk.Button(buttons, text="Save as New File", command=lambda: pick("new"))
    new_button.pack(side="right")
    ttk.Button(buttons, text="Overwrite", command=lambda: pick("overwrite")).pack(side="right", padx=(0, 8))
    dialog.protocol("WM_DELETE_WINDOW", lambda: pick("new"))
    dialog.bind("<Escape>", lambda _e: pick("new"))
    deadline = time.monotonic() + timeout_s

    def tick():
        if not dialog.winfo_exists():
            return
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            pick("new")
            return
        secs = int(np.ceil(remaining))
        countdown.config(text=f"Saving to a new timestamped file in {secs // 60}:{secs % 60:02d}")
        bar["value"] = remaining
        dialog.after(200, tick)

    tick()
    new_button.focus_set()
    dialog.grab_set()
    dialog.wait_window()
    if previous_grab is not None and previous_grab.winfo_exists():
        previous_grab.grab_set()    # e.g. the queue window, so the menu stays locked mid-run
    return choice["value"]


def _create_progress_window(total_files, root=None):
    try:
        if root is None:
            root = tk.Tk()
            root.withdraw()

        progress_win = tk.Toplevel(root)
        progress_win.title("SeedSizer Progress")
        progress_win.geometry("400x120")
        progress_win.resizable(False, False)

        label_status = tk.Label(progress_win, text="Processing TIFF images...", font=("Segoe UI", 11))
        label_status.pack(pady=10)

        label_file = tk.Label(progress_win, text="", font=("Segoe UI", 9))
        label_file.pack()

        progress_bar = ttk.Progressbar(progress_win, length=320, mode="determinate")
        progress_bar.pack(pady=10)
        progress_bar["maximum"] = total_files

        # Closing this window mid-run used to raise TclError on the next update and
        # abort the folder with a partial CSV; and without a grab the start menu
        # stayed clickable, so a second run could start inside this one.
        progress_win.protocol("WM_DELETE_WINDOW", lambda: None)
        progress_win.update()
        try:
            progress_win.grab_set()
        except tk.TclError:
            pass
        return progress_win, label_status, label_file, progress_bar
    except tk.TclError as exc:
        print(f"Progress window unavailable ({exc}); continuing in console.", flush=True)
        return None


def Cycle(folder="Data", root=None, close_progress=False, progress_callback=None,
          reserved_outputs=None, calibration=None, clump_mode=DEFAULT_CLUMP_MODE,
          should_cancel=None, on_existing_output=None):
    folder_path = Path(folder)
    if not folder_path.is_dir():
        print(f"Selected folder does not exist: {folder_path}")
        if progress_callback:
            progress_callback("folder_error", folder_path=folder_path, message="Folder does not exist")
        return {"folder": folder_path, "output_csv": None, "rows": []}

    tif_files = _find_tif_files(folder_path)
    output_csv = _output_csv_path(folder_path, reserved_paths=reserved_outputs)
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    overwrite = False
    if tif_files:
        output_csv, overwrite = _resolve_existing_output(output_csv, on_existing_output, reserved_outputs)

    if progress_callback:
        progress_callback(
            "folder_start",
            folder_path=folder_path,
            output_csv=output_csv,
            file_index=0,
            total_files=len(tif_files),
        )
        progress = None
    else:
        progress = _create_progress_window(len(tif_files), root)

    if not tif_files:
        print(f"No .tif or .tiff files found in {folder_path}")
        if progress_callback:
            progress_callback(
                "folder_empty",
                folder_path=folder_path,
                output_csv=output_csv,
                file_index=0,
                total_files=0,
                message="No TIFF images found",
            )
        if progress:
            progress_win, label_status, label_file, progress_bar = progress
            label_status.config(text="No TIFF images found")
            progress_win.update()
            if close_progress:
                progress_win.destroy()
        return {"folder": folder_path, "output_csv": output_csv, "rows": []}

    result = []
    try:
        cancelled = _cycle_files(tif_files, folder_path, output_csv, progress, progress_callback,
                                 calibration, clump_mode, result, should_cancel, overwrite)
    except BaseException:
        if progress and close_progress:
            try:
                progress[0].destroy()
            except tk.TclError:
                pass
        raise

    if cancelled:
        if progress and close_progress:
            progress[0].destroy()
        return {"folder": folder_path, "output_csv": output_csv, "rows": result, "failed": [r["path"].name for r in result if r["failed"]], "cancelled": True}

    if progress_callback:
        progress_callback(
            "folder_done",
            folder_path=folder_path,
            output_csv=output_csv,
            file_index=len(tif_files),
            total_files=len(tif_files),
        )
    elif progress:
        progress_win, label_status, label_file, progress_bar = progress
        progress_bar["value"] = len(tif_files)
        label_status.config(text=f"Complete - saved to {output_csv.name}")
        label_file.config(text="")
        progress_win.update()
        if close_progress:
            progress_win.destroy()

    return {"folder": folder_path, "output_csv": output_csv, "rows": result, "failed": [r["path"].name for r in result if r["failed"]]}


def _cycle_files(tif_files, folder_path, output_csv, progress, progress_callback,
                 calibration, clump_mode, result, should_cancel=None, overwrite=False):
    """Process each file, appending to output_csv. Returns True if cancelled."""
    for i, tif_file in enumerate(tif_files):
        if should_cancel is not None and should_cancel():
            print(f"Cancelled before {tif_file.name}; {i} of {len(tif_files)} files written.", flush=True)
            return True

        if progress_callback:
            progress_callback(
                "file_start",
                folder_path=folder_path,
                output_csv=output_csv,
                file_index=i,
                total_files=len(tif_files),
                file_name=tif_file.name,
            )
        elif progress:
            progress_win, label_status, label_file, progress_bar = progress
            label_file.config(text=f"Processing {tif_file.name}")
            progress_bar["value"] = i
            progress_win.update()

        try:
            stats = Run(tif_file, calibration=calibration, clump_mode=clump_mode)
            failed = False
        except Exception as exc:        # one bad scan gets an error row; the folder carries on
            print(f"ERROR processing {tif_file.name}: {type(exc).__name__}: {exc}", flush=True)
            stats = _error_result(tif_file, exc, calibration, clump_mode)
            failed = True
        result.append({"path": tif_file, "stats": stats, "output_csv": output_csv, "failed": failed})

        df_row = pd.DataFrame([stats]) 
        write_mode = "w" if overwrite else "a"
        df_row.to_csv(output_csv, mode=write_mode, header=overwrite or not output_csv.exists(), index=False)
        overwrite = False
        print(f"Added {tif_file.name} to {output_csv.name}", flush=True)
        if progress_callback:
            progress_callback(
                "file_done",
                folder_path=folder_path,
                output_csv=output_csv,
                file_index=i + 1,
                total_files=len(tif_files),
                file_name=tif_file.name,
            )
    return False


def CycleQueue(folders, root=None, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    folders = [Path(folder) for folder in folders if folder]
    reserved_outputs = set()
    total_folders = len(folders)
    queue_results = []
    for index, folder in enumerate(folders, start=1):
        print(f"Starting folder {index}/{total_folders}: {folder}", flush=True)
        summary = Cycle(folder, root, close_progress=index < total_folders,
                        reserved_outputs=reserved_outputs,
                        calibration=calibration, clump_mode=clump_mode)
        if summary:
            queue_results.extend(summary["rows"])
    return queue_results


def _short_note(text, limit=90):
    text = str(text or "")
    return text if len(text) <= limit else text[:limit - 3] + "..."


def _run_in_background(widget, work, on_done, poll_ms=50):
    """Run work() on a thread and hand its outcome to on_done(result, error) on
    the Tk main thread.

    Tk is not thread-safe, so the worker never touches a widget (not even
    .after()); the main thread polls a queue instead. If the window is closed
    before the work finishes, the result is dropped rather than drawn into
    destroyed widgets.
    """
    outcome = queue.Queue(maxsize=1)

    def run():
        try:
            outcome.put((work(), None))
        except Exception as exc:
            outcome.put((None, exc))

    def poll():
        try:
            exists = bool(widget.winfo_exists())
        except tk.TclError:
            exists = False
        if not exists:
            return
        try:
            result, error = outcome.get_nowait()
        except queue.Empty:
            widget.after(poll_ms, poll)
            return
        on_done(result, error)

    threading.Thread(target=run, daemon=True).start()
    widget.after(poll_ms, poll)


class _ZoomableOverlayView(tk.Frame):
    """Scrollable overlay preview; render only the visible part when zoomed in."""

    def __init__(self, parent):
        super().__init__(parent, bg="#101820", highlightthickness=1, highlightbackground="#20343b")
        self.source = None
        self.scale = 1.0
        self.fit_mode = True
        self.photo = None
        self.offset = (0.0, 0.0)
        self._redraw_job = None
        self._rendering = False

        toolbar = tk.Frame(self, bg="#e8efeb")
        toolbar.grid(row=0, column=0, columnspan=2, sticky="ew")
        toolbar.columnconfigure(0, weight=1)
        tk.Label(
            toolbar, text="Mouse wheel: zoom  •  Click and drag: move",
            bg="#e8efeb", fg="#52615c", font=("Segoe UI", 9),
        ).grid(row=0, column=0, sticky="w", padx=10, pady=7)
        self.zoom_text = tk.StringVar(value="—")
        self.zoom_out_button = ttk.Button(toolbar, text="−", width=3, command=lambda: self.zoom_by(1 / 1.25))
        self.zoom_out_button.grid(row=0, column=1, padx=2)
        tk.Label(toolbar, textvariable=self.zoom_text, width=7, bg="#e8efeb", fg="#2c3d37").grid(row=0, column=2)
        self.zoom_in_button = ttk.Button(toolbar, text="+", width=3, command=lambda: self.zoom_by(1.25))
        self.zoom_in_button.grid(row=0, column=3, padx=2)
        self.actual_size_button = ttk.Button(toolbar, text="100%", width=7, command=self.actual_size)
        self.actual_size_button.grid(row=0, column=4, padx=(8, 2))
        self.fit_button = ttk.Button(toolbar, text="Fit", width=6, command=self.fit)
        self.fit_button.grid(row=0, column=5, padx=(2, 6))
        self.controls = (self.zoom_out_button, self.zoom_in_button, self.actual_size_button, self.fit_button)
        for button in self.controls:
            button.config(state=tk.DISABLED)

        self.canvas = tk.Canvas(self, bg="#101820", highlightthickness=0, xscrollincrement=1, yscrollincrement=1)
        self.horizontal_scroll = ttk.Scrollbar(self, orient="horizontal", command=self.canvas.xview)
        self.vertical_scroll = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.canvas.configure(xscrollcommand=self._xscrolled, yscrollcommand=self._yscrolled)
        self.canvas.grid(row=1, column=0, sticky="nsew")
        self.vertical_scroll.grid(row=1, column=1, sticky="ns")
        self.horizontal_scroll.grid(row=2, column=0, sticky="ew")
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)
        self.placeholder = self.canvas.create_text(
            0, 0, text="Building overlay...", fill="#c7d8d2", font=("Segoe UI", 12),
        )
        self.item = self.canvas.create_image(0, 0, anchor="nw")
        self.canvas.bind("<MouseWheel>", self._mouse_wheel)
        self.canvas.bind("<Button-4>", self._mouse_wheel)
        self.canvas.bind("<Button-5>", self._mouse_wheel)
        self.canvas.bind("<ButtonPress-1>", self._start_pan)
        self.canvas.bind("<B1-Motion>", self._drag_pan)
        self.canvas.bind("<ButtonRelease-1>", lambda _event: self.canvas.configure(cursor=""))
        self.canvas.bind("<Configure>", self._resized)
        self.bind("<Destroy>", self._destroyed)

    def _dimensions(self):
        return max(1, self.canvas.winfo_width()), max(1, self.canvas.winfo_height())

    def source_point_at(self, x, y):
        return ((self.canvas.canvasx(x) - self.offset[0]) / self.scale,
                (self.canvas.canvasy(y) - self.offset[1]) / self.scale)

    def set_image(self, image):
        self.source = image
        self.canvas.itemconfigure(self.placeholder, state="hidden")
        for button in self.controls:
            button.config(state=tk.NORMAL)
        self.fit()

    def show_error(self):
        self.canvas.itemconfigure(self.placeholder, text="Could not build overlay.", state="normal")

    def fit(self):
        if self.source is None:
            return
        width, height = self._dimensions()
        self.fit_mode = True
        scale = min(max(1, width - 24) / self.source.width, max(1, height - 24) / self.source.height)
        self._set_scale(scale, (self.source.width / 2, self.source.height / 2), (width / 2, height / 2))

    def actual_size(self):
        self._zoom_to(1.0)

    def zoom_by(self, factor, x=None, y=None):
        self._zoom_to(self.scale * factor, x, y)

    def _zoom_to(self, scale, x=None, y=None):
        if self.source is None:
            return
        width, height = self._dimensions()
        if x is None or y is None:
            x, y = width / 2, height / 2
        self.fit_mode = False
        self._set_scale(scale, self.source_point_at(x, y), (x, y))

    def _set_scale(self, scale, anchor_source, anchor_widget):
        width, height = self._dimensions()
        fit_scale = min(width / self.source.width, height / self.source.height)
        self.scale = float(np.clip(scale, min(0.01, fit_scale * 0.25), max(8.0, fit_scale)))
        image_width, image_height = self.source.width * self.scale, self.source.height * self.scale
        self.offset = (max(0, (width - image_width) / 2), max(0, (height - image_height) / 2))
        scroll_width, scroll_height = max(width, image_width), max(height, image_height)
        self.canvas.configure(scrollregion=(0, 0, scroll_width, scroll_height))
        left = np.clip(self.offset[0] + anchor_source[0] * self.scale - anchor_widget[0], 0, max(0, scroll_width - width))
        top = np.clip(self.offset[1] + anchor_source[1] * self.scale - anchor_widget[1], 0, max(0, scroll_height - height))
        self.canvas.xview_moveto(float(left) / scroll_width)
        self.canvas.yview_moveto(float(top) / scroll_height)
        self.zoom_text.set(f"{self.scale * 100:.0f}%")
        self._schedule_render()

    def _xscrolled(self, first, last):
        self.horizontal_scroll.set(first, last)
        self._schedule_render()

    def _yscrolled(self, first, last):
        self.vertical_scroll.set(first, last)
        self._schedule_render()

    def _schedule_render(self):
        if self.source is not None and self._redraw_job is None:
            self._redraw_job = self.after_idle(self._render)

    def _render(self):
        self._redraw_job = None
        if self.source is None or self._rendering:
            return
        self._rendering = True
        try:
            width, height = self._dimensions()
            left = max(self.offset[0], self.canvas.canvasx(0))
            top = max(self.offset[1], self.canvas.canvasy(0))
            right = min(self.offset[0] + self.source.width * self.scale, self.canvas.canvasx(width))
            bottom = min(self.offset[1] + self.source.height * self.scale, self.canvas.canvasy(height))
            if right <= left or bottom <= top:
                return
            box = ((left - self.offset[0]) / self.scale, (top - self.offset[1]) / self.scale,
                   min(self.source.width, (right - self.offset[0]) / self.scale),
                   min(self.source.height, (bottom - self.offset[1]) / self.scale))
            rendered = self.source.resize(
                (max(1, round(right - left)), max(1, round(bottom - top))),
                Image.Resampling.LANCZOS, box=box,
            )
            self.photo = ImageTk.PhotoImage(rendered, master=self.canvas)
            self.canvas.coords(self.item, left, top)
            self.canvas.itemconfigure(self.item, image=self.photo)
        finally:
            self._rendering = False

    def _mouse_wheel(self, event):
        direction = getattr(event, "delta", 0) or (1 if event.num == 4 else -1)
        self.zoom_by(1.22 if direction > 0 else 1 / 1.22, event.x, event.y)
        return "break"

    def _start_pan(self, event):
        self.canvas.focus_set()
        self.canvas.scan_mark(event.x, event.y)
        self.canvas.configure(cursor="fleur")

    def _drag_pan(self, event):
        self.canvas.scan_dragto(event.x, event.y, gain=1)

    def _resized(self, _event):
        width, height = self._dimensions()
        self.canvas.coords(self.placeholder, width / 2, height / 2)
        if self.source is None:
            return
        if self.fit_mode:
            self.fit()
        else:
            self._set_scale(self.scale, self.source_point_at(width / 2, height / 2), (width / 2, height / 2))

    def _destroyed(self, event):
        if event.widget is self and self._redraw_job is not None:
            self.after_cancel(self._redraw_job)
            self._redraw_job = None


def _show_overlay_window(parent, scan_path, calibration=None, default_dir=None, clump_mode=DEFAULT_CLUMP_MODE):
    scan_path = Path(scan_path)
    overlay_win = tk.Toplevel(parent)
    overlay_win.title(f"SeedSizer Overlay - {scan_path.name}")
    overlay_win.geometry("1120x820")
    overlay_win.minsize(840, 620)
    overlay_win.configure(bg="#f4f7f5")

    top = tk.Frame(overlay_win, bg="#f4f7f5")
    top.pack(fill="x", padx=14, pady=(12, 8))
    tk.Label(
        top,
        text=scan_path.name,
        bg="#f4f7f5",
        fg="#24322e",
        font=("Segoe UI", 12, "bold"),
        anchor="w",
    ).pack(fill="x")

    legend = tk.Frame(overlay_win, bg="#f4f7f5")
    legend.pack(fill="x", padx=14, pady=(0, 8))
    for label_text, color in (
        ("Accepted single seeds", "#2ecc71"),
        ("Counted clumps", "#ffc107"),
        ("Rejected objects", "#e74c3c"),
    ):
        chip = tk.Canvas(legend, width=16, height=16, bg="#f4f7f5", highlightthickness=0)
        chip.create_rectangle(2, 2, 14, 14, fill=color, outline="")
        chip.pack(side="left", padx=(0, 5))
        tk.Label(
            legend,
            text=label_text,
            bg="#f4f7f5",
            fg="#34423d",
            font=("Segoe UI", 9),
        ).pack(side="left", padx=(0, 16))

    viewer = _ZoomableOverlayView(overlay_win)
    viewer.pack(fill="both", expand=True, padx=14, pady=(0, 10))

    footer = tk.Frame(overlay_win, bg="#f4f7f5")
    footer.pack(fill="x", padx=14, pady=(0, 12))
    status = tk.StringVar(value="Thresholding scan and drawing detected objects...")
    tk.Label(
        footer,
        textvariable=status,
        bg="#f4f7f5",
        fg="#52615c",
        font=("Segoe UI", 9),
        anchor="w",
    ).pack(side="left", fill="x", expand=True)

    save_button = ttk.Button(footer, text="Save Overlay", state=tk.DISABLED)
    save_button.pack(side="right")

    last = {"image": None}

    def display_overlay(overlay, result, err):
        if err is not None:
            status.set("Overlay failed")
            viewer.show_error()
            messagebox.showerror("SeedSizer Overlay", str(err), parent=overlay_win)
            return

        viewer.set_image(overlay)
        last["image"] = overlay
        status.set(
            f"Count {result['sscount']} | accepted {result['AcceptedObjectCount']} | "
            f"rejected {result['RejectedObjectCount']} | raw {result['RawObjectCount']}"
        )
        save_button.config(state=tk.NORMAL)

    def save_overlay():
        if last["image"] is None:
            return
        folder = Path(default_dir) if default_dir else scan_path.parent / "overlays"
        # Only suggest the overlays folder if it exists; don't create it until the
        # user actually saves there.
        initial_dir = folder if folder.is_dir() else scan_path.parent
        filename = filedialog.asksaveasfilename(
            parent=overlay_win,
            title="Save overlay image",
            initialdir=str(initial_dir),
            initialfile=f"{scan_path.stem}_overlay.png",
            defaultextension=".png",
            filetypes=[("PNG image", "*.png"), ("JPEG image", "*.jpg"), ("All files", "*.*")],
        )
        if not filename:
            return
        try:
            Path(filename).parent.mkdir(parents=True, exist_ok=True)
            image = last["image"]
            if Path(filename).suffix.lower() in {".jpg", ".jpeg"} and image.mode != "RGB":
                image = image.convert("RGB")
            image.save(filename)
        except (OSError, ValueError) as exc:
            status.set("Overlay not saved")
            messagebox.showerror("Save overlay", f"Could not save {filename}:\n\n{exc}", parent=overlay_win)
            return
        status.set(f"Saved overlay to {filename}")

    save_button.config(command=save_overlay)

    def build_overlay():
        with contextlib.redirect_stdout(io.StringIO()):
            return CreateOverlay(
                scan_path, calibration=calibration, max_side=TESTER_PREVIEW_MAX_SIDE, clump_mode=clump_mode,
            )

    def overlay_ready(outcome, err):
        if err is not None:
            display_overlay(None, None, err)
        else:
            display_overlay(outcome[0], outcome[1], None)

    _run_in_background(overlay_win, build_overlay, overlay_ready)


def _show_results_window(parent, rows, title="SeedSizer Results", output_csv=None, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    rows = list(rows or [])
    if not rows:
        messagebox.showinfo("SeedSizer Results", "No scan results to display.", parent=parent)
        return

    result_win = tk.Toplevel(parent)
    result_win.title(title)
    result_win.geometry("1120x560")
    result_win.minsize(860, 420)
    result_win.configure(bg="#f4f7f5")

    header = tk.Frame(result_win, bg="#f4f7f5")
    header.pack(fill="x", padx=14, pady=(12, 8))
    tk.Label(
        header,
        text=title,
        bg="#f4f7f5",
        fg="#24322e",
        font=("Segoe UI", 14, "bold"),
        anchor="w",
    ).pack(fill="x")
    detail = f"Saved to {output_csv}" if output_csv else "Select a row to inspect detection highlighting."
    tk.Label(
        header,
        text=detail,
        bg="#f4f7f5",
        fg="#52615c",
        font=("Segoe UI", 9),
        anchor="w",
        wraplength=1040,
    ).pack(fill="x", pady=(4, 0))

    table_frame = tk.Frame(result_win, bg="#f4f7f5")
    table_frame.pack(fill="both", expand=True, padx=14, pady=(0, 10))
    columns = ("file", "count", "area", "accepted", "rejected", "raw", "clump", "dpi", "note")
    tree = ttk.Treeview(table_frame, columns=columns, show="headings", selectmode="browse")
    yscroll = ttk.Scrollbar(table_frame, orient="vertical", command=tree.yview)
    xscroll = ttk.Scrollbar(table_frame, orient="horizontal", command=tree.xview)
    tree.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)

    headings = {
        "file": ("File", 300),
        "count": ("Count", 70),
        "area": ("Avg seed mm^2", 110),
        "accepted": ("Accepted", 80),
        "rejected": ("Rejected", 80),
        "raw": ("Raw", 70),
        "clump": ("Clumps", 80),
        "dpi": ("DPI", 70),
        "note": ("Note", 280),
    }
    for key, (text, width) in headings.items():
        tree.heading(key, text=text)
        tree.column(key, width=width, minwidth=50, stretch=key in {"file", "note"})

    row_by_iid = {}
    for index, row in enumerate(rows):
        stats = row["stats"]
        iid = str(index)
        row_by_iid[iid] = row
        tree.insert(
            "",
            tk.END,
            iid=iid,
            values=(
                stats.get("fileName", Path(row["path"]).name),
                stats.get("sscount", ""),
                _format_number(stats.get("AvgSizeOfOneSeed", "")),
                stats.get("AcceptedObjectCount", ""),
                stats.get("RejectedObjectCount", ""),
                stats.get("RawObjectCount", ""),
                stats.get("ClumpMode", DEFAULT_CLUMP_MODE),
                _format_number(stats.get("CalibrationPPI", ""), 1),
                _short_note(stats.get("ProcessingNote") or stats.get("CalibrationNote")),
            ),
        )

    tree.grid(row=0, column=0, sticky="nsew")
    yscroll.grid(row=0, column=1, sticky="ns")
    xscroll.grid(row=1, column=0, sticky="ew")
    table_frame.columnconfigure(0, weight=1)
    table_frame.rowconfigure(0, weight=1)

    footer = tk.Frame(result_win, bg="#f4f7f5")
    footer.pack(fill="x", padx=14, pady=(0, 12))
    status = tk.StringVar(value=f"{len(rows)} scan result{'s' if len(rows) != 1 else ''}")
    tk.Label(
        footer,
        textvariable=status,
        bg="#f4f7f5",
        fg="#52615c",
        font=("Segoe UI", 9),
        anchor="w",
    ).pack(side="left", fill="x", expand=True)

    def selected_row():
        selection = tree.selection()
        if not selection:
            messagebox.showinfo("SeedSizer Results", "Select a scan row first.", parent=result_win)
            return None
        return row_by_iid[selection[0]]

    def view_overlay():
        row = selected_row()
        if row:
            default_dir = Path(row.get("output_csv")).parent / "overlays" if row.get("output_csv") else None
            row_mode = row.get("stats", {}).get("ClumpMode", clump_mode)
            _show_overlay_window(
                result_win,
                row["path"],
                calibration=calibration,
                default_dir=default_dir,
                clump_mode=row_mode,
            )

    overlay_button = ttk.Button(footer, text="View Overlay", command=view_overlay)
    overlay_button.pack(side="right")
    tree.bind("<Double-1>", lambda _event: view_overlay())


def _draw_start_logo_fallback(canvas):
    canvas.delete("all")
    w = int(canvas.winfo_width() or 620)
    h = int(canvas.winfo_height() or 190)
    cx = w // 2

    canvas.create_rectangle(0, 0, w, h, fill="#101820", outline="")
    canvas.create_oval(cx - 210, -120, cx + 210, 300, fill="#152c35", outline="")
    canvas.create_rectangle(cx - 170, 58, cx + 170, 132, fill="#20343b", outline="#5fd0a5", width=2)
    canvas.create_rectangle(cx - 145, 78, cx + 145, 112, fill="#0d1518", outline="#31494f")
    canvas.create_line(cx - 130, 95, cx + 130, 95, fill="#5fd0a5", width=2)

    seed_colors = ["#caa45a", "#d8b96f", "#b98f45", "#e0c47d", "#c79b52"]
    seed_points = [
        (-92, 20, 13, 8), (-53, -3, 12, 7), (-18, 22, 14, 8),
        (23, -8, 13, 8), (61, 18, 12, 7), (96, -2, 13, 8),
    ]
    for i, (dx, dy, rx, ry) in enumerate(seed_points):
        x, y = cx + dx, 95 + dy
        canvas.create_oval(x - rx, y - ry, x + rx, y + ry, fill=seed_colors[i % len(seed_colors)],
                           outline="#f1d894", width=1)
        canvas.create_line(x - rx // 2, y, x + rx // 2, y, fill="#8f6d35", width=1)

    canvas.create_text(cx, 28, text="SeedSizer", fill="#f4fbf7", font=("Segoe UI", 30, "bold"))
    canvas.create_text(cx, 156, text="Scan. Count. Export.", fill="#b8cbc5", font=("Segoe UI", 12))


def _draw_start_logo(canvas):
    canvas.delete("all")
    try:
        source = getattr(canvas, "_start_logo_source", None)
        if source is None:
            source = Image.open(START_LOGO_PATH).convert("RGB")
            canvas._start_logo_source = source

        w = int(canvas.winfo_width() or START_LOGO_DEFAULT_WIDTH)
        h = int(canvas.winfo_height() or START_LOGO_DEFAULT_HEIGHT)
        desired_h = max(260, round(w * source.height / source.width))
        if abs(h - desired_h) > 1:
            canvas.configure(height=desired_h)
            h = desired_h

        scale = max(w / source.width, h / source.height)
        resized = source.resize(
            (max(1, round(source.width * scale)), max(1, round(source.height * scale))),
            Image.Resampling.LANCZOS,
        )
        left = max(0, (resized.width - w) // 2)
        top = max(0, (resized.height - h) // 2)
        display = resized.crop((left, top, left + w, top + h))
        photo = ImageTk.PhotoImage(display)
        canvas._start_logo_photo = photo
        canvas.create_image(w // 2, h // 2, image=photo, anchor="center")
    except Exception:
        _draw_start_logo_fallback(canvas)


def _run_single_folder_gui(root, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    folder = filedialog.askdirectory(title="Select folder containing .TIFF images")
    if folder:
        try:
            summary = Cycle(
                folder,
                root,
                close_progress=True,
                calibration=calibration,
                clump_mode=clump_mode,
                on_existing_output=lambda path: _ask_existing_output(root, path),
            )
        except Exception as exc:
            messagebox.showerror(
                "SeedSizer stopped",
                f"Processing {Path(folder).name} stopped with an error:\n\n{exc}\n\n"
                "Rows already written to the CSV were kept.",
                parent=root,
            )
            return
        if summary and not summary["rows"]:
            messagebox.showinfo(
                "No scans found",
                f"No .tif or .tiff files were found in:\n{folder}",
                parent=root,
            )
        if summary and summary["rows"]:
            _show_results_window(
                root,
                summary["rows"],
                title=f"SeedSizer Results - {Path(folder).name}",
                output_csv=summary["output_csv"],
                calibration=calibration,
                clump_mode=clump_mode,
            )
        if summary and summary.get("failed"):
            _warn_failed_scans(root, summary["failed"])


def _warn_failed_scans(parent, names):
    shown = "\n".join(names[:10]) + (f"\n... and {len(names) - 10} more" if len(names) > 10 else "")
    messagebox.showwarning(
        "Some scans could not be processed",
        f"{len(names)} scan(s) could not be read. Their rows have a blank count and an "
        f"ERROR note in ProcessingNote:\n\n{shown}",
        parent=parent,
    )


def _run_folder_queue_gui(root, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    selected_folders = []
    queue_states = []
    is_running = False

    queue_win = tk.Toplevel(root)
    queue_win.title("SeedSizer Folder Queue")
    queue_win.geometry("920x520")
    queue_win.minsize(720, 420)

    label = tk.Label(
        queue_win,
        text="Add folders to process in order. Each CSV is saved in its scan folder's parent.",
        font=("Segoe UI", 11),
    )
    label.pack(anchor="w", padx=12, pady=(12, 6))

    list_frame = tk.Frame(queue_win)
    list_frame.pack(fill="both", expand=True, padx=12, pady=6)

    scrollbar = tk.Scrollbar(list_frame)
    scrollbar.pack(side="right", fill="y")

    listbox = tk.Listbox(list_frame, selectmode=tk.EXTENDED, yscrollcommand=scrollbar.set)
    listbox.pack(side="left", fill="both", expand=True)
    scrollbar.config(command=listbox.yview)

    def refresh_list():
        listbox.delete(0, tk.END)
        for index, folder in enumerate(selected_folders):
            state = queue_states[index] if index < len(queue_states) else "Pending"
            output_text = str(_default_output_dir(folder))
            listbox.insert(tk.END, f"{state:<8} {folder}  ->  {output_text}")
            if state == "Running":
                listbox.itemconfig(index, foreground="#005a9e")
            elif state == "Done":
                listbox.itemconfig(index, foreground="#4f6f52")
            elif state in {"Skipped", "Error"}:
                listbox.itemconfig(index, foreground="#a33a3a")

    def add_folder():
        if is_running:
            return
        folder = filedialog.askdirectory(title="Add folder containing .TIFF images")
        if folder and Path(folder) not in selected_folders:
            folder_path = Path(folder)
            selected_folders.append(folder_path)
            queue_states.append("Pending")
            refresh_list()

    def remove_selected():
        if is_running:
            return
        for index in reversed(listbox.curselection()):
            del selected_folders[index]
            del queue_states[index]
        refresh_list()

    def clear_queue():
        if is_running:
            return
        selected_folders.clear()
        queue_states.clear()
        refresh_list()

    status_frame = tk.Frame(queue_win)
    status_frame.pack(fill="x", padx=12, pady=(2, 6))

    label_status = tk.Label(status_frame, text="Queue idle", anchor="w", font=("Segoe UI", 10))
    label_status.pack(fill="x")

    label_file = tk.Label(status_frame, text="", anchor="w", font=("Segoe UI", 9))
    label_file.pack(fill="x", pady=(2, 0))

    progress_bar = ttk.Progressbar(status_frame, length=500, mode="determinate")
    progress_bar.pack(fill="x", pady=(8, 0))

    button_frame = tk.Frame(queue_win)
    button_frame.pack(fill="x", padx=12, pady=(6, 12))

    button_add = tk.Button(button_frame, text="Add Folder", command=add_folder)
    button_remove = tk.Button(button_frame, text="Remove Selected", command=remove_selected)
    button_clear = tk.Button(button_frame, text="Clear", command=clear_queue)
    button_start = tk.Button(button_frame, text="Start Queue")

    button_add.pack(side="left")
    button_remove.pack(side="left", padx=(8, 0))
    button_clear.pack(side="left", padx=(8, 0))
    button_start.pack(side="right", padx=(0, 8))
    button_cancel = tk.Button(button_frame, text="Cancel Queue", state=tk.DISABLED)
    button_cancel.pack(side="right", padx=(0, 8))
    cancel_requested = {"value": False}

    def request_cancel():
        cancel_requested["value"] = True
        button_cancel.config(state=tk.DISABLED)
        label_status.config(text="Cancelling after the current scan finishes...")

    def set_queue_controls(enabled):
        state = tk.NORMAL if enabled else tk.DISABLED
        for button in (
            button_add, button_remove, button_clear, button_start,
        ):
            button.config(state=state)

    def start_queue():
        nonlocal is_running
        if is_running or not selected_folders:   # #26: a pending key/virtual invoke can re-enter while running
            return
        is_running = True
        cancel_requested["value"] = False
        set_queue_controls(False)
        button_cancel.config(state=tk.NORMAL)
        queue_win.protocol("WM_DELETE_WINDOW", request_cancel)
        total_folders = len(selected_folders)
        reserved_outputs = set()
        queue_results = []
        failed_scans = []
        failed = None
        failed_name = ""
        try:
            for folder_index, folder in enumerate(list(selected_folders)):
                queue_states[folder_index] = "Running"
                refresh_list()
                listbox.selection_clear(0, tk.END)
                listbox.selection_set(folder_index)
                listbox.see(folder_index)
                final_state = {"value": "Done"}

                def update_progress(event, **info):
                    total_files = info.get("total_files", 0)
                    file_index = info.get("file_index", 0)
                    output_csv = info.get("output_csv")
                    file_name = info.get("file_name", "")
                    progress_bar["maximum"] = max(total_files, 1)
                    progress_bar["value"] = file_index
                    if event == "folder_start":
                        label_status.config(text=f"Folder {folder_index + 1}/{total_folders}: {folder.name}")
                        label_file.config(text=f"{total_files} TIFF files found")
                    elif event == "file_start":
                        label_status.config(text=f"Folder {folder_index + 1}/{total_folders}: {folder.name}")
                        label_file.config(text=f"Processing {file_index + 1}/{total_files}: {file_name}")
                    elif event == "file_done":
                        label_file.config(text=f"Completed {file_index}/{total_files}: {file_name}")
                    elif event == "folder_done":
                        label_status.config(text=f"Saved {output_csv.name}")
                        label_file.config(text="")
                    elif event in {"folder_empty", "folder_error"}:
                        final_state["value"] = "Skipped" if event == "folder_empty" else "Error"
                        label_status.config(text=info.get("message", "Folder skipped"))
                        label_file.config(text=str(info.get("folder_path", "")))
                    queue_win.update()

                try:
                    summary = Cycle(
                        folder,
                        progress_callback=update_progress,
                        reserved_outputs=reserved_outputs,
                        calibration=calibration,
                        clump_mode=clump_mode,
                        should_cancel=lambda: cancel_requested["value"],
                        on_existing_output=lambda path: _ask_existing_output(queue_win, path),
                    )
                except Exception as exc:
                    # Leave the controls usable again: an uncaught error here used to
                    # strand the window disabled, uncloseable and holding the grab.
                    failed = exc
                    failed_name = folder.name
                    queue_states[folder_index] = "Error"
                    refresh_list()
                    break
                if summary:
                    queue_results.extend(summary["rows"])
                    failed_scans.extend(f"{folder.name}/{name}" for name in summary.get("failed", []))
                if summary and summary.get("cancelled"):
                    queue_states[folder_index] = "Cancelled"
                    refresh_list()
                    break
                queue_states[folder_index] = final_state["value"]
                refresh_list()
        finally:
            is_running = False
            button_cancel.config(state=tk.DISABLED)
            queue_win.protocol("WM_DELETE_WINDOW", queue_win.destroy)
            set_queue_controls(True)

        if failed is not None:
            label_status.config(text="Queue stopped by an error")
            label_file.config(text="")
            messagebox.showerror(
                "SeedSizer queue stopped",
                f"Processing {failed_name} stopped with an error:\n\n{failed}\n\n"
                "Rows already written to its CSV were kept; later folders were not run.",
                parent=queue_win,
            )
        elif cancel_requested["value"]:
            label_status.config(text="Queue cancelled; rows written so far were kept")
            label_file.config(text="")
        else:
            progress_bar["value"] = progress_bar["maximum"]
            label_status.config(text="Queue complete")
            label_file.config(text="")
        if failed_scans:
            _warn_failed_scans(queue_win, failed_scans)
        if queue_results:
            _show_results_window(
                queue_win,
                queue_results,
                title="SeedSizer Queue Results",
                calibration=calibration,
                clump_mode=clump_mode,
            )

    def cancel_queue():
        if not is_running:
            queue_win.destroy()

    button_start.config(command=start_queue)
    button_cancel.config(command=request_cancel)

    queue_win.protocol("WM_DELETE_WINDOW", cancel_queue)
    queue_win.grab_set()
    queue_win.wait_window()


def _synthetic_seed_gray(brightness):
    brightness = float(np.clip(brightness, 0, 100))
    lo = 42.0 + 0.48 * brightness
    hi = min(155.0, lo + 18.0 + 0.22 * brightness)
    return lo, hi


def _format_number(value, digits=3):
    if value == "" or pd.isna(value):
        return "unavailable"
    return f"{float(value):.{digits}f}"


def _run_test_seedsizer_gui(root, calibration=None, clump_mode=DEFAULT_CLUMP_MODE):
    try:
        import synth_test
    except Exception as exc:
        messagebox.showerror("Test SeedSizer", f"Could not load the synthetic data producer:\n{exc}")
        return

    test_win = tk.Toplevel(root)
    test_win.title("Test SeedSizer")
    test_win.geometry("1120x760")
    test_win.minsize(960, 660)
    test_win.configure(bg="#f4f7f5")

    style = ttk.Style(test_win)
    try:
        style.theme_use("clam")
    except tk.TclError:
        pass
    style.configure("TestPrimary.TButton", font=("Segoe UI", 11), padding=(14, 9))

    shell = tk.Frame(test_win, bg="#f4f7f5")
    shell.pack(fill="both", expand=True, padx=18, pady=16)
    shell.columnconfigure(1, weight=1)
    shell.rowconfigure(1, weight=1)

    header = tk.Frame(shell, bg="#f4f7f5")
    header.grid(row=0, column=0, columnspan=2, sticky="ew")
    header.columnconfigure(0, weight=1)

    tk.Label(
        header,
        text="Test SeedSizer on Synthetic or Uploaded Scans",
        bg="#f4f7f5",
        fg="#24322e",
        font=("Segoe UI", 16, "bold"),
    ).grid(row=0, column=0, sticky="w")
    upload_button = ttk.Button(
        header,
        text="Choose & Analyze Your Scan...",
        style="TestPrimary.TButton",
    )
    upload_button.grid(row=0, column=1, sticky="e", padx=(16, 0))

    controls = tk.Frame(shell, bg="#f4f7f5", width=330)
    controls.grid(row=1, column=0, sticky="nsw", pady=(14, 0), padx=(0, 16))
    controls.columnconfigure(1, weight=1)

    output = tk.Frame(shell, bg="#f4f7f5")
    output.grid(row=1, column=1, sticky="nsew", pady=(14, 0))
    output.columnconfigure(0, weight=1)
    output.rowconfigure(1, weight=1)

    preview_toolbar = tk.Frame(output, bg="#e8efeb", highlightthickness=1, highlightbackground="#c9d6d0")
    preview_toolbar.grid(row=0, column=0, sticky="ew", pady=(0, 8))
    preview_toolbar.columnconfigure(0, weight=1)
    tk.Label(
        preview_toolbar,
        text="Mouse wheel: zoom  •  Click and drag: move",
        bg="#e8efeb",
        fg="#52615c",
        font=("Segoe UI", 9),
    ).grid(row=0, column=0, sticky="w", padx=10, pady=7)
    zoom_out_button = ttk.Button(preview_toolbar, text="−", width=3, state=tk.DISABLED)
    zoom_out_button.grid(row=0, column=1, padx=(6, 2), pady=4)
    zoom_text = tk.StringVar(value="—")
    tk.Label(
        preview_toolbar,
        textvariable=zoom_text,
        width=7,
        bg="#e8efeb",
        fg="#2c3d37",
        font=("Segoe UI", 9, "bold"),
    ).grid(row=0, column=2, padx=2, pady=4)
    zoom_in_button = ttk.Button(preview_toolbar, text="+", width=3, state=tk.DISABLED)
    zoom_in_button.grid(row=0, column=3, padx=2, pady=4)
    actual_size_button = ttk.Button(preview_toolbar, text="100%", width=7, state=tk.DISABLED)
    actual_size_button.grid(row=0, column=4, padx=(8, 2), pady=4)
    fit_button = ttk.Button(preview_toolbar, text="Fit", width=6, state=tk.DISABLED)
    fit_button.grid(row=0, column=5, padx=(2, 6), pady=4)

    seed_count = tk.IntVar(value=120)
    clumped_pct = tk.DoubleVar(value=35)
    cluster_size = tk.IntVar(value=8)
    seed_scale = tk.DoubleVar(value=1.0)
    seed_variation = tk.DoubleVar(value=10.0)
    brightness = tk.DoubleVar(value=70)
    dust_count = tk.IntVar(value=120)
    banding = tk.DoubleVar(value=2.5)
    random_seed = tk.IntVar(value=7)
    bed_pixels = tk.IntVar(value=2800)
    status = tk.StringVar(value="Ready")
    last = {
        "photo": None,
        "scan_path": None,
        "raw_image": None,
        "overlay_image": None,
        "overlay_visible": False,
    }
    busy_widgets = [upload_button]

    def add_row(row, label, widget):
        tk.Label(
            controls,
            text=label,
            bg="#f4f7f5",
            fg="#2c3d37",
            font=("Segoe UI", 10),
        ).grid(row=row, column=0, sticky="w", pady=5)
        widget.grid(row=row, column=1, sticky="ew", pady=5)
        busy_widgets.append(widget)

    row = 0
    add_row(row, "Number of seeds", tk.Spinbox(
        controls, from_=1, to=2500, increment=1, textvariable=seed_count, width=9))

    row += 1
    add_row(row, "Clumped seeds (%)", ttk.Scale(
        controls, from_=0, to=100, variable=clumped_pct, orient="horizontal"))
    clumped_label = tk.Label(controls, text="", bg="#f4f7f5", fg="#52615c", width=5)
    clumped_label.grid(row=row, column=2, sticky="e", padx=(6, 0))

    row += 1
    add_row(row, "Max cluster size", tk.Spinbox(
        controls, from_=2, to=40, increment=1, textvariable=cluster_size, width=9))

    row += 1
    add_row(row, "Seed size scale", tk.Spinbox(
        controls, from_=0.35, to=1.8, increment=0.05, textvariable=seed_scale, width=9))

    row += 1
    add_row(row, "Seed size variation", ttk.Scale(
        controls, from_=0, to=100, variable=seed_variation, orient="horizontal"))
    variation_label = tk.Label(controls, text="", bg="#f4f7f5", fg="#52615c", width=5)
    variation_label.grid(row=row, column=2, sticky="e", padx=(6, 0))

    row += 1
    add_row(row, "Seed visibility", ttk.Scale(
        controls, from_=0, to=100, variable=brightness, orient="horizontal"))
    brightness_label = tk.Label(controls, text="", bg="#f4f7f5", fg="#52615c", width=8)
    brightness_label.grid(row=row, column=2, sticky="e", padx=(6, 0))

    row += 1
    add_row(row, "Dust/chaff objects", tk.Spinbox(
        controls, from_=0, to=5000, increment=10, textvariable=dust_count, width=9))

    row += 1
    add_row(row, "Scanner banding", tk.Spinbox(
        controls, from_=0.0, to=8.0, increment=0.25, textvariable=banding, width=9))

    row += 1
    add_row(row, "Random seed", tk.Spinbox(
        controls, from_=0, to=999999, increment=1, textvariable=random_seed, width=9))

    row += 1
    add_row(row, "Canvas pixels", tk.Spinbox(
        controls, from_=1200, to=6000, increment=200, textvariable=bed_pixels, width=9))

    row += 1
    button_box = tk.Frame(controls, bg="#f4f7f5")
    button_box.grid(row=row, column=0, columnspan=3, sticky="ew", pady=(16, 6))
    button_box.columnconfigure(0, weight=1)
    button_box.columnconfigure(1, weight=1)

    preview_button = ttk.Button(button_box, text="Generate Preview", style="TestPrimary.TButton")
    run_button = ttk.Button(button_box, text="Run Synthetic Test", style="TestPrimary.TButton")
    overlay_button = ttk.Button(button_box, text="Show Detection Overlay", state=tk.DISABLED)
    preview_button.grid(row=0, column=0, sticky="ew", padx=(0, 5))
    run_button.grid(row=0, column=1, sticky="ew", padx=(5, 0))
    overlay_button.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(8, 0))
    busy_widgets.extend([preview_button, run_button])

    row += 1
    tk.Label(
        controls,
        textvariable=status,
        bg="#f4f7f5",
        fg="#52615c",
        font=("Segoe UI", 9),
        anchor="w",
        justify="left",
        wraplength=320,
    ).grid(row=row, column=0, columnspan=3, sticky="ew", pady=(8, 8))

    row += 1
    results = tk.Text(
        controls,
        height=18,
        width=42,
        wrap="word",
        state="disabled",
        bg="#ffffff",
        fg="#23302c",
        relief="solid",
        borderwidth=1,
        font=("Segoe UI", 9),
    )
    results.grid(row=row, column=0, columnspan=3, sticky="nsew")
    controls.rowconfigure(row, weight=1)

    preview_frame = tk.Frame(output, bg="#101820", highlightthickness=1, highlightbackground="#20343b")
    preview_frame.grid(row=1, column=0, sticky="nsew")
    preview_frame.columnconfigure(0, weight=1)
    preview_frame.rowconfigure(0, weight=1)

    preview_canvas = tk.Canvas(
        preview_frame,
        bg="#101820",
        highlightthickness=0,
        xscrollincrement=1,
        yscrollincrement=1,
    )
    horizontal_scroll = ttk.Scrollbar(preview_frame, orient="horizontal", command=preview_canvas.xview)
    vertical_scroll = ttk.Scrollbar(preview_frame, orient="vertical", command=preview_canvas.yview)
    preview_canvas.configure(
        xscrollcommand=horizontal_scroll.set,
        yscrollcommand=vertical_scroll.set,
    )
    preview_canvas.grid(row=0, column=0, sticky="nsew")
    vertical_scroll.grid(row=0, column=1, sticky="ns")
    horizontal_scroll.grid(row=1, column=0, sticky="ew")
    preview_placeholder = preview_canvas.create_text(
        0,
        0,
        text="Generate a synthetic preview or analyze one of your scans.",
        fill="#c7d8d2",
        font=("Segoe UI", 12),
        justify="center",
    )
    zoom_widgets = (zoom_out_button, zoom_in_button, actual_size_button, fit_button)
    view = {
        "source": None,
        "photo": None,
        "item": None,
        "scale": 1.0,
        "offset_x": 0.0,
        "offset_y": 0.0,
        "fit_mode": True,
        "rendering": False,
        "resize_job": None,
    }

    def set_results(text):
        results.config(state="normal")
        results.delete("1.0", tk.END)
        results.insert("1.0", text)
        results.config(state="disabled")

    def set_busy(is_busy):
        state = tk.DISABLED if is_busy else tk.NORMAL
        for widget in busy_widgets:
            try:
                widget.config(state=state)
            except tk.TclError:
                pass

    def update_slider_labels(*_):
        clumped_label.config(text=f"{int(clumped_pct.get())}%")
        variation_label.config(text=f"{int(seed_variation.get())}%")
        lo, hi = _synthetic_seed_gray(brightness.get())
        brightness_label.config(text=f"{int(lo)}-{int(hi)}")

    clumped_pct.trace_add("write", update_slider_labels)
    seed_variation.trace_add("write", update_slider_labels)
    brightness.trace_add("write", update_slider_labels)
    update_slider_labels()

    def in_range(label, variable, low, high):
        """Read a control and reject values outside its Spinbox range.

        Spinboxes accept any typed text, so without this a typo such as 60000
        canvas pixels allocates many gigabytes and the OS kills the app.
        """
        try:
            value = float(variable.get())
        except (tk.TclError, ValueError):
            raise ValueError(f"{label} must be a number.") from None
        if not np.isfinite(value) or not (low <= value <= high):
            raise ValueError(f"{label} must be between {low:g} and {high:g} (got {value:g}).")
        return value

    def selected_params():
        n = int(in_range("Number of seeds", seed_count, 1, 2500))
        frac = in_range("Clumped seeds (%)", clumped_pct, 0, 100) / 100.0
        max_cluster = int(in_range("Max cluster size", cluster_size, 2, 40))
        csize = (2, max_cluster) if frac > 0 else (0, 0)
        scale = in_range("Seed size scale", seed_scale, 0.35, 1.8)
        gray = _synthetic_seed_gray(in_range("Seed visibility", brightness, 0, 100))
        return (
            n,
            frac,
            csize,
            in_range("Scanner banding", banding, 0.0, 8.0),
            int(in_range("Dust/chaff objects", dust_count, 0, 5000)),
            scale,
            gray,
            in_range("Seed size variation", seed_variation, 0, 100) / 100.0,
        )

    def canvas_dimensions():
        preview_canvas.update_idletasks()
        return max(1, preview_canvas.winfo_width()), max(1, preview_canvas.winfo_height())

    def source_point_at(widget_x, widget_y):
        source = view["source"]
        if source is None:
            return 0.0, 0.0
        canvas_x = preview_canvas.canvasx(widget_x)
        canvas_y = preview_canvas.canvasy(widget_y)
        scale = max(float(view["scale"]), 0.0001)
        source_x = (canvas_x - float(view["offset_x"])) / scale
        source_y = (canvas_y - float(view["offset_y"])) / scale
        return (
            float(np.clip(source_x, 0, source.width)),
            float(np.clip(source_y, 0, source.height)),
        )

    def view_scale_limits():
        source = view["source"]
        if source is None:
            return 0.05, 1.0, 1.0
        canvas_width, canvas_height = canvas_dimensions()
        usable_width = max(1, canvas_width - 24)
        usable_height = max(1, canvas_height - 24)
        fit_scale = min(usable_width / source.width, usable_height / source.height)
        minimum_scale = max(0.01, min(1.0, fit_scale * 0.25))
        render_limit = TESTER_MAX_RENDER_SIDE / max(source.width, source.height)
        maximum_scale = max(fit_scale, min(4.0, render_limit))
        return minimum_scale, maximum_scale, fit_scale

    def render_view(scale, anchor_source=None, anchor_widget=None):
        source = view["source"]
        if source is None or view["rendering"]:
            return

        view["rendering"] = True
        try:
            canvas_width, canvas_height = canvas_dimensions()
            if anchor_widget is None:
                anchor_widget = (canvas_width / 2.0, canvas_height / 2.0)
            if anchor_source is None:
                anchor_source = source_point_at(*anchor_widget)

            minimum_scale, maximum_scale, _fit_scale = view_scale_limits()
            scale = float(np.clip(scale, minimum_scale, maximum_scale))
            image_width = max(1, int(round(source.width * scale)))
            image_height = max(1, int(round(source.height * scale)))
            if (image_width, image_height) == source.size:
                rendered = source
            else:
                rendered = source.resize((image_width, image_height), Image.Resampling.LANCZOS)
            photo = ImageTk.PhotoImage(rendered)

            scroll_width = max(canvas_width, image_width)
            scroll_height = max(canvas_height, image_height)
            offset_x = max(0.0, (canvas_width - image_width) / 2.0)
            offset_y = max(0.0, (canvas_height - image_height) / 2.0)
            if view["item"] is None:
                view["item"] = preview_canvas.create_image(offset_x, offset_y, anchor="nw", image=photo)
            else:
                preview_canvas.coords(view["item"], offset_x, offset_y)
                preview_canvas.itemconfigure(view["item"], image=photo, state="normal")

            view["photo"] = photo
            view["scale"] = scale
            view["offset_x"] = offset_x
            view["offset_y"] = offset_y
            last["photo"] = photo
            preview_canvas.itemconfigure(preview_placeholder, state="hidden")
            preview_canvas.configure(scrollregion=(0, 0, scroll_width, scroll_height))

            target_x = offset_x + anchor_source[0] * scale
            target_y = offset_y + anchor_source[1] * scale
            left = float(np.clip(target_x - anchor_widget[0], 0, max(0, scroll_width - canvas_width)))
            top = float(np.clip(target_y - anchor_widget[1], 0, max(0, scroll_height - canvas_height)))
            preview_canvas.xview_moveto(left / max(1, scroll_width))
            preview_canvas.yview_moveto(top / max(1, scroll_height))
            zoom_text.set(f"{scale * 100:.0f}%")
            for widget in zoom_widgets:
                widget.config(state=tk.NORMAL)
        finally:
            view["rendering"] = False

    def fit_image():
        source = view["source"]
        if source is None:
            return
        canvas_width, canvas_height = canvas_dimensions()
        _minimum_scale, _maximum_scale, fit_scale = view_scale_limits()
        view["fit_mode"] = True
        render_view(
            fit_scale,
            anchor_source=(source.width / 2.0, source.height / 2.0),
            anchor_widget=(canvas_width / 2.0, canvas_height / 2.0),
        )

    def zoom_by(factor, widget_x=None, widget_y=None):
        if view["source"] is None:
            return
        canvas_width, canvas_height = canvas_dimensions()
        if widget_x is None or widget_y is None:
            widget_x, widget_y = canvas_width / 2.0, canvas_height / 2.0
        anchor_source = source_point_at(widget_x, widget_y)
        view["fit_mode"] = False
        render_view(
            float(view["scale"]) * factor,
            anchor_source=anchor_source,
            anchor_widget=(widget_x, widget_y),
        )

    def show_actual_size():
        if view["source"] is None:
            return
        view["fit_mode"] = False
        render_view(1.0)

    def display_image(img, reset_view=True):
        pil = img.copy() if isinstance(img, Image.Image) else Image.fromarray(img)
        if pil.mode != "RGB":
            pil = pil.convert("RGB")
        pil.thumbnail((TESTER_PREVIEW_MAX_SIDE, TESTER_PREVIEW_MAX_SIDE), Image.Resampling.LANCZOS)

        old_source = view["source"]
        if not reset_view and old_source is not None:
            canvas_width, canvas_height = canvas_dimensions()
            anchor_widget = (canvas_width / 2.0, canvas_height / 2.0)
            old_x, old_y = source_point_at(*anchor_widget)
            relative_x = old_x / max(1, old_source.width)
            relative_y = old_y / max(1, old_source.height)
            old_scale = float(view["scale"])
            new_scale = old_scale * old_source.width / max(1, pil.width)
            anchor_source = (relative_x * pil.width, relative_y * pil.height)
            keep_fit_mode = bool(view["fit_mode"])
            view["source"] = pil
            view["fit_mode"] = keep_fit_mode
            if keep_fit_mode:
                fit_image()
            else:
                render_view(new_scale, anchor_source=anchor_source, anchor_widget=anchor_widget)
        else:
            view["source"] = pil
            fit_image()

    def show_raw_preview(reset_view=False):
        if last["raw_image"] is not None:
            display_image(last["raw_image"], reset_view=reset_view)
            last["overlay_visible"] = False
            overlay_button.config(text="Show Detection Overlay")

    def show_detection_overlay(reset_view=False):
        if last["overlay_image"] is not None:
            display_image(last["overlay_image"], reset_view=reset_view)
            last["overlay_visible"] = True
            overlay_button.config(text="Hide Detection Overlay")

    def toggle_detection_overlay():
        if last["overlay_visible"]:
            show_raw_preview()
        else:
            show_detection_overlay()

    def mouse_wheel_zoom(event):
        direction = event.delta if getattr(event, "delta", 0) else (1 if event.num == 4 else -1)
        zoom_by(1.22 if direction > 0 else 1 / 1.22, event.x, event.y)
        return "break"

    def start_pan(event):
        preview_canvas.focus_set()
        preview_canvas.scan_mark(event.x, event.y)
        preview_canvas.config(cursor="fleur")

    def drag_pan(event):
        preview_canvas.scan_dragto(event.x, event.y, gain=1)

    def end_pan(_event):
        preview_canvas.config(cursor="")

    def canvas_resized(_event):
        canvas_width, canvas_height = canvas_dimensions()
        preview_canvas.coords(preview_placeholder, canvas_width / 2.0, canvas_height / 2.0)
        if view["source"] is None or view["rendering"]:
            return
        if view["resize_job"] is not None:
            test_win.after_cancel(view["resize_job"])

        def redraw_after_resize():
            view["resize_job"] = None
            if view["fit_mode"]:
                fit_image()
            else:
                render_view(float(view["scale"]))

        view["resize_job"] = test_win.after(120, redraw_after_resize)

    zoom_out_button.config(command=lambda: zoom_by(1 / 1.25))
    zoom_in_button.config(command=lambda: zoom_by(1.25))
    actual_size_button.config(command=show_actual_size)
    fit_button.config(command=fit_image)
    preview_canvas.bind("<MouseWheel>", mouse_wheel_zoom)
    preview_canvas.bind("<Button-4>", mouse_wheel_zoom)
    preview_canvas.bind("<Button-5>", mouse_wheel_zoom)
    preview_canvas.bind("<ButtonPress-1>", start_pan)
    preview_canvas.bind("<B1-Motion>", drag_pan)
    preview_canvas.bind("<ButtonRelease-1>", end_pan)
    preview_canvas.bind("<Configure>", canvas_resized)

    def output_path(n_seeds):
        # Takes the seed count as an argument: this runs on the worker thread,
        # which must not read Tk variables.
        out_dir = Path(__file__).resolve().parent / "SynthScans"
        out_dir.mkdir(parents=True, exist_ok=True)
        stamp = time.strftime("%Y%m%d_%H%M%S")
        return out_dir / f"seedsizer_test_{stamp}_{int(n_seeds)}seeds.png"

    def format_results(truth, measured=None, path=None):
        requested = int(seed_count.get())
        placed = int(truth["n_seeds"])
        touching = int(truth["n_touching"])
        overlap = float(truth["overlap_pct"])
        missed_placement = requested - placed
        lines = [
            "Synthetic truth",
            f"Requested seeds: {requested}",
            f"Placed seeds: {placed}",
            f"Clumped/touching seeds: {touching} ({int(clumped_pct.get())}% requested)",
            f"Seed footprint overlap: {overlap:+.2f}% ({'pass' if abs(overlap) < 5 else 'inspect'})",
            f"Truth mean area: {truth['mean_area_mm2']:.3f} mm^2",
            f"Seed size variation: {truth['seed_variation_pct']:.0f}%",
            f"Dust/chaff objects: {truth['n_dust']}",
            f"Canvas: {truth['bed']}",
        ]
        if placed != requested:
            lines.append(
                f"Placement note: {missed_placement} requested seeds were not drawn. "
                "Increase canvas pixels, lower seed count, lower seed size, or reduce clumping."
            )
        if measured is not None:
            got = int(measured["sscount"])
            placed_err = 100.0 * (got - placed) / max(1, placed)
            lines.extend([
                "",
                "SeedSizer output",
                f"Detected count: {got}",
                f"Difference vs placed truth: {got - placed:+d} ({placed_err:+.2f}%)",
                f"Average single-seed area: {_format_number(measured['AvgSizeOfOneSeed'])} mm^2",
                f"Accepted objects: {measured['AcceptedObjectCount']}",
                f"Rejected objects: {measured['RejectedObjectCount']}",
                f"Raw threshold objects: {measured['RawObjectCount']}",
                f"Clump counting: {measured.get('ClumpMode', clump_mode)}",
                f"Calibration DPI: {_format_number(measured['CalibrationPPI'], 1)}",
            ])
            if measured["CalibrationNote"]:
                lines.append(f"Calibration note: {measured['CalibrationNote']}")
            if measured["ProcessingNote"]:
                lines.append(f"Processing note: {measured['ProcessingNote']}")
        if path is not None:
            lines.extend(["", f"Generated file: {path}"])
        return "\n".join(lines)

    def format_uploaded_results(measured, path):
        lines = [
            "Uploaded scan preview",
            f"File: {path.name}",
            "",
            "SeedSizer output",
            f"Detected count: {int(measured['sscount'])}",
            f"Average single-seed area: {_format_number(measured['AvgSizeOfOneSeed'])} mm^2",
            f"Accepted objects: {measured['AcceptedObjectCount']}",
            f"Rejected objects: {measured['RejectedObjectCount']}",
            f"Raw threshold objects: {measured['RawObjectCount']}",
            f"Clump counting: {measured.get('ClumpMode', clump_mode)}",
            f"Calibration DPI: {_format_number(measured['CalibrationPPI'], 1)}",
        ]
        if measured["CalibrationNote"]:
            lines.append(f"Calibration note: {measured['CalibrationNote']}")
        if measured["ProcessingNote"]:
            lines.append(f"Processing note: {measured['ProcessingNote']}")
        lines.extend([
            "",
            "Preview only — no CSV or other output files were written.",
            f"Source file: {path}",
        ])
        return "\n".join(lines)

    def run_test(analyze):
        try:
            params = selected_params()
            px = int(in_range("Canvas pixels", bed_pixels, 1200, 6000))
            seed = int(in_range("Random seed", random_seed, 0, 999999))
        except Exception as exc:
            messagebox.showerror("Invalid settings", str(exc))
            return

        set_busy(True)
        overlay_button.config(state=tk.DISABLED, text="Show Detection Overlay")
        last["scan_path"] = None
        last["overlay_image"] = None
        last["overlay_visible"] = False
        status.set("Generating synthetic scan...")

        if analyze:
            status.set("Generating synthetic scan and running SeedSizer...")

        def worker():
            rng = np.random.default_rng(seed)
            img, truth = synth_test.generate("seedsizer_test", rng, (px, px), params)
            measured = None
            saved_path = None
            overlay = None
            if analyze:
                saved_path = output_path(params[0])
                Image.fromarray(img).save(saved_path, dpi=(PPI, PPI))
                with contextlib.redirect_stdout(io.StringIO()):
                    # Synthetic scans are always drawn and tagged at PPI, so read
                    # their DPI from the file (auto). The menu's manual DPI is for
                    # real scans and would distort the comparison with truth.
                    overlay, measured = CreateOverlay(
                        saved_path,
                        calibration=None,
                        max_side=TESTER_PREVIEW_MAX_SIDE,
                        clump_mode=clump_mode,
                    )
            return img, truth, measured, saved_path, overlay

        def worker_done(outcome, err):
            if err is not None:
                done(None, None, None, None, None, err)
            else:
                done(*outcome, None)

        def done(img, truth, measured, saved_path, overlay, err):
            set_busy(False)
            if err is not None:
                status.set("Test failed")
                messagebox.showerror("Test SeedSizer", str(err))
                return
            last["raw_image"] = img
            last["overlay_image"] = overlay
            last["overlay_visible"] = False
            if overlay is not None:
                show_detection_overlay(reset_view=True)
            else:
                display_image(img)
            set_results(format_results(truth, measured, saved_path))
            last["scan_path"] = saved_path if measured is not None else None
            overlay_button.config(state=tk.NORMAL if overlay is not None else tk.DISABLED)
            status.set("SeedSizer test complete" if measured is not None else "Preview generated")

        _run_in_background(test_win, worker, worker_done)

    def choose_and_analyze_scan():
        filename = filedialog.askopenfilename(
            parent=test_win,
            title="Choose a seed scan to test",
            filetypes=[
                ("Seed scan images", ("*.tif", "*.tiff", "*.bmp", "*.png", "*.jpg", "*.jpeg")),
                ("TIFF images", ("*.tif", "*.tiff")),
                ("All files", "*.*"),
            ],
        )
        if not filename:
            return

        scan_path = Path(filename)
        set_busy(True)
        overlay_button.config(state=tk.DISABLED, text="Show Detection Overlay")
        last["scan_path"] = scan_path
        last["raw_image"] = None
        last["overlay_image"] = None
        last["overlay_visible"] = False
        status.set(f"Analyzing {scan_path.name}...")
        set_results(f"Analyzing {scan_path.name}. Large scans may take a moment...")

        def worker():
            with contextlib.redirect_stdout(io.StringIO()):
                measured, diagnostics = _analyze_scan(
                    scan_path,
                    calibration=calibration,
                    include_diagnostics=True,
                    clump_mode=clump_mode,
                )
            raw_preview = _make_raw_preview_image(diagnostics, max_side=TESTER_PREVIEW_MAX_SIDE)
            overlay = _make_overlay_image(diagnostics, max_side=TESTER_PREVIEW_MAX_SIDE)
            return raw_preview, overlay, measured

        def worker_done(outcome, err):
            if err is not None:
                done(None, None, None, err)
            else:
                done(*outcome, None)

        def done(raw_preview, overlay, measured, err):
            set_busy(False)
            if err is not None:
                status.set("Scan test failed")
                set_results(f"Could not analyze {scan_path.name}.")
                messagebox.showerror("Test SeedSizer", str(err), parent=test_win)
                return
            last["raw_image"] = raw_preview
            last["overlay_image"] = overlay
            last["overlay_visible"] = False
            show_detection_overlay(reset_view=True)
            set_results(format_uploaded_results(measured, scan_path))
            overlay_button.config(state=tk.NORMAL)
            status.set(f"Preview complete — {int(measured['sscount'])} estimated seeds detected")

        _run_in_background(test_win, worker, worker_done)

    preview_button.config(command=lambda: run_test(False))
    run_button.config(command=lambda: run_test(True))
    upload_button.config(command=choose_and_analyze_scan)
    overlay_button.config(command=toggle_detection_overlay)

    set_results(
        "Generate a synthetic scan with known truth, or choose one of your own scans "
        "to count it and inspect the detection overlay. Uploaded scans are previewed only."
    )
    test_win.grab_set()


def _run_start_menu_gui(root):
    root.title("SeedSizer")
    root.geometry("720x900")
    root.minsize(620, 840)
    root.configure(bg="#f4f7f5")

    style = ttk.Style(root)
    try:
        style.theme_use("clam")
    except tk.TclError:
        pass
    style.configure("Start.TButton", font=("Segoe UI", 12), padding=(16, 12))
    style.configure("Exit.TButton", font=("Segoe UI", 11), padding=(14, 10))
    calibration_mode = tk.StringVar(value="Automatic")
    calibration_dpi = tk.DoubleVar(value=PPI)

    shell = tk.Frame(root, bg="#f4f7f5")
    shell.pack(fill="both", expand=True, padx=24, pady=22)
    shell.columnconfigure(0, weight=1)
    shell.rowconfigure(1, weight=1)

    logo = tk.Canvas(shell, height=START_LOGO_DEFAULT_HEIGHT, highlightthickness=0, bg="#101820")
    logo.grid(row=0, column=0, sticky="ew")
    logo.bind("<Configure>", lambda _event: _draw_start_logo(logo))

    panel = tk.Frame(shell, bg="#f4f7f5")
    panel.grid(row=1, column=0, sticky="nsew", pady=(20, 0))
    panel.columnconfigure(0, weight=1)

    tk.Label(
        panel,
        text="Choose how you want to process seed scans.",
        bg="#f4f7f5",
        fg="#26332f",
        font=("Segoe UI", 14, "bold"),
    ).grid(row=0, column=0, sticky="w")

    tk.Label(
        panel,
        text="Single-folder analysis writes one CSV for one scan folder. Multi-folder queue batches several folders. Test SeedSizer can compare synthetic truth or preview the count and overlay for one of your own scans without writing output.",
        bg="#f4f7f5",
        fg="#52615c",
        font=("Segoe UI", 10),
        wraplength=620,
        justify="left",
    ).grid(row=1, column=0, sticky="w", pady=(6, 16))

    calibration_panel = tk.Frame(panel, bg="#e8efeb", highlightthickness=1, highlightbackground="#c9d6d0")
    calibration_panel.grid(row=3, column=0, sticky="ew", pady=(0, 16))
    calibration_panel.columnconfigure(1, weight=1)

    tk.Label(
        calibration_panel,
        text="Calibration",
        bg="#e8efeb",
        fg="#2c3d37",
        font=("Segoe UI", 10, "bold"),
    ).grid(row=0, column=0, sticky="w", padx=10, pady=(9, 4))

    mode_box = ttk.Combobox(
        calibration_panel,
        textvariable=calibration_mode,
        values=("Automatic", "Manual"),
        state="readonly",
        width=11,
    )
    mode_box.grid(row=0, column=1, sticky="w", padx=(0, 10), pady=(9, 4))

    dpi_label = tk.Label(
        calibration_panel,
        text="DPI",
        bg="#e8efeb",
        fg="#2c3d37",
        font=("Segoe UI", 9),
    )

    dpi_box = tk.Spinbox(
        calibration_panel,
        from_=MIN_PLAUSIBLE_DPI,
        to=MAX_PLAUSIBLE_DPI,
        increment=50,
        textvariable=calibration_dpi,
        width=7,
    )

    def update_calibration_controls(*_):
        mode = calibration_mode.get()
        if mode == "Manual":
            dpi_label.grid(row=0, column=2, sticky="e", padx=(0, 6), pady=(9, 9))
            dpi_box.grid(row=0, column=3, sticky="e", padx=(0, 10), pady=(9, 9))
        else:
            dpi_label.grid_remove()
            dpi_box.grid_remove()

    def current_calibration():
        """Return the calibration settings, or None if the manual DPI is unusable.

        A bad manual value must stop the run: silently substituting the 1200 DPI
        default would mislabel every area in the CSV as a deliberate manual choice.
        """
        mode = {"Automatic": "auto", "Manual": "manual"}.get(calibration_mode.get(), "auto")
        dpi_value = PPI
        if mode == "manual":
            try:
                dpi_value = float(dpi_box.get())
            except ValueError:
                dpi_value = None
            if dpi_value is None or not np.isfinite(dpi_value) or not (
                MIN_PLAUSIBLE_DPI <= dpi_value <= MAX_PLAUSIBLE_DPI
            ):
                messagebox.showerror(
                    "Invalid DPI",
                    f"Manual DPI must be a number from {MIN_PLAUSIBLE_DPI} to {MAX_PLAUSIBLE_DPI}.\n"
                    f"Got: {dpi_box.get()!r}",
                    parent=root,
                )
                return None
        return {
            "mode": mode,
            "default_dpi": PPI,
            "manual_dpi": dpi_value,
        }

    def with_calibration(launch):
        calibration = current_calibration()
        if calibration is not None:
            launch(calibration)

    calibration_mode.trace_add("write", update_calibration_controls)
    update_calibration_controls()

    buttons = tk.Frame(panel, bg="#f4f7f5")
    buttons.grid(row=4, column=0, sticky="ew")
    buttons.columnconfigure(0, weight=1)

    single_button = ttk.Button(
        buttons,
        text="Start Scanning",
        style="Start.TButton",
        command=lambda: with_calibration(lambda calibration: _run_single_folder_gui(
            root,
            calibration=calibration,
            clump_mode=DEFAULT_CLUMP_MODE,
        )),
    )
    queue_button = ttk.Button(
        buttons,
        text="Multi-Folder Queue",
        style="Start.TButton",
        command=lambda: with_calibration(lambda calibration: _run_folder_queue_gui(
            root,
            calibration=calibration,
            clump_mode=DEFAULT_CLUMP_MODE,
        )),
    )
    test_button = ttk.Button(
        buttons,
        text="Test SeedSizer",
        style="Start.TButton",
        command=lambda: with_calibration(lambda calibration: _run_test_seedsizer_gui(
            root,
            calibration,
            DEFAULT_CLUMP_MODE,
        )),
    )
    exit_button = ttk.Button(
        buttons,
        text="Exit",
        style="Exit.TButton",
        command=root.destroy,
    )
    single_button.grid(row=0, column=0, sticky="ew", pady=(0, 10))
    queue_button.grid(row=1, column=0, sticky="ew", pady=(0, 10))
    test_button.grid(row=2, column=0, sticky="ew", pady=(0, 10))
    exit_button.grid(row=3, column=0, sticky="ew", pady=(10, 0))

    tk.Label(
        panel,
        text="CSV files are saved as <folder>_data.csv in each scan folder's parent.",
        bg="#f4f7f5",
        fg="#6c7a75",
        font=("Segoe UI", 9),
    ).grid(row=5, column=0, sticky="w", pady=(16, 0))

    root.mainloop()


# Run SeedSizer.py as a standalone program
# You can also convert to a .exe using pyinstaller and run on any device without Python installed

# Note folder query may take a few seconds due to filedialog performance on some systems

if __name__ == "__main__":
    root = None
    if len(sys.argv) > 1:
        folders = sys.argv[1:]
    else:
        try:
            root = tk.Tk()
            _run_start_menu_gui(root)
            sys.exit(0)
        except tk.TclError as exc:
            print(f"Could not open SeedSizer start menu ({exc}).")
            print("Run with folder paths instead, for example: python3 SeedSizer.py /path/to/scans /path/to/more/scans")
            sys.exit(1)

    if not folders:
        print("No folders selected. Exiting.")
        sys.exit(0)

    CycleQueue(folders, root)
