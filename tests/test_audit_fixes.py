"""Regression tests for the AUDIT.md Step 1 fixes.

Run: python3 -m unittest discover -s tests -v
(Tk tests skip themselves when no display is available.)
"""
import sys
import tempfile
import threading
import tkinter as tk
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import SeedSizer as S  # noqa: E402
import qc  # noqa: E402


def _write_scan(path, n_seeds=12, blank=False):
    img = np.full((600, 600), 30, np.uint8)
    if not blank:
        yy, xx = np.ogrid[:600, :600]
        radius = int(np.sqrt(1.2 * S.PP_SQMM / np.pi))
        for i in range(n_seeds):
            cy, cx = 80 + (i // 4) * 150, 80 + (i % 4) * 140
            img[(yy - cy) ** 2 + (xx - cx) ** 2 <= radius * radius] = 180
    tifffile.imwrite(path, img, resolution=(1200, 1200), resolutionunit="INCH")
    return path


class ResultColumnsTests(unittest.TestCase):
    """#2: empty and normal rows must share columns, in the same order."""

    def test_empty_and_full_rows_have_identical_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            full = S.Run(_write_scan(Path(tmp) / "seeds.tif"))
            empty = S.Run(_write_scan(Path(tmp) / "blank.tif", blank=True))
        self.assertGreater(full["sscount"], 0)
        self.assertEqual(empty["sscount"], 0)
        self.assertEqual(list(full), list(empty))
        self.assertEqual(empty["ClumpMode"], S.DEFAULT_CLUMP_MODE)
        self.assertIn(empty["ThresholdMethod"], {"otsu", "fixed_fallback"})

    def test_csv_stays_aligned_when_blank_scan_comes_first(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "scans"
            folder.mkdir()
            _write_scan(folder / "a_blank.tif", blank=True)
            _write_scan(folder / "b_seeds.tif")
            summary = S.Cycle(folder, progress_callback=lambda *a, **k: None)
            df = pd.read_csv(summary["output_csv"])
        self.assertEqual(len(df), 2)
        self.assertEqual(list(df["CalibrationMode"]), ["auto", "auto"])
        self.assertTrue((df["ClumpMode"] == S.DEFAULT_CLUMP_MODE).all())


class CycleTests(unittest.TestCase):
    def test_cancel_stops_between_files_and_keeps_written_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "scans"
            folder.mkdir()
            for name in ("a.tif", "b.tif", "c.tif"):
                _write_scan(folder / name)
            done = []

            def progress(event, **info):
                if event == "file_done":
                    done.append(info["file_name"])

            summary = S.Cycle(folder, progress_callback=progress,
                              should_cancel=lambda: len(done) >= 1)
            df = pd.read_csv(summary["output_csv"])
        self.assertTrue(summary.get("cancelled"))
        self.assertEqual(len(summary["rows"]), 1)
        self.assertEqual(len(df), 1)

    def test_bad_scan_gets_error_row_and_folder_continues(self):
        """#6 / D2: blank count plus an ERROR note, then the next file runs."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "scans"
            folder.mkdir()
            _write_scan(folder / "b_good.tif")
            (folder / "a_corrupt.tif").write_bytes(b"not a tiff")
            summary = S.Cycle(folder, progress_callback=lambda *a, **k: None)
            df = pd.read_csv(summary["output_csv"])
        self.assertEqual(summary["failed"], ["a_corrupt.tif"])
        self.assertEqual(len(df), 2)
        self.assertTrue(pd.isna(df["sscount"].iloc[0]))
        self.assertTrue(df["ProcessingNote"].iloc[0].startswith("ERROR"))
        self.assertGreater(df["sscount"].iloc[1], 0)

    def test_csv_write_errors_still_stop_the_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "scans"
            folder.mkdir()
            _write_scan(folder / "a.tif")
            with mock.patch.object(pd.DataFrame, "to_csv", side_effect=PermissionError("locked")):
                with self.assertRaises(PermissionError):
                    S.Cycle(folder, progress_callback=lambda *a, **k: None)


class ExistingOutputTests(unittest.TestCase):
    """#3 / D1: a re-run never appends to the earlier CSV."""

    def _rerun(self, choice):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        folder = Path(tmp.name) / "scans"
        folder.mkdir()
        _write_scan(folder / "a.tif")
        first = S.Cycle(folder, progress_callback=lambda *a, **k: None)["output_csv"]
        ask = None if choice is None else (lambda path: choice)
        second = S.Cycle(folder, progress_callback=lambda *a, **k: None, on_existing_output=ask)["output_csv"]
        return first, second

    def test_default_writes_new_timestamped_file(self):
        first, second = self._rerun(None)
        self.assertNotEqual(first, second)
        self.assertTrue(second.name.startswith("scans_data_"))
        self.assertEqual(len(pd.read_csv(first)), 1)
        self.assertEqual(len(pd.read_csv(second)), 1)

    def test_overwrite_replaces_old_rows(self):
        first, second = self._rerun("overwrite")
        self.assertEqual(first, second)
        self.assertEqual(len(pd.read_csv(second)), 1)


class ExistingOutputCancelTests(unittest.TestCase):
    def test_overwrite_then_cancel_keeps_old_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "scans"
            folder.mkdir()
            _write_scan(folder / "a.tif")
            first = S.Cycle(folder, progress_callback=lambda *a, **k: None)["output_csv"]
            S.Cycle(folder, progress_callback=lambda *a, **k: None,
                    on_existing_output=lambda path: "overwrite", should_cancel=lambda: True)
            self.assertEqual(len(pd.read_csv(first)), 1)

    def test_error_row_survives_calibration_failure(self):
        with mock.patch.object(S, "_calibration_from_settings", side_effect=ValueError("NaN DPI")):
            row = S._error_result(Path("x.tif"), OSError("bad"))
        self.assertEqual(row["sscount"], "")
        self.assertTrue(row["ProcessingNote"].startswith("ERROR"))


class ImplausibleCountTests(unittest.TestCase):
    def test_label_sized_object_is_flagged_and_normal_scan_is_not(self):
        with tempfile.TemporaryDirectory() as tmp:
            normal = S.Run(_write_scan(Path(tmp) / "a.tif"))
            path = Path(tmp) / "label.tif"
            img = np.full((3000, 3000), 30, np.uint8)
            img[500:1400, 500:2000] = 230          # one label-sized bright block
            yy, xx = np.ogrid[:3000, :3000]
            for i in range(4):
                img[(yy - 2400) ** 2 + (xx - 400 - 500 * i) ** 2 <= 22 ** 2] = 200
            tifffile.imwrite(path, img, resolution=(1200, 1200), resolutionunit="INCH")
            flagged = S.Run(path)
        self.assertNotIn("WARNING", normal["ProcessingNote"])
        self.assertTrue(flagged["ProcessingNote"].startswith("WARNING"), flagged["ProcessingNote"])


class SixteenBitTests(unittest.TestCase):
    """#10 / D4: 16-bit scans are scaled into the 0-255 units the thresholds use."""

    def test_uint16_matches_uint8(self):
        gray = np.arange(256, dtype=np.uint8).reshape(16, 16)
        np.testing.assert_allclose(S._as_grayscale_float(gray.astype(np.uint16) * 257), gray, atol=1e-3)


class GrayscaleTests(unittest.TestCase):
    """#21: unknown layouts must fail loudly instead of averaging the wrong axis."""

    def test_supported_layouts(self):
        gray = np.arange(30, dtype=np.uint8).reshape(5, 6)
        rgb = np.dstack([gray, gray, gray])
        np.testing.assert_allclose(S._as_grayscale_float(gray), gray)
        np.testing.assert_allclose(S._as_grayscale_float(rgb), gray)
        np.testing.assert_allclose(S._as_grayscale_float(np.dstack([rgb, np.full_like(gray, 255)])), gray)
        np.testing.assert_allclose(S._as_grayscale_float(np.dstack([gray, np.full_like(gray, 255)])), gray)
        np.testing.assert_allclose(S._as_grayscale_float(np.stack([gray] * 3)), gray)

    def test_multipage_stack_is_rejected(self):
        with self.assertRaises(ValueError):
            S._as_grayscale_float(np.zeros((7, 50, 50), np.uint8))


class CalibrationNoteTests(unittest.TestCase):
    """#20: notes must describe the DPI that was actually used."""

    def _tif(self, tmp, resolution):
        path = Path(tmp) / "x.tif"
        tifffile.imwrite(path, np.zeros((10, 10), np.uint8), resolution=resolution, resolutionunit="INCH")
        return path

    def test_manual_mode_does_not_claim_default_was_used(self):
        with tempfile.TemporaryDirectory() as tmp:
            info = S._calibration_from_settings(
                self._tif(tmp, (1200, 600)), {"mode": "manual", "manual_dpi": 800, "default_dpi": 1200})
        self.assertEqual(info["ppi"], 800)
        self.assertNotIn("default", info["note"].lower())

    def test_auto_mode_with_bad_metadata_says_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            info = S._calibration_from_settings(self._tif(tmp, (1200, 600)), None)
        self.assertEqual(info["ppi"], S.PPI)
        self.assertIn("default", info["note"].lower())

    def test_implausible_default_dpi_is_replaced(self):
        with tempfile.TemporaryDirectory() as tmp:
            info = S._calibration_from_settings(
                self._tif(tmp, (1200, 1200)), {"mode": "fixed", "default_dpi": -5})
        self.assertEqual(info["ppi"], S.PPI)
        self.assertIn("implausible", info["note"])


class QcDirectionTests(unittest.TestCase):
    """#5: an under-count has a HIGH TSM and must be reported as too low."""

    def test_reason_direction(self):
        df = pd.DataFrame({"sscount": [100] * 9 + [30, 400], "weight": [4.0] * 11})
        out = qc.check(df, "sscount", "weight")
        self.assertIn("count is too low", out["Reason"].iloc[9])
        self.assertIn("count is too high", out["Reason"].iloc[10])


class BackgroundWorkTests(unittest.TestCase):
    """#16/#19: results arrive on the Tk thread, and are dropped after close."""

    def setUp(self):
        try:
            self.root = tk.Tk()
        except tk.TclError as exc:
            self.skipTest(f"Tk display unavailable: {exc}")
        self.root.withdraw()
        self.addCleanup(self._destroy_root)

    def _destroy_root(self):
        try:
            self.root.destroy()
        except tk.TclError:
            pass

    def _pump(self, until, timeout=5.0):
        import time
        end = time.time() + timeout
        while not until() and time.time() < end:
            self.root.update()
            time.sleep(0.01)

    def test_result_delivered_on_main_thread(self):
        seen = {}

        def on_done(result, error):
            seen.update(result=result, error=error, thread=threading.current_thread())

        S._run_in_background(self.root, lambda: 42, on_done, poll_ms=5)
        self._pump(lambda: seen)
        self.assertEqual(seen["result"], 42)
        self.assertIsNone(seen["error"])
        self.assertIs(seen["thread"], threading.main_thread())

    def test_error_delivered(self):
        seen = {}
        S._run_in_background(self.root, lambda: 1 / 0, lambda r, e: seen.update(error=e), poll_ms=5)
        self._pump(lambda: seen)
        self.assertIsInstance(seen["error"], ZeroDivisionError)

    def test_result_dropped_when_window_closed(self):
        win = tk.Toplevel(self.root)
        release = threading.Event()
        seen = []
        S._run_in_background(win, lambda: release.wait(5), lambda r, e: seen.append(r), poll_ms=5)
        win.destroy()
        release.set()
        self._pump(lambda: False, timeout=0.3)
        self.assertEqual(seen, [])


if __name__ == "__main__":
    unittest.main()
