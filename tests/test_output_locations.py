"""CSV destinations stay beside their source scan folders for every run mode."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest import mock

import SeedSizer as S


class OutputLocationTests(unittest.TestCase):
    @staticmethod
    def result(filename, **_settings):
        return {"fileName": Path(filename).name, "sscount": 12}

    def test_single_folder_writes_to_parent_without_a_path_tag(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "Athena2024" / "ALL"
            folder.mkdir(parents=True)
            (folder / "plot.tif").touch()
            with mock.patch.object(S, "Run", side_effect=self.result):
                summary = S.Cycle(folder, progress_callback=lambda *args, **kwargs: None)

            expected = folder.parent / "ALL_data.csv"
            self.assertEqual(summary["output_csv"], expected)
            with expected.open(newline="") as handle:
                self.assertEqual(list(csv.DictReader(handle)), [{"fileName": "plot.tif", "sscount": "12"}])
            self.assertEqual(list(folder.glob("*.csv")), [])

    def test_queue_separates_same_named_scan_folders_by_their_parents(self):
        with tempfile.TemporaryDirectory() as tmp:
            folders = [Path(tmp) / trial / "ALL" for trial in ("Athena2024", "Lind2022")]
            for index, folder in enumerate(folders):
                folder.mkdir(parents=True)
                (folder / f"plot_{index}.tiff").touch()

            with mock.patch.object(S, "Run", side_effect=self.result), \
                    mock.patch.object(S, "_create_progress_window", return_value=None):
                rows = S.CycleQueue(folders)

            self.assertEqual(len(rows), 2)
            for index, folder in enumerate(folders):
                expected = folder.parent / "ALL_data.csv"
                self.assertEqual(rows[index]["output_csv"], expected)
                with expected.open(newline="") as handle:
                    saved = list(csv.DictReader(handle))
                self.assertEqual([row["fileName"] for row in saved], [f"plot_{index}.tiff"])
                self.assertEqual(list(folder.parent.glob("*.csv")), [expected])
                self.assertEqual(list(folder.glob("*.csv")), [])


if __name__ == "__main__":
    unittest.main()
