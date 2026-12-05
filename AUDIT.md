# SeedSizer Audit — Open Issues

Audit date: 2026-12-02. Read-only review of the whole repo: SeedSizer.py plus
the support scripts (qc.py, tiles.py, audit_seed_objects.py, synth_test.py,
sweep_test.py, launch.sh).

**For agents picking this up:**
- Line numbers match commit `38d718d` (master) at audit time. They are now stale
  (the overlay viewer added about 180 lines and the Step 1 fixes moved more), so
  find each item by the function name given before editing.
- Fix in priority order. P1 items silently produce wrong data, so they matter most.
- After fixing an item, tick its box, add the commit hash, and keep the entry
  (don't delete it).
- `/usr/bin/python3` has all dependencies (see `launch.sh`); the `.venv` is unusable.
- Verify with `python3 synth_test.py demo` and a `synth_test.py batch` run before
  and after any change to the counting pipeline.

Status legend: **Confirmed** = reproduced or verified directly in the code;
**Plausible** = mechanism verified, real-world impact not measured.
Checkboxes: `[x]` fixed, `[~]` partly fixed, `[ ]` open.

---

## Progress and plan (updated 2026-12-04)

Work happens on branch **`fix/audit-sweep`**, which will become a PR to master.

**Step 0 — baseline: done.**
- `regression_check.py` (commit `4d638a0`) built a frozen 70-scan reference set in
  `~/SeedSizerRegression/ref_2026-12-04/`. It is outside the repo; see the README.txt there.
  It contains:
  - 42 real scans, including 3 hand-counted whole scans (Pot_168 = 59, Pot_200 = 140,
    Pot_208 = 12) and multi-DPI scans
  - 24 seeded synthetic scans with exact truth
  - 4 edge cases: a label beside seeds, a blank bed, 16-bit, and a control
- `results_baseline.csv` holds the results of the unmodified pipeline.
- Baseline accuracy:
  - hand-counted scans: mean error 2.6%
  - synthetic scans: mean error 18.2%. Most are within a few percent, but synth_004, 015
    and 021 are under-counted by about 50%. **This is a new finding to look into in Step 2.**
  - label edge case: reproduces #1 (1104 counted for 40 seeds)
- Two of the five TileCheck folders (Pot_208 and the WOCS site) have **no hand counts
  entered yet**, so only 3 tile sets can be used for scoring.

**Step 1 — fixes that don't change results: done** (commits `a15f051` and `5f22831`).
- Re-running the reference set gave identical `sscount`, sizes and errors against truth.
  Only note wording and previously blank empty-scan columns changed.
- Tests: `python3 -m unittest discover -s tests` (19 tests).

**Decisions (answered 2026-12-04) and the fixes they unlocked: done.**
- **D1 (#3):** re-running a folder shows an Overwrite / Save as New File prompt with a 60 s
  countdown; no answer or closing it writes `<folder>_data_<YYYYMMDD-HHMMSS>.csv`. Scripts
  calling `Cycle()` without a callback always get the new file. Never appends.
- **D2 (#6):** a failed scan gets a row with blank counts and an `ERROR:` ProcessingNote, and
  the run continues; a warning lists the failed scans at the end. CSV write errors still stop.
- **D3 (#2):** nothing downstream reads the CSV by column position; nothing more to do.
- **D4 (#10):** 16-bit scans are scaled to 0–255 before thresholding.
- **#26:** `start_queue` now returns immediately if a run is already in progress.
- Regression run `d1d2d4` vs `step1`: no differences on all 70 scans (counts, sizes, DPI).

**Wrap-up (2026-12-04): done.**
- Pot_187 hand-counted: 179 (SeedSizer 174, Claude 184). Added to the reference set as
  `real_hand`. All 4 hand-counted scans are within 4.3%, all slightly under. Jeff judged this
  error acceptable; Step 2 below is optional future work, not required for release.
- **#27 (new, fixed):** nonsense counts had no warning (Pot_103/104 on coloured beds: 93,298 and
  75,878 seeds). Rows whose count is more than 10x the accepted objects (and at least 50) now
  start their ProcessingNote with `WARNING: implausible count`. Counts are unchanged. On the
  reference set it flags exactly the 5 broken scans; correctly counted clumpy synthetic scans
  stay under 6x.

**Step 2 — fixes that change counts or sizes:** #1, #8 and #9, plus the three under-counted synthetic scans. **Do these with the
user present, one at a time.** For each:
1. `python3 regression_check.py run ~/SeedSizerRegression/ref_2026-12-04 <label>`
2. `python3 regression_check.py compare ~/SeedSizerRegression/ref_2026-12-04 baseline <label>`
3. The user reviews the comparison before merging. Accept a change only if it gets closer
   to the hand counts and truth, not merely different.

**Step 3 — testing tools, after Step 2:** #11 and #13. Make tiles.py, audit_seed_objects.py
and `synth_test screen` call the production code directly instead of keeping their own
copies.

---

## P1 — Silently wrong results (no error shown)

### 1. [ ] Large solid objects are counted as hundreds of seeds — Confirmed
- **Where:** `SeedSizer.py` `_analyze_scan`, the `df_filtered` mask (~L588-591)
- **Problem:** The filter is `area >= min & (shape_ok | (big & clump_shape_ok))`.
  `MAX_CLUMP_AREA_MM2` (200) only exists inside `clump_shape_ok`, and
  `MAX_SINGLE_SEED_AREA_MM2` is never used in the filter. So a compact, solid
  large object passes through `shape_ok`, becomes a "clump", and is counted as
  `area / reference_seed_area` seeds.
- **Repro:** A synthetic scan with 40 seeds plus a 20×30 mm bright rectangle
  (standing in for a label, tape or ruler) gave `sscount = 1104`, with no
  ProcessingNote.
- **Fix:** Apply `area <= MAX_CLUMP_AREA_MM2` to every accepted object. Also
  require `area <= MAX_SINGLE_SEED_AREA_MM2` on the singles path (`shape_ok`
  for non-clumps). Add a ProcessingNote when objects are rejected for being too
  large.

### 2. [x] CSV columns shift when a scan has no result — Confirmed
- **Fixed in:** `a15f051` (branch `fix/audit-sweep`) by giving every row the same columns. Still open: rows are appended to an existing CSV without checking its header (see #3).
- **Where:** `SeedSizer.py` `_empty_result` (~L359-389) vs the full result dict
  (~L656-681); the append in `Cycle` (~L934-938)
- **Problem:** `_empty_result` leaves out `ThresholdMethod`, `ThresholdValue`,
  `ThresholdCategory`, `ThresholdOtsuForeground`, `ThresholdFallbackForeground`
  and `ClumpMode`. Each row is written with
  `to_csv(mode="a", header=not file_exists)`, which places values by position,
  not by column name.
- **Effect:** On an empty or blank scan, the calibration values land under the
  Threshold headers. If the first scan in a folder is empty, the header is short
  and every later row has extra columns.
- **Fix:** Give `_empty_result` every key in the same order; better, define one
  `RESULT_COLUMNS` list and `reindex(columns=RESULT_COLUMNS)` before every write.
  `_analyze_scan` already has `threshold_info`, so pass it into `_empty_result`
  along with `clump_mode`.

### 3. [x] Re-running a folder appends duplicate rows to the old CSV — Confirmed
- **Routing update (2026-12-04):** Output-folder controls and overrides were
  removed at the user's request. Single-folder, GUI queue, and command-line
  runs now always target the scan folder's parent as `<folder>_data.csv`.
  Existing untagged parent-folder CSVs can therefore be reused by the current
  append writer. Overwrite/new-file policy remains decision D1 for the audit
  owner; this routing change does not modify it or move existing results.
- **Where:** `SeedSizer.py` `_output_csv_path` (~L815-840), `Cycle` (~L935)
- **Problem:** The output name is fixed (`<folder>_data.csv`), and
  `reserved_paths` only prevents clashes within one queue run. A second run
  appends every scan again. A CSV left by an older version gets new rows under
  its old headers.
- **Fix:** Do one of the following:
  - Write to a temp file and replace the CSV at the end of the folder.
  - Or detect an existing CSV and ask overwrite/new-file. A timestamped or `_2`
    name is the safe default.

### 4. [x] A typo in Manual DPI silently becomes 1200 DPI — Confirmed
- **Fixed in:** `a15f051` (branch `fix/audit-sweep`)
- **Where:** `SeedSizer.py` `_run_start_menu_gui` → `current_calibration()`
  (~L2357-2360); `_calibration_from_settings` (~L276-278)
- **Problem:** A `TclError`/`ValueError` from the DPI field falls back to `PPI`
  (1200) while the mode stays `"manual"`. A `0` is also treated as missing
  (`or default_dpi`). Because 1200 is inside the plausible range, no
  CalibrationNote is written.
- **Effect:** Intended 600 typed as `6OO` → all areas 4× off, CSV says
  "manual, 1200".
- **Fix:** Validate when a run starts. If manual DPI is unparseable or outside
  `MIN_PLAUSIBLE_DPI..MAX_PLAUSIBLE_DPI`, show an error and don't start. Never
  substitute a value silently.

### 5. [x] qc.py FAIL reasons are reversed — Confirmed
- **Fixed in:** `5f22831` (branch `fix/audit-sweep`)
- **Where:** `qc.py` `check()` (~L61-64)
- **Problem:** `ratio = implied / count = TSM / expected_tsm`. So `ratio > tolerance`
  means TSM is far **above** the median and the count is too **low**. The message
  says the opposite, and the `ratio < 1/tolerance` branch is reversed the same way.
  (The comment on L49 is correct.)
- **Repro:** median TSM 40, row with count 30 → TSM 133, reason printed:
  "far below run median; count is too high".
- **Fix:** Swap the two reason strings. Add a unit test with one over-count and
  one under-count row.

---

## P2 — Crashes and lockups

### 6. [x] One bad TIF stops the whole batch; the queue window locks — Confirmed
- **Partly fixed in:** `a15f051`. The lockup is fixed: the queue window always restores its controls, close
  handler and grab, marks the folder "Error" and shows the message, and the single-folder run reports
  errors too. **Still open (needs decision D2):** skip the bad file and continue, writing an error row.
  Today the folder/queue stops at the first bad file (rows already written are kept).
- **Where:** `SeedSizer.py` `Cycle` (~L931, the `Run()` call);
  `_run_folder_queue_gui.start_queue` (~L1436-1496)
- **Problem:** Nothing catches exceptions around `Run()`. A corrupt, truncated
  or multi-page TIF, a MemoryError, or a CSV permission error ends the loop.
- **Effect in the queue window:**
  - `is_running` stays True, all controls stay disabled, and `WM_DELETE_WINDOW`
    is `lambda: None`.
  - The window holds `grab_set()`, so the app has to be killed.
  - The CSV is left partial, and the error appears only on stderr.
- **Fix:**
  - In `Cycle`, wrap each file in try/except. Write an error row (with
    `ProcessingNote`) and continue to the next file.
  - In `start_queue`, use try/finally to restore the controls, the close handler
    and `is_running`. Mark the folder "Error" and show a messagebox.

### 7. [x] Single-folder run can be aborted or started twice — Confirmed (re-entrancy: Plausible)
- **Fixed in:** `a15f051` (branch `fix/audit-sweep`)
- **Where:** `SeedSizer.py` `_run_single_folder_gui` (~L1288-1298), `Cycle` progress
  branch (~L892-929), `_create_progress_window`
- **Problem:** `Cycle` runs on the main thread and calls `progress_win.update()`,
  so user events are processed during the run. The progress window has no close
  handler and no grab.
  - Closing it mid-run → `TclError` on the next `label_file.config` → the folder
    stops partway, silently.
  - Clicking "Start Scanning" again starts a nested `Cycle` → duplicate rows (see #3).
  - Progress windows are never destroyed (`close_progress=False`) and pile up.
- **Fix:** Grab the progress window and disable the start button while running.
  Handle close as a cancel (see #17), and destroy the window at the end.

---

## Additional queue finding (2026-12-04)

### 26. [x] Pending button events can re-enter Start Queue — Confirmed mechanism
- **Where:** `SeedSizer.py` `_run_folder_queue_gui.start_queue` and its progress
  callback; installed Tk `button.tcl` `ButtonInvoke` / `ButtonInvokeEnd`.
- **Problem:** `start_queue` sets `is_running` but does not reject entry while
  already running. `queue_win.update()` services pending GUI events. Tk's delayed
  keyboard/virtual-button invocation restores the previous button state before
  invoking it, so disabling Start alone does not reject an already-pending event.
- **Verification:** A memory-only simulation using the queue code and installed
  Tcl invocation procedures, with scans and CSV writes replaced by in-memory
  objects, entered the queue three times and appended three complete passes to
  one initially absent output with one header. No real scans or CSVs were used.
- **Scope:** This requires pending keyboard/virtual invocations; ordinary mouse
  clicks check the disabled state. It was not established as the cause of the
  reported mouse-started run. The latest tagged outputs inspected had no repeats.
- **Fix for the audit owner:** Reject duplicate entry inside `start_queue`
  independently of the button state, and keep the running guard until the active
  invocation has finished. This finding is recorded for follow-up, not fixed here.

---

## P3 — Accuracy and methodology

### 8. [ ] Size statistics include clumps — Confirmed
- **Where:** `SeedSizer.py` `_analyze_scan` (~L633-643)
- **Problem:** `Area`, `Length`, `Width` and `Eccentricity` (mean and std) are
  computed over `df_filtered`, which includes clump objects. Only
  `AvgSizeOfOneSeed` uses singles.
- **Effect:** In the #1 repro, `Area` was 15.2 mm² while a seed was about 0.6 mm².
- **Fix:** Compute these over singles only, or rename and document them as
  "per object". Confirm the intended meaning with the user before changing,
  because downstream analyses may depend on these columns.

### 9. [ ] Watershed distance map computed on an unpadded crop — Confirmed mechanism / Plausible impact
- **Where:** `SeedSizer.py` `_clump_count_watershed` (~L435-442)
- **Problem:** `mask` is cropped exactly to the bbox, and `distance_transform_edt`
  only measures distance to zeros inside the array. Object pixels on the crop
  edge get large distances (an all-True mask returned 8.6 instead of 1). That
  shifts the peaks, the `threshold_abs` gating and the split counts. It affects
  the default `hybrid` mode and `watershed` mode.
- **Fix:** `np.pad(mask, 1)` before the EDT, then account for the 1-px offset
  (or crop the result back). Re-run `synth_test.py batch` before and after to
  measure the change.

### 10. [x] Thresholds assume 8-bit images — Plausible
- **Where:** `SeedSizer.py` constants (~L68-71), `_threshold_decision` (~L127-213),
  `_as_grayscale_float` (~L102)
- **Problem:** `FALLBACK_THRESHOLD=50`, `LOW_CONTRAST_GRAY` and
  `NOISY_BACKGROUND_MAD` are in 0–255 units, but the dtype is never checked. On a
  16-bit scan the fallback marks almost the whole bed as foreground, and the
  empty-scan check (`p999 <= 50`) is meaningless. (With Otsu, the 16-bit test
  matched 8-bit.)
- **Fix:** Normalize in `_as_grayscale_float` (uint16 → scale by 255/65535),
  or reject non-uint8 scans with a clear note.

### 11. [ ] tiles.py and audit_seed_objects.py have drifted from production — Confirmed
- **Where:** `tiles.py` `detect()` (~L155-199); `audit_seed_objects.py` `_detect()`
  (~L45-160)
- **Problem:** Both re-implement an older `Run()`:
  - the simple "Otsu fg > 15% → fixed 50" rule instead of `_threshold_decision`
  - a fixed `S.PP_SQMM` (1200 DPI) instead of `_calibration_from_settings`
  - area-only clump counts instead of `_apply_clump_counts` (default `hybrid` →
    watershed)
- **Effect:**
  - `tiles.py sample` asserts its total equals `Run()`, so it exits whenever
    hybrid splits a clump differently, which is most clumpy scans.
  - `audit_seed_objects.py` has no such check and silently reports numbers that
    differ from production.
- **Fix:** Don't duplicate the pipeline. Call
  `S._analyze_scan(path, include_diagnostics=True)` and use its diagnostics
  payload (`df_all`, `df_filtered`, `clumps`, labeled image) to build the tile
  and audit tables.

### 12. [x] tiles.py sample wipes hand counts; tile folder names collide — Confirmed
- **Fixed in:** `5f22831` (branch `fix/audit-sweep`). Existing TileCheck folders keep their old names; new samples get `<stem40>_<hash8>`.
- **Where:** `tiles.py` `sample()` (~L217 folder name, ~L312 `open(..., "w")`)
- **Problem:**
  - Re-running `sample` overwrites `counts.csv`, losing the `my_count` values.
    The `.gitignore` treats those hand counts as irreplaceable.
  - The output folder is the scan stem cut to 40 characters, so different scans
    of the same pot (e.g. different Temp/Flat) map to the same folder. See the
    existing `TileCheck/...{Pot_121}{Tem` folders.
- **Fix:** Refuse to overwrite a `counts.csv` that has any non-empty `my_count`
  (or write `counts_<timestamp>.csv`). Name folders as truncated stem +
  short hash of the full name (like `_folder_output_tag` in SeedSizer.py).

### 13. [ ] synth_test.py screen results are mixed with the production fallback — Confirmed mechanism
- **Where:** `synth_test.py` `screen()` (~L478-485)
- **Problem:** It swaps each candidate in through `S.threshold_otsu`. But
  production `_threshold_decision` then checks that value's foreground and can
  replace it with `FALLBACK_THRESHOLD` (50). Candidates with high foreground
  are therefore partly scored as fixed-50, not as themselves.
- **Fix:** Patch `S._threshold_decision` instead, returning a dict with
  `threshold = candidate`, `used_fallback = False` and the other keys filled in.
  Alternatively, add a threshold override parameter to `_analyze_scan`.

### 14. [x] Synthetic tester inherits the main menu's calibration — Confirmed
- **Fixed in:** `a15f051` (branch `fix/audit-sweep`)
- **Where:** `SeedSizer.py` `_run_start_menu_gui` → `_run_test_seedsizer_gui` call
  (~L2400-2404); used at ~L2122 and ~L2126-2131
- **Problem:** Synthetic scans are always drawn at 1200 DPI. With Manual 600 set
  on the main menu, measured sizes are 4× off from the truth, which looks like a
  SeedSizer bug.
- **Fix:** Pass `calibration=None` (auto: reads the PNG's 1200 dpi) for synthetic
  runs. Keep the menu calibration only for "analyze uploaded scan".

### 15. [x] Tester Spinbox values have no upper limit — Confirmed
- **Fixed in:** `a15f051` (branch `fix/audit-sweep`) (out-of-range values show an error instead of being clamped).
- **Where:** `SeedSizer.py` `_run_test_seedsizer_gui.selected_params()` (~L1797-1808)
  and the canvas size read (~L2100)
- **Problem:** Tk Spinboxes accept any typed value, and only lower bounds are
  applied. Canvas 60000 → float arrays of about 14 GB → likely killed for using
  too much memory, not a catchable error. Banding can be negative. Seed count and
  cluster size have no maximum.
- **Fix:** Clamp every value to its Spinbox `from_`/`to`, and show an error for
  out-of-range input.

---

## P4 — Low

- [x] **16. Background threads touch Tk.**
  - `output_path()` calls `seed_count.get()` inside the worker
    (`SeedSizer.py` ~L2121 → ~L2025). Compute the path before starting the thread.
  - Workers call `widget.after()` from their own thread (~L1103, ~L2123-2134,
    `synth_test.py` gui `worker`). This is not guaranteed safe. Use a
    `queue.Queue` polled with `after()` from the main thread.
  - **Fixed in:** `a15f051` for SeedSizer.py (`_run_in_background`). The developer GUI in
    `synth_test.py` still calls `root.after()` from its worker; left as is, low priority.
- [x] **17. Queue has no cancel button.** `cancel_queue` (~L1506) does nothing
  while a run is active. Add a cancel flag checked between files.
  - **Fixed in:** `a15f051`.
- [x] **18. Save Overlay hides errors** (`_show_overlay_window.save_overlay`
  ~L1080-1095). `overlays/` is created before the dialog, even if the user
  cancels. mkdir and `save()` errors only reach stderr. Wrap them in try and
  show a messagebox.
  - **Fixed in:** `a15f051`.
- [x] **19. Closing a window while its worker runs causes `TclError` tracebacks**
  (~L1103, ~L2132-2134, ~L2190-2195). Check `winfo_exists()` in callbacks.
  - **Fixed in:** `a15f051`.
- [x] **20. DPI handling:**
  - Metadata read errors are silently ignored (`_read_metadata_dpi` ~L253, ~L264).
    Note the failure in CalibrationNote.
  - The axis-mismatch and implausible notes say "using default DPI" even in
    manual mode (~L293-302).
  - `default_dpi` is never range-checked (~L277).
  - **Fixed in:** `a15f051`.
- [x] **21. `_as_grayscale_float` assumes H×W×C** (~L102). Multi-page or planar
  (C×H×W) TIFFs are averaged over the wrong axis. Check the shape and reject or
  transpose.
  - **Fixed in:** `a15f051`.
- [x] **22. Memory:** `label()` returns int64, about 1 GB for a full 1200-DPI bed.
  The diagnostics path keeps the gray and labeled arrays together. Consider
  `label(...).astype(np.int32)` where the counts allow. (Plausible)
  - **Fixed in:** `a15f051`.
- [x] **23. tiles.py robustness:**
  - `IndexError` on `rows[0]` when the scan is smaller than one tile (~L313).
  - `score()` crashes on a non-numeric `my_count` and never closes its file.
  - HTML `href`/`src` aren't escaped.
  - **Fixed in:** `5f22831`.
- [x] **24. sweep_test.py is Windows-only:** it reads `os.environ["USERPROFILE"]`
  and `D:\ALL` (~L24-25), giving a KeyError on Linux. The docstring says
  "changes nothing" but it writes `SweepResults.csv`. Either make the paths
  arguments or mark the script as archived (SETUP.md already calls it
  "kept for reference").
  - **Fixed in:** `5f22831`.
- [x] **25. qc.py "worst offenders" lists only over-counts:** `nsmallest(..., "TSM")`
  (~L106) hides under-counts. Sort by `abs(log(CountRatio))` instead.
  - **Fixed in:** `5f22831`.

---

## Checked and fine
- `launch.sh`
- File-dialog cancel handling (`''`/`()`) at every dialog call
- PhotoImage references are kept alive
- Zoom/pan math: division by zero is guarded and the render size is capped
- Linux mouse-wheel zoom (Button-4/5)
- `clump_mode` is passed through every call path
- Silent logo fallback (acceptable as is)
