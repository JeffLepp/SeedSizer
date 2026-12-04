"""Before/after regression check for changes to the SeedSizer pipeline.

    python3 regression_check.py build   <set_dir> [real_list.txt]
    python3 regression_check.py run     <set_dir> <label> [--jobs N] [--clump-mode M]
    python3 regression_check.py compare <set_dir> <before_label> <after_label>

WHY THIS EXISTS
A change to thresholding, filtering, clump counting or calibration changes the
numbers researchers get. A change like that is only acceptable if it gets
closer to the truth, not just different. So: freeze a reference set once, run
it before the change, run it again after, and compare against known truth
wherever there is any.

build    Writes <set_dir>/manifest.csv. It contains:
         - every path in real_list.txt (optionally `path,truth` to attach a hand count),
         - seeded synthetic scans with exact truth (synth_test.generate),
         - edge cases: a bright label next to seeds, a blank bed, a 16-bit scan.
         The synthetic and edge images are written once into <set_dir>/synth and
         reused, so every run sees exactly the same pixels.
run      Runs SeedSizer.Run() on every manifest entry and writes
         <set_dir>/results_<label>.csv. A failing scan is recorded, not fatal.
compare  Prints the per-scan differences between two runs and the error against
         truth for each.

Nothing here changes SeedSizer's behaviour; it only calls Run().
"""
import argparse
import contextlib
import csv
import io
import os
import subprocess
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

COMPARE_COLS = ["sscount", "AvgSizeOfOneSeed", "Area", "Length", "Width",
                "AcceptedObjectCount", "CalibrationPPI"]


# ----------------------------------------------------------------------- build

def _write_edge_cases(synth_dir, px_per_mm, pp_sqmm):
    import tifffile

    rows = []
    size = 4000
    img = np.zeros((size, size), np.uint8)
    img[:] = 30
    radius = int(np.sqrt(0.6 * pp_sqmm / np.pi))
    yy, xx = np.ogrid[:size, :size]
    for i in range(40):
        cy, cx = 200 + (i // 8) * 150, 200 + (i % 8) * 150
        img[(yy - cy) ** 2 + (xx - cx) ** 2 <= radius * radius] = 200
    with_label = img.copy()
    with_label[1500:1500 + int(20 * px_per_mm), 500:500 + int(30 * px_per_mm)] = 230

    cases = {
        "edge_seeds40.tif": (img, 40, "40 seeds, no label (control for the label case)"),
        "edge_seeds40_label.tif": (with_label, 40, "40 seeds plus a 20x30 mm bright label"),
        "edge_seeds40_16bit.tif": (img.astype(np.uint16) * 257, 40, "same 40 seeds as 16-bit"),
        "edge_blank.tif": (np.full((800, 800), 30, np.uint8), 0, "blank bed"),
    }
    for name, (arr, truth, note) in cases.items():
        path = synth_dir / name
        tifffile.imwrite(path, arr, resolution=(1200, 1200), resolutionunit="INCH")
        rows.append({"path": str(path), "group": "edge", "truth": truth,
                     "truth_area": "", "note": note})
    return rows


def _write_synthetic(synth_dir, n=24, bed=3000, seed=11):
    import synth_test as T
    from PIL import Image

    rows = []
    rng = np.random.default_rng(seed)
    for i in range(n):
        params = T._random_params(rng, bed)
        img, truth = T.generate("_random", rng, (bed, bed), params)
        path = synth_dir / f"synth_{i:03d}.png"
        Image.fromarray(img).save(path, dpi=(T.PPI, T.PPI))
        rows.append({"path": str(path), "group": "synthetic", "truth": truth["n_seeds"],
                     "truth_area": truth["mean_area_mm2"],
                     "note": f"touching={truth['n_touching']} fill={truth['fill_pct']:.2f}%"})
    return rows


def build(set_dir, real_list=None):
    import SeedSizer as S

    set_dir = Path(set_dir)
    synth_dir = set_dir / "synth"
    synth_dir.mkdir(parents=True, exist_ok=True)
    manifest = set_dir / "manifest.csv"
    if manifest.exists():
        sys.exit(f"{manifest} already exists; a reference set is built once. Use a new set_dir.")

    rows = []
    if real_list:
        for line in Path(real_list).read_text().splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            path, _, truth = line.partition("\t")
            if not os.path.exists(path):
                print(f"  skip (missing): {path}")
                continue
            rows.append({"path": path, "group": "real_hand" if truth else "real",
                         "truth": truth, "truth_area": "", "note": ""})
    print(f"  real scans: {len(rows)}")
    rows += _write_edge_cases(synth_dir, S.PX_PER_MM, S.PP_SQMM)
    synth = _write_synthetic(synth_dir)
    rows += synth
    print(f"  synthetic scans: {len(synth)}   edge cases: 4")

    pd.DataFrame(rows).to_csv(manifest, index=False)
    print(f"wrote {manifest} ({len(rows)} entries)")


# ------------------------------------------------------------------------- run

def _run_one(args):
    path, clump_mode = args
    import SeedSizer as S
    start = time.time()
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            result = S.Run(path, clump_mode=clump_mode) if clump_mode else S.Run(path)
        result = dict(result)
        result["error"] = ""
    except Exception:
        result = {"error": traceback.format_exc(limit=3).strip().splitlines()[-1]}
    result["seconds"] = round(time.time() - start, 1)
    result["path"] = path
    return result


def _git_rev():
    try:
        rev = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "SeedSizer.py"],
                               capture_output=True, text=True).stdout.strip()
        return rev + ("+dirty" if dirty else "")
    except OSError:
        return "unknown"


def run(set_dir, label, jobs=4, clump_mode=None):
    set_dir = Path(set_dir)
    manifest = pd.read_csv(set_dir / "manifest.csv", dtype=str, keep_default_na=False)
    out = set_dir / f"results_{label}.csv"
    if out.exists():
        sys.exit(f"{out} already exists; pick a new label so earlier results are kept.")

    # Record the version before starting: workers load SeedSizer.py when they
    # start, so this is the code that actually ran.
    code_version = _git_rev()
    tasks = [(p, clump_mode) for p in manifest["path"]]
    rows = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for i, result in enumerate(pool.map(_run_one, tasks), 1):
            rows.append(result)
            status = result["error"] or f"sscount={result.get('sscount')}"
            print(f"  [{i}/{len(tasks)}] {Path(result['path']).name[:70]:70s} {status}", flush=True)

    df = manifest.merge(pd.DataFrame(rows), on="path", how="left")
    df.insert(0, "code_version", code_version)
    df.to_csv(out, index=False)
    print(f"wrote {out}")


# --------------------------------------------------------------------- compare

def _num(series):
    return pd.to_numeric(series, errors="coerce")


def compare(set_dir, before, after):
    set_dir = Path(set_dir)
    a = pd.read_csv(set_dir / f"results_{before}.csv", dtype=str, keep_default_na=False)
    b = pd.read_csv(set_dir / f"results_{after}.csv", dtype=str, keep_default_na=False)
    m = a.merge(b, on="path", suffixes=("_before", "_after"))
    m["name"] = m["path"].map(lambda p: Path(p).name[:60])
    m["group"] = m["group_before"]
    truth = _num(m["truth_before"])

    print(f"before: {before} ({a['code_version'].iloc[0]})   after: {after} ({b['code_version'].iloc[0]})")
    print(f"scans compared: {len(m)}\n")

    errors = m[(m["error_before"] != m["error_after"])]
    if not errors.empty:
        print("===== error status changed =====")
        for _, r in errors.iterrows():
            print(f"  {r['name']:60s} before: {r['error_before'] or 'ok'}   after: {r['error_after'] or 'ok'}")
        print()

    changed = []
    for col in COMPARE_COLS:
        cb, ca = f"{col}_before", f"{col}_after"
        if cb not in m or ca not in m:
            continue
        vb, va = _num(m[cb]), _num(m[ca])
        diff = ~(np.isclose(vb, va, rtol=1e-6, equal_nan=True))
        if diff.any():
            changed.append(col)
            print(f"===== {col}: {int(diff.sum())} scans changed =====")
            for i in np.flatnonzero(diff.to_numpy()):
                r = m.iloc[i]
                t = f"  truth {r['truth_before']}" if r["truth_before"] != "" else ""
                print(f"  {r['name']:60s} {r[cb]:>12s} -> {r[ca]:<12s}{t}")
            print()
    if not changed:
        print("No differences in compared columns.\n")

    has_truth = truth.notna()
    if has_truth.any():
        print("===== count error vs truth (mean absolute % error; empty-truth rows use abs count) =====")
        for group, g in m[has_truth].groupby("group"):
            t = truth[g.index]
            for side in ("before", "after"):
                got = _num(g[f"sscount_{side}"])
                pct = np.where(t > 0, 100 * (got - t).abs() / t.where(t > 0), np.nan)
                print(f"  {group:10s} {side:6s} n={len(g):3d}  MAPE {np.nanmean(pct):6.2f}%  "
                      f"worst {np.nanmax(pct) if np.isfinite(pct).any() else float('nan'):6.1f}%")
        print()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build"); p.add_argument("set_dir"); p.add_argument("real_list", nargs="?")
    p = sub.add_parser("run"); p.add_argument("set_dir"); p.add_argument("label")
    p.add_argument("--jobs", type=int, default=4); p.add_argument("--clump-mode")
    p = sub.add_parser("compare"); p.add_argument("set_dir"); p.add_argument("before"); p.add_argument("after")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        build(a.set_dir, a.real_list)
    elif a.cmd == "run":
        run(a.set_dir, a.label, a.jobs, a.clump_mode)
    else:
        compare(a.set_dir, a.before, a.after)


if __name__ == "__main__":
    main()
