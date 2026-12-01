"""Validate the Python solar-angle port against the MATLAB script logic.

Runs matlab_reference.m (MATLAB R2025a, batch mode) over a set of sites/years,
then compares solar elevation and the acceptable-window lists for
solarMin = 30, 35, 40, 45.

  python validate_against_matlab.py                 # full set
  python validate_against_matlab.py --quick         # 4 sites, 1 year
  python validate_against_matlab.py --skip-matlab   # reuse existing MATLAB output
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from site_solar_angle_check import (build_time_grid, find_windows, load_sites,
                                    solar_elevation)

HERE = Path(__file__).resolve().parent
NIS_ROOT = Path(r"C:\Users\jmusinsky\Documents\MATLAB\NIS_test_code")
MATLAB_EXE = r"C:\Program Files\MATLAB\R2025a\bin\matlab.exe"
SOLAR_MINS = [30, 35, 40, 45]

SITES_FULL = ["DSNY", "PUUM", "NIWO", "ABBY", "SRER", "ORNL", "GUAN", "SERC",
              "BARR", "TOOL", "BONA", "DEJU", "HEAL", "ANTA"]
YEARS_FULL = [2027, 2028, 2039, 2050]
SITES_QUICK = ["DSNY", "NIWO", "BARR", "BONA"]
YEARS_QUICK = [2028]


def num_days_for(year):
    return 366 if year % 4 == 0 else 365


def build_cases(sites, years):
    db = load_sites()
    rows = []
    for year in years:
        for s in sites:
            p = db[s]
            rows.append(dict(site=s, lat=p["lat"], lon=p["lon"], elev=p["elev"],
                             utc_offset=p["utc_offset"], year=year,
                             num_days=num_days_for(year)))
    return pd.DataFrame(rows)


def run_matlab(cases_csv, out_dir):
    cmd = (f"matlab_reference('{cases_csv}','{out_dir}','{NIS_ROOT}')")
    print("Running MATLAB (this takes a few minutes)...", flush=True)
    res = subprocess.run([MATLAB_EXE, "-batch", f"addpath('{HERE}'); {cmd}"],
                         capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stdout[-3000:], res.stderr[-3000:])
        raise SystemExit("MATLAB run failed")


def read_matlab_windows(path):
    starts, ends = [], []
    for line in Path(path).read_text().splitlines()[1:]:
        s, _, e = line.partition("\t")
        if s.strip():
            starts.append(pd.Timestamp(s.strip()))
        if e.strip():
            ends.append(pd.Timestamp(e.strip()))
    return pd.DatetimeIndex(starts), pd.DatetimeIndex(ends)


def matlab_style_windows(times, sol_el, solar_min):
    """The unpadded diff() edge search used by the MATLAB script."""
    above = (np.asarray(sol_el) >= solar_min).astype(int)
    d = np.diff(above)
    return times[np.flatnonzero(d == 1) + 1], times[np.flatnonzero(d == -1)]


def max_diff_seconds(a, b):
    if len(a) != len(b):
        return np.inf
    if len(a) == 0:
        return 0.0
    return float(np.max(np.abs((a - b).total_seconds())))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--skip-matlab", action="store_true")
    ap.add_argument("--work-dir", default=str(HERE / "validation_output"))
    args = ap.parse_args()

    sites, years = (SITES_QUICK, YEARS_QUICK) if args.quick else (SITES_FULL, YEARS_FULL)
    work = Path(args.work_dir)
    mat_dir = work / "matlab"
    mat_dir.mkdir(parents=True, exist_ok=True)
    cases = build_cases(sites, years)
    cases_csv = work / "cases.csv"
    cases.to_csv(cases_csv, index=False)

    if not args.skip_matlab:
        run_matlab(cases_csv, mat_dir)

    results = []
    for c in cases.itertuples():
        times = build_time_grid(c.year, 1, 1, c.utc_offset, c.num_days, 10)
        jd, el = solar_elevation(times, c.lat, c.lon, c.elev)
        ref = np.loadtxt(mat_dir / f"{c.year}_{c.site}_solEl.csv", delimiter=",")
        row = dict(site=c.site, year=c.year,
                   max_jd_diff_s=float(np.max(np.abs(ref[:, 0] - jd)) * 86400))
        diff = np.abs(ref[:, 1] - el)
        # MATLAB's refraction formula can emit spurious sub-horizon spikes; those are
        # expected to differ (Python gives 0) and must stay below every solarMin.
        glitch = diff > 1e-4
        row["max_el_diff_deg"] = float(np.max(diff[~glitch]))
        row["n_ml_glitch"] = int(glitch.sum())
        row["glitch_ok"] = bool(np.all((ref[glitch, 1] < min(SOLAR_MINS)) & (el[glitch] == 0)))
        for m in SOLAR_MINS:
            ms, me = read_matlab_windows(mat_dir / f"{c.year}_{c.site}_El{m}.txt")
            ps, pe = matlab_style_windows(times, el, m)
            row[f"n{m}"] = f"{len(ps)}/{len(ms)}"
            row[f"dt{m}_s"] = max(max_diff_seconds(ps, ms), max_diff_seconds(pe, me))
            fs, fe = find_windows(times, el, m)
            row[f"edge{m}"] = len(fs) != len(ps) or len(fe) != len(pe)
        results.append(row)

    df = pd.DataFrame(results)
    pd.set_option("display.width", 250, "display.max_columns", 50)
    print("\nelevation / Julian date differences (Python vs MATLAB)")
    print(df[["site", "year", "max_jd_diff_s", "max_el_diff_deg", "n_ml_glitch"]]
          .to_string(index=False))
    print("\nwindow counts (python/matlab) and max start/end time difference in seconds")
    cols = ["site", "year"] + [c for m in SOLAR_MINS for c in (f"n{m}", f"dt{m}_s")]
    print(df[cols].to_string(index=False))

    edge = df[[f"edge{m}" for m in SOLAR_MINS]].any(axis=1)
    if edge.any():
        print("\ncases where the Python padded edge handling differs from MATLAB's "
              "(sun above the minimum at the first/last sample):")
        print(df.loc[edge, ["site", "year"] + [f"edge{m}" for m in SOLAR_MINS]]
              .to_string(index=False))

    dt_cols = [f"dt{m}_s" for m in SOLAR_MINS]
    ok = (df["max_el_diff_deg"].max() < 1e-4 and df["glitch_ok"].all()
          and np.isfinite(df[dt_cols].to_numpy()).all()
          and df[dt_cols].to_numpy().max() <= 1.0)
    print(f"\nmax |elevation diff| = {df['max_el_diff_deg'].max():.3e} deg "
          f"(excluding {int(df['n_ml_glitch'].sum())} MATLAB refraction-singularity "
          f"samples, all below 30 deg: {df['glitch_ok'].all()}); "
          f"max window time diff = {df[dt_cols].to_numpy().max():.1f} s")
    print("RESULT:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
