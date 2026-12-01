"""Find the daily windows when solar elevation is at or above a minimum.

Python port of siteSolarAngleCheck.m. Output files match the MATLAB format.

Output goes to the output\ folder next to this script; --out-dir selects a subfolder.

Examples
  python site_solar_angle_check.py DSNY --year 2027 --solar-min 30 35 40 45 --out-dir 2027/P1C1
  python site_solar_angle_check.py BARR TOOL --year 2030
  python site_solar_angle_check.py --survey-csv surveys_2027.csv --year 2027 --solar-min 40
  python site_solar_angle_check.py --custom-site MYSITE 40.0 -105.2 1600 6 --year 2028
"""
import argparse
import csv
import sys
from datetime import datetime
from pathlib import Path

import dateutil.parser
import numpy as np
import pandas as pd

from solar_ephemeris import DEFAULT_DELTAT_FILE, compute_solar_ephemeris, datetime64_to_jd

DATA_DIR = Path(__file__).resolve().parent / "data"
SITES_FILE = DATA_DIR / "sites.csv"
OUTPUT_ROOT = Path(r"C:\Users\jmusinsky\Documents\Python Scripts\SolarAngle_Calculations\output")
TIME_FMT = "%Y-%m-%d %H:%M:%S"


def load_sites(path=SITES_FILE):
    with open(path, newline="") as f:
        return {
            r["site"]: dict(lat=float(r["lat"]), lon=float(r["lon"]),
                            elev=float(r["elev"]), utc_offset=float(r["utc_offset"]))
            for r in csv.DictReader(f)
        }


def estimate_pressure(elev):
    """Pressure (mbar) from elevation (m ASL), same estimate as the MATLAB script."""
    return float(np.exp(-(elev / 7000.0)) * 1013.25)


def build_time_grid(year, month, day, utc_offset, num_days, interval_min):
    """UTC timestamps starting at local midnight (= midnight + utc_offset hours)."""
    start = pd.Timestamp(year=year, month=month, day=day) + pd.Timedelta(hours=utc_offset)
    n = int(num_days * 1440 // interval_min)
    return start + pd.to_timedelta(np.arange(n) * interval_min, unit="m")


def default_num_days(year, month, day):
    """Days from the start date to the same date one year later."""
    start = pd.Timestamp(year=year, month=month, day=day)
    return (start + pd.DateOffset(years=1) - start).days


def solar_elevation(times, lat, lon, elev, temperature=30.0,
                    delta_t_file=DEFAULT_DELTAT_FILE):
    """Refracted solar elevation (deg, clamped to >= 0 like the MATLAB script)."""
    jd = datetime64_to_jd(times.to_numpy())
    _, zenith, _ = compute_solar_ephemeris(
        jd, lat, lon, elev, estimate_pressure(elev), temperature, delta_t_file)
    zenith = np.where(zenith > 90, 90.0, zenith)
    return jd, 90.0 - zenith


def find_windows(times, sol_el, solar_min):
    """Return (start_times, end_times); end is the last sample at/above solar_min.

    Unlike the MATLAB edge search, windows already open at the first or last
    sample are still returned, so start and end lists always pair up.
    """
    above = np.concatenate(([False], np.asarray(sol_el) >= solar_min, [False]))
    edges = np.diff(above.astype(int))
    start_idx = np.flatnonzero(edges == 1)
    end_idx = np.flatnonzero(edges == -1) - 1
    return times[start_idx], times[end_idx]


def write_results(path, site, lat, lon, utc_offset, solar_min, starts, ends):
    with open(path, "w", newline="\n") as f:
        f.write(f"{site} ({lat:g}, {lon:g})\n\n")
        f.write("All times are given in UTC\n")
        f.write(f"Local offset entered as {utc_offset:g} hours\n")
        f.write(f"Solar elevation minimum entered as {solar_min:g} degrees\n\n")
        f.write("Minimum Starting Time\tMinimum Ending Time\n")
        for s, e in zip(starts, ends):
            f.write(f"{s.strftime(TIME_FMT)}\t{e.strftime(TIME_FMT)}\n")


def output_name(year, site, solar_min):
    return f"{year}_{site}_minEl{solar_min:g}deg_Acceptable_Solar_angles.txt"


def parse_survey_date(text, year):
    """Parse e.g. '2027-04-21', '4/21/2027' or 'Apr 21' (missing year -> `year`)."""
    return pd.Timestamp(dateutil.parser.parse(str(text), default=datetime(year, 1, 1))).normalize()


def load_surveys(path, year):
    """Read survey records: site, start_date, end_date, solar_angle, optional out_dir.

    One output file is made per record. A blank/missing solar_angle falls back to
    --solar-min. A bare filename is looked up in the data folder if not found as given.
    """
    path = Path(path)
    if not path.exists() and (DATA_DIR / path).exists():
        path = DATA_DIR / path
    surveys = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            r = {k.strip().lower(): (v or "").strip() for k, v in r.items() if k}
            angle = r.get("solar_angle", "")
            surveys.append(dict(site=r["site"],
                                start=parse_survey_date(r["start_date"], year),
                                end=parse_survey_date(r["end_date"], year),
                                solar_min=float(angle) if angle else None,
                                out_dir=r.get("out_dir", "")))
    return surveys


def subset_windows(starts, ends, utc_offset, first_day, last_day):
    """Keep windows whose local calendar day lies in [first_day, last_day]."""
    local_day = (starts - pd.Timedelta(hours=utc_offset)).normalize()
    keep = (local_day >= first_day) & (local_day <= last_day)
    return starts[keep], ends[keep]


def process_site(site, params, year, month, day, num_days, interval_min,
                 solar_mins, temperature, jobs, buffer_days=3, plot=False):
    """jobs: list of dicts with out_dir, optional start/end (survey dates) and solar_min.

    A job without its own solar_min uses every value in `solar_mins`.
    """
    times = build_time_grid(year, month, day, params["utc_offset"], num_days, interval_min)
    jd, sol_el = solar_elevation(times, params["lat"], params["lon"], params["elev"], temperature)

    all_mins = set(solar_mins)
    for job in jobs:
        mins = [job["solar_min"]] if job.get("solar_min") is not None else solar_mins
        all_mins.update(mins)
        for solar_min in mins:
            starts, ends = find_windows(times, sol_el, solar_min)
            label = ""
            if job.get("start") is not None:
                first = job["start"] - pd.Timedelta(days=buffer_days)
                last = job["end"] + pd.Timedelta(days=buffer_days)
                starts, ends = subset_windows(starts, ends, params["utc_offset"], first, last)
                label = f" [{first:%Y-%m-%d} to {last:%Y-%m-%d}]"
            out_file = Path(job["out_dir"]) / output_name(year, site, solar_min)
            out_file.parent.mkdir(parents=True, exist_ok=True)
            write_results(out_file, site, params["lat"], params["lon"], params["utc_offset"],
                          solar_min, starts, ends)
            note = "" if len(starts) else "  (no days reach this elevation)"
            print(f"{site} solarMin={solar_min:g}{label}: {len(starts)} windows "
                  f"-> {out_file}{note}")
            if job.get("start") is None and len(starts) and (
                    sol_el[0] >= solar_min or sol_el[-1] >= solar_min):
                print("  note: sun is above the minimum at the start/end of the period")

    if plot:
        import matplotlib.pyplot as plt
        mins = sorted(all_mins)
        fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
        ax1.plot(times, sol_el)
        ax1.set_ylabel("Solar elevation (deg)")
        for m in mins:
            ax1.axhline(m, color="r", lw=0.5)
        ax2.plot(times, sol_el >= mins[0])
        ax2.set_ylabel(f"Above {mins[0]:g} deg")
        ax1.set_title(f"{site} {year}")
        plt.show()


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sites", nargs="*", help="site names from sites.csv (or 'ALL')")
    p.add_argument("--custom-site", nargs=5, action="append", default=[],
                   metavar=("NAME", "LAT", "LON", "ELEV_M", "UTC_OFFSET_H"),
                   help="define a site on the command line")
    p.add_argument("--year", type=int, required=True)
    p.add_argument("--month", type=int, default=1)
    p.add_argument("--day", type=int, default=1)
    p.add_argument("--num-days", type=int, default=None,
                   help="default: one full year from the start date (366 in leap years)")
    p.add_argument("--interval", type=int, default=10, help="minutes between samples")
    p.add_argument("--solar-min", type=float, nargs="+", default=[40.0],
                   help="minimum solar elevation(s) in degrees, e.g. 30 35 40 45")
    p.add_argument("--temperature", type=float, default=30.0, help="deg C")
    p.add_argument("--out-dir", default="",
                   help="subfolder of the output folder, e.g. 2027/P1C1 (an absolute path "
                        "is used as is); default: the output folder itself")
    p.add_argument("--survey-csv",
                   help="CSV with columns site,start_date,end_date,solar_angle[,out_dir]; one "
                        "output file per row (a bare filename is looked up in the data folder); "
                        "output is limited "
                        "to survey start - buffer through survey end + buffer (local days)")
    p.add_argument("--buffer-days", type=int, default=3,
                   help="days added before the survey start and after the end (default 3)")
    p.add_argument("--plot", action="store_true")
    p.add_argument("--list-sites", action="store_true")
    return p.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    sites = load_sites()
    if args.list_sites:
        for name, s in sites.items():
            print(f"{name:12s} lat={s['lat']:8.3f} lon={s['lon']:9.3f} "
                  f"elev={s['elev']:6.0f} utc_offset={s['utc_offset']:g}")
        return 0

    for name, lat, lon, elev, off in args.custom_site:
        sites[name] = dict(lat=float(lat), lon=float(lon), elev=float(elev),
                           utc_offset=float(off))

    surveys = load_surveys(args.survey_csv, args.year) if args.survey_csv else None
    if surveys is not None:
        csv_sites = list(dict.fromkeys(s["site"] for s in surveys))
        names = [n for n in csv_sites if not args.sites or n in args.sites]
    elif [s.upper() for s in args.sites] == ["ALL"]:
        names = list(sites)
    else:
        names = list(args.sites)
    names += [c[0] for c in args.custom_site if c[0] not in names]
    if not names:
        print("No sites given.", file=sys.stderr)
        return 2
    unknown = [n for n in names if n not in sites]
    if unknown:
        print(f"Unknown site(s): {', '.join(unknown)} (use --list-sites)", file=sys.stderr)
        return 2

    num_days = args.num_days or default_num_days(args.year, args.month, args.day)
    for name in names:
        if surveys is None:
            jobs = [dict(out_dir=OUTPUT_ROOT / args.out_dir)]
        else:
            jobs = [dict(start=s["start"], end=s["end"], solar_min=s["solar_min"],
                         out_dir=OUTPUT_ROOT / (s["out_dir"] or args.out_dir))
                    for s in surveys if s["site"] == name]
            keys = [(j["out_dir"], j["solar_min"]) for j in jobs]
            if len(set(keys)) < len(keys):
                print(f"{name} has several survey rows with the same output folder and "
                      "solar_angle; give them different out_dir values (e.g. 2027/P1C1) "
                      "to keep them apart.", file=sys.stderr)
                return 2
        process_site(name, sites[name], args.year, args.month, args.day, num_days,
                     args.interval, args.solar_min, args.temperature, jobs,
                     args.buffer_days, args.plot)
    return 0


if __name__ == "__main__":
    sys.exit(main())
