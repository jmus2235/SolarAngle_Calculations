"""Find the daily windows when solar elevation is at or above a minimum.

Python port of siteSolarAngleCheck.m. Output files match the MATLAB format.

Output goes to the output\ folder next to this script; --out-dir selects a subfolder.

Examples
  python site_solar_angle_check.py DSNY --year 2027 --solar-min 30 35 40 45 --out-dir 2027/P1C1
  python site_solar_angle_check.py BARR TOOL --year 2030
  python site_solar_angle_check.py --custom-site MYSITE 40.0 -105.2 1600 6 --year 2028
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from solar_ephemeris import DEFAULT_DELTAT_FILE, compute_solar_ephemeris, datetime64_to_jd

SITES_FILE = Path(__file__).resolve().parent / "sites.csv"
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


def output_name(year, site, solar_min, tag_min):
    suffix = f"_minEl{solar_min:g}deg" if tag_min else ""
    return f"{year}_{site}{suffix}_Acceptable_Solar_angles.txt"


def process_site(site, params, year, month, day, num_days, interval_min,
                 solar_mins, temperature, out_dir, plot=False):
    times = build_time_grid(year, month, day, params["utc_offset"], num_days, interval_min)
    jd, sol_el = solar_elevation(times, params["lat"], params["lon"], params["elev"], temperature)

    tag_min = len(solar_mins) > 1
    for solar_min in solar_mins:
        starts, ends = find_windows(times, sol_el, solar_min)
        out_file = Path(out_dir) / output_name(year, site, solar_min, tag_min)
        write_results(out_file, site, params["lat"], params["lon"], params["utc_offset"],
                      solar_min, starts, ends)
        note = "" if len(starts) else "  (no days reach this elevation)"
        print(f"{site} solarMin={solar_min:g}: {len(starts)} windows -> {out_file}{note}")
        if len(starts) and (sol_el[0] >= solar_min or sol_el[-1] >= solar_min):
            print("  note: sun is above the minimum at the start/end of the period")

    if plot:
        import matplotlib.pyplot as plt
        fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
        ax1.plot(times, sol_el)
        ax1.set_ylabel("Solar elevation (deg)")
        for m in solar_mins:
            ax1.axhline(m, color="r", lw=0.5)
        ax2.plot(times, sol_el >= solar_mins[0])
        ax2.set_ylabel(f"Above {solar_mins[0]:g} deg")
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

    names = list(sites) if [s.upper() for s in args.sites] == ["ALL"] else list(args.sites)
    names += [c[0] for c in args.custom_site if c[0] not in names]
    if not names:
        print("No sites given.", file=sys.stderr)
        return 2
    unknown = [n for n in names if n not in sites]
    if unknown:
        print(f"Unknown site(s): {', '.join(unknown)} (use --list-sites)", file=sys.stderr)
        return 2

    out_dir = OUTPUT_ROOT / args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    num_days = args.num_days or default_num_days(args.year, args.month, args.day)
    for name in names:
        process_site(name, sites[name], args.year, args.month, args.day, num_days,
                     args.interval, args.solar_min, args.temperature, out_dir, args.plot)
    return 0


if __name__ == "__main__":
    sys.exit(main())
