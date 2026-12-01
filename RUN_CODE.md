# Solar Angle Window Calculator – How to Run

## Purpose

`site_solar_angle_check.py` finds, for each site and day, the time window(s) when the
sun's elevation is **at or above a minimum angle** (e.g. 40°). It is a Python port of the
MATLAB script `siteSolarAngleCheck.m` (reference copy: `matlab_reference.m`) and writes
output files in the same format as the MATLAB version.

- Solar position comes from `solar_ephemeris.py` (port of `compute_solar_ephemeris_v2.m`).
- Elevation is refracted and clamped to >= 0. Pressure is estimated from site elevation.
- Samples are taken every 10 minutes by default (`--interval`), starting at local midnight.
- All output times are **UTC**.
- Each output file lists `Minimum Starting Time` / `Minimum Ending Time` pairs. The end
  time is the last sample at or above the minimum.

## Files

| File | Role |
|------|------|
| `site_solar_angle_check.py` | Main script (run this) |
| `solar_ephemeris.py` | Sun position / deltaT / Julian date routines |
| `validate_against_matlab.py` | Optional: compares Python results to MATLAB (needs MATLAB) |
| `matlab_reference.m` | MATLAB reference used by the validation script |
| `data\sites.csv` | Site table (**must be updated for new sites**) |
| `data\surveys_2027.csv` | Survey schedule (**update each survey season**) |
| `data\deltaT.txt` | Earth-rotation correction table (year, month, deltaT seconds) |
| `output\` | Results (git-ignored) |

## Requirements

Python 3 with `numpy`, `pandas`, `python-dateutil` (and `matplotlib` only for `--plot`).

Run all commands from this folder:

```powershell
cd "C:\Users\jmusinsky\Documents\Python Scripts\SolarAngle_Calculations"
```

## Data files to keep up to date

### 1. `data\sites.csv`
Header: `site,lat,lon,elev,utc_offset`

- `lat`/`lon` in decimal degrees (west longitudes negative).
- `elev` in meters above sea level.
- `utc_offset` is the **positive number of hours local time is behind UTC**
  (e.g. 4 for Florida EDT, 7 for Pacific, 8 for Alaska). It is added to local midnight
  to get UTC.
- Every site named in a survey CSV or on the command line must exist here, or the script
  stops with `Unknown site(s)`. Check with `--list-sites`. A site can also be given
  ad hoc with `--custom-site`.

### 2. `data\surveys_2027.csv` (or a new file for another year)
Header: `domain,site,start_date,end_date,solar_angle,out_dir`

```
domain,site,start_date,end_date,solar_angle,out_dir
3,DSNY,21-Apr,12-May,40,2027\P1C1
```

- Required columns: `site`, `start_date`, `end_date`. Optional: `solar_angle`, `out_dir`.
  `domain` is ignored by the script (informational).
- Dates may be `21-Apr`, `Apr 21`, `4/21/2027` or `2027-04-21`. A missing year uses `--year`.
- `solar_angle`: minimum elevation for that row. If blank, the `--solar-min` value(s) from
  the command line are used (default 40).
- `out_dir`: subfolder of `output\` for that row's file. If blank, `--out-dir` is used.
- One output file is written per row, covering start date − buffer through end date +
  buffer (default 3 days, `--buffer-days`), in local calendar days.
- **Two rows for the same site with the same `out_dir` and `solar_angle` are rejected.**
  Give them different `out_dir` values so one doesn't overwrite the other.
- A bare filename passed to `--survey-csv` is looked up in `data\` automatically.

### 3. `data\deltaT.txt`
Columns: `year  month  deltaT_seconds`. The table currently ends in **2016-02**, so later
years use the last entry (a small constant error; it has negligible effect on window
times at this scale). To refine, append newer values from IERS/USNO and keep the same
three-column format.

### 4. `OUTPUT_ROOT` in `site_solar_angle_check.py`
Hard-coded to `...\SolarAngle_Calculations\output`. Change it if the project folder moves.

## Common ways to run

Survey-driven run (the usual workflow – one file per survey row):

```powershell
python site_solar_angle_check.py --survey-csv surveys_2027.csv --year 2027
```

Restrict to certain sites from the survey file, or use several elevations:

```powershell
python site_solar_angle_check.py DSNY OSBS --survey-csv surveys_2027.csv --year 2027
python site_solar_angle_check.py --survey-csv surveys_2027.csv --year 2027 --solar-min 30 35 40 45
```
(`--solar-min` only applies to rows with a blank `solar_angle`.)

Full-year windows for sites, without a survey file:

```powershell
python site_solar_angle_check.py DSNY --year 2027 --solar-min 30 35 40 45 --out-dir 2027/P1C1
python site_solar_angle_check.py BARR TOOL --year 2030
python site_solar_angle_check.py ALL --year 2028
```

Custom site not in `sites.csv` (NAME LAT LON ELEV_M UTC_OFFSET_H):

```powershell
python site_solar_angle_check.py --custom-site MYSITE 40.0 -105.2 1600 6 --year 2028
```

Other options: `--month/--day` (start date, default Jan 1), `--num-days` (default one year),
`--interval` (minutes, default 10), `--temperature` (°C, default 30), `--plot`,
`--list-sites`. Note `--year` is always required, even with `--list-sites`.

## Output

`output\<out_dir>\<year>_<site>_minEl<angle>deg_Acceptable_Solar_angles.txt`, e.g.
`output\2027\P1C1\2027_DSNY_minEl40deg_Acceptable_Solar_angles.txt`.

Files contain a header (site, lat/lon, UTC note, local offset, minimum angle) followed by
tab-separated start/end times in UTC. The console prints the window count per file and
warns when no days reach the elevation (high latitude/winter) or when the sun is already
above the minimum at the start/end of the period.

## Checklist for a new survey season

1. Add any new sites to `data\sites.csv` (lat, lon, elev, utc_offset).
2. Add/update rows in the survey CSV (unique `out_dir` per site/angle).
3. Run with `--survey-csv ... --year <year>` and check the console for `Unknown site(s)`
   or `(no days reach this elevation)` messages.
4. Spot-check an output file (local day windows should look sensible for the site's UTC offset).

## Validation (optional)

`python validate_against_matlab.py --quick` runs the MATLAB reference (needs MATLAB R2025a
at the path set in the script) and compares results. Use `--skip-matlab` to reuse previous
MATLAB output. Results go to `validation_output\` (git-ignored).
