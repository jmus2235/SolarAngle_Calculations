"""Solar position (Meeus-style) ported from compute_solar_ephemeris_v2.m.

The arithmetic follows the MATLAB original so results agree to numerical
precision. Two MATLAB quirks are deliberately preserved for parity:
  * the geocentric-latitude term ``u`` (atan of a value scaled by 180/pi,
    then used as degrees) - worth < 0.002 deg in the parallax correction;
  * no leap-second handling in the Julian date.
Intentional difference: refraction is skipped below alt = -1 deg, where the
MATLAB formula is erratic (singular at -5.11) and can emit spurious positive
elevations of several degrees.
The scalar ``if`` wrap-arounds in MATLAB (which only fire when *all* elements
qualify) are replaced by element-wise ``np.mod``; the results are identical
for post-2000 dates because every wrapped quantity is only used in trig.
"""
from pathlib import Path

import numpy as np

DEFAULT_DELTAT_FILE = Path(__file__).resolve().parent / "data" / "deltaT.txt"

_UNIX_EPOCH_JD = 2440587.5


def datetime64_to_jd(times):
    """Julian date for numpy datetime64 values (UTC, no leap seconds)."""
    t = np.asarray(times, dtype="datetime64[ms]")
    days = (t - np.datetime64("1970-01-01T00:00:00", "ms")) / np.timedelta64(1, "D")
    return days + _UNIX_EPOCH_JD


def calc_julian_date(year, month, day, hour=0.0, minute=0.0, second=0.0):
    """Julian date from calendar components (same formula as calcJulianDate.m)."""
    year = np.array(year, dtype=float)
    month = np.array(month, dtype=float)
    jan_feb = month <= 2
    year = np.where(jan_feb, year - 1.0, year)
    month = np.where(jan_feb, month + 12.0, month)
    return (
        np.floor(365.25 * (year + 4716.0))
        + np.floor(30.6001 * (month + 1.0))
        + 2.0
        - np.floor(year / 100.0)
        + np.floor(np.floor(year / 100.0) / 4.0)
        + day
        - 1524.5
        + (hour + minute / 60.0 + second / 3600.0) / 24.0
    )


def load_delta_t(path=DEFAULT_DELTAT_FILE):
    """Return (julian_date_of_15th, deltaT_seconds) from a year/month/deltaT file."""
    data = np.loadtxt(path)
    jd = calc_julian_date(data[:, 0], data[:, 1], 15)
    return jd, data[:, 2]


def lookup_delta_t(jd, path=DEFAULT_DELTAT_FILE):
    """deltaT nearest the mean of ``jd`` (clamps to the table's last entry)."""
    table_jd, table_dt = load_delta_t(path)
    return table_dt[np.argmin(np.abs(table_jd - np.mean(jd)))]


def _sind(x):
    return np.sin(np.radians(x))


def _cosd(x):
    return np.cos(np.radians(x))


def _tand(x):
    return np.tan(np.radians(x))


def compute_solar_ephemeris(jd, latitude, longitude, elevation, pressure,
                            temperature, delta_t_file=DEFAULT_DELTAT_FILE):
    """Return (azimuth_deg, zenith_deg, earth_sun_distance_AU) for each Julian date.

    longitude is positive east, elevation in meters, pressure in mbar,
    temperature in deg C.
    """
    date = np.asarray(jd, dtype=float)
    delta_t = lookup_delta_t(date, delta_t_file)

    jde = date + delta_t / 86400.0
    T = (jde - 2451545.0) / 36525.0

    L = 280.46646 + 36000.76983 * T + 0.0003032 * T**2
    M = 357.5291092 + 35999.0502909 * T - 0.0001536 * T**2 + T**3 / 24490000.0
    ecc = 0.016708634 - 0.000042037 * T - 0.0000001267 * T**2

    C = ((1.914602 - 0.004817 * T - 0.000014 * T**2) * _sind(M)
         + (0.019993 - 0.000101 * T) * _sind(2 * M)
         + 0.000289 * _sind(3 * M))

    theta = L + C
    v = M + C
    R = 1.000001018 * (1 - ecc**2) / (1 + ecc * _cosd(v))

    # Nutation and obliquity
    omega = 125.04452 - 1934.136261 * T + 0.0020708 * T**2 + T**3 / 450000.0
    L_prime = (218.3164477 + 481267.88123421 * T - 0.0015786 * T**2
               + T**3 / 538841.0 - T**4 / 65194000.0)

    d_psi = (-0.004777777778 * _sind(omega) - 3.66666666667e-4 * _sind(2 * L)
             - 6.3888888889e-5 * _sind(2 * L_prime) + 5.83333333333e-5 * _cosd(2 * omega))
    d_epsilon = (0.002555555556 * _cosd(omega) + 1.58333333333e-4 * _cosd(2 * L)
                 + 2.77777777778e-5 * _cosd(2 * L_prime) - 2.5e-5 * _cosd(2 * omega))

    epsilon_o = (23.439291111111 - 0.013004166667 * T - 1.63888888889e-7 * T**2
                 + 5.03611111111e-7 * T**3)
    epsilon = epsilon_o + d_epsilon

    # Greenwich sidereal time
    ut = 24 * (date - np.floor(date)) + 12
    ut = np.where(ut >= 24, ut - 24, ut)
    T0 = (date - ut / 24 - 2451545) / 36525
    gmst = (100.46061837 + 36000.770053608 * T0 + 0.000387933 * T0**2
            - T0**3 / 38710000 + 1.00273790935 * ut * 15)
    gast = gmst + d_psi * _cosd(epsilon)

    # Apparent solar coordinates
    lam = np.mod(theta - 0.005691611 / R + d_psi, 360)
    alpha = np.degrees(np.arctan(_cosd(epsilon) * _tand(lam)))
    alpha = np.where((lam > 90) & (lam < 270), alpha + 180, alpha)
    delta = np.degrees(np.arcsin(_sind(epsilon) * _sind(lam)))

    H = np.mod(gast + longitude - alpha, 360)

    # Observer geocentric terms (MATLAB's atan/degree mix preserved)
    u = np.arctan(0.99664719 * _tand(latitude) * (180 / np.pi))
    rho_sin_phi = 0.99664719 * _sind(u) + elevation / 6378140 * _sind(latitude)
    rho_cos_phi = _cosd(u) + elevation / 6378140 * _cosd(latitude)

    # Parallax correction
    sin_pi = _sind(0.002442777778) / R
    d_alpha = np.degrees(np.arctan(
        (-rho_cos_phi * sin_pi * _sind(H)) / _cosd(delta)
        - rho_cos_phi * sin_pi * _cosd(H)))
    d_delta = -np.degrees(np.arcsin(sin_pi)) * (
        rho_sin_phi * _cosd(delta) - rho_cos_phi * _cosd(H) * _sind(delta))

    alpha_prime = np.mod(alpha + d_alpha, 360)
    delta_prime = delta + d_delta
    H_prime = np.mod(gast + longitude - alpha_prime, 360)

    # Azimuth
    with np.errstate(divide="ignore", invalid="ignore"):
        x = _sind(H_prime) / (_cosd(H_prime) * _sind(latitude)
                              - _tand(delta_prime) * _cosd(latitude))
    azimuth = np.degrees(np.arctan(x))
    east = (H_prime > 0) & (H_prime < 180)
    west = (H_prime > 180) & (H_prime < 360)
    sol_az = np.select(
        [east & (x > 0), east & (x < 0), west & (x > 0), west & (x < 0)],
        [azimuth + 180, azimuth + 360, azimuth, azimuth + 180],
        default=0.0)

    # Elevation and atmospheric refraction
    alt = np.degrees(np.arcsin(
        _sind(latitude) * _sind(delta_prime)
        + _cosd(latitude) * _cosd(delta_prime) * _cosd(H_prime)))
    # The refraction formula is only meaningful near/above the horizon and is
    # erratic for alt below about -4.5 deg (singular at -5.11), where it can return
    # spurious large values. Refraction cannot lift the sun from below -1 deg to
    # above the horizon, so it is only applied above -1 deg. (MATLAB applies it
    # everywhere; this only changes sub-horizon samples.)
    with np.errstate(divide="ignore", invalid="ignore"):
        refract = ((1.02 / _tand(alt + 10.3 / (alt + 5.11)) + 0.0019279) / 60
                   * pressure / 1010.0 * 283 / (273.0 + temperature))
    alt = alt + np.where(alt > -1.0, refract, 0.0)

    return sol_az, 90 - alt, R
