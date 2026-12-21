"""
GPS TEC from dual-frequency RINEX 2 observation + navigation files.

Usage:
    python tec.py data/                      # every *.17o in data/ (searched recursively)
    python tec.py data/ --ionex data/ionex  # recommended
    python tec.py data/ --ionex data/ionex --dcb P1C11709.DCB  # + small C1 correction
    python tec.py path/to/t4302490.17o       # single file

Processing steps
 1. Geometry-free combinations:  code  P4 = P2 - C1      (absolute, noisy)
                                 phase L4 = L1*lam1 - L2*lam2 (precise, unknown offset)
 2. Split each satellite's data into continuous arcs (data gaps, cycle slips).
 3. Level phase to code per arc (weighted mean of the difference).
 4. Remove satellite DCBs (IONEX or CODE .DCB files) and the receiver DCB
    (estimated per day, then by default fixed per station + firmware version).
 5. Satellite position from broadcast ephemeris -> elevation, azimuth.
 6. Thin-shell mapping function -> vertical TEC (VTEC) and ionospheric pierce point.
 7. Rate of TEC (ROT) and ROTI from the phase.
"""

import argparse
import re
import warnings
from pathlib import Path

import georinex as gr
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=FutureWarning)

C = 299_792_458.0  # speed of light [m/s]
F1, F2 = 1575.42e6, 1227.60e6  # GPS L1, L2 [Hz]
LAM1, LAM2 = C / F1, C / F2
K_TEC = F1**2 * F2**2 / (40.3 * (F1**2 - F2**2)) / 1e16  # TECU per metre of P2-P1 (9.52)
TECU_PER_NS = C * 1e-9 * K_TEC  # TECU per ns of DCB (2.85)
LAM_WL = C / (F1 - F2)  # wide-lane wavelength (0.86 m)

MU = 3.986005e14  # WGS-84 gravitational constant
OMEGA_E = 7.2921151467e-5  # earth rotation rate [rad/s]
RE = 6371e3  # mean earth radius for the thin-shell model [m]
GPS_EPOCH = np.datetime64("1980-01-06T00:00:00")
SHELL_H = 450e3 # ionospheric simple thinshell height [m]
CUTOFF_DEG = 15.0 # cutoff for elevation angle for satellites


def ecef_to_geodetic(x, y, z):
    """XYZ in Earth centered earth fixed to Geodetic lat lon h using WGS-84"""
    a, f = 6378137.0, 1 / 298.257223563
    e2 = f * (2 - f)
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(5):
        n = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - n
        lat = np.arctan2(z, p * (1 - e2 * n / (n + h)))
    return lat, lon, h


def elev_azim(rx_xyz, sat_xyz):
    """Elevation and azimuth [rad] of satellites (N x 3, ECEF) seen from the receiver."""
    lat, lon, _ = ecef_to_geodetic(*rx_xyz)
    d = sat_xyz - np.asarray(rx_xyz)
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    e = -so * d[:, 0] + co * d[:, 1]
    n = -sl * co * d[:, 0] - sl * so * d[:, 1] + cl * d[:, 2]
    u = cl * co * d[:, 0] + cl * so * d[:, 1] + sl * d[:, 2]
    return np.arctan2(u, np.hypot(e, n)), np.mod(np.arctan2(e, n), 2 * np.pi)


def pierce_point(lat, lon, el, az, h_shell):
    """Ionospheric pierce point lat/lon [deg] and mapping function (thin shell)."""
    sin_z = RE / (RE + h_shell) * np.cos(el)  # zenith angle at the shell
    mapping = 1 / np.sqrt(1 - sin_z**2)
    psi = np.pi / 2 - el - np.arcsin(sin_z)  # earth-central angle
    ipp_lat = np.arcsin(np.sin(lat) * np.cos(psi) + np.cos(lat) * np.sin(psi) * np.cos(az))
    ipp_lon = lon + np.arcsin(np.sin(psi) * np.sin(az) / np.cos(ipp_lat))
    return np.degrees(ipp_lat), np.degrees(ipp_lon), mapping


def gps_seconds_of_week(times):
    s = (times - GPS_EPOCH) / np.timedelta64(1, "s")
    return np.mod(s, 604800.0)


def sat_positions(nav, sv, times, pseudorange=None):
    # ECEF position [m] and clock bias [s] of one satellite from broadcast ephemeris (IS-GPS-200 algorithm)
    tau = np.zeros(len(times)) if pseudorange is None else pseudorange / C
    times = times - (tau * 1e9).astype("timedelta64[ns]")
    eph = nav.sel(sv=sv).dropna(dim="time", how="all", subset=["sqrtA"])
    eph = eph.where(eph["health"] == 0, drop=True)
    if eph.sizes["time"] == 0:
        return np.full((len(times), 3), np.nan), np.full(len(times), np.nan)

    # nearest ephemeris (by time of clock) for every epoch, max 2 h away
    toc = eph["time"].values
    idx = np.abs(times[:, None] - toc[None, :]).argmin(axis=1)
    too_far = np.abs(times - toc[idx]) > np.timedelta64(2, "h")
    g = {k: eph[k].values[idx] for k in [
        "sqrtA", "Eccentricity", "Io", "Omega0", "omega", "M0", "DeltaN", "IDOT",
        "OmegaDot", "Cuc", "Cus", "Crc", "Crs", "Cic", "Cis", "Toe",
        "SVclockBias", "SVclockDrift", "SVclockDriftRate"]}

    t = gps_seconds_of_week(times)
    tk = t - g["Toe"]
    tk = np.where(tk > 302400, tk - 604800, np.where(tk < -302400, tk + 604800, tk))

    a = g["sqrtA"] ** 2
    n = np.sqrt(MU / a**3) + g["DeltaN"]
    m = g["M0"] + n * tk
    e = g["Eccentricity"]
    ek = m.copy()
    for _ in range(10):  # Kepler's equation
        ek = m + e * np.sin(ek)
    nu = np.arctan2(np.sqrt(1 - e**2) * np.sin(ek), np.cos(ek) - e)
    phi = nu + g["omega"]
    du = g["Cus"] * np.sin(2 * phi) + g["Cuc"] * np.cos(2 * phi)
    dr = g["Crs"] * np.sin(2 * phi) + g["Crc"] * np.cos(2 * phi)
    di = g["Cis"] * np.sin(2 * phi) + g["Cic"] * np.cos(2 * phi)
    u = phi + du
    r = a * (1 - e * np.cos(ek)) + dr
    i = g["Io"] + di + g["IDOT"] * tk
    xp, yp = r * np.cos(u), r * np.sin(u)
    om = g["Omega0"] + (g["OmegaDot"] - OMEGA_E) * tk - OMEGA_E * g["Toe"]
    xyz = np.column_stack([
        xp * np.cos(om) - yp * np.cos(i) * np.sin(om),
        xp * np.sin(om) + yp * np.cos(i) * np.cos(om),
        yp * np.sin(i),
    ])
    rot = OMEGA_E * tau  # earth rotation during signal travel
    x, y = xyz[:, 0].copy(), xyz[:, 1].copy()
    xyz[:, 0] = np.cos(rot) * x + np.sin(rot) * y
    xyz[:, 1] = -np.sin(rot) * x + np.cos(rot) * y

    # satellite clock (used only for the sanity check)
    toc_sow = gps_seconds_of_week(toc[idx])
    dt = t - toc_sow
    dt = np.where(dt > 302400, dt - 604800, np.where(dt < -302400, dt + 604800, dt))
    rel = -4.442807633e-10 * e * g["sqrtA"] * np.sin(ek)
    clk = g["SVclockBias"] + g["SVclockDrift"] * dt + g["SVclockDriftRate"] * dt**2 + rel

    xyz[too_far] = np.nan
    clk[too_far] = np.nan
    return xyz, clk


def read_code_dcb(paths):
    # Satellite DCBs [ns] from CODE .DCB files. Returns (p1p2, p1c1) dicts.
    p1p2, p1c1 = {}, {}
    for p in paths or []:
        text = Path(p).read_text(errors="ignore")
        target = p1c1 if "P1-C1" in text[:2000] else p1p2
        for line in text.splitlines():
            mm = re.match(r"^(G\d\d)\s+(-?\d+\.\d+)", line)
            if mm:
                target[mm.group(1)] = float(mm.group(2))
    return p1p2, p1c1


def combine_dcb(p1p2, p1c1):
    return {sv: p1p2.get(sv, 0.0) - p1c1.get(sv, 0.0) for sv in set(p1p2) | set(p1c1)}


def read_ionex(path):
    # Returns GPS satellite DCBs (C1W-C2W = P1-P2, ns) and the TEC maps: dict(times, lats, lons, tec[time, lat, lon] in TECU)
    lines = Path(path).read_text(errors="ignore").splitlines()
    dcb, exponent, maps, times = {}, -1, [], []
    i = 0
    while i < len(lines):
        line, label = lines[i], lines[i][60:].strip()
        if label == "PRN / BIAS / RMS" and line[3] == "G":
            dcb[line[3:6]] = float(line[6:16])
        elif label == "LAT1 / LAT2 / DLAT":
            lat1, lat2, dlat = map(float, line[:60].split())
        elif label == "LON1 / LON2 / DLON":
            lon1, lon2, dlon = map(float, line[:60].split())
        elif label == "EXPONENT":
            exponent = int(line[:60])
        elif label == "START OF TEC MAP":
            ep = list(map(int, lines[i + 1][:36].split()))
            times.append(np.datetime64(f"{ep[0]:04d}-{ep[1]:02d}-{ep[2]:02d}T{ep[3]:02d}:{ep[4]:02d}:{ep[5]:02d}"))
            rows, i = [], i + 2
            while lines[i][60:].strip() != "END OF TEC MAP":
                if lines[i][60:].strip().startswith("LAT/LON1/LON2/DLON/H"):
                    vals = []
                    i += 1
                    while not re.search(r"[A-Z]", lines[i][60:]):  # number lines have no label
                        vals += lines[i].split()
                        i += 1
                    rows.append(vals)
                else:
                    i += 1
            maps.append(np.array(rows, dtype=float))
        elif label == "START OF RMS MAP":
            break  # only TEC maps are needed
        i += 1
    tec = np.array(maps)
    tec[tec == 9999] = np.nan
    gim = dict(times=np.array(times), lats=np.arange(lat1, lat2 + dlat / 2, dlat),
               lons=np.arange(lon1, lon2 + dlon / 2, dlon), tec=tec * 10.0**exponent)
    return dcb, gim


def gim_vtec(gim, times, lat, lon):
    """GIM VTEC at given times and positions: bilinear in space, linear in time."""
    def frac_index(grid, x):
        f = (x - grid[0]) / (grid[1] - grid[0])
        f = np.clip(f, 0, len(grid) - 1.000001)
        return f.astype(int), f - f.astype(int)

    t_sec = (times - gim["times"][0]) / np.timedelta64(1, "s")
    t_grid = (gim["times"] - gim["times"][0]) / np.timedelta64(1, "s")
    it, ft = frac_index(t_grid, t_sec)
    ia, fa = frac_index(gim["lats"], lat)
    io, fo = frac_index(gim["lons"], lon)
    tec = gim["tec"]

    def at(k):
        return ((1 - fa) * (1 - fo) * tec[k, ia, io] + fa * (1 - fo) * tec[k, ia + 1, io]
                + (1 - fa) * fo * tec[k, ia, io + 1] + fa * fo * tec[k, ia + 1, io + 1])

    return (1 - ft) * at(it) + ft * at(it + 1)


def estimate_receiver_dcb(stec, mapping, time_idx):
    """Minimum-standard-deviation method: the receiver bias (in TECU) that makes
    the VTEC of all satellites seen at the same epoch agree best."""
    df = pd.DataFrame({"s": stec, "m": mapping, "t": time_idx}).dropna()

    def cost(b):
        v = (df["s"] - b) / df["m"]
        return v.groupby(df["t"]).std().mean()

    grid = np.arange(-150, 150, 1.0)  # coarse, then fine
    best = grid[np.argmin([cost(b) for b in grid])]
    fine = np.arange(best - 1, best + 1, 0.05)
    return fine[np.argmin([cost(b) for b in fine])]


def find_arcs(t_sec, l4_tecu, mw_cycles, interval):
    """Arc id per sample. New arc at data gaps or a cycle slip
    (Melbourne-Wubbena jump or jump in the phase TEC rate)."""
    arc = np.zeros(len(t_sec), dtype=int)
    current, mw_mean, mw_n = 0, mw_cycles[0], 1
    for k in range(1, len(t_sec)):
        new = t_sec[k] - t_sec[k - 1] > 1.5 * interval
        new |= abs(mw_cycles[k] - mw_mean) > 4.0
        if k >= 2 and arc[k - 1] == arc[k - 2] == current:
            d2 = (l4_tecu[k] - l4_tecu[k - 1]) - (l4_tecu[k - 1] - l4_tecu[k - 2])
            new |= abs(d2) > 3.0
        if new:
            current += 1
            mw_mean, mw_n = mw_cycles[k], 1
        else:
            mw_n += 1
            mw_mean += (mw_cycles[k] - mw_mean) / mw_n
        arc[k] = current
    return arc


def process(obs_path, nav_path, sat_dcb, h_shell=450e3, cutoff=15.0, min_arc=20, gim=None):
    obs = gr.load(obs_path, use="G", meas=["C1", "P2", "L1", "L2"])
    nav = gr.load(nav_path, use="G")
    station = Path(obs_path).name[:4].upper()
    rx = np.array(obs.position)
    lat, lon, _ = ecef_to_geodetic(*rx)
    interval = float(obs.attrs.get("interval", 30.0))
    times = obs["time"].values

    rows, check = [], []
    for sv in obs["sv"].values:
        d = obs.sel(sv=sv)
        ok = np.isfinite(d["C1"]) & np.isfinite(d["P2"]) & np.isfinite(d["L1"]) & np.isfinite(d["L2"])
        ok = ok.values
        if ok.sum() < min_arc:
            continue
        t = times[ok]
        c1, p2 = d["C1"].values[ok], d["P2"].values[ok]
        phi1, phi2 = d["L1"].values[ok] * LAM1, d["L2"].values[ok] * LAM2

        p4 = (p2 - c1) * K_TEC  # code STEC  [TECU]
        l4 = (phi1 - phi2) * K_TEC  # phase STEC [TECU] + unknown constant
        mw = ((F1 * phi1 - F2 * phi2) / (F1 - F2) - (F1 * c1 + F2 * p2) / (F1 + F2)) / LAM_WL

        xyz, clk = sat_positions(nav, sv, t, pseudorange=c1)
        el, az = elev_azim(rx, xyz)
        el_deg = np.degrees(el)

        # sanity check data: C1 - range + c*dt_sat (should share one receiver clock per epoch)
        rng = np.linalg.norm(xyz - rx, axis=1)
        check.append(pd.DataFrame({"t": t, "res": c1 - rng + C * clk, "el": el_deg}))

        t_sec = (t - t[0]) / np.timedelta64(1, "s")
        arcs = find_arcs(t_sec, l4, mw, interval)
        for a in np.unique(arcs):
            s = (arcs == a) & (el_deg >= cutoff)
            if s.sum() < min_arc:
                continue
            w = np.sin(el[s]) ** 2
            offset = np.sum(w * (p4[s] - l4[s])) / np.sum(w)
            stec = l4[s] + offset + sat_dcb.get(sv, 0.0) * TECU_PER_NS
            ts = t_sec[s]
            rot = np.full(s.sum(), np.nan)
            step = np.diff(ts)
            rot[1:] = np.where(step <= 1.5 * interval, np.diff(l4[s]) / step * 60, np.nan)
            ipp_lat, ipp_lon, mapf = pierce_point(lat, lon, el[s], az[s], h_shell)
            rows.append(pd.DataFrame({
                "time": t[s], "station": station, "prn": sv, "arc": f"{sv}_{a}",
                "elev": el_deg[s], "azim": np.degrees(az[s]),
                "ipp_lat": ipp_lat, "ipp_lon": ipp_lon, "mapping": mapf,
                "stec_raw": stec, "rot": rot,
            }))

    df = pd.concat(rows, ignore_index=True)

    # ROTI: std of ROT over 5 minutes, per arc
    win = max(int(round(300 / interval)), 2)
    df["roti"] = df.groupby("arc")["rot"].transform(lambda r: r.rolling(win, min_periods=win).std())
    df = df.sort_values(["time", "prn"]).reset_index(drop=True)
    if gim is not None:  # CODE global map value at the same pierce point and time
        df["gim_vtec"] = gim_vtec(gim, df["time"].values, df["ipp_lat"].values, df["ipp_lon"].values)

    # sanity check of orbits: spread of residuals across satellites at each epoch
    ch = pd.concat(check)
    ch = ch[ch["el"] > 15]
    spread = ch.groupby("t")["res"].agg(lambda r: r.max() - r.min()).median()
    neg_el = (pd.concat(check)["el"] < -1).mean() * 100

    # this day's receiver DCB estimate (used directly with --rx-dcb daily)
    rx_dcb = estimate_receiver_dcb(df["stec_raw"], df["mapping"], df["time"])
    info = dict(station=station, receiver=receiver_version(obs_path), rx_dcb_daily=round(float(rx_dcb), 2),
                orbit_check_spread_m=round(float(spread), 1), pct_below_horizon=round(float(neg_el), 2))
    return df, info


def apply_receiver_dcb(df, info, rx_dcb):
    # Remove the receiver DCB [TECU] -> absolute slant and vertical TEC
    df["stec"] = df["stec_raw"] - rx_dcb
    df["vtec"] = df["stec"] / df["mapping"]
    df = df.drop(columns=["stec_raw"])
    info["rx_dcb_used"] = round(float(rx_dcb), 2)
    if "gim_vtec" in df:
        d = (df["vtec"] - df["gim_vtec"])[df["elev"] > 30]
        info.update(vs_gim_mean_tecu=round(float(d.mean()), 2), vs_gim_std_tecu=round(float(d.std()), 2))
    return df, info


def receiver_version(obs_path):
    # Receiver type + firmware from the RINEX header. A firmware change can change the receiver DCB.
    with open(obs_path, errors="ignore") as f:
        for line in f:
            if "REC # / TYPE / VERS" in line:
                return " ".join(line[20:60].split())
            if "END OF HEADER" in line:
                return "unknown"
    return "unknown"


def quicklook(df, out_png, title):
    fig, ax = plt.subplots(figsize=(11, 4.5))
    for prn, g in df.groupby("prn"):
        ax.plot(g["time"], g["vtec"], ".", ms=2, label=prn)
    if "gim_vtec" in df:
        hi = df[df["elev"] > 30].groupby("time")["gim_vtec"].mean()
        ax.plot(hi.index, hi.values, "k-", lw=1.5, label="CODE GIM")
    ax.set_ylabel("VTEC [TECU]")
    ax.set_xlabel("Time (UTC)")
    ax.set_title(title)
    ax.grid(alpha=0.3)
    ax.legend(ncol=8, fontsize=7, markerscale=4, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_png, dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="obs files or folders containing them")
    ap.add_argument("--ionex", help="folder with CODE IONEX files (codgDDD0.YYi): "
                    "satellite DCBs + global maps for comparison")
    ap.add_argument("--dcb", nargs="*", default=[], help="CODE P1P2 / P1C1 .DCB files (optional)")
    ap.add_argument("--out", default="results")
    ap.add_argument("--shell-km", type=float, default=450.0,
                    help="thin shell height (450 km matches the CODE maps)")
    ap.add_argument("--cutoff", type=float, default=15.0, help="elevation cutoff [deg]")
    ap.add_argument("--rx-dcb", choices=["fixed", "daily"], default="fixed",
                    help="fixed (default): one receiver DCB per station and firmware version, the "
                         "median of the daily estimates, so storm days cannot distort it. "
                         "daily: a separate estimate for every day")
    args = ap.parse_args()

    obs_files = []
    for p in map(Path, args.inputs):
        obs_files += sorted(p.rglob("*.[0-9][0-9]o")) if p.is_dir() else [p]

    file_p1p2, file_p1c1 = read_code_dcb(args.dcb)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    results = []
    for obs_path in obs_files:
        nav_path = obs_path.with_name(obs_path.name[:-1] + "n")
        if not nav_path.exists():
            print(f"skip {obs_path.name}: no nav file {nav_path.name}")
            continue

        # satellite DCBs: same-day IONEX file first, else .DCB files
        doy, yy = obs_path.name[4:7], obs_path.suffix[1:3]
        ionex_path = Path(args.ionex) / f"codg{doy}0.{yy}i" if args.ionex else None
        gim, p1p2 = None, file_p1p2
        if ionex_path and ionex_path.exists():
            p1p2, gim = read_ionex(ionex_path)
        elif args.ionex:
            print(f"note: {ionex_path.name} not found, no GIM comparison for {obs_path.name}")
        sat_dcb = combine_dcb(p1p2, file_p1c1)
        if not p1p2:
            print(f"WARNING {obs_path.name}: no satellite DCBs. Absolute TEC can be off by\n"
                  "         several TECU per satellite (variations are still fine).")

        df, info = process(obs_path, nav_path, sat_dcb, args.shell_km * 1e3, args.cutoff, gim=gim)
        results.append((obs_path, df, info))

    # receiver DCB: median of the daily estimates per station + firmware version
    daily = pd.DataFrame([info for _, _, info in results])
    fixed = daily.groupby(["station", "receiver"])["rx_dcb_daily"].median()
    if args.rx_dcb == "fixed":
        print("Receiver DCB per station and firmware [TECU] (median of daily estimates):")
        for (sta, rec), val in fixed.items():
            n = ((daily["station"] == sta) & (daily["receiver"] == rec)).sum()
            print(f"  {sta}  {rec:<28} {val:7.2f}   from {n} day(s)")

    for obs_path, df, info in results:
        rx_dcb = fixed[(info["station"], info["receiver"])] if args.rx_dcb == "fixed" else info["rx_dcb_daily"]
        df, info = apply_receiver_dcb(df, info, rx_dcb)
        stem = f"tec_{info['station']}_{obs_path.name[4:7]}"
        df.to_csv(out / f"{stem}.csv", index=False, float_format="%.4f")
        quicklook(df, out / f"{stem}.png", f"{info['station']}  {obs_path.name}")
        print(obs_path.name, {k: v for k, v in info.items() if k != "receiver"})


if __name__ == "__main__":
    main()
