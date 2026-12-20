""" Turn one archived station-night into calibration cells.

A cell is (meteor class, time bin, sky block) for one camera:
    n    Geminid/sporadic/... meteors whose peak falls in the block during the bin
    A    collecting area of the block at the class height, times clear hours in the bin
         (times sin(radiant elevation)^gamma for showers, as Utils/Flux.py)
    LM   the block's meteor limiting magnitude without the angular-velocity loss for sporadics
         (applied at fit time from the pod's pooled sporadic speeds), with it for showers

The per-block terms follow Utils/Flux.py: stellar LM from the night's sensitivity map moved by
0.832 (mag_lev_bin - mag_lev_ref); range term -5 log10(r/100 km); showers drop blocks within
rad_dist_min of the radiant or slower than ang_vel_min. Meteors count only if their peak lies inside a
listed block (above the 20 deg cut), so numerator and area cover the same sky.

Noise term (RMS.MeteorNoise): every bin also gets noise_raw = median over the map blocks of
-2.5 log10(T_lin/G_ref_lin), the meteor threshold of a few of the bin's FFs against the map's star gate
reference. c0 and the +-MAX_TERM clip are applied at fit time (dm = clip(noise_raw + c0)), so a new c0 needs
no re-ingest. NaN where the bin has no readable FF (archives keep only a few FFs, CapturedFiles is purged
after some days) or the map has no star gate reference; the fit fills those from the camera's other bins.
"""
import datetime as dt
import glob
import json
import os
import sys

import numpy as np

FPS_DEFAULT = 25.0


def _rms(settings):
    if settings.rms_dir not in sys.path:
        sys.path.insert(0, settings.rms_dir)


def nightDirs(settings, station):
    """ Archived night folders of a station, oldest first: [(night YYYYMMDD, path)]. """
    out = []
    for d in sorted(glob.glob(os.path.join(station.data_dir, "ArchivedFiles", station.id + "_*"))):
        if not os.path.isdir(d):
            continue
        night = os.path.basename(d).split("_")[1]
        if night >= settings.min_night:
            out.append((night, d))
    return out


def ready(night_dir):
    """ True if the night's processing products needed here are all archived. """
    need = ["flux_time_intervals.json", "platepars_flux_recalibrated.json", "flux_sensor_characterization.json",
            "platepar_cmn2010.cal"]
    return all(os.path.exists(os.path.join(night_dir, n)) for n in need) \
        and bool(glob.glob(os.path.join(night_dir, "flux_col_areas_*.json"))) and bool(_ftp(night_dir))


def _ftp(night_dir):
    f = [x for x in glob.glob(os.path.join(night_dir, "FTPdetectinfo_*.txt"))
         if not x.endswith("_unfiltered.txt") and "_backup_" not in x]
    return f[0] if len(f) == 1 else None


def _enu(az, el):
    az, el = np.radians(az), np.radians(el)
    return np.stack([np.cos(el)*np.sin(az), np.cos(el)*np.cos(az), np.sin(el)], axis=-1)


def _sensitivityMap(settings, station, night_dir):
    from RMS.SensitivityMap import SensitivityMap
    night_copy = os.path.join(night_dir, os.path.basename(night_dir) + "_sensitivity_map.json")
    path = night_copy if os.path.exists(night_copy) else os.path.join(station.data_dir, station.id + "_sensitivity_map.json")
    with open(path) as f:
        d = json.load(f)
    return SensitivityMap(d), d, path


def _ffTime(name):
    p = name.split("_")
    return dt.datetime.strptime(p[2] + p[3] + p[4], "%Y%m%d%H%M%S%f")


def gateForm():
    """ 'nominal': the noise term's star gate taken at RMS.MeteorNoise's nominal gate factor (RMS 73b6226b+);
        'station': at the station's star_gate_factor (older RMS). Pods must agree for a joint fit. """
    try:
        from RMS.MeteorNoise import gateReference  # noqa: F401
        return "nominal"
    except ImportError:
        return "station"


def noiseByBin(config, night_dir, smap, bins):
    """ {bin index: noise_raw (mag) or NaN}, and the number of FFs read. Samples the bin's FFs like
        RMS.MeteorNoise.BinNoiseTerm.binTerm, without c0 and the clip. """
    from RMS.MeteorNoise import ffDirs, ffThresholds, FFS_PER_BIN
    from RMS.Formats import FFfile

    out = {bi["i"]: np.nan for bi in bins}
    try:
        from RMS.MeteorNoise import gateReference
        g_ref = gateReference(smap, config)
    except ImportError:     # RMS before the nominal gate factor: the gate at the station's factor
        g_ref = getattr(smap, "star_gate_lin_ref", None)
    if g_ref is None or smap.x_res is None or smap.y_res is None:
        return out, 0
    g_ref = np.asarray(g_ref, dtype=np.float64).ravel()
    x, y = smap.blockCentres(smap.x_res, smap.y_res)

    ffs = {}
    for d in ffDirs(night_dir, config):
        for f in glob.glob(os.path.join(d, "FF_*.fits")):
            ffs.setdefault(os.path.basename(f), d)
    if not ffs:
        return out, 0
    try:
        from RMS.DetectionTools import loadImageCalibration
        mask, dark, flat = loadImageCalibration(night_dir, config)
    except Exception:
        mask, dark, flat = None, None, None

    times = {}
    for n in ffs:
        try:
            times[n] = _ffTime(n)
        except ValueError:
            pass
    n_read = 0
    for bi in bins:
        names = sorted(n for n, t in times.items() if bi["t0"] <= t < bi["t1"])
        if not names:
            continue
        idx = np.unique(np.linspace(0, len(names) - 1, min(FFS_PER_BIN, len(names))).astype(int))
        tl = []
        for i in idx:
            try:
                thr = ffThresholds(FFfile.read(ffs[names[i]], names[i]), config, x, y, mask=mask, dark=dark,
                                   flat_struct=flat)
            except Exception:
                thr = None
            n_read += 1
            if thr is not None:
                tl.append(thr["t_lin"])
        if not tl:
            continue
        t = np.median(np.array(tl), axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = -2.5*np.log10(t/g_ref)
        raw = raw[np.isfinite(raw) & (t > 0) & (g_ref > 0)]
        if len(raw):
            out[bi["i"]] = float(np.median(raw))
    return out, n_read


def ingestNight(settings, station, night, night_dir):
    """ Cells and sporadic speed samples for one station-night, as a dict of arrays + metadata. """
    _rms(settings)
    import RMS.ConfigReader as cr
    from RMS.Astrometry.Conversions import datetime2JD, raDec2AltAz
    from RMS.Formats.FTPdetectinfo import readFTPdetectinfo
    from RMS.Formats.Platepar import Platepar
    from RMS.Routines.SolarLongitude import jd2SolLonSteyaert
    from Utils.ShowerAssociation import showerAssociation, heightModel

    config_file = os.path.join(station.config_dir, ".config")
    config = cr.loadConfigFromDirectory([config_file], [night_dir])

    pp = Platepar(); pp.read(os.path.join(night_dir, "platepar_cmn2010.cal"))
    smap, smap_d, smap_path = _sensitivityMap(settings, station, night_dir)
    zp_ref = smap_d["mag_lev_ref"]
    with open(os.path.join(night_dir, "flux_sensor_characterization.json")) as f:
        fwj = json.load(f)
    fwhm = float(np.median([v[0] for k, v in fwj.items() if k.startswith("FF")]))
    with open(os.path.join(night_dir, "platepars_flux_recalibrated.json")) as f:
        ppf = json.load(f)
    zps = sorted((dt.datetime.strptime("_".join(k.split("_")[2:5]), "%Y%m%d_%H%M%S_%f"), v["mag_lev"])
                 for k, v in ppf.items() if v.get("auto_recalibrated"))
    with open(os.path.join(night_dir, "flux_time_intervals.json")) as f:
        ti = [(dt.datetime.fromisoformat(a), dt.datetime.fromisoformat(b)) for a, b in json.load(f)["time_intervals"]]
    with open(sorted(glob.glob(os.path.join(night_dir, "flux_col_areas_*.json")))[-1]) as f:
        col_areas = json.load(f)
    heights = np.array([float(k) for k in col_areas if k != "-1"])

    ftp_path = _ftp(night_dir)
    meteors = readFTPdetectinfo(*os.path.split(ftp_path))
    assoc, _ = showerAssociation(config, [ftp_path])

    def blocks(ht_km):
        key = "{:.1f}".format(heights[np.argmin(np.abs(heights - 1000*ht_km))])
        ca = col_areas[key]; keys = list(ca)
        xy = np.array([[float(v) for v in k.split(",")] for k in keys])
        b = dict(xy=xy, area=np.array([ca[k][0] for k in keys])/1e6, az=np.array([ca[k][1] for k in keys]),
                 el=np.array([ca[k][2] for k in keys]), rng=np.array([ca[k][4] for k in keys])/1e3)
        ux, uy = np.unique(xy[:, 0]), np.unique(xy[:, 1])
        b["dx"] = np.min(np.diff(ux)) if len(ux) > 1 else 1e9
        b["dy"] = np.min(np.diff(uy)) if len(uy) > 1 else 1e9
        b["lm_map"] = smap.lmAt(xy[:, 0], xy[:, 1])
        b["dir"] = _enu(b["az"], b["el"])
        return b

    def blockOf(b, x, y, el):
        j = int(np.argmin(np.hypot(b["xy"][:, 0] - x, b["xy"][:, 1] - y)))
        if abs(b["xy"][j, 0] - x) > b["dx"]/2 + 0.5 or abs(b["xy"][j, 1] - y) > b["dy"]/2 + 0.5 or el < 20:
            return None
        return j

    # Time bins over the night (UTC), with the clear hours of each
    t_first = min(a for a, _ in ti) if ti else None
    if t_first is None:
        return None
    day0 = dt.datetime(t_first.year, t_first.month, t_first.day)
    nb = int(np.ceil(36*60/settings.bin_minutes))
    edges = [day0 + dt.timedelta(minutes=settings.bin_minutes*i) for i in range(nb + 1)]
    bins = []
    for i in range(nb):
        t0, t1 = edges[i], edges[i + 1]
        clear = sum(max(0.0, (min(t1, y) - max(t0, x)).total_seconds()) for x, y in ti)/3600.0
        if clear > 0:
            zb = [z for tt, z in zps if t0 <= tt < t1]
            zp = float(np.median(zb)) if zb else (float(np.median([z for _, z in zps])) if zps else zp_ref)
            tm = t0 + (t1 - t0)/2
            bins.append(dict(i=i, t0=t0, t1=t1, tm=tm, clear=clear, zp=zp, jd=datetime2JD(tm)))
    bin_of = lambda t: int((t - day0).total_seconds()//(settings.bin_minutes*60))
    noise, n_noise_ffs = noiseByBin(config, night_dir, smap, bins) if settings.noise_term else ({}, 0)

    # Meteors: class, bin, peak pixel/elevation, angular speed
    rows = []
    for m in meteors:
        ff, mno, fps = m[0], int(m[2]), float(m[4]) or FPS_DEFAULT
        a = np.array(m[11])
        if len(a) < 3:
            continue
        t = dt.datetime.strptime("_".join(ff.split("_")[2:5]), "%Y%m%d_%H%M%S_%f")
        sh = assoc.get((ff, mno), assoc.get((ff, float(mno))))
        code = sh[1].name if (sh is not None and sh[1] is not None) else "SPO"
        i = int(np.argmin(a[:, 9]))
        p0 = _enu(a[0, 6], a[0, 7]); p1 = _enu(a[-1, 6], a[-1, 7])
        dur = max((a[-1, 1] - a[0, 1])/fps, 1e-3)
        w = np.degrees(np.arccos(np.clip(np.dot(p0, p1), -1, 1)))/dur
        rows.append(dict(code=code, bin=bin_of(t), x=a[i, 2], y=a[i, 3], az=a[i, 6], el=a[i, 7], w=w))

    showers = {}
    for (ff, mno), (mobj, sh) in assoc.items():
        if sh is not None:
            showers[sh.name] = sh

    out_cells = {k: [] for k in ("cls", "bin", "block", "LM", "A", "n", "el", "az", "rng", "sol", "noise_raw")}

    def addCells(code, b, lm_by_bin, A_by_bin, keep_by_bin, counts):
        for bi in bins:
            lm, A, keep = lm_by_bin[bi["i"]], A_by_bin[bi["i"]], keep_by_bin[bi["i"]]
            for j in np.where(keep)[0]:
                out_cells["cls"].append(code); out_cells["bin"].append(bi["i"]); out_cells["block"].append(j)
                out_cells["LM"].append(lm[j]); out_cells["A"].append(A[j]); out_cells["n"].append(counts.get((bi["i"], j), 0))
                out_cells["el"].append(b["el"][j]); out_cells["az"].append(b["az"][j]); out_cells["rng"].append(b["rng"][j])
                out_cells["sol"].append(np.degrees(jd2SolLonSteyaert(bi["jd"])))
                out_cells["noise_raw"].append(noise.get(bi["i"], np.nan))

    # Sporadics: no radiant; LM without the angular-velocity loss
    b = blocks(settings.sporadic_height_km)
    counts = {}
    spo_speed = []
    for r in rows:
        if r["code"] != "SPO":
            continue
        spo_speed.append((r["az"], r["el"], r["w"]))
        j = blockOf(b, r["x"], r["y"], r["el"])
        if j is not None:
            counts[(r["bin"], j)] = counts.get((r["bin"], j), 0) + 1
    lm_by, A_by, k_by = {}, {}, {}
    for bi in bins:
        lm_by[bi["i"]] = b["lm_map"] + 0.832*(bi["zp"] - zp_ref) - 5*np.log10(b["rng"]/100)
        A_by[bi["i"]] = b["area"]*bi["clear"]
        k_by[bi["i"]] = b["area"] > 0
    addCells("SPO", b, lm_by, A_by, k_by, counts)

    # Showers: the flux code's radiant geometry
    for code, sh in showers.items():
        lm_by, A_by, k_by = {}, {}, {}
        b = None
        for bi in bins:
            ra, dec, v_init = sh.computeApparentRadiant(pp.lat, pp.lon, bi["jd"])
            az_r, el_r = raDec2AltAz(ra, dec, bi["jd"], pp.lat, pp.lon)
            if b is None:
                ht = (heightModel(v_init, "beg") + heightModel(v_init, "end"))/2/1000.0
                b = blocks(ht)
            if el_r < 10:
                k_by[bi["i"]] = np.zeros(len(b["area"]), bool); lm_by[bi["i"]] = A_by[bi["i"]] = np.zeros(len(b["area"]))
                continue
            rd = np.degrees(np.arccos(np.clip(b["dir"] @ _enu(az_r, el_r), -1, 1)))
            angv = np.degrees(v_init*np.sin(np.radians(rd))/(1000*b["rng"]))
            loss = np.minimum(0, -2.5*np.log10(np.maximum(pp.F_scale*angv/(FPS_DEFAULT*fwhm), 1e-6)))
            lm_by[bi["i"]] = b["lm_map"] + 0.832*(bi["zp"] - zp_ref) - 5*np.log10(b["rng"]/100) + loss
            A_by[bi["i"]] = b["area"]*np.sin(np.radians(el_r))**settings.gamma*bi["clear"]
            k_by[bi["i"]] = (b["area"] > 0) & (rd >= settings.rad_dist_min) & (angv >= settings.ang_vel_min)
        counts = {}
        for r in rows:
            if r["code"] != code:
                continue
            j = blockOf(b, r["x"], r["y"], r["el"])
            if j is not None and r["bin"] in k_by and k_by[r["bin"]][j]:
                counts[(r["bin"], j)] = counts.get((r["bin"], j), 0) + 1
        addCells(code, b, lm_by, A_by, k_by, counts)

    cells = {k: np.array(v) for k, v in out_cells.items()}
    meta = dict(station=station.id, night=night, night_dir=night_dir, day0=day0.isoformat(),
                bin_minutes=settings.bin_minutes, F_scale=pp.F_scale, fwhm=fwhm, fps=FPS_DEFAULT,
                map_path=smap_path, map_fit_date=smap_d.get("fit_date"), map_nights=smap_d.get("nights"),
                showers={c: dict(n=int(sum(1 for r in rows if r["code"] == c))) for c in showers},
                noise_c0=float(getattr(config, "flux_noise_c0", 2.5)), noise_ffs_read=n_noise_ffs,
                noise_bins=int(sum(np.isfinite(v) for v in noise.values())), clear_bins=len(bins),
                noise_gate_ref=getattr(smap, "star_gate_lin_ref", None) is not None, noise_gate=gateForm(),
                n_meteors=len(rows), n_spo=int(sum(1 for r in rows if r["code"] == "SPO")),
                created=dt.datetime.utcnow().isoformat())
    return dict(cells=cells, spo_speed=np.array(spo_speed).reshape(-1, 3), meta=meta)


def save(settings, result):
    meta = result["meta"]
    d = os.path.join(settings.store_dir, "nights", meta["station"])
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, meta["night"] + ".npz")
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, spo_speed=result["spo_speed"], meta=json.dumps(meta),
                        **{"c_" + k: v for k, v in result["cells"].items()})
    os.replace(tmp, path)
    return path


def load(path):
    z = np.load(path, allow_pickle=False)
    cells = {k[2:]: z[k] for k in z.files if k.startswith("c_")}
    return dict(cells=cells, spo_speed=z["spo_speed"], meta=json.loads(str(z["meta"])))
