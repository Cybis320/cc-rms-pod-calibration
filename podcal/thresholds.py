""" Meteor threshold and star gate of a night's time bins, kept without reference to a sensitivity map.

RMS.MeteorNoise.ffThresholds on a few FFs of every bin, at a fixed 12 x 9 grid of image positions plus the
centres of the current map's blocks. The FFs are purged after some days; with these values the noise term
of the night can still be computed against a map fitted later. A 4 x 3 map's centres lie on the grid.
"""
import glob
import json
import logging
import os
import zipfile

import numpy as np

log = logging.getLogger("podcal")

GRID = (12, 9)
# Settings the thresholds depend on: values measured with others are not interchangeable
KEYS = ("gamma", "bit_depth", "k1_det", "j1_det", "star_gate_factor")


def positions(smap, config):
    w = (getattr(smap, "x_res", None) if smap is not None else None) or config.width
    h = (getattr(smap, "y_res", None) if smap is not None else None) or config.height
    gx, gy = np.meshgrid((np.arange(GRID[0]) + 0.5)*w/GRID[0], (np.arange(GRID[1]) + 0.5)*h/GRID[1])
    x, y = gx.ravel(), gy.ravel()
    if smap is not None and smap.x_res is not None and smap.y_res is not None:
        mx, my = smap.blockCentres(smap.x_res, smap.y_res)
        x, y = np.concatenate([x, np.ravel(mx)]), np.concatenate([y, np.ravel(my)])
    return x.astype(float), y.astype(float)


def _key(config):
    return {k: getattr(config, k, None) for k in KEYS}


def measure(config, night_dir, smap, bins):
    """ dict(x, y, bin, n_ff, t_lin, g_lin, settings) with one row per bin that has a readable FF. """
    from RMS.MeteorNoise import ffDirs, ffThresholds, FFS_PER_BIN
    from RMS.Formats import FFfile
    from .ingest import _ffTime, gateForm

    x, y = positions(smap, config)
    out = dict(x=x, y=y, bin=[], n_ff=[], t_lin=[], g_lin=[], n_read=0,
               settings=dict(_key(config), gate=gateForm()))
    ffs = {}
    for d in ffDirs(night_dir, config):
        for f in glob.glob(os.path.join(d, "FF_*.fits")):
            ffs.setdefault(os.path.basename(f), d)
    times = {}
    for n in ffs:
        try:
            times[n] = _ffTime(n)
        except (ValueError, IndexError):
            pass
    if times:
        try:
            from RMS.DetectionTools import loadImageCalibration
            mask, dark, flat = loadImageCalibration(night_dir, config)
        except Exception:
            mask, dark, flat = None, None, None
        for bi in bins:
            names = sorted(n for n, t in times.items() if bi["t0"] <= t < bi["t1"])
            if not names:
                continue
            idx = np.unique(np.linspace(0, len(names) - 1, min(FFS_PER_BIN, len(names))).astype(int))
            got = []
            for i in idx:
                try:
                    thr = ffThresholds(FFfile.read(ffs[names[i]], names[i]), config, x, y, mask=mask, dark=dark,
                                       flat_struct=flat)
                except Exception:
                    thr = None
                out["n_read"] += 1
                if thr is not None:
                    got.append(thr)
            if got:
                out["bin"].append(bi["i"]); out["n_ff"].append(len(got))
                out["t_lin"].append(np.median(np.array([g["t_lin"] for g in got]), axis=0))
                out["g_lin"].append(np.median(np.array([g["g_lin"] for g in got]), axis=0))
    return _arrays(out)


def _arrays(d):
    n = len(d["x"])
    d["bin"], d["n_ff"] = np.asarray(d["bin"], int), np.asarray(d["n_ff"], int)
    for k in ("t_lin", "g_lin"):
        d[k] = np.asarray(d[k], float).reshape(-1, n)
    return d


def _path(settings, station, night_dir):
    from .products import base
    return base(settings, station, night_dir) + "_thresholds.npz"


def load(path):
    try:
        with np.load(path, allow_pickle=False) as z:
            d = {k: z[k] for k in ("x", "y", "bin", "n_ff", "t_lin", "g_lin")}
            m = json.loads(str(z["meta"]))
    except (OSError, ValueError, KeyError, zipfile.BadZipFile):
        return None
    d.update(m)
    return d


def save(path, d):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, x=d["x"], y=d["y"], bin=d["bin"], n_ff=d["n_ff"], t_lin=d["t_lin"], g_lin=d["g_lin"],
                        meta=json.dumps(dict(settings=d["settings"], n_read=int(d["n_read"]), day0=d["day0"],
                                             bin_minutes=d["bin_minutes"])))
    os.replace(tmp, path)


def _nearest(d, x, y):
    """ Row positions of d closest to every (x, y) """
    return np.argmin(np.hypot(d["x"][None, :] - np.ravel(x)[:, None], d["y"][None, :] - np.ravel(y)[:, None]), axis=1)


def merge(new, old):
    """ The new measurement, with the saved bins it lacks or has from fewer FFs (the night's FFs may be gone
        by now). Saved values taken with other settings or time bins are not used. """
    if old is None or old["settings"] != new["settings"] or old["bin_minutes"] != new["bin_minutes"] \
            or old["day0"] != new["day0"]:
        return new
    pos = _nearest(old, new["x"], new["y"])
    rows = {int(b): (int(n), t, g) for b, n, t, g in zip(new["bin"], new["n_ff"], new["t_lin"], new["g_lin"])}
    for b, n, t, g in zip(old["bin"], old["n_ff"], old["t_lin"], old["g_lin"]):
        if int(b) not in rows or rows[int(b)][0] < n:
            rows[int(b)] = (int(n), t[pos], g[pos])
    ks = sorted(rows)
    out = dict(new, bin=ks, n_ff=[rows[k][0] for k in ks], t_lin=[rows[k][1] for k in ks], g_lin=[rows[k][2] for k in ks])
    return _arrays(out)


def forNight(settings, station, config, night_dir, smap, day0, bins):
    """ Measure the night, complete it from the saved values, save and return it. """
    path = _path(settings, station, night_dir)
    d = measure(config, night_dir, smap, bins)
    d.update(day0=day0.isoformat(), bin_minutes=settings.bin_minutes)
    d = merge(d, load(path))
    if len(d["bin"]):
        save(path, d)
    return d


def noiseRaw(d, smap, config):
    """ {bin: median over the map blocks of -2.5 log10(T_lin/G_ref_lin)}, or {} without a gate reference. """
    try:
        from RMS.MeteorNoise import gateReference
        g_ref = gateReference(smap, config)
    except ImportError:     # RMS before the nominal gate factor: the gate at the station's factor
        g_ref = getattr(smap, "star_gate_lin_ref", None)
    if g_ref is None or smap.x_res is None or smap.y_res is None:
        return {}
    g_ref = np.asarray(g_ref, dtype=np.float64).ravel()
    pos = _nearest(d, *smap.blockCentres(smap.x_res, smap.y_res))
    out = {}
    for b, t in zip(d["bin"], d["t_lin"]):
        t = t[pos]
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = -2.5*np.log10(t/g_ref)
        raw = raw[np.isfinite(raw) & (t > 0) & (g_ref > 0)]
        if len(raw):
            out[int(b)] = float(np.median(raw))
    return out


def collect(settings, station, night_dir):
    """ Make sure the night's thresholds are saved; a short summary for its .json. """
    from . import ingest
    d = load(_path(settings, station, night_dir))
    if d is None:
        try:
            import RMS.MeteorNoise  # noqa: F401
        except ImportError:
            return dict(bins=0, note="RMS without MeteorNoise")
        import RMS.ConfigReader as cr
        config = cr.loadConfigFromDirectory([os.path.join(station.config_dir, ".config")], [night_dir])
        day0, bins = ingest.timeBins(settings, night_dir)
        if not bins:
            return dict(bins=0, note="no clear time")
        try:
            smap = ingest._sensitivityMap(settings, station, night_dir)[0]
        except (OSError, ValueError, KeyError):
            smap = None
        d = forNight(settings, station, config, night_dir, smap, day0, bins)
    return dict(bins=len(d["bin"]), ffs=int(np.sum(d["n_ff"])), settings=d["settings"])
