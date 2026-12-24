""" What a pod reports about itself, so its gaps can be explained from the server:

- export/status.json: per camera and night folder, what became of it. Kept across runs;
- export/health/<date>.json: per camera the state of its sensitivity map (why it is stale, what the refits
  logged), its masks, the last captured nights and the disk;
- export/logs/podcal_<date>.log: podcal's own log.

Home folders are written as ~; no addresses, coordinates or RMS logs beyond the sensitivity map lines.
"""
import datetime as dt
import glob
import json
import logging
import os
import re
import shutil

import numpy as np

from .products import scrub, writeJson, observationSummary

log = logging.getLogger("podcal")

MAP_LOG_DAYS = 14       # RMS logs searched for sensitivity map lines
CAPTURED_NIGHTS = 8


def _now():
    return dt.datetime.utcnow().isoformat(timespec="seconds")


class _ScrubbedFormatter(logging.Formatter):
    def format(self, record):
        return scrub(super().format(record))


def logHandler(settings):
    path = os.path.join(settings.store_dir, "export", "logs", f"podcal_{dt.datetime.utcnow():%Y%m%d}.log")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    h = logging.FileHandler(path)
    h.setFormatter(_ScrubbedFormatter("%(asctime)s %(levelname)s %(message)s"))
    return h


class Record(object):
    """ export/status.json: {station: {night_dir: dict(night, status, detail, since, checked)}} """

    def __init__(self, settings):
        self.path = os.path.join(settings.store_dir, "export", "status.json")
        try:
            with open(self.path) as f:
                self.nights = json.load(f)["nights"]
        except (OSError, ValueError, KeyError):
            self.nights = {}

    def set(self, station, night, night_dir, status, detail=None):
        by = self.nights.setdefault(station, {})
        k = os.path.basename(os.path.normpath(night_dir))
        old = by.get(k, {})
        detail = scrub(detail)[:500] if detail else None
        same = old.get("status") == status and old.get("detail") == detail
        by[k] = dict(night=night, status=status, detail=detail, since=old["since"] if same else _now(), checked=_now())

    def save(self):
        writeJson(self.path, dict(updated=_now(), nights=self.nights))


def maskInfo(path, name="mask.bmp"):
    """ Masked fraction of the image (RMS masks: 0 = masked). RMS ignores a mask that is all white. """
    p = os.path.join(path, name)
    if not os.path.isfile(p):
        return dict(present=False)
    from RMS.Routines.MaskImage import loadMask
    m = loadMask(p)
    if m is None:
        return dict(present=True, readable=False)
    img = np.asarray(m.img)
    return dict(present=True, readable=True, shape=list(img.shape), masked=round(float(np.mean(img == 0)), 4),
                all_white=bool(np.all(img == 255)))


def capturedNights(station, config, n=CAPTURED_NIGHTS):
    """ The last night folders in CapturedFiles: FF count, first and last FF, archived or not. """
    from .ingest import _ffTime
    root = os.path.join(station.data_dir, getattr(config, "captured_dir", "CapturedFiles"))
    out = []
    for d in sorted(glob.glob(os.path.join(root, station.id + "_*")))[-n:]:
        if not os.path.isdir(d):
            continue
        ffs = sorted(e.name for e in os.scandir(d) if e.name.startswith("FF_") and e.name.endswith(".fits"))
        t = []
        for f in (ffs[:1] + ffs[-1:]):
            try:
                t.append(_ffTime(f).isoformat(timespec="seconds"))
            except (ValueError, IndexError):
                t.append(None)
        out.append(dict(night_dir=os.path.basename(d), n_ff=len(ffs), first_ff=t[0] if t else None,
                        last_ff=t[1] if t else None,
                        archived=os.path.isdir(os.path.join(station.data_dir, "ArchivedFiles", os.path.basename(d)))))
    return out


def mapLogLines(station, days=MAP_LOG_DAYS, n=20):
    """ What RMS logged on the station's map refits: due, fitted from, installed, rejected and why. """
    since = dt.datetime.now().timestamp() - days*86400
    lines = set()
    for f in glob.glob(os.path.join(station.data_dir, "logs", "log_*.log*")):
        try:
            if os.path.getmtime(f) < since:
                continue
            with open(f, "rb") as fh:
                for line in fh:
                    # "Sensitivity map: 4x3 blocks..." only says that the map was loaded
                    if b"ensitivity map" in line and re.search(rb"retired|refit|fit from|fit produced|rejected|not installed|"
                                                               rb"installed|No sensitivity map|no clear archived", line):
                        lines.add(scrub(line.decode(errors="replace").strip())[:400])
        except OSError:
            continue
    return sorted(lines)[-n:]


def mapInfo(station, config, night_dir):
    path = os.path.join(station.data_dir, station.id + "_sensitivity_map.json")
    out = dict(present=os.path.isfile(path), log=mapLogLines(station))
    try:
        with open(os.path.join(station.data_dir, station.id + "_sensitivity_map_fit_attempt.json")) as f:
            out["last_attempt"] = json.load(f).get("date")
    except (OSError, ValueError, AttributeError):
        out["last_attempt"] = None
    if not out["present"]:
        return out
    with open(path) as f:
        d = json.load(f)
    out.update(fit_date=d.get("fit_date"), nights=d.get("nights"), has_star_gate_ref=d.get("star_gate_lin_ref") is not None)
    from RMS.SensitivityMap import mapStaleness
    from RMS.Formats.Platepar import Platepar
    pp = None
    if night_dir and os.path.isfile(os.path.join(night_dir, "platepar_cmn2010.cal")):
        pp = Platepar()
        pp.read(os.path.join(night_dir, "platepar_cmn2010.cal"))
    hard, soft = mapStaleness(d, config, platepar=pp, night_dir=night_dir)
    out.update(unusable_because=hard, refit_because=soft)
    return out


def _try(f, *args):
    try:
        return f(*args)
    except Exception as e:      # one broken camera must not hide the others
        return dict(error=scrub(f"{type(e).__name__}: {e}")[:300])


def stationHealth(settings, station):
    import RMS.ConfigReader as cr
    from .ingest import nightDirs
    config = cr.loadConfigFromDirectory([os.path.join(station.config_dir, ".config")], station.config_dir)
    dirs = nightDirs(settings, station)
    last = dirs[-1][1] if dirs else None
    cap = _try(capturedNights, station, config)
    ffs = [c["last_ff"] for c in cap if c["last_ff"]] if isinstance(cap, list) else []
    du = shutil.disk_usage(station.data_dir)
    return dict(map=_try(mapInfo, station, config, last),
                mask=dict(station=_try(maskInfo, station.config_dir, config.mask_file),
                          last_night=_try(maskInfo, last, config.mask_file) if last else None),
                captured=cap, last_ff=max(ffs) if ffs else None,
                last_archived=os.path.basename(last) if last else None,
                last_summary=observationSummary(last) if last else None,
                disk=dict(free_gb=round(du.free/1e9, 1), total_gb=round(du.total/1e9, 1)))


def writeHealth(settings):
    from .ingest import _rms
    _rms(settings)
    out = dict(created=_now(), stations={s.id: _try(stationHealth, settings, s) for s in settings.stations})
    du = shutil.disk_usage(settings.store_dir)
    out["store_disk"] = dict(free_gb=round(du.free/1e9, 1), total_gb=round(du.total/1e9, 1))
    writeJson(os.path.join(settings.store_dir, "export", "health", f"{dt.datetime.utcnow():%Y%m%d}.json"), out)
    return out
