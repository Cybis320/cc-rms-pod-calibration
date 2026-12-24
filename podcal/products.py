""" What a station-night leaves in the store beside its cells, so the night can be understood and ingested
again after the pod has purged it. In store/products/<station>/:

- <night_dir>.json: the night's own settings (from the .config archived with it), the RMS version that
  processed it, and a few capture facts. Written last: it marks the night's products as complete;
- <night_dir>.tar.xz: the processing files ingest reads (detections, clear intervals, recalibrated
  platepars, collecting areas, mask, sensitivity map);
- <night_dir>_thresholds.npz: meteor threshold and star gate in linear light per time bin at fixed image
  positions, before any map's gate reference, from the FFs while they are on disk (thresholds.py).

Privacy: site coordinates are rounded to 0.01 deg and azimuths/elevations to 0.01 deg, home folders
become ~, and the raw .config is never copied: only the options in SETTINGS_KEYS.
"""
import io
import json
import logging
import os
import re
import tarfile
import datetime as dt
import glob

log = logging.getLogger("podcal")

VERSION = 1

# RMS Config attributes recorded per night: what detection, photometry and flux depend on
SETTINGS_KEYS = (
    "stationID", "gamma", "bit_depth", "fps", "width", "height", "k1_det", "j1_det", "k1", "j1",
    "detection_binning_factor", "stripe_width", "star_gate_factor", "intensity_threshold", "neighborhood_size",
    "border", "max_stars", "segment_radius", "max_feature_ratio", "roundness_threshold", "max_global_intensity",
    "flux_noise_term", "flux_noise_c0", "use_flat", "use_dark", "mask_file", "elev_limit", "ang_vel_min",
    "rad_dist_min", "shower_max_radiant_separation", "shower_lasun_threshold", "camera_group_name")

# Fields taken from RMS's observation summary (no coordinates or addresses among them)
SUMMARY_KEYS = (
    "commit_hash", "commit_date", "remote_branch", "camera_firmware_version", "camera_firmware_build_date",
    "camera_information", "camera_lens", "total_fits", "total_expected_fits", "fits_file_shortfall",
    "dropped_frame_rate", "jitter_quality", "photometry_good", "detections_after_ml", "time_first_fits_file",
    "time_last_fits_file", "traceback_count", "storage_free_gb", "clock_synchronized", "clock_ahead_ms")


def scrub(text):
    """ Home folders (they carry the account name) -> ~ """
    home = os.path.expanduser("~")
    if len(home) > 1:
        text = text.replace(home, "~")
    return re.sub(r"/(?:home|Users)/[^/\s'\"]+", "~", text)


def writeJson(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=str)
    os.replace(tmp, path)


def base(settings, station, night_dir):
    return os.path.join(settings.store_dir, "products", station.id, os.path.basename(os.path.normpath(night_dir)))


def observationSummary(night_dir):
    f = sorted(glob.glob(os.path.join(night_dir, "*_observation_summary.json")))
    try:
        with open(f[-1]) as fh:
            d = json.load(fh)
        return {k: d[k] for k in SUMMARY_KEYS if k in d}
    except (IndexError, OSError, ValueError):
        return None


def configValues(config):
    out = {}
    for k in SETTINGS_KEYS:
        if hasattr(config, k):
            v = getattr(config, k)
            out[k] = v if isinstance(v, (int, float, str, bool, type(None))) else str(v)
    # ~1 km, as the manifest
    out["latitude"], out["longitude"] = round(float(config.latitude), 2), round(float(config.longitude), 2)
    out["elevation"] = round(float(config.elevation))
    return out


def nightSettings(station, night_dir):
    """ The settings the night was taken with, not the ones the station has today. """
    import RMS.ConfigReader as cr
    from .ingest import _ftp
    own = os.path.join(night_dir, ".config")
    src = own if os.path.isfile(own) else os.path.join(station.config_dir, ".config")
    out = dict(config_from="night" if src == own else "station (the night has none)",
               config=configValues(cr.loadConfigFromDirectory([src], os.path.dirname(src))),
               summary=observationSummary(night_dir), processed_with=None, camera_settings_hash=None)
    ftp = _ftp(night_dir)
    if ftp:
        with open(ftp, errors="replace") as f:
            m = re.search(r"^Processed with (.*)$", f.read(4000), re.M)
        out["processed_with"] = m.group(1).strip() if m else None
    # The camera settings file is not archived: today's describes only a recent night
    age_d = (dt.datetime.now() - dt.datetime.fromtimestamp(os.path.getmtime(night_dir))).total_seconds()/86400
    if age_d < 1.5:
        try:
            from RMS.SensitivityMap import configFingerprint
            c = cr.loadConfigFromDirectory([os.path.join(station.config_dir, ".config")], station.config_dir)
            out["camera_settings_hash"] = configFingerprint(c).get("camera_settings")
        except Exception as e:
            log.debug("camera settings hash: %s", e)
    return out


def _coarseSite(d):
    for k, n in (("lat", 2), ("lon", 2), ("elev", 0), ("height_wgs84", 0), ("az_centre", 2), ("alt_centre", 2)):
        if isinstance(d.get(k), (int, float)):
            d[k] = round(float(d[k]), n)
    return d


def coarsePlatepar(text):
    return json.dumps(_coarseSite(json.loads(text)))


def coarsePlatepars(text):
    return json.dumps({k: _coarseSite(v) if isinstance(v, dict) else v for k, v in json.loads(text).items()})


def coarseAreas(text):
    """ height -> "x,y" -> [area, azimuth, elevation, sensitivity, range] """
    d = json.loads(text)
    for ht, blocks in d.items():
        if ht == "-1":
            continue
        for v in blocks.values():
            v[1], v[2] = round(v[1], 2), round(v[2], 2)
    return json.dumps(d)


def coarseFTP(text):
    """ FTPdetectinfo with azimuth and elevation (columns 6, 7 of the segment lines) to 0.01 deg. """
    out = []
    for line in scrub(text).split("\n"):
        p = line.split()
        if len(p) >= 8 and all(re.match(r"^[+-]?\d+\.\d+$", v) for v in p[:7]):
            p[5], p[6] = "{:010.6f}".format(round(float(p[5]), 2)), "{:+.6f}".format(round(float(p[6]), 2))
            line = " ".join(p)
        out.append(line)
    return "\n".join(out)


def _files(settings, station, night_dir):
    """ (name in the archive, path, converter or None for a plain copy) """
    from .ingest import _ftp
    j = lambda n: os.path.join(night_dir, n)
    out = [("platepar_cmn2010.cal", j("platepar_cmn2010.cal"), coarsePlatepar),
           ("platepars_flux_recalibrated.json", j("platepars_flux_recalibrated.json"), coarsePlatepars),
           ("flux_time_intervals.json", j("flux_time_intervals.json"), scrub),
           ("flux_sensor_characterization.json", j("flux_sensor_characterization.json"), scrub),
           ("mask.bmp", j("mask.bmp"), None)]
    areas = sorted(glob.glob(j("flux_col_areas_*.json")))
    if areas:
        out.append((os.path.basename(areas[-1]), areas[-1], coarseAreas))
    ftp = _ftp(night_dir)
    if ftp:
        out.append((os.path.basename(ftp), ftp, coarseFTP))
        unf = ftp[:-4] + "_unfiltered.txt"
        out.append((os.path.basename(unf), unf, coarseFTP))
    name = os.path.basename(os.path.normpath(night_dir)) + "_sensitivity_map.json"
    own = j(name)
    out.append((name, own if os.path.exists(own) else
                os.path.join(station.data_dir, station.id + "_sensitivity_map.json"), scrub))
    return [f for f in out if os.path.isfile(f[1])]


def archive(settings, station, night_dir):
    """ Write the night's processing files as <night_dir>.tar.xz; return the names in it. """
    path = base(settings, station, night_dir) + ".tar.xz"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    folder = os.path.basename(os.path.normpath(night_dir))
    names = []
    with tarfile.open(path + ".tmp", "w:xz") as tar:
        for name, src, conv in _files(settings, station, night_dir):
            if conv is None:
                with open(src, "rb") as f:
                    data = f.read()
            else:
                with open(src, errors="replace") as f:
                    data = conv(f.read()).encode()
            ti = tarfile.TarInfo(folder + "/" + name)
            ti.size, ti.mtime = len(data), int(os.path.getmtime(src))
            tar.addfile(ti, io.BytesIO(data))
            names.append(name)
    os.replace(path + ".tmp", path)
    return names


def done(settings, station, night_dir):
    try:
        with open(base(settings, station, night_dir) + ".json") as f:
            return json.load(f).get("version") == VERSION
    except (OSError, ValueError):
        return False


def collect(settings, station, night, night_dir):
    """ Thresholds, processing files and settings of one processed night. """
    from . import ingest, thresholds
    ingest._rms(settings)
    info = nightSettings(station, night_dir)
    thr = thresholds.collect(settings, station, night_dir)
    files = archive(settings, station, night_dir)
    info.update(version=VERSION, station=station.id, night=night, night_dir=os.path.basename(os.path.normpath(night_dir)),
                created=dt.datetime.utcnow().isoformat(timespec="seconds"), files=files, thresholds=thr)
    writeJson(base(settings, station, night_dir) + ".json", info)
    return info
