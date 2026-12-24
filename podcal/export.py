""" Upload the pod's store to the central server, for the fit across pods.

What goes up, under the pod's group folder on the server (the station's camera_group_name):

- nights/<station>/<night>.npz: the ingested cells. They carry what only the pod can measure while its
  FFs are still in CapturedFiles (the per-bin noise term), so they are the one product that cannot be
  rebuilt later from the night archives;
- pod_calibration.json: the pod's own fit;
- export/manifest.json: RMS and podcal versions, and per camera the settings that move the flux (gamma,
  detection thresholds, star gate factor, noise term c0) and the state of its sensitivity map;
- export/maps/<station>_sensitivity_map.json: the maps themselves;
- export/status.json: what became of every camera-night (ingested, no clear time, not ready, error);
- export/health/<date>.json: maps, masks, captured nights, disk (podcal.status);
- export/logs/podcal_<date>.log: podcal's own log;
- products/<station>/<night_dir>*: the night's settings, processing files and star/meteor thresholds
  (podcal.products), enough to ingest it again without the pod.

The transport is rsync over ssh with the pod's own key; the server confines every key to its group folder
and to writing (rrsync -wo), so a pod can neither read other pods' data nor delete anything. Nothing is
deleted on the server: a file removed from the store stays there.
"""
import collections
import datetime as dt
import json
import logging
import os
import re
import shutil
import subprocess

from .config import HERE

log = logging.getLogger("podcal")

DEFAULT_HOST = "pods.contrailcast.com"
DEFAULT_USER = "podcal"
DEFAULT_KEY = "~/.ssh/podcal_ed25519"
DEFAULT_PORT = 22022

# Station settings recorded in the manifest (RMS Config attributes)
CONFIG_KEYS = ("gamma", "bit_depth", "fps", "width", "height", "k1_det", "j1_det", "star_gate_factor",
               "flux_noise_term", "flux_noise_c0", "detection_binning_factor", "camera_group_name")

# Sensitivity map fields recorded in the manifest
MAP_KEYS = ("fit_date", "nights", "s", "n_trials", "mag_lev_ref", "depth_ref", "pointing", "star_gate_ref_factor")


def uploadSettings(settings):
    u = dict(settings.upload or {})
    return dict(host=u.get("host", DEFAULT_HOST), user=u.get("user", DEFAULT_USER), port=int(u.get("port", DEFAULT_PORT)),
                key=os.path.expanduser(u.get("key", DEFAULT_KEY)), group=u.get("group"))


def _git(path, *args):
    try:
        return subprocess.run(["git", "-C", path] + list(args), capture_output=True, text=True,
                              timeout=20).stdout.strip() or None
    except Exception:
        return None


def _configValue(path, key):
    """ A top-level option from an RMS .config without loading RMS (for the group name). """
    try:
        m = re.search(r"^" + re.escape(key) + r"\s*:\s*(.*?)\s*$", open(path, errors="replace").read(), re.M)
    except OSError:
        return None
    return m.group(1) if m else None


def safeGroup(name):
    g = re.sub(r"[^A-Za-z0-9._-]+", "-", str(name)).strip("-.")
    return g or None


def podGroup(settings):
    """ The pod's folder name on the server: upload.group, else the stations' camera_group_name. """
    u = uploadSettings(settings)
    if u["group"]:
        return safeGroup(u["group"])
    names = [_configValue(os.path.join(s.config_dir, ".config"), "camera_group_name") for s in settings.stations]
    names = [n for n in names if n and n.lower() != "none"]
    if not names:
        return None
    common = collections.Counter(names).most_common()
    if len(common) > 1:
        log.warning("stations disagree on camera_group_name %s: using %s", dict(common), common[0][0])
    return safeGroup(common[0][0])


def _stationInfo(settings, station):
    info = dict(id=station.id)
    try:
        import RMS.ConfigReader as cr
        config = cr.loadConfigFromDirectory([os.path.join(station.config_dir, ".config")], station.config_dir)
        cfg = {}
        for k in CONFIG_KEYS:
            v = getattr(config, k, None)
            cfg[k] = v if isinstance(v, (int, float, str, bool, type(None))) else str(v)
        # ~1 km: enough to tell the sites apart and to place the radiant, no street address
        cfg["latitude"] = round(float(config.latitude), 2)
        cfg["longitude"] = round(float(config.longitude), 2)
        cfg["elevation"] = round(float(config.elevation))
        info["config"] = cfg
    except Exception as e:
        info["config_error"] = str(e)
    path = os.path.join(station.data_dir, station.id + "_sensitivity_map.json")
    try:
        d = json.load(open(path))
        info["map"] = {k: d.get(k) for k in MAP_KEYS}
        info["map"]["has_star_gate_ref"] = d.get("star_gate_lin_ref") is not None
        info["map"]["fingerprint"] = d.get("fingerprint")
        info["map_path"] = path
    except (OSError, ValueError):
        info["map"] = None
    return info


def writeManifest(settings):
    """ Write export/manifest.json and copy the maps next to it; return the manifest. """
    from .ingest import _rms
    _rms(settings)
    out = os.path.join(settings.store_dir, "export")
    os.makedirs(os.path.join(out, "maps"), exist_ok=True)
    stations = [_stationInfo(settings, s) for s in settings.stations]
    for s in stations:
        p = s.pop("map_path", None)
        if p:
            shutil.copy2(p, os.path.join(out, "maps", os.path.basename(p)))
    man = dict(created=dt.datetime.utcnow().isoformat(timespec="seconds"), group=podGroup(settings),
               podcal=dict(commit=_git(HERE, "rev-parse", "--short", "HEAD"), branch=_git(HERE, "rev-parse", "--abbrev-ref", "HEAD")),
               rms=dict(commit=_git(settings.rms_dir, "rev-parse", "--short", "HEAD"),
                        branch=_git(settings.rms_dir, "rev-parse", "--abbrev-ref", "HEAD"),
                        subject=_git(settings.rms_dir, "log", "-1", "--format=%s")),
               settings=dict(min_night=settings.min_night, window_nights=settings.window_nights,
                             free_efficiency=settings.free_efficiency, noise_term=settings.noise_term,
                             noise_c0=settings.noise_c0),
               stations=stations)
    tmp = os.path.join(out, "manifest.json.tmp")
    with open(tmp, "w") as f:
        json.dump(man, f, indent=1)
    os.replace(tmp, os.path.join(out, "manifest.json"))
    return man


def rsyncCommand(settings):
    u = uploadSettings(settings)
    ssh = (f"ssh -i {u['key']} -p {u['port']} -o BatchMode=yes -o IdentitiesOnly=yes "
           f"-o StrictHostKeyChecking=accept-new -o ConnectTimeout=30")
    srcs = [p for p in ("nights/", "pod_calibration.json", "export/", "products/")
            if os.path.exists(os.path.join(settings.store_dir, p))]
    # Relative paths (-R) from the store: the server side is rooted at the pod's group folder
    return ["rsync", "-azR", "--partial", "--timeout=300", "-e", ssh] + srcs + [f"{u['user']}@{u['host']}:"]


def upload(settings):
    """ Manifest + rsync. Returns True on success; never raises (the daily run must not fail on it). """
    u = uploadSettings(settings)
    if not os.path.exists(u["key"]):
        log.warning("upload: no key at %s (python -m podcal enroll)", u["key"])
        return False
    try:
        writeManifest(settings)
    except Exception as e:
        log.exception("upload: manifest failed: %s", e)
    try:
        from . import status
        status.writeHealth(settings)
    except Exception as e:
        log.exception("upload: health summary failed: %s", e)
    try:
        r = subprocess.run(rsyncCommand(settings), cwd=settings.store_dir, capture_output=True, text=True, timeout=3600)
    except Exception as e:
        log.warning("upload failed: %s", e)
        return False
    if r.returncode != 0:
        log.warning("upload failed (rsync %d): %s", r.returncode, (r.stderr or r.stdout).strip()[-500:])
        return False
    log.info("uploaded the store to %s@%s (group %s)", u["user"], u["host"], podGroup(settings))
    return True


def enroll(settings):
    """ Create the pod's upload key if needed and print the command that registers it on the server. """
    u = uploadSettings(settings)
    group = podGroup(settings)
    if not group:
        raise SystemExit("No group: set camera_group_name in the stations' .config, or upload.group in config.yaml")
    if not os.path.exists(u["key"]):
        os.makedirs(os.path.dirname(u["key"]), mode=0o700, exist_ok=True)
        subprocess.run(["ssh-keygen", "-q", "-t", "ed25519", "-N", "", "-C", f"podcal-{group}", "-f", u["key"]], check=True)
        print(f"Created {u['key']}")
    pub = open(u["key"] + ".pub").read().strip()
    print(f"\nOn {u['host']}, register this pod (group {group}) with:\n")
    print(f"  sudo podcal-add-pod {group} '{pub}'\n")
    print("Then test from here with: python -m podcal export")
    return group, pub
