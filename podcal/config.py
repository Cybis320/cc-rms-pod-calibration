""" Settings, read from config.yaml next to the package (or the path in PODCAL_CONFIG). """
import os
from dataclasses import dataclass, field

import yaml

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@dataclass
class Station:
    id: str
    config_dir: str          # RMS station config folder (holds .config, platepar, mask)
    data_dir: str            # RMS data folder (holds ArchivedFiles, the sensitivity map)


@dataclass
class Settings:
    stations: list
    store_dir: str
    rms_dir: str = "~/source/RMS"
    min_night: str = "20261214"      # first night processed with the current detection settings
    window_nights: int = 30          # nights in the rolling fit
    bin_minutes: float = 30.0
    sporadic_height_km: float = 95.0
    min_shower_meteors: int = 20     # pod total in the window for a shower to get its own r
    free_efficiency: list = field(default_factory=list)   # cameras without the efficiency prior
    efficiency_prior: float = 0.15   # sd of ln(efficiency) for the others
    rad_dist_min: float = 15.0       # as Utils/Flux.py
    ang_vel_min: float = 4.0
    gamma: float = 1.5
    noise_term: bool = True          # meteor-vs-star noise term on the cell LM (RMS.MeteorNoise)
    noise_c0: float = None           # None: the c0 the stations' .config gives (flux_noise_c0)
    upload: dict = None              # central server (podcal.export): {host, user, port, key, group}; None: no upload


def load(path=None):
    path = path or os.environ.get("PODCAL_CONFIG") or os.path.join(HERE, "config.yaml")
    with open(path) as f:
        d = yaml.safe_load(f)
    d["stations"] = [Station(**{k: os.path.expanduser(v) for k, v in s.items()}) for s in d["stations"]]
    d["store_dir"] = os.path.expanduser(d["store_dir"])
    d["rms_dir"] = os.path.expanduser(d.get("rms_dir", "~/source/RMS"))
    return Settings(**d)
