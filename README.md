# cc-rms-pod-calibration

Daily self-calibration of a pod of co-located [RMS](https://github.com/CroatianMeteorNetwork/RMS) cameras
from the meteors themselves:

- **camera efficiencies**: one factor per camera, shared by all nights and meteor classes, so camera-to-camera
  differences the sensitivity maps miss (focus, photometry, detection) become visible and correctable;
- **population indices**: one for sporadics over the window, and r(solar longitude) for every shower with
  enough meteors. The pod's cameras see very different meteor limiting magnitudes of the same sky (low
  pointings ~+2, zenith ~+4), which is the lever arm.

It lives outside RMS because the RMS checkout is reset to its branch every day at 19:00 UTC. It only reads
RMS's archived night products and imports RMS's readers from `~/source/RMS`.

## Install

On the station computer, as the user that runs RMS:

    curl -fsSL https://raw.githubusercontent.com/Cybis320/cc-rms-pod-calibration/main/install.sh | bash

It clones or updates `~/source/CC_Utils/pod_calibration`, checks the RMS environment, writes `config.yaml`
on the first run from the stations it finds in `~/source/Stations/*/.config`, and installs a daily systemd
timer (16:30 UTC, asks for sudo). Re-run it any time to update. Overrides: `CC_VENV` (default `~/vRMS`),
`CC_RMS_DIR` (`~/source/RMS`), `CC_STATIONS_DIR` (`~/source/Stations`), `CC_NO_SYSTEMD=1` (no timer),
`CC_DEST`, `CC_BRANCH`.

After the first install, review `config.yaml`:

- `min_night`: the first night processed with the detection settings all cameras still use;
- `free_efficiency`: cameras with a known problem (out of focus...), which get no efficiency prior.

It needs the RMS flux products in the night archives (`flux_time_intervals.json`,
`platepars_flux_recalibrated.json`, `flux_sensor_characterization.json`, `flux_col_areas_*.json`) and a
camera sensitivity map per station (`<data_dir>/<station>_sensitivity_map.json`), as produced by an RMS
branch with the sensitivity-map flux code.

## Model

Every archived station-night becomes cells (meteor class x 30-min bin x sky block), built the way
`Utils/Flux.py` builds its effective collecting area:

    ln E[n] = ln A + ln Phi[class, night, bin] + (LM - 6.5) ln r_class(sol) + ln eps[camera]

- `A`: block area at the class height x clear hours (x sin(radiant elevation)^1.5 for showers);
- `LM`: block meteor limiting magnitude = sensitivity-map LM + 0.832 (zero point - map reference)
  - 5 log10(range / 100 km) + angular-velocity loss. Showers use their radiant; sporadics use the pod's
  pooled sporadic angular speeds per sky position, the same for every camera;
- showers drop blocks within 15 deg of the radiant or slower than 4 deg/s, as the flux code does;
- a meteor counts only if its peak is inside a listed block (elevation >= 20 deg).

`Phi` is free per class, night and bin (activity and the absolute LM convention are not modelled), so `r`
comes from the spread of limiting magnitudes, within and across cameras. `ln eps` has a N(0, 0.15) prior
(cameras listed in `free_efficiency` have none) and the prior cameras' mean is fixed at 0.

Each cell LM also gets the meteor-vs-star noise term that `Utils/Flux.py` applies (`RMS.MeteorNoise`):
`clip(noise_raw + c0, +-1.5)`, where `noise_raw` is measured per 30-min bin from a few of the bin's FFs against
the sensitivity map's star gate reference. The FFs are looked up in the archived night and in CapturedFiles;
bins with none left on disk take the camera's median over the window. Without the term, cameras whose
sensor noise lets stars go deeper than meteors (darker skies, less fixed-pattern noise) read low.

## Use

    cd ~/source/CC_Utils/pod_calibration
    ~/vRMS/bin/python -m podcal run        # ingest new archived nights, then fit the rolling window
    ~/vRMS/bin/python -m podcal ingest --night 20261214 --force
    ~/vRMS/bin/python -m podcal fit [--night YYYYMMDD]   # window ending at that night
    ~/vRMS/bin/python -m podcal status

Settings are in `config.yaml` (stations, store folder, first usable night, window length, priors);
`python -m podcal discover` rewrites it from the station folders.

Output, under `store_dir` (default `~/RMS_data/pod_calibration`):

- `nights/<station>/<night>.npz`: cells and sporadic speed samples per station-night;
- `pod_calibration.json`: the latest fit (efficiencies, r per class, checks); `fits/fit_<night>.json`: history.

## Notes

- Only nights processed with the current detection settings are comparable; `min_night` sets the first.
  Nights reprocessed later can be re-ingested with `--force`.
- RMS's single-station shower association labels the meteors; near a strong radiant it can absorb
  sporadics, which slightly lowers the sporadic counts of cameras looking near that radiant.
- Results are read-only for RMS for now: nothing feeds back into the flux computation yet.

## Central upload (fit across pods)

Each pod can upload its store to a central server every day after the fit, so the pods can be fitted together
(they share the sky flux, so their offsets test every site's limiting magnitudes against the others). What goes
up is small (about 3 MB per pod-night for six cameras) and includes what only the pod can measure while its FFs
are still in CapturedFiles (the per-bin noise term):

- `nights/<station>/<night>.npz` and `pod_calibration.json`;
- `export/manifest.json`: RMS and podcal versions; per camera the settings that move the flux (gamma, k1_det,
  j1_det, star_gate_factor, flux_noise_c0...), the site to ~1 km, and the state of its sensitivity map;
- `export/maps/`: the sensitivity maps.
- `export/status.json`: what became of every camera-night: ingested, no clear time, not ready (and which file is
  missing), error;
- `export/health/<date>.json`: per camera why its map is stale and what the refits logged, masked fraction, FF counts
  of the last captured nights, last FF, disk space;
- `export/logs/podcal_<date>.log`: podcal's own log;
- `products/<station>/<night_dir>`: `.json` (the settings and RMS version of that night, not today's), `.tar.xz` (the
  processing files ingest reads) and `_thresholds.npz` (meteor threshold and star gate per time bin, measured before
  the FFs are purged and independent of the sensitivity map). About 0.25 MB per camera-night. Enough to ingest the
  night again without the pod (`ingest.ingestNight(..., config=)`), after a code change or against a map fitted later.

Not uploaded: FFs, FRs, CALSTARS, the raw `.config`, RMS logs. Site coordinates, azimuths and elevations are rounded
to 0.01 deg (about 1 km), and home folders are written as `~`.

Nights already in the store get their products on the next run; their thresholds only from the FFs still on disk.

**Server**, once (`pods.contrailcast.com`): `sudo bash scripts/server/setup.sh`. It creates the `podcal` user
and `/srv/podcal`, and `podcal-add-pod`. Every pod key is confined by `rrsync -wo -no-del` to its own folder
`/srv/podcal/<group>`: it can write there, not read, delete, or open a shell.

**Pod**, once: add to `config.yaml`

    upload:
      host: pods.contrailcast.com

then run `python -m podcal enroll` (the server listens on port 22022, the default; set `upload: port:` otherwise). It creates `~/.ssh/podcal_ed25519` and prints the `sudo podcal-add-pod
<group> '<key>'` line to run on the server. The group is the stations' `camera_group_name` (or `upload.group`).
`python -m podcal export` uploads now; afterwards the daily `run` uploads after the fit. A failed upload is
logged and caught up the next day (rsync sends only what is missing); nothing is ever deleted on the server.

**Joint fit**, on the server (or on a copy of `/srv/podcal`): `python -m podcal joint --root /srv/podcal`.
One fit of every pod's last `window_nights` nights. Shower flux is shared by all pods, sporadic flux only by
pods within `--region-km` (300) of each other. The reference pod (`--ref`, default the one with the most
station-nights) keeps the efficiency prior; every other pod gets a free offset, the factor by which its cameras
see more or fewer meteors than the shared flux predicts from their limiting magnitudes. An offset near 1 means
that pod's flux agrees with the reference. The report (`podcal_joint_<night>.json` and the printed summary) also
lists per pod the cameras' efficiencies within the pod, the noise term, the star gate form, and the RMS version.
Pods ingested with different star gate forms (RMS before and after 73b6226b) are refused: re-ingest the old
ones with `podcal ingest --force`.

A read-only key for the joint fit off the server: on the server add to `/srv/podcal/.ssh/authorized_keys`

    command="/usr/bin/rrsync -ro /srv/podcal",restrict ssh-ed25519 AAAA... reader

then `rsync -az -e "ssh -p 22022 -i <key>" podcal@pods.contrailcast.com: <copy>/`.
