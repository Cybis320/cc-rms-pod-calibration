# cc-rms-pod-calibration

Daily self-calibration of a pod of co-located RMS cameras (US005A-F) from the meteors themselves:

- **camera efficiencies**: one factor per camera, shared by all nights and meteor classes, so camera-to-camera
  differences the sensitivity maps miss (focus, photometry, detection) become visible and correctable;
- **population indices**: one for sporadics over the window, and r(solar longitude) for every shower with
  enough meteors. The pod's cameras see very different meteor limiting magnitudes of the same sky (low
  pointings ~+2, zenith ~+4), which is the lever arm.

It lives outside RMS because the RMS checkout is reset to its branch every day at 19:00 UTC. It only reads
RMS's archived night products and imports RMS's readers from `~/source/RMS`.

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

## Use

    cd ~/source/CC_Utils/pod_calibration
    ~/vRMS/bin/python -m podcal run        # ingest new archived nights, then fit the rolling window
    ~/vRMS/bin/python -m podcal ingest --night 20261214 --force
    ~/vRMS/bin/python -m podcal fit [--night YYYYMMDD]   # window ending at that night
    ~/vRMS/bin/python -m podcal status

Settings are in `config.yaml` (stations, store folder, first usable night, window length, priors).

Output, under `store_dir` (default `~/RMS_data/pod_calibration`):

- `nights/<station>/<night>.npz`: cells and sporadic speed samples per station-night;
- `pod_calibration.json`: the latest fit (efficiencies, r per class, checks); `fits/fit_<night>.json`: history.

## Install the daily run

    sudo ./install.sh     # cc-pod-calibration.timer, 16:30 UTC daily, runs as ops

## Notes

- Only nights processed with the current detection settings are comparable; `min_night` sets the first.
  Nights reprocessed later can be re-ingested with `--force`.
- RMS's single-station shower association labels the meteors; near a strong radiant it can absorb
  sporadics, which slightly lowers the sporadic counts of cameras looking near that radiant.
- Results are read-only for RMS for now: nothing feeds back into the flux computation yet.
