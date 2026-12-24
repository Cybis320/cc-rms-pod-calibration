""" python -m podcal {run,ingest,fit,status,discover,export,enroll,joint} """
import argparse
import logging
import os
import sys

from . import config as cfg
from . import ingest, fit, export, joint, products, status

log = logging.getLogger("podcal")


def cmdIngest(settings, force=False, night=None):
    done = 0
    rec = status.Record(settings)
    for st in settings.stations:
        for n, d in ingest.nightDirs(settings, st):
            if night and n != night:
                continue
            try:
                done += _ingestOne(settings, rec, st, n, d, force)
            except Exception as e:
                log.exception("%s %s: ingest failed: %s", st.id, n, e)
                rec.set(st.id, n, d, "error", f"{type(e).__name__}: {e}")
            if ingest.missing(d) or (products.done(settings, st, d) and not force):
                continue
            try:
                products.collect(settings, st, n, d)
            except Exception as e:      # the cells are what matters: tried again the next day
                log.exception("%s %s: products failed: %s", st.id, n, e)
    rec.save()
    return done


def _ingestOne(settings, rec, st, n, d, force):
    """ Ingest one night folder unless it is in the store; record what became of it. Returns 1 if ingested. """
    out = os.path.join(settings.store_dir, "nights", st.id, n + ".npz")
    if os.path.exists(out) and not force:
        used = os.path.basename(os.path.normpath(ingest.load(out)["meta"]["night_dir"]))
        if used == os.path.basename(d):
            rec.set(st.id, n, d, "ingested")
        else:
            rec.set(st.id, n, d, "not used", f"the night's cells come from {used}")
        return 0
    miss = ingest.missing(d)
    if miss:
        log.info("%s %s: not ready (missing %s), skipped", st.id, n, ", ".join(miss))
        rec.set(st.id, n, d, "not ready", "missing " + ", ".join(miss))
        return 0
    r = ingest.ingestNight(settings, st, n, d)
    if r is None:
        log.info("%s %s: no clear time, skipped", st.id, n)
        rec.set(st.id, n, d, "no clear time")
        return 0
    ingest.save(settings, r)
    m = r["meta"]
    log.info("%s %s: %d meteors (%d sporadic, showers %s), %d cells", st.id, n, m["n_meteors"], m["n_spo"],
             {k: v["n"] for k, v in m["showers"].items()}, len(r["cells"]["n"]))
    rec.set(st.id, n, d, "ingested")
    return 1


def discover(stations_dir, rms_dir, out_path, example_path):
    """ Write config.yaml from the example, listing every station folder with an RMS .config. """
    import glob, re
    rows = []
    for cfg_path in sorted(glob.glob(os.path.join(os.path.expanduser(stations_dir), "*", ".config"))):
        txt = open(cfg_path, errors="replace").read()
        sid = re.search(r"^stationID\s*:\s*(\S+)", txt, re.M)
        dd = re.search(r"^data_dir\s*:\s*(\S+)", txt, re.M)
        if not sid:
            continue
        sid = sid.group(1)
        data_dir = os.path.expanduser(dd.group(1)) if dd else os.path.expanduser(f"~/RMS_data/{sid}")
        if not os.path.isabs(data_dir):
            data_dir = os.path.join(os.path.expanduser("~"), data_dir)
        rows.append(f"  - {{id: {sid}, config_dir: {os.path.dirname(cfg_path)}, data_dir: {data_dir}}}")
    txt = open(example_path).read()
    txt = re.sub(r"^rms_dir:.*$", f"rms_dir: {rms_dir}", txt, flags=re.M)
    txt = re.sub(r"^stations: \[\]\n(#.*\n?)*", "stations:\n" + "\n".join(rows) + "\n", txt, flags=re.M) if rows else txt
    with open(out_path, "w") as f:
        f.write(txt)
    print(f"{out_path}: {len(rows)} station(s): " + ", ".join(r.split(",")[0].split()[-1] for r in rows))
    return len(rows)


def summary(out):
    if out is None:
        return "no nights in the store"
    lines = [f"nights {out['nights'][0]}..{out['nights'][-1]} ({len(out['nights'])}), {out['station_nights']} station-nights, "
             f"{out['n_meteors']} meteors, converged {out['converged']}"]
    lines.append("camera efficiency:  " + "  ".join(f"{c}: {v['eff']:.2f} (ln {v['ln_eff']:+.2f}+-{v['ln_eff_se']:.2f}, n {v['n']}, obs/exp {v['obs_exp']:.2f})"
                                                   for c, v in out["cameras"].items()))
    for cl, v in out["classes"].items():
        s = f"   {cl}: n {v['n']}, r = {v['r']:.2f} +- {v['r_se']:.2f}"
        if "dlnr_dsol" in v:
            s += f" at sol {v['sol_ref']:.2f}, d ln r/d sol {v['dlnr_dsol']:+.3f} +- {v['dlnr_dsol_se']:.3f}"
        lines.append(s)
    lines.append(f"obs/exp by LM: {out['checks']['obs_exp_by_LM']}")
    nt = out.get("noise_term")
    if nt and nt["on"]:
        lines.append(f"noise term (c0 {nt['c0']:.2f}): " + "  ".join(
            f"{c}: {v['dm_median']:+.2f} ({v['bins_measured']} bins measured, {v['bins_filled']} filled)"
            if v["dm_median"] is not None else f"{c}: none" for c, v in nt["cameras"].items()))
    lines.append(f"deviance/cell {out['checks']['deviance_per_cell']:.3f}; sporadic speed median {out['sporadic_speed']['median_deg_s']:.1f} deg/s (n {out['sporadic_speed']['n']})")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="podcal")
    ap.add_argument("command", choices=["run", "ingest", "fit", "status", "discover", "export", "enroll", "joint"])
    ap.add_argument("--stations-dir", default="~/source/Stations", help="discover: station config folders")
    ap.add_argument("--rms-dir", default="~/source/RMS", help="discover: RMS checkout")
    ap.add_argument("--config")
    ap.add_argument("--force", action="store_true", help="re-ingest nights already in the store")
    ap.add_argument("--night", help="only this night (YYYYMMDD) for ingest; last night of the window for fit")
    ap.add_argument("--root", default="/srv/podcal", help="joint: the server's pod stores (<root>/<group>/nights)")
    ap.add_argument("--ref", help="joint: reference pod (group); default the one with most station-nights")
    ap.add_argument("--out", help="joint: report path (default podcal_joint_<last night>.json)")
    ap.add_argument("--region-km", type=float, default=joint.REGION_KM, help="joint: pods closer than this share sporadic flux")
    ap.add_argument("--allow-mixed-gate", action="store_true", help="joint: fit pods ingested with different star gate forms")
    a = ap.parse_args(argv)
    h = logging.StreamHandler(sys.stdout); h.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    log.addHandler(h); log.setLevel(logging.INFO); log.propagate = False
    if a.command == "discover":
        out = a.config or os.path.join(cfg.HERE, "config.yaml")
        discover(a.stations_dir, a.rms_dir, out, os.path.join(cfg.HERE, "config.example.yaml"))
        return
    if a.command == "joint":
        have = a.config or os.environ.get("PODCAL_CONFIG") or os.path.exists(os.path.join(cfg.HERE, "config.yaml"))
        st = cfg.load(a.config) if have else cfg.Settings(stations=[], store_dir=a.root)
        out = joint.run(st, a.root, ref=a.ref, last_night=a.night, region_km=a.region_km,
                        allow_mixed_gate=a.allow_mixed_gate, out_path=a.out)
        print(joint.summary(out))
        return
    settings = cfg.load(a.config)
    if a.command in ("run", "ingest", "fit", "export"):
        log.addHandler(status.logHandler(settings))
    if a.command in ("run", "ingest"):
        n = cmdIngest(settings, a.force, a.night if a.command == "ingest" else None)
        log.info("ingested %d station-night(s)", n)
    if a.command in ("run", "fit"):
        out = fit.run(settings, a.night if a.command == "fit" else None)
        print(summary(out))
    if (a.command == "run" and settings.upload is not None) or a.command == "export":
        export.upload(settings)
    if a.command == "enroll":
        export.enroll(settings)
    if a.command == "status":
        import json
        p = os.path.join(settings.store_dir, "pod_calibration.json")
        print(summary(json.load(open(p))) if os.path.exists(p) else "no fit yet")


if __name__ == "__main__":
    main()
