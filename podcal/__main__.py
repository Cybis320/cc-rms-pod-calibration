""" python -m podcal {run,ingest,fit,status} """
import argparse
import logging
import sys

from . import config as cfg
from . import ingest, fit

log = logging.getLogger("podcal")


def cmdIngest(settings, force=False, night=None):
    done = 0
    for st in settings.stations:
        for n, d in ingest.nightDirs(settings, st):
            if night and n != night:
                continue
            out = f"{settings.store_dir}/nights/{st.id}/{n}.npz"
            import os
            if os.path.exists(out) and not force:
                continue
            if not ingest.ready(d):
                log.info("%s %s: not ready (processing products missing), skipped", st.id, n)
                continue
            try:
                r = ingest.ingestNight(settings, st, n, d)
            except Exception as e:
                log.exception("%s %s: ingest failed: %s", st.id, n, e)
                continue
            if r is None:
                log.info("%s %s: no clear time, skipped", st.id, n)
                continue
            ingest.save(settings, r)
            m = r["meta"]
            log.info("%s %s: %d meteors (%d sporadic, showers %s), %d cells", st.id, n, m["n_meteors"], m["n_spo"],
                     {k: v["n"] for k, v in m["showers"].items()}, len(r["cells"]["n"]))
            done += 1
    return done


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
    lines.append(f"deviance/cell {out['checks']['deviance_per_cell']:.3f}; sporadic speed median {out['sporadic_speed']['median_deg_s']:.1f} deg/s (n {out['sporadic_speed']['n']})")
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="podcal")
    ap.add_argument("command", choices=["run", "ingest", "fit", "status"])
    ap.add_argument("--config")
    ap.add_argument("--force", action="store_true", help="re-ingest nights already in the store")
    ap.add_argument("--night", help="only this night (YYYYMMDD) for ingest; last night of the window for fit")
    a = ap.parse_args(argv)
    h = logging.StreamHandler(sys.stdout); h.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    log.addHandler(h); log.setLevel(logging.INFO); log.propagate = False
    settings = cfg.load(a.config)
    if a.command in ("run", "ingest"):
        n = cmdIngest(settings, a.force, a.night if a.command == "ingest" else None)
        log.info("ingested %d station-night(s)", n)
    if a.command in ("run", "fit"):
        out = fit.run(settings, a.night if a.command == "fit" else None)
        print(summary(out))
    if a.command == "status":
        import json, os
        p = os.path.join(settings.store_dir, "pod_calibration.json")
        print(summary(json.load(open(p))) if os.path.exists(p) else "no fit yet")


if __name__ == "__main__":
    main()
