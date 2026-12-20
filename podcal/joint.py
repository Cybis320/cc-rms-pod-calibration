""" Joint fit across pods: the central server's /srv/podcal/<group>/ stores, one shared flux model.

    ln E[n_cell] = ln A + ln Phi[class, UT bin(, region)] + (LM_cell - 6.5) ln r_class + ln eps[camera]

The single-pod model (podcal.fit), with the stores of every pod pooled:
- Phi is shared by every pod for showers (A carries the radiant elevation). Sporadic flux depends on
  local time, so sporadic Phi is shared only within a region: pods closer than region_km.
- The reference pod's cameras keep the efficiency prior and fix the scale (mean ln eps = 0); every
  other pod's cameras are free. A pod's offset is its mean ln eps: a common factor of all its cameras
  that the shared flux cannot absorb. A pod with an offset near 0 measures the same flux as the
  reference; a pod with no shared Phi (another region, no shower in common) is not tied to it.
- Stores ingested with different star gate forms (ingest.gateForm) do not compare; the fit refuses
  them unless allow_mixed_gate.

Reads only the uploaded stores and manifests (np.load without pickle, JSON); writes the report.
"""
import collections
import datetime as dt
import glob
import json
import logging
import math
import os

import numpy as np

from . import fit, ingest

log = logging.getLogger("podcal")

REGION_KM = 300.0


def _km(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (a[0], a[1], b[0], b[1]))
    h = math.sin((la2 - la1)/2)**2 + math.cos(la1)*math.cos(la2)*math.sin((lo2 - lo1)/2)**2
    return 2*6371.0*math.asin(math.sqrt(min(1.0, h)))


def loadPods(root):
    """ {group: dict(files={(station, night): path}, manifest)} for every folder with a nights/ store. """
    pods = {}
    for d in sorted(glob.glob(os.path.join(root, "*", "nights"))):
        g = os.path.basename(os.path.dirname(d))
        files = {}
        for f in glob.glob(os.path.join(d, "*", "*.npz")):
            st, night = os.path.basename(os.path.dirname(f)), os.path.basename(f)[:8]
            if night.isdigit():
                files[(st, night)] = f
        man = None
        mp = os.path.join(os.path.dirname(d), "export", "manifest.json")
        if os.path.exists(mp):
            try:
                man = json.load(open(mp))
            except ValueError:
                log.warning("%s: unreadable manifest", g)
        if files:
            pods[g] = dict(files=files, manifest=man)
    return pods


def podLocation(pod):
    st = (pod["manifest"] or {}).get("stations") or []
    ll = [(s["config"]["latitude"], s["config"]["longitude"]) for s in st
          if s.get("config", {}).get("latitude") is not None and s["config"].get("longitude") is not None]
    if not ll:
        return None
    return float(np.mean([a for a, _ in ll])), float(np.mean([b for _, b in ll]))


def regions(pods, region_km=REGION_KM):
    """ {group: region label}: connected groups of pods closer than region_km. Unlocated pods alone. """
    loc = {g: podLocation(p) for g, p in pods.items()}
    label = {g: g for g in pods}
    groups = sorted(pods)
    changed = True
    while changed:
        changed = False
        for i, a in enumerate(groups):
            for b in groups[i + 1:]:
                if loc[a] and loc[b] and label[a] != label[b] and _km(loc[a], loc[b]) < region_km:
                    lo, hi = sorted((label[a], label[b]))
                    for g in groups:
                        if label[g] == hi:
                            label[g] = lo
                    changed = True
    return label, loc


def run(settings, root, ref=None, last_night=None, region_km=REGION_KM, allow_mixed_gate=False, out_path=None):
    pods = loadPods(root)
    if not pods:
        raise SystemExit(f"no pod stores under {root}")

    # Window: the last window_nights nights (from min_night) over all pods
    nights = sorted({n for p in pods.values() for _, n in p["files"]})
    nights = [n for n in nights if n >= settings.min_night and (not last_night or n <= last_night)]
    nights = nights[-settings.window_nights:]

    label, loc = regions(pods, region_km)
    results, owner, skipped = [], {}, []
    for g, p in pods.items():
        for (st, night), f in sorted(p["files"].items()):
            if night not in nights:
                continue
            if owner.setdefault(st, g) != g:
                skipped.append(f"{st} in both {owner[st]} and {g}: kept {owner[st]}")
                continue
            try:
                r = ingest.load(f)
            except Exception as e:      # a damaged upload must not stop the fit
                skipped.append(f"{g}/{st}/{night}: {e}")
                continue
            r["meta"]["region"] = label[g]
            r["meta"]["pod"] = g
            results.append(r)
    if not results:
        raise SystemExit("no station-nights in the window")

    pod_sn = collections.Counter(r["meta"]["pod"] for r in results)
    ref = ref or pod_sn.most_common(1)[0][0]
    if ref not in pod_sn:
        raise SystemExit(f"reference pod {ref} has no station-nights in the window")

    gate = {g: collections.Counter(r["meta"].get("noise_gate", "unknown") for r in results if r["meta"]["pod"] == g)
            for g in pod_sn}
    known = {f for c in gate.values() for f in c if f != "unknown"}
    if settings.noise_term and len(known) > 1 and not allow_mixed_gate:
        raise SystemExit("pods ingested with different star gate forms: "
                         + "; ".join(f"{g}: {dict(c)}" for g, c in gate.items())
                         + ". Re-ingest the 'station' pods (podcal ingest --force with current RMS), or pass --allow-mixed-gate")

    cams_of = collections.defaultdict(set)
    for r in results:
        cams_of[r["meta"]["pod"]].add(r["meta"]["station"])
    ref_free = ((pods[ref]["manifest"] or {}).get("settings") or {}).get("free_efficiency") or []
    free = [c for g, cs in cams_of.items() if g != ref for c in cs] + [c for c in ref_free if c in cams_of[ref]]
    import dataclasses
    s = dataclasses.replace(settings, free_efficiency=free)

    D, totals = fit.assemble(s, results)
    out, cov = fit.fit(s, D, return_cov=True)
    cams = D["cams"]

    pods_out = {}
    for g in sorted(pod_sn):
        idx = [cams.index(c) for c in sorted(cams_of[g])]
        w = np.zeros(len(cams)); w[idx] = 1/len(idx)
        lne = float(w @ np.array([out["cameras"][c]["ln_eff"] for c in cams]))
        se = float(math.sqrt(max(w @ cov @ w, 0.0)))
        man = pods[g]["manifest"] or {}
        sts = {s_["id"]: s_ for s_ in man.get("stations") or []}
        cfgs = [sts[c]["config"] for c in cams_of[g] if c in sts]
        k = np.isin(D["cam"], idx)
        pods_out[g] = dict(
            reference=(g == ref), region=label[g], location=loc[g], station_nights=pod_sn[g],
            n_meteors=int(D["n"][k].sum()), offset_ln=lne, offset_se=se, offset=math.exp(lne),
            tied=bool(g == ref or se < 0.5),
            cameras={c: dict(eff=out["cameras"][c]["eff"], eff_in_pod=math.exp(out["cameras"][c]["ln_eff"] - lne),
                             ln_eff_se=out["cameras"][c]["ln_eff_se"], n=out["cameras"][c]["n"],
                             obs_exp=out["cameras"][c]["obs_exp"]) for c in sorted(cams_of[g])},
            meteor_weighted_LM=float(np.average(D["LM"][k], weights=D["n"][k])) if D["n"][k].sum() else None,
            noise_dm_median={c: D["noise"]["cameras"][c]["dm_median"] for c in sorted(cams_of[g])} if D["noise"]["on"] else None,
            gate=dict(gate[g]),
            rms=man.get("rms"), podcal=man.get("podcal"), uploaded=man.get("created"),
            star_gate_factor=sorted({c.get("star_gate_factor") for c in cfgs}, key=str),
            c0=sorted({c.get("flux_noise_c0") for c in cfgs}, key=str))

    out.update(dict(pods=pods_out, reference=ref, nights=nights, station_nights=len(results), class_totals=totals,
                    skipped=skipped, region_km=region_km,
                    settings=dict(window_nights=settings.window_nights, min_night=settings.min_night,
                                  noise_term=settings.noise_term, noise_c0=settings.noise_c0,
                                  efficiency_prior=settings.efficiency_prior, free_efficiency=free),
                    created=dt.datetime.utcnow().isoformat()))
    out_path = out_path or f"podcal_joint_{nights[-1]}.json"
    tmp = out_path + ".tmp"
    with open(tmp, "w") as fo:
        json.dump(out, fo, indent=2)
    os.replace(tmp, out_path)
    log.info("wrote %s", out_path)
    return out


def summary(out):
    lines = [f"nights {out['nights'][0]}..{out['nights'][-1]} ({len(out['nights'])}), {len(out['pods'])} pods, "
             f"{out['station_nights']} station-nights, {out['n_meteors']} meteors, converged {out['converged']}"]
    for cl, v in out["classes"].items():
        s = f"   {cl}: n {v['n']}, r = {v['r']:.2f} +- {v['r_se']:.2f}"
        if "dlnr_dsol" in v:
            s += f", d ln r/d sol {v['dlnr_dsol']:+.3f} +- {v['dlnr_dsol_se']:.3f}"
        lines.append(s)
    lines.append(f"pod offsets (flux relative to {out['reference']}; region = pods within {out['region_km']:.0f} km share sporadic flux):")
    for g, p in out["pods"].items():
        tag = "reference" if p["reference"] else (f"x{p['offset']:.2f}  (ln {p['offset_ln']:+.3f} +- {p['offset_se']:.3f})"
                                                   if p["tied"] else "not tied to the reference (no shared flux)")
        lm = f"LM {p['meteor_weighted_LM']:.2f}" if p["meteor_weighted_LM"] is not None else "LM -"
        lines.append(f"  {g:<16} {tag:<34} region {p['region']}, {p['station_nights']} station-nights, "
                     f"{p['n_meteors']} meteors, {lm}, gate {p['gate']}, star_gate_factor {p['star_gate_factor']}, "
                     f"c0 {p['c0']}, RMS {(p['rms'] or {}).get('branch')} {(p['rms'] or {}).get('commit')}")
        lines.append("      " + "  ".join(f"{c}: {v['eff_in_pod']:.2f}" + (f" (dm {p['noise_dm_median'][c]:+.2f})"
                                                                         if p["noise_dm_median"] and p["noise_dm_median"][c] is not None else "")
                                         for c, v in p["cameras"].items()))
    for s in out["skipped"]:
        lines.append(f"  skipped: {s}")
    lines.append(f"deviance/cell {out['checks']['deviance_per_cell']:.3f}")
    return "\n".join(lines)
