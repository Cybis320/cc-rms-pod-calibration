""" Joint Poisson fit of camera efficiencies and population indices over the stored nights.

    ln E[n_cell] = ln A + ln Phi[class, night, bin] + (LM_cell - 6.5) ln r_class(sol) + ln eps[camera]

- Phi is free for every (class, night, bin): activity and the absolute LM convention are not modelled.
- Sporadics: one r for the window. Their cell LM gets the angular-velocity loss here, from the pod's
  pooled sporadic speeds per sky position (azimuth, elevation), so every camera uses the same model.
- Showers with at least min_shower_meteors in the window: ln r = a + b (sol - mean), weak prior on b.
  Other showers are left out.
- Noise term (RMS.MeteorNoise): LM += clip(noise_raw + c0, +-MAX_TERM) per (camera, night, bin), the
  correction Utils/Flux.py applies. Bins without a measurement (no FFs left on disk) take the camera's
  median noise_raw over the window.
- eps: one per camera, shared by all classes and nights; prior N(0, efficiency_prior) on ln eps except
  for free_efficiency cameras; the mean ln eps of the prior cameras is fixed at 0.
"""
import datetime as dt
import glob
import json
import os

import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

from . import ingest

SLOPE_PRIOR = 1.0       # sd of d ln r / d sol (per degree)
MAX_TERM = 1.5          # as RMS.MeteorNoise.MAX_TERM


def noiseModel(settings, results):
    """ The camera's fill value (median noise_raw over the window), c0, and a per-camera summary. """
    by_cam = {}
    for r in results:
        raw = r["cells"].get("noise_raw")
        if raw is None:
            continue
        # one value per bin, not per cell
        b, i = np.unique(r["cells"]["bin"], return_index=True)
        v = raw[i].astype(float)
        by_cam.setdefault(r["meta"]["station"], []).extend(v[np.isfinite(v)].tolist())
    c0s = [r["meta"]["noise_c0"] for r in results if "noise_c0" in r["meta"]]
    c0 = settings.noise_c0 if settings.noise_c0 is not None else (float(np.median(c0s)) if c0s else 2.5)
    fill = {c: float(np.median(v)) for c, v in by_cam.items() if v}
    return fill, c0


def loadWindow(settings, last_night=None):
    files = sorted(glob.glob(os.path.join(settings.store_dir, "nights", "*", "*.npz")))
    nights = sorted(set(os.path.basename(f)[:8] for f in files))
    if last_night:
        nights = [n for n in nights if n <= last_night]
    nights = nights[-settings.window_nights:]
    out = [ingest.load(f) for f in files if os.path.basename(f)[:8] in nights]
    return out, nights


def speedModel(results):
    """ Median sporadic angular speed (deg/s) per (azimuth 45 deg, elevation 10 deg) cell, pooled. """
    parts = [r["spo_speed"] for r in results if len(r["spo_speed"])]
    s = np.concatenate(parts) if parts else np.zeros((0, 3))
    s = s[np.isfinite(s).all(1) & (s[:, 2] > 0)]
    glob_med = float(np.median(s[:, 2])) if len(s) else 10.0
    table = {}
    for ia in range(8):
        for ie in range(9):
            k = (s[:, 0]//45 == ia) & (np.clip(s[:, 1], 0, 89.9)//10 == ie)
            table[(ia, ie)] = float(np.median(s[k, 2])) if k.sum() >= 15 else None
    def w(az, el):
        ia = (np.asarray(az)//45).astype(int) % 8; ie = (np.clip(np.asarray(el), 0, 89.9)//10).astype(int)
        return np.array([table[(a, e)] if table[(a, e)] is not None else glob_med for a, e in zip(ia, ie)])
    return w, glob_med, len(s)


def assemble(settings, results):
    w_model, w_med, n_speed = speedModel(results)
    totals = {}
    for r in results:
        c = r["cells"]
        for code in np.unique(c["cls"]):
            totals[code] = totals.get(code, 0) + int(c["n"][c["cls"] == code].sum())
    keep_cls = {"SPO"} | {k for k, v in totals.items() if k != "SPO" and v >= settings.min_shower_meteors}

    cam_list = sorted(set(r["meta"]["station"] for r in results))
    fill, c0 = noiseModel(settings, results) if settings.noise_term else ({}, 0.0)
    noise_sum = {c: dict(measured=0, filled=0, dm=[]) for c in cam_list}
    parts = []
    for r in results:
        c, m = r["cells"], r["meta"]
        k = np.isin(c["cls"], list(keep_cls)) & (c["A"] > 0)
        if not k.any():
            continue
        LM = c["LM"][k].astype(float).copy()
        spo = c["cls"][k] == "SPO"
        if spo.any():
            w = w_model(c["az"][k][spo], c["el"][k][spo])
            LM[spo] += np.minimum(0, -2.5*np.log10(np.maximum(m["F_scale"]*w/(m["fps"]*m["fwhm"]), 1e-6)))
        if settings.noise_term:
            raw = c["noise_raw"][k].astype(float) if "noise_raw" in c else np.full(k.sum(), np.nan)
            meas = np.isfinite(raw)
            c0_r = settings.noise_c0 if settings.noise_c0 is not None else m.get("noise_c0", c0)
            raw = np.where(meas, raw, fill.get(m["station"], -c0_r))
            dm = np.clip(raw + c0_r, -MAX_TERM, MAX_TERM)
            LM += dm
            ns = noise_sum[m["station"]]
            ub, ui = np.unique(c["bin"][k], return_index=True)
            ns["measured"] += int(meas[ui].sum()); ns["filled"] += int((~meas[ui]).sum()); ns["dm"].extend(dm[ui].tolist())
        # Phi key: the bin's absolute UT start, so stations (and pods) whose night began on another
        # UT date share it; sporadics also by region (m["region"], set by the joint fit) since their
        # flux depends on local time
        ut0 = int((dt.datetime.fromisoformat(m["day0"]) - dt.datetime(2000, 1, 1)).total_seconds()//60)
        reg = m.get("region", "")
        parts.append(dict(cam=np.full(k.sum(), cam_list.index(m["station"])), cls=c["cls"][k],
                          key=np.array([f"{cl}|{ut0 + int(b*m['bin_minutes'])}" + (f"|{reg}" if cl == "SPO" and reg else "")
                                        for cl, b in zip(c["cls"][k], c["bin"][k])]),
                          LM=LM, A=c["A"][k].astype(float), n=c["n"][k].astype(float), sol=c["sol"][k].astype(float),
                          night=np.full(k.sum(), m["night"])))
    D = {f: np.concatenate([p[f] for p in parts]) for f in parts[0]}
    D["cams"] = cam_list; D["keep_cls"] = sorted(keep_cls); D["speed"] = dict(median_deg_s=w_med, n=n_speed)
    D["noise"] = dict(on=bool(settings.noise_term), c0=c0,
                      cameras={c: dict(dm_median=float(np.median(v["dm"])) if v["dm"] else None,
                                       bins_measured=v["measured"], bins_filled=v["filled"])
                               for c, v in noise_sum.items()})
    return D, totals


def fit(settings, D, return_cov=False):
    cams, classes = D["cams"], D["keep_cls"]
    ncell = len(D["n"])
    keys, kidx = np.unique(D["key"], return_inverse=True)
    nk = len(keys)

    # r parameters: SPO -> 1 column, showers -> 2 (level, slope in sol)
    rcols, rnames, rprior = [], [], []
    sol_mean = {}
    x = D["LM"] - 6.5
    for cl in classes:
        k = D["cls"] == cl
        if cl == "SPO":
            rcols.append(np.where(k, x, 0.0)); rnames.append(("SPO", "level")); rprior.append(None)
        else:
            sm = float(np.average(D["sol"][k], weights=np.maximum(D["n"][k], 0.05)))
            sol_mean[cl] = sm
            rcols.append(np.where(k, x, 0.0)); rnames.append((cl, "level")); rprior.append(None)
            rcols.append(np.where(k, x*(D["sol"] - sm), 0.0)); rnames.append((cl, "slope")); rprior.append(SLOPE_PRIOR)
    nr = len(rcols)
    nc = len(cams)
    free = [c in settings.free_efficiency for c in cams]

    rows = np.arange(ncell)
    X = sp.hstack([sp.csr_matrix((np.ones(ncell), (rows, kidx)), shape=(ncell, nk)),
                   sp.csr_matrix(np.stack(rcols, 1)),
                   sp.csr_matrix((np.ones(ncell), (rows, D["cam"])), shape=(ncell, nc))]).tocsr()
    off = np.log(D["A"])
    n = D["n"]
    P = nk + nr + nc
    prior_eps = np.array([0.0 if f else 1/settings.efficiency_prior**2 for f in free])
    ref = ~np.array(free)
    LAMBDA = 1e4

    def prior(beta):
        e = beta[nk + nr:]; rb = beta[nk:nk + nr]
        val = 0.5*np.sum(prior_eps*e**2) + 0.5*LAMBDA*np.mean(e[ref])**2
        g = np.zeros(P); g[nk + nr:] = prior_eps*e
        g[nk + nr:][ref] += LAMBDA*np.mean(e[ref])/ref.sum()
        for i, s in enumerate(rprior):
            if s:
                val += 0.5*(rb[i]/s)**2; g[nk + i] += rb[i]/s**2
        return val, g

    def f(beta):
        eta = off + X @ beta
        mu = np.exp(np.minimum(eta, 50))
        pv, pg = prior(beta)
        return np.sum(mu - n*eta) + pv, X.T @ (mu - n) + pg

    beta0 = np.zeros(P)
    sumA = np.bincount(kidx, weights=D["A"]*1.9**x, minlength=nk); sumN = np.bincount(kidx, weights=n, minlength=nk)
    beta0[:nk] = np.log(np.maximum(sumN, 0.5)/np.maximum(sumA, 1e-12))
    for i, (cl, kind) in enumerate(rnames):
        beta0[nk + i] = np.log(1.9) if kind == "level" else 0.0
    res = minimize(f, beta0, jac=True, method="L-BFGS-B", options=dict(maxiter=20000, maxfun=40000))
    beta = res.x

    # Covariance from the Fisher information X^T diag(mu) X plus the priors
    mu = np.exp(off + X @ beta)
    Hm = (X.T @ sp.diags(mu) @ X).toarray()
    Hm[nk + nr:, nk + nr:] += np.diag(prior_eps) + LAMBDA*np.outer(ref, ref)/ref.sum()**2
    for i, s in enumerate(rprior):
        if s:
            Hm[nk + i, nk + i] += 1/s**2
    cov = np.linalg.pinv(Hm)
    se = np.sqrt(np.abs(np.diag(cov)))

    out = dict(converged=bool(res.success), message=str(res.message), n_cells=int(ncell), n_meteors=int(n.sum()),
               cameras={}, classes={}, checks={})
    e, ese = beta[nk + nr:], se[nk + nr:]
    for i, c in enumerate(cams):
        k = D["cam"] == i
        out["cameras"][c] = dict(ln_eff=float(e[i]), ln_eff_se=float(ese[i]), eff=float(np.exp(e[i])),
                                 prior="free" if free[i] else settings.efficiency_prior,
                                 n=int(n[k].sum()), obs_exp=float(n[k].sum()/mu[k].sum()))
    for i, (cl, kind) in enumerate(rnames):
        d = out["classes"].setdefault(cl, dict(n=int(n[D["cls"] == cl].sum())))
        if kind == "level":
            d["r"] = float(np.exp(beta[nk + i])); d["r_se"] = float(np.exp(beta[nk + i])*se[nk + i])
            if cl in sol_mean:
                d["sol_ref"] = sol_mean[cl]
        else:
            d["dlnr_dsol"] = float(beta[nk + i]); d["dlnr_dsol_se"] = float(se[nk + i])
    edges = [-5, 0, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 9]
    out["checks"]["obs_exp_by_LM"] = {f"{edges[i]}..{edges[i+1]}": [int(n[(D['LM']>=edges[i])&(D['LM']<edges[i+1])].sum()),
                                      round(float(mu[(D['LM']>=edges[i])&(D['LM']<edges[i+1])].sum()), 1)]
                                      for i in range(len(edges) - 1) if ((D['LM']>=edges[i])&(D['LM']<edges[i+1])).any()}
    out["checks"]["obs_exp_by_class"] = {cl: [int(n[D["cls"] == cl].sum()), round(float(mu[D["cls"] == cl].sum()), 1)] for cl in classes}
    k = n > 0
    dev = 2*np.sum(np.where(k, n*np.log(np.where(k, n, 1)/mu), 0) - (n - mu))
    out["checks"]["deviance_per_cell"] = float(dev/ncell)
    out["sporadic_speed"] = D["speed"]
    out["noise_term"] = D.get("noise")
    if return_cov:
        return out, cov[nk + nr:, nk + nr:]
    return out


def run(settings, last_night=None):
    results, nights = loadWindow(settings, last_night)
    if not results:
        return None
    D, totals = assemble(settings, results)
    out = fit(settings, D)
    out.update(dict(nights=nights, stations=sorted(set(r["meta"]["station"] for r in results)),
                    station_nights=len(results), class_totals=totals,
                    settings=dict(window_nights=settings.window_nights, bin_minutes=settings.bin_minutes,
                                  efficiency_prior=settings.efficiency_prior, free_efficiency=settings.free_efficiency,
                                  min_shower_meteors=settings.min_shower_meteors),
                    created=dt.datetime.utcnow().isoformat()))
    os.makedirs(os.path.join(settings.store_dir, "fits"), exist_ok=True)
    path = os.path.join(settings.store_dir, "fits", f"fit_{nights[-1]}.json")
    for p in (path, os.path.join(settings.store_dir, "pod_calibration.json")):
        tmp = p + ".tmp"
        with open(tmp, "w") as fo:
            json.dump(out, fo, indent=2)
        os.replace(tmp, p)
    return out
