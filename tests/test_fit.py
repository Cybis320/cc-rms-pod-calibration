""" The joint fit recovers known camera efficiencies and population indices from synthetic cells. """
import numpy as np

from podcal import fit
from podcal.config import Settings


def _synthetic(seed=1):
    rng = np.random.default_rng(seed)
    cams = ["C1", "C2", "C3", "C4"]
    true_eps = np.array([0.0, 0.15, -0.2, 0.05])          # ln eps
    lm_centre = [2.0, 2.3, 3.8, 4.1]                      # two shallow, two deep cameras
    r_spo, r_shw0, slope = 2.7, 2.0, -0.15
    rows = dict(cam=[], cls=[], key=[], LM=[], A=[], n=[], sol=[], night=[])
    for night in range(3):
        for b in range(20):
            sol = 261.0 + night + b*0.02
            lphi = {"SPO": np.log(2e-3), "SHW": np.log(6e-3)}
            for ci, c in enumerate(cams):
                LM = lm_centre[ci] + rng.uniform(-0.8, 0.8, 60)
                A = rng.uniform(200, 800, 60)
                for cl in ("SPO", "SHW"):
                    r = r_spo if cl == "SPO" else r_shw0*np.exp(slope*(sol - 262.0))
                    mu = A*np.exp(lphi[cl])*r**(LM - 6.5)*np.exp(true_eps[ci])
                    n = rng.poisson(mu)
                    rows["cam"] += [ci]*60; rows["cls"] += [cl]*60; rows["key"] += [f"{cl}|{night}|{b}"]*60
                    rows["LM"] += list(LM); rows["A"] += list(A); rows["n"] += list(n); rows["sol"] += [sol]*60
                    rows["night"] += [str(night)]*60
    D = {k: np.array(v) for k, v in rows.items()}
    D["cams"] = cams; D["keep_cls"] = ["SHW", "SPO"]; D["speed"] = dict(median_deg_s=0, n=0)
    return D, true_eps - true_eps.mean(), (r_spo, r_shw0, slope)


def test_recovers_efficiencies_and_r():
    D, eps, (r_spo, r_shw0, slope) = _synthetic()
    s = Settings(stations=[], store_dir="/tmp", efficiency_prior=10.0)   # effectively no prior
    out = fit.fit(s, D)
    assert out["converged"]
    for i, c in enumerate(D["cams"]):
        v = out["cameras"][c]
        assert abs(v["ln_eff"] - eps[i]) < 4*v["ln_eff_se"] + 0.02, (c, v, eps[i])
    spo = out["classes"]["SPO"]
    assert abs(spo["r"] - r_spo) < 4*spo["r_se"]
    shw = out["classes"]["SHW"]
    r_at_ref = r_shw0*np.exp(slope*(shw["sol_ref"] - 262.0))
    assert abs(shw["r"] - r_at_ref) < 4*shw["r_se"]
    assert abs(shw["dlnr_dsol"] - slope) < 4*shw["dlnr_dsol_se"]


def _night(station, night, raw, lm=3.0, c0=2.5, day0="2026-12-14T00:00:00", region=None):
    bins = np.arange(len(raw))
    cells = dict(cls=np.array(["SPO"]*len(raw)), bin=bins, block=np.zeros(len(raw), int), LM=np.full(len(raw), lm),
                 A=np.ones(len(raw)), n=np.ones(len(raw)), el=np.full(len(raw), 60.0), az=np.zeros(len(raw)),
                 rng=np.full(len(raw), 100.0), sol=np.full(len(raw), 265.0), noise_raw=np.array(raw, float))
    meta = dict(station=station, night=night, F_scale=1e-9, fps=25.0, fwhm=1.0, noise_c0=c0, day0=day0, bin_minutes=30.0)
    if region:
        meta["region"] = region
    return dict(cells=cells, spo_speed=np.zeros((0, 3)), meta=meta)


def test_noise_term_added_and_filled_per_camera():
    s = Settings(stations=[], store_dir="/tmp")
    res = [_night("E", "1", [np.nan, np.nan]),            # no FFs left: camera median fills
           _night("E", "2", [-2.9, -3.1]),                # dm -0.4, -0.6
           _night("A", "2", [-2.5, -9.0])]                # dm 0, clipped to -1.5
    D, _ = fit.assemble(s, res)
    dm = D["LM"] - 3.0
    np.testing.assert_allclose(dm, [-0.5, -0.5, -0.4, -0.6, 0.0, -1.5], atol=1e-9)
    assert D["noise"]["cameras"]["E"]["bins_filled"] == 2 and D["noise"]["cameras"]["E"]["bins_measured"] == 2

    s_off = Settings(stations=[], store_dir="/tmp", noise_term=False)
    D, _ = fit.assemble(s_off, res)
    np.testing.assert_allclose(D["LM"], 3.0)


def test_phi_keyed_by_ut_and_sporadic_region():
    s = Settings(stations=[], store_dir="/tmp", noise_term=False)
    # bin 48 of a night that started on the 13th is bin 0 of one that started on the 14th
    a = _night("A", "20261213", [0, 0, 0], day0="2026-12-13T00:00:00")
    a["cells"]["bin"] = np.array([47, 48, 49])
    b = _night("B", "20261214", [0, 0], day0="2026-12-14T00:00:00")
    D, _ = fit.assemble(s, [a, b])
    assert D["key"][1] == D["key"][3] and D["key"][2] == D["key"][4] and D["key"][0] not in D["key"][3:]
    c = _night("C", "20261214", [0, 0], region="R1")
    D, _ = fit.assemble(s, [b, c])
    assert D["key"][0] != D["key"][2] and D["key"][0] == D["key"][2].rsplit("|", 1)[0]
