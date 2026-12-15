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
