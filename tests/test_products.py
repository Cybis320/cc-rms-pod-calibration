""" What the pod uploads beside the cells: rounding, saved thresholds, night status (no RMS needed). """
import json
import logging

import numpy as np

from podcal import products, status, thresholds
from podcal.config import Settings


def test_scrub_home_folders():
    assert products.scrub("CAL folder = /home/someone/RMS_data/X") == "CAL folder = ~/RMS_data/X"


def test_ftp_rounded_and_still_readable():
    seg = "0231.2761 0463.79 0372.78 323.962946 +70.268296 036.499357 -03.002183 000000107 +01.72 000004 31.32 000000"
    head = "US005A 0001 0017 0025.00 000.0 000.0  00.0   4.7 0381.7 -155.4"
    out = products.coarseFTP("FF  folder = /home/ops/x\n" + head + "\n" + seg).split("\n")
    assert out[0] == "FF  folder = ~/x" and out[1] == head
    p, q = out[2].split(), seg.split()
    assert float(p[5]) == 36.5 and float(p[6]) == -3.0 and p[:5] == q[:5] and p[7:] == q[7:]


def test_site_rounded():
    d = json.loads(products.coarsePlatepar(json.dumps(dict(lat=33.58044, lon=-112.01988, elev=443.5, RA_d=281.5998647))))
    assert d["lat"] == 33.58 and d["lon"] == -112.02 and d["RA_d"] == 281.5998647
    a = json.loads(products.coarseAreas(json.dumps({"-1": {"height": {}}, "90000.0": {"1,2": [5.5, 12.3456, 45.6789, 1, 2]}})))
    assert a["90000.0"]["1,2"] == [5.5, 12.35, 45.68, 1, 2]


def _thr(bins, n_ff, value, k1=3.5):
    d = dict(x=np.array([0., 100.]), y=np.array([0., 0.]), bin=bins, n_ff=n_ff, n_read=3, day0="2026-12-24T00:00:00",
             bin_minutes=30, settings=dict(k1_det=k1), t_lin=[[value, value]]*len(bins), g_lin=[[1., 1.]]*len(bins))
    return thresholds._arrays(d)


def test_saved_thresholds_survive_purged_ffs(tmp_path):
    p = str(tmp_path / "a" / "n_thresholds.npz")
    thresholds.save(p, _thr([2, 3, 4], [3, 3, 1], 7.0))
    old = thresholds.load(p)
    m = thresholds.merge(_thr([3, 4], [1, 2], 9.0), old)      # bin 2 purged, bin 3 now from fewer FFs
    assert list(m["bin"]) == [2, 3, 4] and list(m["t_lin"][:, 0]) == [7.0, 7.0, 9.0]
    assert list(thresholds.merge(_thr([], [], 0), old)["bin"]) == [2, 3, 4]
    assert list(thresholds.merge(_thr([3], [1], 9.0, k1=2.0), old)["bin"]) == [3]      # other settings: not mixed


def test_unreadable_thresholds(tmp_path):
    p = tmp_path / "x.npz"
    p.write_bytes(b"PK broken")
    assert thresholds.load(str(p)) is None and thresholds.load(str(tmp_path / "none.npz")) is None


def test_status_kept_across_runs(tmp_path):
    s = Settings(stations=[], store_dir=str(tmp_path))
    r = status.Record(s)
    r.set("A", "20261223", "/x/A_1", "not ready", "missing /home/me/f")
    r.save()
    r = status.Record(s)
    since = r.nights["A"]["A_1"]["since"]
    r.set("A", "20261223", "/x/A_1", "not ready", "missing /home/me/f")
    assert r.nights["A"]["A_1"]["since"] == since and r.nights["A"]["A_1"]["detail"] == "missing ~/f"
    r.set("A", "20261223", "/x/A_1", "ingested")
    assert r.nights["A"]["A_1"]["status"] == "ingested"


def test_log_has_no_home_folder(tmp_path):
    h = status.logHandler(Settings(stations=[], store_dir=str(tmp_path)))
    h.emit(logging.LogRecord("podcal", logging.INFO, "", 0, "read /home/me/x", None, None))
    h.close()
    assert "read ~/x" in next((tmp_path / "export" / "logs").iterdir()).read_text()
