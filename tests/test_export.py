""" Upload settings: the pod's group folder and the rsync command (no network). """
from podcal import export
from podcal.config import Settings, Station


def _settings(tmp_path, groups, upload=None):
    stations = []
    for i, g in enumerate(groups):
        d = tmp_path / f"S{i}"
        d.mkdir()
        (d / ".config").write_text(f"[System]\nstationID: S{i}\ncamera_group_name: {g}\n")
        stations.append(Station(id=f"S{i}", config_dir=str(d), data_dir=str(d)))
    store = tmp_path / "store"
    (store / "nights").mkdir(parents=True)
    return Settings(stations=stations, store_dir=str(store), upload=upload)


def test_group_from_camera_group_name(tmp_path):
    assert export.podGroup(_settings(tmp_path, ["Phoenix-1", "Phoenix-1", "none"])) == "Phoenix-1"


def test_group_override_and_sanitised(tmp_path):
    g = export.podGroup(_settings(tmp_path, ["Phoenix-1"], upload=dict(group="My pod/../x")))
    assert g == "My-pod-..-x" and "/" not in g


def test_no_group(tmp_path):
    assert export.podGroup(_settings(tmp_path, ["none"])) is None


def test_rsync_command(tmp_path):
    s = _settings(tmp_path, ["Phoenix-1"], upload=dict(host="h.example", port=2222, key="/k"))
    cmd = export.rsyncCommand(s)
    assert cmd[0] == "rsync" and "-azR" in cmd and "--delete" not in cmd
    assert cmd[-1] == "podcal@h.example:"
    assert "nights/" in cmd and "pod_calibration.json" not in cmd       # only what exists
    ssh = cmd[cmd.index("-e") + 1]
    assert "-i /k" in ssh and "-p 2222" in ssh and "BatchMode=yes" in ssh
