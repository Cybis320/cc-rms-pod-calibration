#!/usr/bin/env bash
#
# Set up this checkout: check the RMS environment, write config.yaml (first run only) and install the
# daily systemd timer. Idempotent.
#
# Overrides:
#   CC_VENV          Python environment with RMS's dependencies   (default ~/vRMS)
#   CC_RMS_DIR       RMS checkout                                  (default ~/source/RMS)
#   CC_STATIONS_DIR  folder of station config folders              (default ~/source/Stations)
#   CC_NO_SYSTEMD=1  skip the timer (run python -m podcal run yourself)
#
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
VENV="${CC_VENV:-$HOME/vRMS}"
RMS_DIR="${CC_RMS_DIR:-$HOME/source/RMS}"
STATIONS_DIR="${CC_STATIONS_DIR:-$HOME/source/Stations}"
PY="$VENV/bin/python"

[ -x "$PY" ] || { echo "No Python at $PY (set CC_VENV to the RMS virtualenv)" >&2; exit 1; }
[ -f "$RMS_DIR/RMS/ConfigReader.py" ] || { echo "No RMS checkout at $RMS_DIR (set CC_RMS_DIR)" >&2; exit 1; }
"$PY" -c "import yaml, scipy, numpy" 2>/dev/null || "$PY" -m pip install --quiet pyyaml

cd "$DIR"
if [ ! -f config.yaml ]; then
    echo "Writing config.yaml from the stations in $STATIONS_DIR"
    "$PY" -m podcal discover --stations-dir "$STATIONS_DIR" --rms-dir "$RMS_DIR"
    echo "Review config.yaml (min_night, free_efficiency) before the first run."
else
    echo "Keeping the existing config.yaml"
fi

if [ "${CC_NO_SYSTEMD:-0}" = "1" ]; then
    echo "Skipping the systemd timer (CC_NO_SYSTEMD=1)."
    exit 0
fi

TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
sed -e "s|@USER@|$(id -un)|" -e "s|@DIR@|$DIR|" -e "s|@PYTHON@|$PY|" \
    systemd/cc-pod-calibration.service.in > "$TMP/cc-pod-calibration.service"
echo "Installing cc-pod-calibration.timer (daily 16:30 UTC) - needs sudo"
sudo install -m 644 "$TMP/cc-pod-calibration.service" systemd/cc-pod-calibration.timer /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now cc-pod-calibration.timer
systemctl list-timers cc-pod-calibration.timer --no-pager || true
echo "Done. Run now with: (cd $DIR && $PY -m podcal run)"
