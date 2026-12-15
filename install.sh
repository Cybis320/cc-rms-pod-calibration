#!/bin/bash
# Install the daily pod-calibration timer (system units running as ops). Run with sudo.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
install -m 644 "$HERE/systemd/cc-pod-calibration.service" /etc/systemd/system/
install -m 644 "$HERE/systemd/cc-pod-calibration.timer" /etc/systemd/system/
systemctl daemon-reload
systemctl enable --now cc-pod-calibration.timer
systemctl list-timers cc-pod-calibration.timer --no-pager
