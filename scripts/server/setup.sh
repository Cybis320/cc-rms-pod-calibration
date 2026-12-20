#!/usr/bin/env bash
#
# Central pod-calibration store, on the server (pods.contrailcast.com). Run once as root:
#
#   sudo bash setup.sh
#
# Creates the `podcal` user (no password, every key confined by rrsync), the store /srv/podcal, and
# /usr/local/sbin/podcal-add-pod, which registers a pod's key (printed by `python -m podcal enroll` on the pod):
#
#   sudo podcal-add-pod <group> '<ssh-ed25519 public key>'
#
# A key can only write into /srv/podcal/<group>: no reading, no deletion, no shell. Idempotent.
#
set -euo pipefail
[ "$(id -u)" = 0 ] || { echo "run as root (sudo bash $0)" >&2; exit 1; }

STORE="${PODCAL_STORE:-/srv/podcal}"
command -v rsync >/dev/null || apt-get install -y rsync
RRSYNC="$(command -v rrsync || true)"
if [ -z "$RRSYNC" ]; then
    # Older Debian/Ubuntu ship it as a doc script only
    src="$(ls /usr/share/doc/rsync/scripts/rrsync* 2>/dev/null | head -1 || true)"
    [ -n "$src" ] || { echo "rrsync not found (rsync >= 3.2.4 ships /usr/bin/rrsync)" >&2; exit 1; }
    case "$src" in *.gz) zcat "$src" > /usr/local/bin/rrsync ;; *) cp "$src" /usr/local/bin/rrsync ;; esac
    chmod 755 /usr/local/bin/rrsync; RRSYNC=/usr/local/bin/rrsync
fi
"$RRSYNC" -h 2>&1 | grep -q -- "-no-lock" || { echo "$RRSYNC lacks -no-lock: needs rsync >= 3.2.4" >&2; exit 1; }

if ! id podcal >/dev/null 2>&1; then
    useradd --system --home-dir "$STORE" --create-home --shell /bin/sh podcal
fi
passwd -l podcal >/dev/null
install -d -o podcal -g podcal -m 750 "$STORE"
install -d -o podcal -g podcal -m 700 "$STORE/.ssh"
[ -f "$STORE/.ssh/authorized_keys" ] || install -o podcal -g podcal -m 600 /dev/null "$STORE/.ssh/authorized_keys"

cat > /usr/local/sbin/podcal-add-pod <<EOF
#!/usr/bin/env bash
# Register (or re-key) a pod: podcal-add-pod <group> '<public key>'
set -euo pipefail
[ "\$(id -u)" = 0 ] || { echo "run as root" >&2; exit 1; }
group="\${1:-}"; key="\${2:-}"
[[ "\$group" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*\$ ]] || { echo "bad group name: '\$group'" >&2; exit 1; }
[[ "\$key" =~ ^(ssh-ed25519|ssh-rsa|ecdsa-sha2-nistp256)\ [A-Za-z0-9+/=]+(\ .*)?\$ ]] || { echo "not an ssh public key" >&2; exit 1; }
install -d -o podcal -g podcal -m 750 "$STORE/\$group"
ak="$STORE/.ssh/authorized_keys"
blob="\$(echo "\$key" | awk '{print \$2}')"
grep -v -F "\$blob" "\$ak" > "\$ak.tmp" || true
echo "command=\"$RRSYNC -wo -no-del -no-lock $STORE/\$group\",restrict \$key" >> "\$ak.tmp"
chown podcal:podcal "\$ak.tmp"; chmod 600 "\$ak.tmp"; mv "\$ak.tmp" "\$ak"
echo "pod \$group registered: uploads land in $STORE/\$group"
EOF
chmod 755 /usr/local/sbin/podcal-add-pod

# sshd must let podcal in (AllowUsers/AllowGroups would lock it out)
if sshd -T 2>/dev/null | grep -qiE "^(allowusers|allowgroups) "; then
    echo "NOTE: sshd has AllowUsers/AllowGroups: add podcal to it, then reload sshd" >&2
fi
echo "Store ready at $STORE. Register pods with: sudo podcal-add-pod <group> '<public key>'"
