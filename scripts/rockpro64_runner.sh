#!/bin/bash
# Turn a Batocera RockPro64 into an ARM64 GitHub Actions runner WITHOUT touching Batocera:
# an Ubuntu 24.04 arm64 root filesystem lives in /userdata/ubuntu and the runner runs inside it.
# Undo: rm -rf /userdata/ubuntu and remove the kepler block from /userdata/system/custom.sh.
#
# Run from the laptop (WSL), with a runner registration token from GitHub
# (repo Settings -> Actions -> Runners -> New self-hosted runner; valid ~1 hour):
#   ssh root@192.168.4.34 "RUNNER_TOKEN=<token> bash -s" < rockpro64_runner.sh
set -euo pipefail
umask 022                      # Batocera's SSH sessions default to 077: files would be root-only
REPO_URL=https://github.com/nichher/kepler-searched-again
ROOT=/userdata/ubuntu
say() { printf '\n== %s\n' "$*"; }
[ -n "${RUNNER_TOKEN:-}" ] || { echo "RUNNER_TOKEN not set"; exit 1; }
[ "$(uname -m)" = aarch64 ] || { echo "not aarch64"; exit 1; }
for t in curl tar xz sha256sum chroot awk grep; do command -v $t >/dev/null || { echo "missing tool on the board: $t"; exit 1; }; done
avail_mb=$(df -m /userdata | awk 'NR==2{print $4}')
[ "$avail_mb" -gt 6000 ] || { echo "need 6 GB free on /userdata, have ${avail_mb} MB"; exit 1; }

for c in /sys/devices/system/cpu/cpu[0-5]/online; do [ -w "$c" ] && echo 1 > "$c" 2>/dev/null || true; done
echo "cpus online: $(cat /sys/devices/system/cpu/online)"
say "1/5 Ubuntu 24.04 arm64 root filesystem -> $ROOT"
if [ ! -x "$ROOT/usr/bin/apt-get" ]; then
  base=https://images.linuxcontainers.org/images/ubuntu/noble/arm64/default
  build=$(curl -fsSL "$base/" | grep -o '20[0-9]\{6\}_[0-9][0-9]:[0-9][0-9]/' | sort -u | tail -1)
  [ -n "$build" ] || { echo "could not find an image build at $base"; exit 1; }
  echo "image build: $build"
  mkdir -p "$ROOT"
  curl -fL "$base/$build/rootfs.tar.xz" -o /userdata/ubuntu-rootfs.tar.xz
  curl -fsSL "$base/$build/SHA256SUMS" -o /userdata/ubuntu-SHA256SUMS
  want=$(awk '$2=="rootfs.tar.xz"{print $1}' /userdata/ubuntu-SHA256SUMS)
  have=$(sha256sum /userdata/ubuntu-rootfs.tar.xz | awk '{print $1}')
  [ -n "$want" ] && [ "$want" = "$have" ] || { echo "checksum mismatch ($have vs $want)"; exit 1; }
  tar -xJf /userdata/ubuntu-rootfs.tar.xz -C "$ROOT"
  rm -f /userdata/ubuntu-rootfs.tar.xz /userdata/ubuntu-SHA256SUMS
else
  echo "already present"
fi

say "2/5 mounts for the chroot"
cat > /userdata/ubuntu-mounts.sh <<'EOF'
#!/bin/bash
umask 022
R=/userdata/ubuntu
for d in proc sys dev dev/pts; do
  grep -q " $R/$d " /proc/mounts && continue
  mkdir -p "$R/$d"
  case $d in proc) mount -t proc proc "$R/proc";; sys) mount -t sysfs sys "$R/sys";;
             dev) mount --bind /dev "$R/dev";; dev/pts) mount -t devpts devpts "$R/dev/pts";; esac
done
# Batocera's resolver can point at a local address; give the chroot real servers.
gw=$(ip route 2>/dev/null | awk '/^default/{print $3; exit}')
rm -f "$R/etc/resolv.conf"
{ [ -n "$gw" ] && echo "nameserver $gw"; echo "nameserver 1.1.1.1"; echo "nameserver 8.8.8.8"; } > "$R/etc/resolv.conf"
mkdir -p "$R/etc/apt/apt.conf.d"
# The board has no IPv6 route but DNS returns IPv6 first: force apt onto IPv4.
echo 'Acquire::Retries "8"; Acquire::http::Timeout "30"; Acquire::ForceIPv4 "true";' > "$R/etc/apt/apt.conf.d/80-retries"
# apt's download helper drops to the _apt user; inside a chroot that often hangs silently.
echo 'APT::Sandbox::User "root";' > "$R/etc/apt/apt.conf.d/81-no-sandbox"
chmod 644 "$R/etc/resolv.conf" "$R/etc/apt/apt.conf.d/80-retries" "$R/etc/apt/apt.conf.d/81-no-sandbox"
EOF
chmod +x /userdata/ubuntu-mounts.sh
/userdata/ubuntu-mounts.sh
IN() { chroot "$ROOT" /usr/bin/env -i HOME=/root PATH=/usr/sbin:/usr/bin:/sbin:/bin DEBIAN_FRONTEND=noninteractive "$@"; }

say "3/5 build tools, Octave, runner dependencies (several minutes)"
# stop apt processes left hanging by an earlier run (they hold apt's lock)
stale=$(ps | grep -E '[a]pt-get|[/]usr/lib/apt/methods|[d]pkg' | awk '{print $1}' || true)
[ -n "$stale" ] && { echo "stopping stale apt: $stale"; kill $stale 2>/dev/null; sleep 3; kill -9 $stale 2>/dev/null || true; }
rm -f "$ROOT/var/lib/apt/lists/lock" "$ROOT/var/lib/dpkg/lock" "$ROOT/var/lib/dpkg/lock-frontend" "$ROOT/var/cache/apt/archives/lock"
IN dpkg --configure -a || true
IN apt-get update -q
for try in 1 2 3; do
  IN apt-get install -y -q --fix-missing --no-install-recommends build-essential git curl ca-certificates sudo \
   octave octave-dev octave-statistics octave-signal libicu74 libkrb5-3 zlib1g liblttng-ust1t64 && break
  [ $try = 3 ] && { echo "apt install failed 3 times"; exit 1; }
  echo "apt install failed (try $try); retrying in 20 s"; sleep 20; IN apt-get update -q || true
done
IN bash -c 'id runner >/dev/null 2>&1 || useradd -m -s /bin/bash runner'

say "4/5 GitHub Actions runner"
ver=$(curl -4 -fsSL https://api.github.com/repos/actions/runner/releases/latest | grep -o '"tag_name": *"v[0-9.]*"' | grep -o '[0-9.]*[0-9]' || true)
[ -n "$ver" ] || { echo "could not read runner version"; exit 1; }
echo "runner $ver"
IN su - runner -c "getent hosts github.com >/dev/null" || { echo "runner user cannot resolve github.com"; ls -l "$ROOT/etc/resolv.conf"; exit 1; }
IN su - runner -c "set -e; mkdir -p actions-runner; cd actions-runner
  [ -x ./config.sh ] || { curl -4 -fsSL -o r.tgz https://github.com/actions/runner/releases/download/v$ver/actions-runner-linux-arm64-$ver.tar.gz && tar xzf r.tgz && rm r.tgz; }
  ./config.sh --unattended --replace --url $REPO_URL --token $RUNNER_TOKEN --name rockpro64 --labels rockpro64,arm64 --work _work"

say "5/5 start now and at every boot"
cat > /userdata/ubuntu-runner-start.sh <<'EOF'
#!/bin/bash
umask 022
# Batocera leaves the four Cortex-A53 cores offline; bring all six online for builds and tests.
for c in /sys/devices/system/cpu/cpu[0-5]/online; do [ -w "$c" ] && echo 1 > "$c" 2>/dev/null; done
/userdata/ubuntu-mounts.sh
ps | grep -v grep | grep -q 'Runner.Listener' && exit 0
chroot /userdata/ubuntu /usr/bin/env -i HOME=/home/runner PATH=/usr/sbin:/usr/bin:/sbin:/bin \
  su - runner -c 'cd actions-runner && nohup ./run.sh >> runner.log 2>&1 &'
EOF
chmod +x /userdata/ubuntu-runner-start.sh
C=/userdata/system/custom.sh
touch "$C"; chmod +x "$C"
if ! grep -q 'kepler-runner' "$C"; then
  [ -s "$C" ] && cp "$C" "$C.before-kepler"
  printf '\n# kepler-runner: start the GitHub Actions runner (remove these 2 lines to disable)\n[ "$1" = start ] && /userdata/ubuntu-runner-start.sh &\n' >> "$C"
fi
/userdata/ubuntu-runner-start.sh
sleep 8
tail -n 5 "$ROOT/home/runner/actions-runner/runner.log" || true
echo; echo "DONE. The runner 'rockpro64' should now show as Idle on GitHub."
