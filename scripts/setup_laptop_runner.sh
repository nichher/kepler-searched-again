#!/usr/bin/env bash
# Sets up this Ubuntu machine (WSL on the laptop, or a cloud VM) as a self-hosted GitHub Actions runner
# for nichher/kepler-searched-again, running as a systemd service so it survives restarts.
# Laptop:      bash setup_laptop_runner.sh                     (labels laptop,wsl,cpu)
# Oracle VM:   RUNNER_LABELS=oracle,cpu bash setup_laptop_runner.sh
# It will ask for the registration token: copy it from
#   GitHub repo -> Settings -> Actions -> Runners -> New self-hosted runner
# (the long string after --token). Paste it only into this terminal, never into chat.
set -euo pipefail
RUNNER_LABELS=${RUNNER_LABELS:-laptop,wsl,cpu}
REPO_URL=https://github.com/nichher/kepler-searched-again
DIR="$HOME/actions-runner"

echo "== 1/5 systemd check"
if [ "$(ps -p 1 -o comm=)" != systemd ]; then
  echo "systemd is off in this WSL. Enabling it; then run in PowerShell:  wsl --shutdown"
  echo "and run this script again."
  printf '[boot]\nsystemd=true\n' | sudo tee /etc/wsl.conf >/dev/null
  exit 1
fi

echo "== 2/5 packages (Octave, compilers, Python libs)"
sudo apt-get update -qq
OCTDEV=octave-dev; apt-cache show octave-dev >/dev/null 2>&1 || OCTDEV=liboctave-dev   # name differs by Ubuntu version
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
  git curl jq bc build-essential octave $OCTDEV octave-statistics octave-signal \
  python3 python3-numpy python3-astropy python3-scipy

echo "== 3/5 download the runner"
mkdir -p "$DIR" && cd "$DIR"
if [ ! -x ./config.sh ]; then
  V=$(curl -fsSL https://api.github.com/repos/actions/runner/releases/latest | jq -r .tag_name | sed 's/^v//')
  curl -fsSLo runner.tgz "https://github.com/actions/runner/releases/download/v$V/actions-runner-linux-x64-$V.tar.gz"
  tar xzf runner.tgz && rm runner.tgz
fi

echo "== 4/5 register (paste the token from the GitHub 'New self-hosted runner' page)"
read -rsp "Registration token: " TOKEN; echo
./config.sh --unattended --url "$REPO_URL" --token "$TOKEN" \
  --name "${RUNNER_LABELS%%,*}-$(hostname)" --labels "${RUNNER_LABELS:-laptop,wsl,cpu}" --work _work --replace
unset TOKEN

echo "== 5/5 install as a service"
sudo ./svc.sh install "$USER"
sudo ./svc.sh start
sudo ./svc.sh status | head -5
echo
echo "Done. Cores: $(nproc), RAM: $(free -g | awk '/Mem/{print $2}') GB."
echo "Check GitHub -> Settings -> Actions -> Runners: '${RUNNER_LABELS%%,*}-$(hostname)' should show Idle."
