#!/bin/bash
# One-shot environment setup for the meltio-meltpool-cfd anchor work on a fresh
# Ubuntu box (validated on Ubuntu 26.04 / WSL2, 2026-08-06). Run as a normal
# user with sudo; idempotent. Mirrors MELTIO.md's containment rules: everything
# lives under ~/meltio-cfd/.
set -euo pipefail

echo "== system packages =="
curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash
sudo DEBIAN_FRONTEND=noninteractive apt-get install -y \
    openfoam2506-default build-essential flex libfl-dev \
    python3-venv python3-pip xvfb libgl1 libxrender1 libosmesa6 git

echo "== workspace =="
mkdir -p ~/meltio-cfd/{cases-run,renders,logs}
cd ~/meltio-cfd
if [ ! -d meltio-meltpool-cfd ]; then
    git clone https://github.com/Machine-Software/meltio-meltpool-cfd.git
fi

echo "== solver build =="
cd ~/meltio-cfd/meltio-meltpool-cfd
# OpenFOAM's bashrc is not `set -u`-safe (WM_PROJECT_DIR unbound) — relax around it.
set +u
# shellcheck disable=SC1091
source /usr/lib/openfoam/openfoam2506/etc/bashrc || true
set -u
export WM_NCOMPPROCS="$(nproc)"
./Allwmake > ~/meltio-cfd/logs/allwmake.log 2>&1
tail -3 ~/meltio-cfd/logs/allwmake.log

echo "== viz venv =="
python3 -m venv ~/meltio-cfd/viz-venv
~/meltio-cfd/viz-venv/bin/pip install -q "pyvista[jupyter]" imageio numpy

echo "== smoke test (wire + 9-beam ring, ~40 steps) =="
cd ~/meltio-cfd/meltio-meltpool-cfd
rm -rf ~/meltio-cfd/cases-run/setup-smoke
python3 tools/make_case.py cases/examples/ring-dwell.json \
    ~/meltio-cfd/cases-run/setup-smoke --mesh-um 100 --track-mm 0.001 \
    --np 4 --wire-stub --smoke
cd ~/meltio-cfd/cases-run/setup-smoke
blockMesh > log.blockMesh 2>&1
cp -r initial 0
setFields > log.setFields 2>&1
decomposePar > log.decomposePar 2>&1
mpirun -np 4 laserbeamFoam -parallel > log.laserbeamFoam 2>&1
echo "smoke exit: $? (0 = environment ready)"
