#!/usr/bin/env bash
# Set up esp-figure on a Linux machine:  bash scripts/setup_linux.sh [VENV_DIR]     (default ~/esp-venv)
# Needs no admin rights and never calls sudo: if a system package is missing it prints the command for you.
# Safe to run again (also after `git pull`): it reuses the venv and repeats the water test.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
venv=${1:-$HOME/esp-venv}

pkg() {   # pkg "apt packages" "dnf packages": the install command for this distribution
    if command -v apt-get >/dev/null; then echo "    sudo apt update && sudo apt install -y $1"
    elif command -v dnf >/dev/null; then echo "    sudo dnf install -y $2"
    else echo "    (install with your package manager; Ubuntu names: $1)"; fi
}
no_python() {
    echo "$1"; pkg python3-venv python3
    echo "Without admin rights: get Python with uv (https://docs.astral.sh/uv/), then run this script again:"
    echo "    uv venv --clear --seed --python 3.12 \"$venv\""
    exit 1
}

# 1. Python and the virtual environment
if [ ! -x "$venv/bin/pip" ]; then
    if [ -d "$venv" ] && [ ! -f "$venv/pyvenv.cfg" ] && [ -n "$(ls -A "$venv")" ]; then
        echo "$venv exists and is not a Python environment; give another folder: bash $0 VENV_DIR"; exit 1
    fi
    py=
    for p in python3 python3.14 python3.13 python3.12 python3.11 python3.10; do
        if command -v $p >/dev/null && $p -c 'import sys; sys.exit(sys.version_info < (3, 10))'; then py=$p; break; fi
    done
    [ -n "$py" ] || no_python "Python 3.10 or newer was not found."
    $py -m venv "$venv" || no_python "$py cannot create virtual environments (message above)."
fi
echo "== Python: $("$venv/bin/python" --version) in $venv"

# 2. The package and its dependencies (editable: a later `git pull` takes effect without reinstalling)
"$venv/bin/pip" install --quiet --disable-pip-version-check --prefer-binary -e "$repo"
echo "== installed: $("$venv/bin/pip" list 2>/dev/null | grep -iE '^(esp-figure|pyscf|rdkit|pyvista|vtk) ' | tr -s ' ' | paste -sd, | sed 's/,/, /g')"

# 3. Water test. calc needs no graphics; render needs EGL or OSMesa, and VTK crashes without a message if both are missing
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT; cd "$tmp"
"$venv/bin/esp-figure" calc O --name water > calc.log 2>&1 || { cat calc.log; echo "== calc FAILED (log above)"; exit 1; }
echo "== calc works ($(grep 'wall time' runs/water/method.txt))"
rc=0; "$venv/bin/esp-figure" render water > render.log 2>&1 || rc=$?
if [ $rc = 0 ] && [ -s runs/water/rwb_esp.png ]; then
    echo "== render works"
else
    tail -5 render.log
    echo "== render FAILED (exit $rc). Libraries the system does not have:"
    "$venv/bin/python" - <<'P'
import ctypes
for lib in ("libEGL.so.1", "libX11.so.6", "libGL.so.1", "libXrender.so.1"):
    try:
        ctypes.CDLL(lib)
    except OSError:
        print("   ", lib)
P
    pkg "libegl1 libgl1 libxrender1" "mesa-libEGL mesa-libGL mesa-dri-drivers libX11 libXrender"
    echo "Without admin rights: calc works here as it is; copy runs/<name>/ to your own computer and render there."
fi

# 4. The machine, and settings that suit it
threads=$(env -u OMP_NUM_THREADS nproc)   # nproc would otherwise report that variable, not the machine
cores=$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)   # physical: hyperthreads don't help DFT
[ "$cores" -ge 1 ] && [ "$cores" -le "$threads" ] || cores=$threads
ram=$(awk '/MemTotal/ {print int($2 / 1024)}' /proc/meminfo)
echo "== machine: $cores cores ($threads threads), $((ram / 1024)) GB RAM, $(df -Ph "$HOME" | awk 'NR == 2 {print $4}') free in $HOME"
command -v nvidia-smi >/dev/null && echo "   (NVIDIA GPU present; esp-figure does not use it)"
cat <<P
Put these in ~/.bashrc (lower them if others share the machine):
    source "$venv/bin/activate"
    export OMP_NUM_THREADS=$cores        # threads per calculation
    export PYSCF_MAX_MEMORY=$((ram * 7 / 10))     # MB; the default of 4000 makes large jobs slow
    export PYSCF_TMPDIR=\$HOME/.cache/esp-scratch   # scratch: a large local disk, not a network drive or /tmp in RAM
P
[ $rc = 0 ]
