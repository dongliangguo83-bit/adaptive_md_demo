#!/usr/bin/env bash
# ============================================================================
# AdaptiveMD demo project -- environment setup
#
#   bash setup.sh            # full setup (python env + MongoDB)
#   bash setup.sh --skip-mongo
#
# What it does:
#   1. creates a virtualenv (`.venv`) and installs the dependencies
#   2. installs the patched AdaptiveMD framework from ./framework
#   3. makes sure a MongoDB server is available on localhost:27017
#      (uses an existing mongod, a conda-forge package, or the official
#       MongoDB tarball)
# ============================================================================
set -euo pipefail
cd "$(dirname "$0")"

SKIP_MONGO=0
[ "${1:-}" = "--skip-mongo" ] && SKIP_MONGO=1

PYTHON="${PYTHON:-python3}"
VENV=".venv"

# ---------------------------------------------------------------------------
echo "==> [1/3] python environment ($VENV)"
# ---------------------------------------------------------------------------
if [ ! -x "$VENV/bin/python" ]; then
    "$PYTHON" -m venv "$VENV"
fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python - <<'EOF'
import sys
v = sys.version_info
print('  python %d.%d.%d' % (v.major, v.minor, v.micro))
if v >= (3, 13):
    print('  WARNING: OpenMM/PyEMMA wheels for Python >= 3.13 may be '
          'unavailable; 3.10-3.12 are recommended.')
EOF
pip install --upgrade pip wheel -q
pip install -r requirements.txt
pip install -e ./framework
echo "  adaptivemd import check:"
python -c "import adaptivemd; from adaptivemd.engine.openmm import OpenMMEngine; from adaptivemd.analysis.pyemma import PyEMMAAnalysis; print('  OK ->', adaptivemd.__version__)"

# ---------------------------------------------------------------------------
# PyEMMA ships no wheels on PyPI (source build). Its C extensions need
# pybind11 + mdtraj + deeptime, and its bundled versioneer breaks on
# Python >= 3.12 (removed configparser.SafeConfigParser / readfp), so we
# download the sdist, patch versioneer if needed, and build in-place.
# ---------------------------------------------------------------------------
if python -c "import pyemma" >/dev/null 2>&1; then
    echo "  pyemma already installed"
else
    pip install pybind11 cython setuptools -q
    tmp=$(mktemp -d)
    url=$(curl -s https://pypi.org/pypi/pyemma/json | python -c \
        "import json,sys; d=json.load(sys.stdin); print([u['url'] for u in d['urls'] if u['packagetype']=='sdist'][0])")
    curl -fsSL "$url" -o "$tmp/pyemma.tgz"
    tar xzf "$tmp/pyemma.tgz" -C "$tmp"
    pkg=$(ls -d "$tmp"/pyEMMA-* "$tmp"/pyemma-* 2>/dev/null | head -1)
    sed -i 's/configparser\.SafeConfigParser()/configparser.ConfigParser()/g' "$pkg/versioneer.py"
    sed -i 's/\.readfp(/.read_file(/g' "$pkg/versioneer.py"
    pip install --no-build-isolation "$pkg"
    rm -rf "$tmp"
fi
python -c "import pyemma; print('  pyemma OK ->', pyemma.__version__)"

# ---------------------------------------------------------------------------
echo "==> [2/3] optional extras (mdconvert CLI check)"
# ---------------------------------------------------------------------------
if command -v mdconvert >/dev/null 2>&1 || [ -x "$VENV/bin/mdconvert" ]; then
    echo "  mdconvert available (provided by mdtraj)"
else
    echo "  WARNING: mdconvert not found on PATH - adaptive frame extraction"
    echo "           will fail. Re-install mdtraj into this venv."
fi

# ---------------------------------------------------------------------------
echo "==> [3/3] MongoDB on localhost:27017"
# ---------------------------------------------------------------------------
if [ "$SKIP_MONGO" = "1" ]; then
    echo "  skipped (--skip-mongo)"
    exit 0
fi

MONGO_DATA_DIR="${MONGO_DATA_DIR:-$HOME/admd/mongo-data}"
MONGO_LOG="$HOME/admd/mongo.log"

mongo_up() {
    (exec 3<>/dev/tcp/127.0.0.1/27017) 2>/dev/null && exec 3>&- && return 0
    return 1
}

if mongo_up; then
    echo "  MongoDB already listening on 27017 - nothing to do."
    exit 0
fi

# --- option A: conda-forge --------------------------------------------------
if command -v conda >/dev/null 2>&1; then
    echo "  using conda-forge mongodb-server ..."
    conda create -y -q -n admd-mongo -c conda-forge mongodb-server
    conda run -n admd-mongo --no-capture-output bash -c '
        mkdir -p '"$MONGO_DATA_DIR"'
        mongod --dbpath '"$MONGO_DATA_DIR"' --fork --logpath '"$MONGO_LOG"'
    '
fi

# --- option B: official tarball ----------------------------------------------
if ! mongo_up; then
    if command -v mongod >/dev/null 2>&1; then
        echo "  starting existing mongod ..."
        mkdir -p "$MONGO_DATA_DIR"
        mongod --dbpath "$MONGO_DATA_DIR" --fork --logpath "$MONGO_LOG"
    else
        echo "  downloading official MongoDB 8.0 tarball (this is ~120 MB) ..."
        ARCH=$(uname -m)
        case "$(uname -s)" in
            Linux)
                case "$ARCH" in
                    x86_64)  OSARCH="linux-x86_64-debian12" ;;
                    aarch64) OSARCH="linux-aarch64-ubuntu2204" ;;
                    *) echo "  no tarball for arch $ARCH - install MongoDB manually"; exit 1 ;;
                esac
                URL="https://fastdl.mongodb.org/linux/mongodb-${OSARCH}-8.0.12.tgz"
                ;;
            Darwin)
                echo "  macOS: brew install mongodb-community && brew services start mongodb-community"
                exit 1
                ;;
            *) echo "  unsupported platform - install MongoDB manually"; exit 1 ;;
        esac
        TARBALL=$(mktemp -d)/mongo.tgz
        curl -fsSL "$URL" -o "$TARBALL"
        MONGO_BIN="$HOME/.local/mongodb"
        mkdir -p "$MONGO_BIN"
        tar -xzf "$TARBALL" -C "$MONGO_BIN" --strip-components=1
        rm -rf "$(dirname "$TARBALL")"
        mkdir -p "$MONGO_DATA_DIR"
        echo "  starting mongod from $MONGO_BIN ..."
        "$MONGO_BIN/bin/mongod" --dbpath "$MONGO_DATA_DIR" \
            --fork --logpath "$MONGO_LOG"
    fi
fi

if mongo_up; then
    echo "  MongoDB is up (data: $MONGO_DATA_DIR, log: $MONGO_LOG)"
else
    echo "  ERROR: could not start MongoDB - please start it manually"
    exit 1
fi

echo
echo "All set. Next steps:"
echo "  source $VENV/bin/activate"
echo "  python 1_setup_project.py"
echo "  python 3_run.py"
