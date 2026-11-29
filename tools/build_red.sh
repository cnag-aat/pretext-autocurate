#!/usr/bin/env bash
# Build Red from source and install it. Girgis, H.Z. (2015) BMC Bioinformatics 16, 227,
# https://pmc.ncbi.nlm.nih.gov/articles/PMC4513396/ ; https://github.com/BioinformaticsToolsmith/Red
# Bioconda has no osx-arm64 build of Red; this gives a native one, which finds the
# same repeats as bioconda's x86 build and runs faster than it does under Rosetta.
#
#   tools/build_red.sh [PREFIX]    # installs PREFIX/bin/Red; default $CONDA_PREFIX
#
# Needs git, make and GNU g++ >= 8 with OpenMP (on macOS: brew install gcc). Set CXX to pick a
# compiler; otherwise the newest g++-N on PATH, then g++, is used. Apple clang has no OpenMP.
set -euo pipefail

RED_REPO=https://github.com/BioinformaticsToolsmith/Red.git
RED_COMMIT=8fce7b1b7ac724ad92d723318008e06f984f20d7   # 2018-09-10, = bioconda red 2018.09.10

prefix=${1:-${CONDA_PREFIX:-}}
if [[ -z "$prefix" ]]; then
    echo "usage: $0 PREFIX   (or activate a conda env)" >&2
    exit 2
fi

if [[ -z "${CXX:-}" ]]; then
    CXX=$(compgen -c g++- | grep -E '^g\+\+-[0-9]+$' | sort -t- -k2 -n | tail -1 || true)
    CXX=${CXX:-g++}
fi
if ! "$CXX" --version 2>/dev/null | grep -qiE 'gcc|g\+\+'; then
    echo "$CXX is not GNU g++ (Red needs OpenMP). Install gcc or set CXX." >&2
    exit 1
fi

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
git clone -q "$RED_REPO" "$work/Red"
git -C "$work/Red" checkout -q "$RED_COMMIT"
log="$work/build.log"
if ! { make -C "$work/Red/src_2.0" bin &&
       make -C "$work/Red/src_2.0" -j"$(getconf _NPROCESSORS_ONLN)" CXX="$CXX"; } >"$log" 2>&1; then
    cat "$log" >&2
    echo "Red build failed (log above)" >&2
    exit 1
fi
mkdir -p "$prefix/bin"
install -m 755 "$work/Red/bin/Red" "$prefix/bin/Red"
echo "installed $prefix/bin/Red (built with $CXX)"
