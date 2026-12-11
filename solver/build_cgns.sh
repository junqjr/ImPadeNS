#!/bin/bash
# Builds the CGNS library used by the solvers (64-bit, Fortran, HDF5) with the
# Intel compilers, into <repo>/libs/cgns-intel (the default CGNS_DIR of the
# makefiles). Run on a login node after loading the compiler modules, e.g. on
# Jean Zay:
#   module purge; module load intel-oneapi-all/2025.1.2 hdf5/1.12.0 cmake
#   bash solver/build_cgns.sh
#
#   HDF5_DIR     HDF5 installation (lib/libhdf5.so, include/hdf5.h); default
#                $HDF5_ROOT, or the prefix of h5dump of a loaded hdf5 module.
#                Serial HDF5 is enough.
#   CGNS_VERSION default 4.4.0
#   CGNS_SRC     an already downloaded CGNS-<version>.tar.gz or source folder,
#                if the machine cannot reach github.com
#   PREFIX       install folder (default <repo>/libs/cgns-intel)
#   CC, FC       compilers (default icx, ifx)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
VER=${CGNS_VERSION:-4.4.0}
PREFIX=${PREFIX:-$ROOT/libs/cgns-intel}
HDF5=${HDF5_DIR:-${HDF5_ROOT:-}}
if [ -z "$HDF5" ] && command -v h5dump > /dev/null; then
    HDF5=$(dirname "$(dirname "$(command -v h5dump)")")
fi
[ -n "$HDF5" ] && [ -e "$HDF5/include/hdf5.h" ] || {
    echo "set HDF5_DIR to an HDF5 installation (with include/hdf5.h)"; exit 1; }
export CC=${CC:-icx} FC=${FC:-ifx}
command -v cmake > /dev/null || { echo "cmake not found (module load cmake)"; exit 1; }

WORK=$(mktemp -d "${TMPDIR:-/tmp}/cgns-build.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"
if [ -n "${CGNS_SRC:-}" ] && [ -d "$CGNS_SRC" ]; then
    SRC=$CGNS_SRC
else
    tarball=${CGNS_SRC:-}
    if [ -z "$tarball" ]; then
        tarball=$WORK/cgns.tar.gz
        if ! curl -fsSL -o "$tarball" "https://github.com/CGNS/CGNS/archive/refs/tags/v$VER.tar.gz"; then
            tarball=
            git clone -q --depth 1 -b "v$VER" https://github.com/CGNS/CGNS.git "$WORK/CGNS-git" || {
                echo "download failed: get CGNS v$VER elsewhere and set CGNS_SRC"; exit 1; }
        fi
    fi
    [ -n "$tarball" ] && tar xzf "$tarball"
    SRC=$(ls -d "$WORK"/CGNS-* | head -1)
fi

cmake -S "$SRC" -B build \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCGNS_ENABLE_FORTRAN=ON \
    -DCGNS_ENABLE_64BIT=ON \
    -DCGNS_ENABLE_HDF5=ON \
    -DHDF5_ROOT="$HDF5" \
    -DCGNS_BUILD_SHARED=ON \
    -DCGNS_ENABLE_TESTS=OFF \
    -DCGNS_BUILD_CGNSTOOLS=OFF
cmake --build build -j 8
cmake --install build
echo
echo "CGNS $VER installed in $PREFIX (HDF5: $HDF5)"
echo "build the solvers with:  make -C solver/rome HDF5_DIR=$HDF5"
echo "                         make -C solver_legacy/rome HDF5_DIR=$HDF5"
