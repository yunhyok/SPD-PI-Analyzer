#!/usr/bin/env bash
# Build fparser, CSXCAD and openEMS (C++ only, no GUI, no VTK) into ./opt/openems.
# Usage: bash build_openems.sh   (needs: apt packages listed in README.md, sources in ./src/openEMS-Project)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC="$HERE/src/openEMS-Project"
PREFIX="$HERE/opt/openems"
mkdir -p "$PREFIX" "$HERE/build"
for mod in fparser CSXCAD openEMS; do
  b="$HERE/build/$mod"; mkdir -p "$b"; cd "$b"
  extra=()
  [ "$mod" != fparser ] && extra+=(-DFPARSER_ROOT_DIR="$PREFIX")
  [ "$mod" = openEMS ] && extra+=(-DCSXCAD_ROOT_DIR="$PREFIX")
  cmake "$SRC/$mod" -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_BUILD_TYPE=Release "${extra[@]}"
  nice -n 10 make -j2
  make install
done
echo BUILD_DONE
