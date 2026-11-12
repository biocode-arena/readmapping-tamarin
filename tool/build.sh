#!/bin/sh
# Builds the mapper binary into mapper/bin (inside this directory).
# -march=x86-64-v2 (SSE4.2 + POPCNT) instead of -march=native: measured to be as
# fast, and safe if the build host and the run host differ.
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$DIR/bin"
CXX="${CXX:-g++}"
if ! "$CXX" -O3 -march=x86-64-v2 -std=c++17 -pthread -o "$DIR/bin/tamarin" "$DIR/src/main.cpp" 2>"$DIR/bin/build.log"; then
    "$CXX" -O2 -std=c++17 -pthread -o "$DIR/bin/tamarin" "$DIR/src/main.cpp"
fi
