#!/bin/sh
# Ferrite build step.  Compiles the mapper inside this directory.
set -e
here=$(cd "$(dirname "$0")" && pwd)
CXX=${CXX:-g++}
# x86-64-v2 gives POPCNT/SSE4.2 and runs on anything from 2009 onwards; fall
# back to a plain build if the compiler or the host does not take it.
if "$CXX" -std=c++17 -O3 -funroll-loops -fno-math-errno -pthread \
      -march=x86-64-v2 -o "$here/ferrite" \
      "$here/src/main.cpp" "$here/src/index.cpp" 2>"$here/build.log"; then
  echo "ferrite built (x86-64-v2)"
else
  echo "x86-64-v2 build failed, building without -march" >&2
  "$CXX" -std=c++17 -O3 -funroll-loops -fno-math-errno -pthread \
      -o "$here/ferrite" "$here/src/main.cpp" "$here/src/index.cpp"
  echo "ferrite built (generic)"
fi
