#!/bin/sh
# Builds export.cpp against the workspace's sources and writes the paper's
# data into this directory. Run from anywhere, after colcon has built
# varietas_ik once (for the kernel's generated source header). VARIETAS_ROOT, if
# set, names another checkout to build against.
set -e
here=$(cd "$(dirname "$0")" && pwd)
root=${VARIETAS_ROOT:-$(cd "$here/../../.." && pwd)}
build=${TMPDIR:-/tmp}/varietas_paper_export
mkdir -p "$build"
includes=""
for p in varietas_core varietas_codegen varietas_kinematics varietas_ik; do
  includes="$includes -I$root/$p/include"
done
g++ -std=c++17 -O2 -DNDEBUG $includes \
  -I"$(cd "$here/../../.." && pwd)/build/varietas_ik/kernel_include" -I"$root/varietas_ik/test" \
  -I/usr/include/eigen3 "$here/export.cpp" -o "$build/export" -lgmpxx -lgmp
"$build/export" "$here"
