#!/bin/sh
# Generates IKFast's solvers for the arms of typed_cases.hpp, one a kind of
# target, with OpenRAVE 0.9 in Docker (the image the MoveIt IKFast tutorial
# uses), into build/vs_ikfast/typed: <case>.robot.xml from export_openrave,
# <case>.cpp from IKFast, <case>.log its output. Each is given LIMIT seconds
# (default 3 hours); IKFast's search on an arm of no special shape can run
# longer, or fail.
#
# Run from the repository root; then typed_run.sh compiles and compares them.
set -e
T=${T:-build/vs_ikfast/typed}
LIMIT=${LIMIT:-10800}
IMAGE=${IMAGE:-personalrobotics/ros-openrave}
mkdir -p "$T/home"
inc="-Itools/vs_ikfast -Ivarietas_ik/test -Ivarietas_core/include -Ivarietas_codegen/include \
  -Ivarietas_kinematics/include -Ivarietas_ik/include -Ibuild/varietas_ik/kernel_include -I/usr/include/eigen3"
g++ -std=c++17 -O1 -w $inc tools/vs_ikfast/export_openrave.cpp -lgmpxx -lgmp -o "$T/export_openrave"
"$T/export_openrave" "$T" > "$T/cases.txt"
# The header IKFast's sources include, this OpenRAVE's own.
docker run --rm --network none "$IMAGE" cat /usr/lib/python2.7/dist-packages/openravepy/_openravepy_/ikfast.h > "$T/ikfast.h"
here=$(pwd)
while read -r name file kind; do
  [ -n "$ONLY" ] && [ "$ONLY" != "$name" ] && continue
  (
    start=$(date +%s)
    if docker run --rm --network none -u "$(id -u):$(id -g)" -e HOME=/work/home \
        -v "$here/$T:/work" -v "$here/tools/vs_ikfast/generate_ikfast.py:/gen.py:ro" -w /work "$IMAGE" \
        timeout "$LIMIT" python /gen.py "$name.robot.xml" "$kind" "$name.cpp" > "$T/$name.log" 2>&1; then
      echo "$name $kind: generated in $(( $(date +%s) - start )) s"
    else
      echo "$name $kind: no solver after $(( $(date +%s) - start )) s, see $T/$name.log"
    fi
  ) &
done < "$T/cases.txt"
wait
