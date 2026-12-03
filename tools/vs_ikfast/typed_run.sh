#!/bin/sh
# Compiles each IKFast solver generate_typed.sh made beside varietas, and asks
# both the same 2000 random targets of the case's kind (typed_bench.cpp). A
# case IKFast made no solver for is reported as such.
#
# Run from the repository root after a colcon build of varietas_ik.
T=${T:-build/vs_ikfast/typed}
inc="-Itools/vs_ikfast -Ivarietas_ik/test -Ivarietas_core/include -Ivarietas_codegen/include \
  -Ivarietas_kinematics/include -Ivarietas_ik/include -Ibuild/varietas_ik/kernel_include -I/usr/include/eigen3"
while read -r name file kind; do
  [ -n "$ONLY" ] && [ "$ONLY" != "$name" ] && continue
  robot=""
  if [ -s "$T/$name.cpp" ]; then
    robot="-DROBOT_CPP=\"$(pwd)/$T/$name.cpp\""
  else
    echo "$name, $kind: IKFast made no solver: $(grep -h 'Error' "$T/$name.log" | tail -1)"
  fi
  g++ -std=c++17 -O2 -DNDEBUG -w -DCASE_NAME="\"$name\"" $robot \
    $inc tools/vs_ikfast/typed_bench.cpp -llapack -lgmpxx -lgmp -lpthread -o "$T/$name.bench" &&
    "$T/$name.bench"
done < "$T/cases.txt"
