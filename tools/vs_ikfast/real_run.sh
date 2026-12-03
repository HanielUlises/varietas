#!/bin/sh
# Compiles each real arm's IKFast solver generate_real.sh made beside varietas
# and asks both the same 2000 random targets (real_bench.cpp); an arm IKFast
# made no solver for is timed for varietas alone.
#
# Run from the repository root after a colcon build of varietas_ik.
T=${T:-build/vs_ikfast/real}
inc="-Itools/vs_ikfast -Ivarietas_ik/test -Ivarietas_core/include -Ivarietas_codegen/include \
  -Ivarietas_kinematics/include -Ivarietas_ik/include -Ibuild/varietas_ik/kernel_include -I/usr/include/eigen3"
while read -r name robot manip kind; do
  [ -n "$ONLY" ] && [ "$ONLY" != "$name" ] && continue
  if [ ! -s "$T/$name.arm" ]; then
    echo "$name: no arm file, see $T/$name.log"
    continue
  fi
  robot_cpp=""
  if [ -s "$T/$name.cpp" ]; then
    robot_cpp="-DROBOT_CPP=\"$(pwd)/$T/$name.cpp\""
  else
    echo "$name, $kind: IKFast made no solver: $(grep -h 'Error' "$T/$name.log" | tail -1)"
  fi
  g++ -std=c++17 -O2 -DNDEBUG -w -DCASE_NAME="\"$name\"" $robot_cpp \
    $inc tools/vs_ikfast/real_bench.cpp -llapack -lgmpxx -lgmp -lpthread -o "$T/$name.bench" &&
    "$T/$name.bench" "$T/$name.arm"
done < "$T/cases.txt"
