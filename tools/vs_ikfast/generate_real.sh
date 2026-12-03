#!/bin/sh
# Generates IKFast's solvers for arms of real robots OpenRAVE ships, each for
# the kind of target its users would ask of it, into build/vs_ikfast/real:
# <case>.cpp from IKFast, <case>.arm the arm as OpenRAVE holds it
# (real_arms.py), <case>.log. Each is given LIMIT seconds (default 3 hours).
# IMAGE picks the OpenRAVE image, as in generate_typed.sh.
#
# Run from the repository root; then real_run.sh compiles and compares them.
set -e
T=${T:-build/vs_ikfast/real}
LIMIT=${LIMIT:-10800}
IMAGE=${IMAGE:-personalrobotics/ros-openrave}
mkdir -p "$T/home"
docker run --rm --network none "$IMAGE" cat /usr/lib/python2.7/dist-packages/openravepy/_openravepy_/ikfast.h > "$T/ikfast.h"
here=$(pwd)
# case, robot file, manipulator, kind
cat > "$T/cases.txt" <<'EOF'
youbot kuka-youbot.zae arm TranslationDirection5D
katana neuronics-katana.zae arm TranslationDirection5D
puma pumaarm.zae arm_nogripper Transform6D
hironx_arm kawada-hironx.zae rightarm Transform6D
pa10 mitsubishi-pa10.zae arm_nogripper Transform6D
wam barrettwam.robot.xml arm Transform6D
lwa3 schunk-lwa3.zae arm_nogripper Transform6D
pr2_arm pr2-beta-static.zae rightarm Transform6D
pr2_arm_torso pr2-beta-static.zae rightarm_torso Transform6D
hironx_head kawada-hironx.zae head Lookat3D
pr2_head pr2-beta-static.zae head Lookat3D
EOF
while read -r name robot manip kind; do
  [ -n "$ONLY" ] && [ "$ONLY" != "$name" ] && continue
  (
    start=$(date +%s)
    if docker run --rm --network none -u "$(id -u):$(id -g)" -e HOME=/work/home -w /tmp \
        -v "$here/$T:/work" -v "$here/tools/vs_ikfast/real_arms.py:/real_arms.py:ro" "$IMAGE" \
        timeout "$LIMIT" python /real_arms.py "$robot" "$manip" "$kind" "/work/$name" > "$T/$name.log" 2>&1; then
      echo "$name $kind: generated in $(( $(date +%s) - start )) s"
    else
      echo "$name $kind: no solver after $(( $(date +%s) - start )) s, see $T/$name.log"
    fi
  ) &
done < "$T/cases.txt"
wait
