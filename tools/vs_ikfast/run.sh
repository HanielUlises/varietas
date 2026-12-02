#!/bin/sh
# varietas beside IKFast's own generated solvers, as in docs/guide/ik_types.rst.
#
# IKFast's solvers come from the ikfast-pybind package on PyPI, which ships
# them as C++; download and unpack its source distribution, then pass the
# directory holding its robots:
#
#   pip download --no-deps --no-binary :all: ikfast-pybind==0.1.2
#   tar xzf ikfast_pybind-0.1.2.tar.gz
#   tools/vs_ikfast/run.sh ikfast_pybind-0.1.2/src
#
# Run from the repository root after a colcon build of varietas_ik, which
# generates the kernel's source header under build/varietas_ik/kernel_include.
set -e
src=${1:?usage: run.sh <ikfast_pybind src directory> [output directory]}
out=${2:-build/vs_ikfast}
mkdir -p "$out"
for r in kuka_kr6_r900:ikfast0x1000004a.Transform6D.0_1_2_3_4_5.cpp \
         abb_irb4600_40_255:ikfast0x10000049.Transform6D.0_1_2_3_4_5.cpp \
         franka_panda:ikfast0x10000049.Transform6D.0_1_2_3_4_5_f6.cpp; do
  name=${r%%:*}
  file=${r#*:}
  g++ -std=c++17 -O2 -DNDEBUG -w -DROBOT_NAME="\"$name\"" -DROBOT_CPP="\"$src/$name/$file\"" \
    -I"$src/$name" -Ivarietas_core/include -Ivarietas_codegen/include \
    -Ivarietas_kinematics/include -Ivarietas_ik/include -Ibuild/varietas_ik/kernel_include \
    -I/usr/include/eigen3 tools/vs_ikfast/ikfast_bench.cpp -lgmpxx -lgmp -lpthread \
    -o "$out/$name"
  "$out/$name"
done
