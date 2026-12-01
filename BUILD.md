# Building

ROS 2 Humble or Jazzy, C++17. Eigen and GMP are the only non-ROS dependencies. On Jazzy, read
`jazzy` for `humble` in the package names below.

## Dependencies

```sh
sudo apt install libeigen3-dev libgmp-dev
sudo apt install ros-humble-urdf ros-humble-kdl-parser ros-humble-robot-state-publisher ros-humble-rviz2
```

## Build

```sh
source /opt/ros/humble/setup.bash
colcon build
source install/setup.bash
```

A single package and what it depends on:

```sh
colcon build --packages-up-to varietas_kinematics
```

## Test

```sh
colcon test
colcon test-result --all --verbose
```

```sh
colcon test --packages-select varietas_codegen
```

## Packages

| Package | Contents | Depends on |
|---|---|---|
| `varietas_core` | Orders, polynomials, ideals, quotient algebra, solving | Eigen |
| `varietas_codegen` | Exact rationals and rational functions | `varietas_core`, GMP |
| `varietas_kinematics` | Chains, rationalisation, workspace, singularities | `varietas_core` |
| `varietas_ik` | Inverse kinematics over Q(pose), ready to emit | `varietas_kinematics`, `varietas_codegen` |
| `varietas_urdf` | URDF to exact chain, the audit, and `urdf_codegen` | `varietas_ik`, `urdf` |
| `varietas_demo` | RViz demonstrations, sweep, branches and solve-all | `varietas_urdf`, `rclcpp` |
| `varietas_moveit` | MoveIt kinematics plugin for six-joint arms with a spherical wrist | `varietas_urdf`, `moveit_core` |

`varietas_core`, `varietas_codegen`, `varietas_kinematics` and `varietas_ik` are header-only interface targets.

## Without ROS

The algebra needs no ROS. `varietas_core` needs Eigen; `varietas_codegen` and `varietas_kinematics` additionally need GMP.

```sh
g++ -std=c++17 -O2 example.cpp \
  -Ivarietas_core/include -Ivarietas_codegen/include -Ivarietas_kinematics/include \
  -Ivarietas_ik/include \
  -I/usr/include/eigen3 -lgmpxx -lgmp
```

A header `urdf_codegen` produced needs neither: it includes `<cstddef>` and
`<cstdint>`, plus Eigen when it was emitted with the solver.

```sh
g++ -std=c++17 -O2 consumer.cpp -I. -I/usr/include/eigen3
```

`varietas_urdf`, `varietas_demo` and `varietas_moveit` require ROS. The plugin needs MoveIt
(`sudo apt install ros-humble-moveit-core`), and `rosdep install --from-paths . --ignore-src -y`
installs everything at once.

## Running

```sh
ros2 run varietas_urdf urdf_report <file.urdf> [tip_link] [root_link]
ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> [--tip L] [--root L] [--coords xy|xyz]
ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --decouple   # sweep the base joint out (three joints, no --coords)
ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --reconstruct # three joints with offsets: from fixed poses, checked over Q

# Six joints whose last three axes meet: a header for the full pose.
ros2 run varietas_urdf urdf_codegen <file.urdf> <output.hpp> --wrist

# One pose, solved exactly, orientation included. Up to five joints in practice.
ros2 run varietas_urdf urdf_solve <file.urdf> --xyz X Y Z [--rpy R P Y | --quat X Y Z W]
ros2 run varietas_urdf urdf_solve <file.urdf> --xyz X Y Z --position-only
# Drive a model from the chain recovered from it, and mark the tool pose.
ros2 launch varietas_demo sweep.launch.py urdf:=<file.urdf> period:=12.0

# Draw every configuration the generated solver returns for a moving target.
# The arm is fixed: the header is emitted for it during the build, so urdf:=
# alone will not retarget it.
ros2 launch varietas_demo branches.launch.py period:=24.0

# An arm with pairwise skew axes, which only the reconstruction can solve, drawn
# with every configuration beside a damped least squares iteration.
ros2 launch varietas_demo solve_all.launch.py
```
