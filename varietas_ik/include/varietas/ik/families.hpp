#ifndef VARIETAS_IK_FAMILIES_HPP
#define VARIETAS_IK_FAMILIES_HPP

// Families of configurations at a singular pose. Where two revolute joints'
// axes lie on one line at a configuration, turning one by t and the other by
// -t, or by +t where the axes point opposite ways, moves nothing after them:
// the configurations reaching that pose form a family of one parameter, on
// which only q_a + s q_b is fixed. A wrist with its middle joint at zero or a
// half turn is the commonest case, and it is the one IKFast reports as a
// solution with a free parameter. Two sliding joints along parallel axes form
// one the same way. The solvers return points of such a family; this names
// the family a configuration lies on.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/evaluate.hpp"

namespace varietas {
namespace ik {

// Joints `first` < `second` whose motions cancel along the family: moving
// q_first by t and q_second by -sign * t leaves the pose as it was, so
// q_first + sign * q_second is what the pose fixes.
struct axis_family {
  std::size_t first = 0;
  std::size_t second = 0;
  int sign = 1;
};

// The pairs of joints that form such a family at q: two revolute joints whose
// axes lie on one line, or two prismatic joints along parallel axes, within
// `tolerance` (directions) and `tolerance` times the arm's size (lines).
inline std::vector<axis_family> coincident_axes(const chain<double>& arm, const std::vector<double>& q,
                                                double tolerance = 1e-9) {
  const auto frames = link_frames(arm, q);
  const auto& joints = arm.joints();
  std::vector<vector3<double>> axis, point;
  double size = 1.0;
  for (std::size_t i = 0; i < joints.size(); ++i) {
    // link_frames leads with the base, so joint i's frame is entry i + 1.
    const auto& f = frames[i + 1];
    axis.push_back(f.rotation() * joints[i].axis);
    point.push_back(f.translation());
    size = std::max(size, std::sqrt(point.back()[0] * point.back()[0] + point.back()[1] * point.back()[1] +
                                    point.back()[2] * point.back()[2]));
  }
  const auto cross = [](const vector3<double>& a, const vector3<double>& b) {
    return vector3<double>(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]);
  };
  const auto norm = [](const vector3<double>& v) { return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); };
  std::vector<axis_family> out;
  for (std::size_t a = 0; a < joints.size(); ++a) {
    for (std::size_t b = a + 1; b < joints.size(); ++b) {
      const bool slides = joints[a].type == joint_type::prismatic;
      if (slides != (joints[b].type == joint_type::prismatic) || !joints[a].is_actuated() ||
          !joints[b].is_actuated()) {
        continue;
      }
      if (norm(cross(axis[a], axis[b])) > tolerance) {
        continue;  // not parallel
      }
      const vector3<double> apart(point[b][0] - point[a][0], point[b][1] - point[a][1], point[b][2] - point[a][2]);
      if (!slides && norm(cross(apart, axis[a])) > tolerance * size) {
        continue;  // parallel turns on different lines move the tool differently
      }
      const double along = axis[a][0] * axis[b][0] + axis[a][1] * axis[b][1] + axis[a][2] * axis[b][2];
      out.push_back({a, b, along > 0.0 ? 1 : -1});
    }
  }
  return out;
}

}  // namespace ik
}  // namespace varietas

#endif
