#ifndef VARIETAS_IK_PARALLEL_6R_HPP
#define VARIETAS_IK_PARALLEL_6R_HPP

#include <array>
#include <cstddef>
#include <optional>
#include <string>

#include "varietas/codegen/rational.hpp"
#include "varietas/ik/general_6r.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rigid_transform.hpp"

// The closed form for an arm whose second, third and fourth axes are parallel
// and whose fifth and sixth meet (six_r_kernel::solve_parallel): the shape of
// the arms Universal Robots build. Whether an arm has it is decided here over
// Q, on the exact chain, and so are the constants the closed form needs; the
// mirror of the shape is the arm taken from its tool.
namespace varietas {
namespace ik {

namespace parallel_detail {

inline rational dot(const vector3<rational>& a, const vector3<rational>& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline vector3<rational> cross(const vector3<rational>& a, const vector3<rational>& b) {
  return vector3<rational>(a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                           a[0] * b[1] - a[1] * b[0]);
}

// The constants for the arm, or nothing if it does not have the shape.
inline std::optional<six_r_kernel::parallel_arm> shape(const chain<rational>& arm, bool reversed) {
  if (arm.joints().size() != 6) {
    return std::nullopt;
  }
  for (const auto& j : arm.joints()) {
    if (j.type != joint_type::revolute) {
      return std::nullopt;
    }
  }
  std::array<rigid_transform<rational>, 6> frame;
  rigid_transform<rational> running = rigid_transform<rational>::identity();
  std::array<vector3<rational>, 6> w;
  for (std::size_t i = 0; i < 6; ++i) {
    running = running * arm.joints()[i].origin;
    frame[i] = running;
    w[i] = running.rotation() * arm.joints()[i].axis;
  }
  const auto parallel = [](const vector3<rational>& a, const vector3<rational>& b) {
    return cross(a, b).is_zero();
  };
  if (!parallel(w[1], w[2]) || !parallel(w[2], w[3]) || parallel(w[0], w[1]) ||
      parallel(w[4], w[1]) || parallel(w[4], w[5])) {
    return std::nullopt;
  }
  // Where the fifth and sixth axes meet, exactly, if they do.
  const vector3<rational> p4 = frame[4].translation(), p5 = frame[5].translation();
  const vector3<rational> normal = cross(w[4], w[5]);
  const rational s = dot(cross(p5 - p4, w[5]), normal) / dot(normal, normal);
  const vector3<rational> c = p4 + s * w[4];
  if (!cross(c - p5, w[5]).is_zero()) {
    return std::nullopt;
  }
  six_r_kernel::parallel_arm pa;
  pa.reversed = reversed;
  const auto in_frame = [](const rigid_transform<rational>& f, const vector3<rational>& point) {
    return f.inverse().apply(point);
  };
  const vector3<rational> n = frame[0].rotation().transpose() * w[1];
  const vector3<rational> c5 = in_frame(frame[4], c);
  const vector3<rational> c6 = in_frame(frame[5], c);
  const rational kappa = dot(n, in_frame(frame[0], c));
  const rational sign4 = dot(n, frame[0].rotation().transpose() * w[3]);
  for (std::size_t i = 0; i < 3; ++i) {
    pa.n[i] = n[i].get_d();
    pa.c5[i] = c5[i].get_d();
    pa.c6[i] = c6[i].get_d();
  }
  pa.kappa = kappa.get_d();
  pa.sign4 = sign4.get_d();
  pa.arm = kernel_arm(arm);
  return pa;
}

// The arm taken from its tool, as a chain: the loop of six_r::loop_of.
inline chain<rational> reversed(const chain<rational>& folded) {
  const auto l = six_r::loop_of(folded, true);
  chain<rational> out(folded.name() + "_reversed");
  for (std::size_t i = 0; i < 6; ++i) {
    out.add_joint(revolute_joint<rational>(folded.joints()[5 - i].name, l.axis[i], l.origin[i]));
  }
  out.set_tool(l.tool);
  return out;
}

}  // namespace parallel_detail

// The closed form's constants for the arm, either way round, or nothing.
inline std::optional<six_r_kernel::parallel_arm> parallel_form(const chain<rational>& robot) {
  const chain<rational> folded = robot.fold_fixed_joints();
  if (folded.joints().size() != 6) {
    return std::nullopt;
  }
  if (auto forward = parallel_detail::shape(folded, false)) {
    return forward;
  }
  return parallel_detail::shape(parallel_detail::reversed(folded), true);
}

}  // namespace ik
}  // namespace varietas

#endif
