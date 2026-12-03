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

// The constants for the arm, or nothing if it does not have the shape. With
// `offset`, a fifth and sixth axis that do not meet are taken too, C then the
// point of the sixth nearest the fifth: the closed form solves the first and
// fifth joints together, and a target where they are degenerate finds
// nothing, so this is for a caller with a route behind it.
inline std::optional<six_r_kernel::parallel_arm> shape(const chain<rational>& arm, bool reversed,
                                                       bool offset = false) {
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
  vector3<rational> c = p4 + s * w[4];
  const bool meets = cross(c - p5, w[5]).is_zero();
  if (!meets) {
    if (!offset) {
      return std::nullopt;
    }
    const rational t = dot(cross(p5 - p4, w[4]), normal) / dot(normal, normal);
    c = p5 + t * w[5];
  }
  six_r_kernel::parallel_arm pa;
  pa.reversed = reversed;
  pa.meets = meets;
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

// The closed form with a spherical wrist that six joints admit, taken as
// they are: their last three axes meeting, and before them a shoulder pair,
// two parallel axes across the first, any other three turns, or a slide
// along the first turn's axis and a second turn. Exact, at the zero
// configuration.
inline six_r_kernel::closed_shape closed_shape_of(const chain<rational>& six) {
  using parallel_detail::cross;
  using parallel_detail::dot;
  using shape = six_r_kernel::closed_shape;
  if (six.joints().size() != 6) {
    return shape::none;
  }
  std::vector<vector3<rational>> w, p;
  rigid_transform<rational> f = rigid_transform<rational>::identity();
  // A slide may come first, along the first turn's axis; every other joint
  // turns.
  for (std::size_t i = 0; i < 6; ++i) {
    const auto& j = six.joints()[i];
    if (j.type != joint_type::revolute && !(i == 0 && j.type == joint_type::prismatic)) {
      return shape::none;
    }
    f = f * j.origin;
    w.push_back(f.rotation() * j.axis);
    p.push_back(f.translation());
  }
  const bool slides = six.joints()[0].type == joint_type::prismatic;
  // Where axes i and j meet, if they do and are not parallel.
  const auto meet = [&](std::size_t i, std::size_t j) -> std::optional<vector3<rational>> {
    const auto n = cross(w[i], w[j]);
    if (n.is_zero() || dot(p[j] - p[i], n) != 0) {
      return std::nullopt;
    }
    const rational t = dot(cross(p[j] - p[i], w[j]), n) / dot(n, n);
    return p[i] + t * w[i];
  };
  const auto c = meet(3, 4), c5 = meet(4, 5);
  if (!c || !c5 || *c != *c5 || cross(*c - p[2], w[2]).is_zero()) {
    return shape::none;
  }
  if (slides) {
    // The slide along the first turn's axis, and the second turn's axis not
    // that one, or it would not move the centre's distance from it.
    const bool along = cross(w[0], w[1]).is_zero();
    const bool same_axis = cross(w[1], w[2]).is_zero() && cross(p[2] - p[1], w[1]).is_zero();
    return along && !same_axis ? shape::slide_pair : shape::none;
  }
  if (const auto s = meet(0, 1); s && !cross(*s - p[2], w[2]).is_zero()) {
    return shape::shoulder_pair;
  }
  if (cross(w[1], w[2]).is_zero() && !cross(w[0], w[1]).is_zero() &&
      !cross(p[2] - p[1], w[1]).is_zero()) {
    return shape::parallel_pair;
  }
  // Any other three turns before the wrist, by Pieper's quartic, unless the
  // first two axes meet on the third (the shoulder pair's degenerate case),
  // coincide, or all three are parallel: then the wrist centre is not placed
  // by the three at finitely many angles.
  const bool parallel01 = cross(w[0], w[1]).is_zero();
  if (!meet(0, 1) && !(parallel01 && cross(p[1] - p[0], w[0]).is_zero()) &&
      !(parallel01 && cross(w[1], w[2]).is_zero())) {
    return shape::general_arm;
  }
  return shape::none;
}

// What a closed shape is, for logs and descriptions.
inline std::string closed_shape_name(six_r_kernel::closed_shape shape) {
  using s = six_r_kernel::closed_shape;
  switch (shape) {
    case s::shoulder_pair: return "closed form for a shoulder pair and a wrist";
    case s::parallel_pair: return "closed form for two parallel axes and a wrist";
    case s::general_arm: return "closed form for three turns and a wrist, by a quartic";
    case s::slide_pair: return "closed form for a slide along a turn's axis, a turn and a wrist";
    default: return "no closed form";
  }
}

// The closed form's constants for the arm, either way round, or nothing.
inline std::optional<six_r_kernel::parallel_arm> parallel_form(const chain<rational>& robot,
                                                               bool offset = false) {
  const chain<rational> folded = robot.fold_fixed_joints();
  if (folded.joints().size() != 6) {
    return std::nullopt;
  }
  if (auto forward = parallel_detail::shape(folded, false, offset)) {
    return forward;
  }
  return parallel_detail::shape(parallel_detail::reversed(folded), true, offset);
}

}  // namespace ik
}  // namespace varietas

#endif
