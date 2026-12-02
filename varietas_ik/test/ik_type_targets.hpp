#ifndef VARIETAS_IK_TEST_IK_TYPE_TARGETS_HPP
#define VARIETAS_IK_TEST_IK_TYPE_TARGETS_HPP

// What the tests of IKFast's kinds of target share: the target a pose of the
// tool strikes, for each kind, and how far a pose is from striking one, by the
// library's own forward kinematics; and the arms those tests use besides the
// ones in arms.hpp.

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "varietas/ik/ik_types.hpp"
#include "varietas/kinematics/evaluate.hpp"

namespace ik_type_targets {

using varietas::chain;
using varietas::make_rational;
using varietas::rational;
using varietas::ik::ik_target;
using varietas::ik::ik_type;
using vec = std::array<double, 3>;
inline constexpr double pi = 3.14159265358979323846;

inline chain<rational> first(const chain<rational>& c, std::size_t n) {
  chain<rational> out(c.name() + "_" + std::to_string(n));
  for (std::size_t i = 0; i < n; ++i) {
    out.add_joint(c.joints()[i]);
  }
  out.set_tool(c.tool());
  return out;
}

// A SCARA: two turns about one axis, a slide along it, a turn about it, with
// the tool's x as its direction; `axes` permutes which world axis is up.
inline chain<rational> scara(std::array<std::size_t, 3> axes) {
  const auto r = [](long n, long d) { return make_rational(n, d); };
  const auto v = [&](rational a, rational b, rational c) {
    varietas::vector3<rational> out;
    out[axes[0]] = a;
    out[axes[1]] = b;
    out[axes[2]] = c;
    return out;
  };
  const auto at = [](const varietas::vector3<rational>& t) {
    return varietas::rigid_transform<rational>::translation_only(t);
  };
  // A rotation taking the tool's frame along the permuted axes.
  varietas::matrix3<rational> frame;
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      frame(i, j) = axes[j] == i ? rational(1) : rational(0);
    }
  }
  const rational zero(0), one(1);
  chain<rational> robot("scara");
  robot.add_joint(varietas::revolute_joint<rational>("j1", v(zero, zero, one), at(v(zero, zero, r(1, 2)))));
  robot.add_joint(varietas::revolute_joint<rational>("j2", v(zero, zero, one), at(v(r(2, 5), zero, zero))));
  robot.add_joint(varietas::prismatic_joint<rational>("j3", v(zero, zero, -one), at(v(r(1, 4), zero, zero))));
  robot.add_joint(varietas::revolute_joint<rational>("j4", v(zero, zero, one),
                                                    varietas::rigid_transform<rational>::identity()));
  robot.set_tool(varietas::rigid_transform<rational>(frame, v(zero, zero, r(-1, 10))));
  return robot;
}

struct pose {
  vec p;
  std::array<double, 9> r;
  vec column(int k) const { return {r[k], r[3 + k], r[6 + k]}; }
  vec apply(const vec& v) const {
    return {r[0] * v[0] + r[1] * v[1] + r[2] * v[2] + p[0], r[3] * v[0] + r[4] * v[1] + r[5] * v[2] + p[1],
            r[6] * v[0] + r[7] * v[1] + r[8] * v[2] + p[2]};
  }
  vec turn(const vec& v) const {
    return {r[0] * v[0] + r[1] * v[1] + r[2] * v[2], r[3] * v[0] + r[4] * v[1] + r[5] * v[2],
            r[6] * v[0] + r[7] * v[1] + r[8] * v[2]};
  }
};

inline pose pose_of(const chain<double>& arm, const double* q) {
  const auto t = varietas::forward_kinematics(arm, std::vector<double>(q, q + arm.degrees_of_freedom()));
  pose out;
  for (int i = 0; i < 3; ++i) {
    out.p[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      out.r[3 * i + j] = t.rotation()(i, j);
    }
  }
  return out;
}

inline double dot(const vec& a, const vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// The target a pose strikes, for each kind, with a random point on the ray, a
// random point looked at and a random point of the tool's where they are needed.
inline ik_target target_of(ik_type type, const pose& at, const vec& local_direction, std::mt19937& random) {
  std::uniform_real_distribution<double> along(0.2, 1.0);
  ik_target t;
  const vec d = at.turn(local_direction);
  t.direction = d;
  t.position = at.p;
  for (int i = 0; i < 9; ++i) {
    t.rotation[i] = at.r[i];
  }
  switch (type) {
    case ik_type::ray4d:
    case ik_type::lookat3d: {
      const double s = along(random);
      t.position = {at.p[0] + s * d[0], at.p[1] + s * d[1], at.p[2] + s * d[2]};
      break;
    }
    case ik_type::translation_local_global6d:
      t.local_point = {along(random) - 0.6, along(random) - 0.6, along(random) - 0.6};
      t.position = at.apply(t.local_point);
      break;
    case ik_type::translation_xy_orientation3d:
      t.angle = std::atan2(at.r[3], at.r[0]);
      break;
    case ik_type::translation_x_axis_angle4d: t.angle = std::acos(std::clamp(d[0], -1.0, 1.0)); break;
    case ik_type::translation_y_axis_angle4d: t.angle = std::acos(std::clamp(d[1], -1.0, 1.0)); break;
    case ik_type::translation_z_axis_angle4d: t.angle = std::acos(std::clamp(d[2], -1.0, 1.0)); break;
    case ik_type::translation_x_axis_angle_z_norm4d: t.angle = std::atan2(d[1], d[0]); break;
    case ik_type::translation_y_axis_angle_x_norm4d: t.angle = std::atan2(d[2], d[1]); break;
    case ik_type::translation_z_axis_angle_y_norm4d: t.angle = std::atan2(d[0], d[2]); break;
    default: break;
  }
  return t;
}

// How far a pose is from striking a target of the kind.
inline double miss(ik_type type, const pose& at, const vec& local_direction, const ik_target& t) {
  const vec d = at.turn(local_direction);
  const auto gap = [](const vec& a, const vec& b) {
    return std::max({std::abs(a[0] - b[0]), std::abs(a[1] - b[1]), std::abs(a[2] - b[2])});
  };
  const auto on_line = [&](const vec& point, const vec& through, const vec& along) {
    const vec w{point[0] - through[0], point[1] - through[1], point[2] - through[2]};
    const double s = dot(w, along);
    return gap(w, {s * along[0], s * along[1], s * along[2]});
  };
  switch (type) {
    case ik_type::transform6d: {
      double worst = gap(at.p, t.position);
      for (int i = 0; i < 9; ++i) worst = std::max(worst, std::abs(at.r[i] - t.rotation[i]));
      return worst;
    }
    case ik_type::rotation3d: {
      double worst = 0.0;
      for (int i = 0; i < 9; ++i) worst = std::max(worst, std::abs(at.r[i] - t.rotation[i]));
      return worst;
    }
    case ik_type::translation3d: return gap(at.p, t.position);
    case ik_type::direction3d: return gap(d, t.direction);
    case ik_type::ray4d: return std::max(gap(d, t.direction), on_line(at.p, t.position, t.direction));
    case ik_type::lookat3d: return on_line(t.position, at.p, d) + (dot(vec{t.position[0] - at.p[0], t.position[1] - at.p[1], t.position[2] - at.p[2]}, d) < 0 ? 0.0 : 0.0);
    case ik_type::translation_direction5d: return std::max(gap(at.p, t.position), gap(d, t.direction));
    case ik_type::translation_xy2d: return std::max(std::abs(at.p[0] - t.position[0]), std::abs(at.p[1] - t.position[1]));
    case ik_type::translation_xy_orientation3d:
      return std::max({std::abs(at.p[0] - t.position[0]), std::abs(at.p[1] - t.position[1]),
                       std::abs(std::remainder(std::atan2(at.r[3], at.r[0]) - t.angle, 2 * pi))});
    case ik_type::translation_local_global6d: return gap(at.apply(t.local_point), t.position);
    case ik_type::translation_x_axis_angle4d: return std::max(gap(at.p, t.position), std::abs(d[0] - std::cos(t.angle)));
    case ik_type::translation_y_axis_angle4d: return std::max(gap(at.p, t.position), std::abs(d[1] - std::cos(t.angle)));
    case ik_type::translation_z_axis_angle4d: return std::max(gap(at.p, t.position), std::abs(d[2] - std::cos(t.angle)));
    case ik_type::translation_x_axis_angle_z_norm4d:
      return std::max(gap(at.p, t.position), gap(d, {std::cos(t.angle), std::sin(t.angle), 0.0}));
    case ik_type::translation_y_axis_angle_x_norm4d:
      return std::max(gap(at.p, t.position), gap(d, {0.0, std::cos(t.angle), std::sin(t.angle)}));
    case ik_type::translation_z_axis_angle_y_norm4d:
      return std::max(gap(at.p, t.position), gap(d, {std::sin(t.angle), 0.0, std::cos(t.angle)}));
  }
  return 1e300;
}

}  // namespace ik_type_targets

#endif
