#ifndef VARIETAS_IK_IK_TYPES_HPP
#define VARIETAS_IK_IK_TYPES_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <random>
#include <string>
#include <vector>

#include "varietas/codegen/rational.hpp"
#include "varietas/core/config.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rigid_transform.hpp"

// The kinds of target IKFast solves for, besides a full pose.
//
// Each constrains fewer coordinates of the tool than a pose does, and each is
// turned into a pose here by appending virtual joints at the tool that absorb
// exactly the freedom the target leaves: a position and a direction leave the
// turn about the direction, so one virtual revolute joint about it; a ray
// leaves that and the slide along it; a position alone leaves every turn, so a
// virtual spherical wrist. The padded arm is solved by the six-joint solvers,
// and the virtual joints' values are dropped. Where the target has a number of
// its own that changes the virtual chain, the angle of a cone or the point on
// the tool of TranslationLocalGlobal6D, that number is the value of a virtual
// joint held as a free joint is (varietas/ik/redundant.hpp).
//
// Rotation3D and Direction3D are different: the three virtual slides that
// would absorb a free position leave every cut of the loop degenerate, so they
// are solved in closed form by the subproblems of Paden and Kahan, in the
// kernel (six_r_kernel::solve_rotation and solve_direction).
//
// Virtual joints can absorb more than the freedom they stand for: two turns
// about x and y make a half turn about z, so a planar arm padded with them
// would reach an orientation half a turn from the one asked. Every
// configuration of the padded arm is therefore checked against the target as
// its kind states it, by the arm's own forward kinematics, and kept only if it
// strikes it. The conversions, the check and the routing are in the kernel
// (six_r_kernel::solve_typed), so that a generated header does the same.
//
// The direction of a target is a direction of the tool, fixed in its frame:
// the tool's z axis unless the options name another. IKFast calls it the
// manipulator's direction.
namespace varietas {
namespace ik {

// The kinds, as the kernel numbers them (six_r_kernel::ik_kind): transform6d,
// rotation3d, translation3d, direction3d, ray4d, lookat3d,
// translation_direction5d, translation_xy2d, translation_xy_orientation3d,
// translation_local_global6d, translation_{x,y,z}_axis_angle4d, and
// translation_x_axis_angle_z_norm4d, translation_y_axis_angle_x_norm4d,
// translation_z_axis_angle_y_norm4d.
using ik_type = six_r_kernel::ik_kind;

inline const char* to_string(ik_type t) {
  switch (t) {
    case ik_type::transform6d: return "Transform6D";
    case ik_type::rotation3d: return "Rotation3D";
    case ik_type::translation3d: return "Translation3D";
    case ik_type::direction3d: return "Direction3D";
    case ik_type::ray4d: return "Ray4D";
    case ik_type::lookat3d: return "Lookat3D";
    case ik_type::translation_direction5d: return "TranslationDirection5D";
    case ik_type::translation_xy2d: return "TranslationXY2D";
    case ik_type::translation_xy_orientation3d: return "TranslationXYOrientation3D";
    case ik_type::translation_local_global6d: return "TranslationLocalGlobal6D";
    case ik_type::translation_x_axis_angle4d: return "TranslationXAxisAngle4D";
    case ik_type::translation_y_axis_angle4d: return "TranslationYAxisAngle4D";
    case ik_type::translation_z_axis_angle4d: return "TranslationZAxisAngle4D";
    case ik_type::translation_x_axis_angle_z_norm4d: return "TranslationXAxisAngleZNorm4D";
    case ik_type::translation_y_axis_angle_x_norm4d: return "TranslationYAxisAngleXNorm4D";
    case ik_type::translation_z_axis_angle_y_norm4d: return "TranslationZAxisAngleYNorm4D";
  }
  return "unknown";
}

// The joints a target of this kind needs, beyond any held.
inline std::size_t joints_for(ik_type t) {
  switch (t) {
    case ik_type::transform6d: return 6;
    case ik_type::translation_direction5d: return 5;
    case ik_type::ray4d:
    case ik_type::translation_x_axis_angle4d:
    case ik_type::translation_y_axis_angle4d:
    case ik_type::translation_z_axis_angle4d:
    case ik_type::translation_x_axis_angle_z_norm4d:
    case ik_type::translation_y_axis_angle_x_norm4d:
    case ik_type::translation_z_axis_angle_y_norm4d: return 4;
    case ik_type::rotation3d:
    case ik_type::translation3d:
    case ik_type::translation_xy_orientation3d:
    case ik_type::translation_local_global6d: return 3;
    case ik_type::direction3d:
    case ik_type::lookat3d:
    case ik_type::translation_xy2d: return 2;
  }
  return 6;
}

// A target. Which fields are read depends on the kind: `position` for every
// kind with a position (a point of the ray for Ray4D, the point looked at for
// Lookat3D, x and y for the planar kinds), `rotation` (row-major) for
// Transform6D and Rotation3D, `direction` for the kinds with a direction,
// `angle` for the 4D kinds and TranslationXYOrientation3D, and `local_point`,
// in the tool's frame, for TranslationLocalGlobal6D.
using ik_target = six_r_kernel::ik_target;

struct ik_type_options {
  // The tool's direction, in its own frame: a unit vector with rational
  // entries, as the virtual joints about it are exact.
  vector3<rational> direction = vector3<rational>::unit(2);
  // Joints of the arm held, beyond the joints the kind needs, as free joints.
  std::vector<std::size_t> free_joints;
  general_6r_solver_options solver;
};

namespace ik_types_detail {

// A rotation over Q taking the rational unit vector a to b, by the quaternion
// (1 + a.b, a x b), whose rotation is rational without a square root; for
// b = -a, a half turn about an axis perpendicular to a.
inline matrix3<rational> rotation_taking(const vector3<rational>& a, const vector3<rational>& b) {
  const rational w = rational(1) + a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  if (w == 0) {
    // A half turn about a coordinate axis perpendicular to a, or a cross
    // product with one.
    for (std::size_t k = 0; k < 3; ++k) {
      if (a[k] == 0) {
        const vector3<rational> e = vector3<rational>::unit(k);
        return rotation_from_quaternion(rational(0), e[0], e[1], e[2]);
      }
    }
    const vector3<rational> e(a[1], rational(-a[0]), rational(0));
    return rotation_from_quaternion(rational(0), e[0], e[1], e[2]);
  }
  return rotation_from_quaternion(w, rational(a[1] * b[2] - a[2] * b[1]),
                                  rational(a[2] * b[0] - a[0] * b[2]),
                                  rational(a[0] * b[1] - a[1] * b[0]));
}

inline rigid_transform<rational> I() { return rigid_transform<rational>::identity(); }
inline rigid_transform<rational> turned_to(const matrix3<rational>& r) {
  return rigid_transform<rational>::rotation_only(r);
}

// The arm with the virtual joints of the kind appended at its tool, and which
// of those are held: the cone's angle, or the tool's point.
struct padded {
  chain<rational> arm;
  std::vector<std::size_t> held_virtual;
};

inline padded pad(const chain<rational>& folded, ik_type type, const vector3<rational>& d) {
  padded out;
  out.arm = folded;
  const rigid_transform<rational> tool = folded.tool();
  out.arm.set_tool(I());
  const std::size_t n = folded.joints().size();
  const auto x = vector3<rational>::unit(0), y = vector3<rational>::unit(1), z = vector3<rational>::unit(2);
  auto& a = out.arm;
  const auto r = [&](const char* name, const vector3<rational>& axis, rigid_transform<rational> at) {
    a.add_joint(revolute_joint<rational>(std::string("virtual_") + name, axis, at));
  };
  const auto p = [&](const char* name, const vector3<rational>& axis, rigid_transform<rational> at) {
    a.add_joint(prismatic_joint<rational>(std::string("virtual_") + name, axis, at));
  };
  switch (type) {
    case ik_type::transform6d:
      a.set_tool(tool);
      break;
    case ik_type::translation_direction5d:
      r("spin", d, tool);
      break;
    case ik_type::ray4d:
      r("spin", d, tool);
      p("slide", d, I());
      break;
    case ik_type::translation3d:
      r("x", x, tool);
      r("y", y, I());
      r("z", z, I());
      break;
    case ik_type::translation_local_global6d:
      // The tool's point is where three held slides from its origin put it.
      p("local_x", x, tool);
      p("local_y", y, I());
      p("local_z", z, I());
      out.held_virtual = {n, n + 1, n + 2};
      r("x", x, I());
      r("y", y, I());
      r("z", z, I());
      break;
    case ik_type::lookat3d:
      r("spin", d, tool);
      p("slide", d, I());
      r("tilt_a", rotation_taking(z, d) * x, I());
      r("tilt_b", rotation_taking(z, d) * y, I());
      break;
    case ik_type::translation_xy2d:
      p("z", z, tool);
      r("x", x, I());
      r("y", y, I());
      r("z_turn", z, I());
      break;
    case ik_type::translation_xy_orientation3d:
      p("z", z, tool);
      r("x", x, I());
      r("y", y, I());
      break;
    case ik_type::translation_x_axis_angle4d:
    case ik_type::translation_y_axis_angle4d:
    case ik_type::translation_z_axis_angle4d:
      // The spin about the direction; a held turn by the cone's angle, about
      // an axis perpendicular to it, in a frame whose z is the direction; and
      // the turn about the cone's axis, which the target's frame makes the
      // world's x, y or z.
      r("spin", d, tool);
      r("cone", y, turned_to(rotation_taking(z, d)));
      out.held_virtual = {n + 1};
      r("azimuth", z, I());
      break;
    case ik_type::translation_x_axis_angle_z_norm4d:
    case ik_type::translation_y_axis_angle_x_norm4d:
    case ik_type::translation_z_axis_angle_y_norm4d:
      // The spin about the direction, in a frame whose x is the direction,
      // and a tilt out of the plane the direction must lie in, which comes out
      // zero for an arm whose direction stays in it.
      r("spin", x, tool * turned_to(rotation_taking(x, d)));
      r("tilt", y, I());
      break;
    case ik_type::rotation3d:
    case ik_type::direction3d:
      break;
  }
  return out;
}

// The arm as a planar arm or a SCARA for the kinds measured about one world
// axis, if its turns are all about that axis and its slides along it, with
// the counts the kind needs; else an arm with no turns, which is not tried.
inline six_r_kernel::planar_arm planar_form(const chain<rational>& folded, ik_type type,
                                            const vector3<rational>& dir) {
  six_r_kernel::planar_arm a;
  std::size_t up = 2, from = 0, turns = 3, slides = 0;
  switch (type) {
    case ik_type::translation_xy2d: turns = 2; break;
    case ik_type::translation_xy_orientation3d: break;
    case ik_type::translation_x_axis_angle_z_norm4d: slides = 1; break;
    case ik_type::translation_y_axis_angle_x_norm4d: up = 0; from = 1; slides = 1; break;
    case ik_type::translation_z_axis_angle_y_norm4d: up = 1; from = 2; slides = 1; break;
    default: return a;
  }
  const vector3<rational> n = vector3<rational>::unit(up), e1 = vector3<rational>::unit(from);
  const vector3<rational> e2(n[1] * e1[2] - n[2] * e1[1], n[2] * e1[0] - n[0] * e1[2],
                             n[0] * e1[1] - n[1] * e1[0]);
  const auto dot = [](const vector3<rational>& x, const vector3<rational>& y) {
    return rational(x[0] * y[0] + x[1] * y[1] + x[2] * y[2]);
  };
  const auto along = [&](const vector3<rational>& v) -> int {
    return v == n ? 1 : v == vector3<rational>(rational(-n[0]), rational(-n[1]), rational(-n[2])) ? -1 : 0;
  };
  six_r_kernel::planar_arm none;
  std::vector<std::array<rational, 2>> centres;
  rigid_transform<rational> f = rigid_transform<rational>::identity();
  const auto& joints = folded.joints();
  for (std::size_t i = 0; i < joints.size(); ++i) {
    f = f * joints[i].origin;
    const vector3<rational> w = f.rotation() * joints[i].axis;
    const int s = along(w);
    if (s == 0) {
      return none;
    }
    if (joints[i].type == joint_type::prismatic) {
      if (a.slide >= 0) {
        return none;
      }
      a.slide = static_cast<int>(i);
      a.slide_sign = s;
      continue;
    }
    if (a.turns == 3) {
      return none;
    }
    a.turn[a.turns] = static_cast<int>(i);
    a.sign[a.turns] = s;
    centres.push_back({dot(f.translation(), e1), dot(f.translation(), e2)});
    ++a.turns;
  }
  if (a.turns != static_cast<int>(turns) || (a.slide >= 0 ? 1u : 0u) != slides) {
    return none;
  }
  const rigid_transform<rational> tool = f * folded.tool();
  const std::array<rational, 2> point{dot(tool.translation(), e1), dot(tool.translation(), e2)};
  // Turns whose centres coincide, or a placed point on the last centre, leave
  // the law of cosines no angle to find.
  const std::array<rational, 2> placed = turns == 3 ? centres[2] : point;
  if (centres[0] == centres[1] || placed == centres[1]) {
    return none;
  }
  if (turns == 3) {
    // The heading: of the tool's x for TranslationXYOrientation3D, of its
    // direction for the Norm4D kinds, which must lie across n.
    const vector3<rational> h =
        tool.rotation() * (slides == 0 ? vector3<rational>::unit(0) : dir);
    if ((slides == 1 && dot(h, n) != 0) || (dot(h, e1) == 0 && dot(h, e2) == 0)) {
      return none;
    }
    a.heading = std::atan2(dot(h, e2).get_d(), dot(h, e1).get_d());
  }
  for (std::size_t k = 0; k < centres.size(); ++k) {
    a.centre[k] = {centres[k][0].get_d(), centres[k][1].get_d()};
  }
  a.tool = {point[0].get_d(), point[1].get_d()};
  a.height = dot(tool.translation(), n).get_d();
  a.joints = static_cast<int>(joints.size());
  for (std::size_t k = 0; k < 3; ++k) {
    a.n[k] = n[k].get_d();
    a.e1[k] = e1[k].get_d();
    a.e2[k] = e2[k].get_d();
  }
  return a;
}

// The target the arm at q strikes, for its kind, with a random point on the
// ray, a point looked at and a point of the tool where the kind has one.
inline six_r_kernel::ik_target target_at(const six_r_kernel::typed_solver& ts, const double* q,
                                         std::mt19937& random) {
  namespace k = six_r_kernel;
  std::uniform_real_distribution<double> along(0.2, 1.0);
  const k::motion at = k::forward(ts.real, q);
  const k::vector3 d = at.r * k::to_vector(ts.direction).normalized();
  k::ik_target t;
  for (int i = 0; i < 3; ++i) {
    t.position[i] = at.t[i];
    t.direction[i] = d[i];
    for (int j = 0; j < 3; ++j) {
      t.rotation[3 * i + j] = at.r(i, j);
    }
  }
  switch (ts.kind) {
    case ik_type::ray4d:
    case ik_type::lookat3d: {
      const double s = along(random);
      for (int i = 0; i < 3; ++i) {
        t.position[i] += s * d[i];
      }
      break;
    }
    case ik_type::translation_local_global6d: {
      const k::vector3 local(along(random) - 0.6, along(random) - 0.6, along(random) - 0.6);
      const k::vector3 point = at.r * local + at.t;
      for (int i = 0; i < 3; ++i) {
        t.local_point[i] = local[i];
        t.position[i] = point[i];
      }
      break;
    }
    case ik_type::translation_xy_orientation3d: t.angle = std::atan2(at.r(1, 0), at.r(0, 0)); break;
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

// The padded arm's cuts were ranked on poses of random configurations, of
// random orientation. A kind's own targets can all lie where one cut is ill
// conditioned: TranslationZAxisAngle4D puts the last virtual axis along the
// world's z, parallel to the first joint of most arms, at every target. So
// the cuts are ranked again, by how often each alone is clean at targets of
// the kind, and the cleanest is tried first; ties keep the first ranking.
inline void rank_cuts_for_kind(six_r_kernel::typed_solver& ts, const std::vector<std::size_t>& free) {
  namespace k = six_r_kernel;
  if (ts.route != 0 && ts.route != 1) {
    return;
  }
  k::data& base = ts.route == 0 ? ts.six : ts.held.base;
  const int cuts = std::min(base.cut_count, k::max_cuts);
  if (cuts < 2) {
    return;
  }
  constexpr double pi = 3.14159265358979323846;
  std::mt19937 random(17);
  std::uniform_real_distribution<double> angle(-pi, pi), slide(-0.3, 0.3);
  std::array<int, k::max_cuts> unclean{};
  std::vector<double> out(64 * k::max_joints);
  for (int trial = 0; trial < 24; ++trial) {
    std::array<double, k::max_joints> q{};
    for (int i = 0; i < ts.real.joints; ++i) {
      q[i] = ts.real.prismatic[i] ? slide(random) : angle(random);
    }
    const k::ik_target t = target_at(ts, q.data(), random);
    std::array<double, k::max_joints> held{};
    int held_count = 0;
    for (const std::size_t f : free) {
      held[held_count++] = q[f];
    }
    const k::motion pose = k::pose_for(ts, t, held.data(), held_count);
    const k::data d = ts.route == 0 ? ts.six : k::hold(ts.held, held.data());
    double p[3], r[9];
    for (int a = 0; a < 3; ++a) {
      p[a] = pose.t[a];
      for (int b = 0; b < 3; ++b) {
        r[3 * a + b] = pose.r(a, b);
      }
    }
    for (int c = 0; c < cuts; ++c) {
      k::data one = d;
      one.cuts[0] = d.cuts[c];
      one.cut_count = 1;
      k::report rep;
      k::solve(one, p, r, out.data(), 64, k::options{}, nullptr, &rep);
      unclean[c] += rep.perturbed ? 1 : 0;
    }
  }
  std::array<int, k::max_cuts> order{};
  for (int c = 0; c < cuts; ++c) {
    order[c] = c;
  }
  std::stable_sort(order.begin(), order.begin() + cuts, [&](int a, int b) { return unclean[a] < unclean[b]; });
  const k::data before = base;
  const auto varies = ts.held.varies;
  for (int c = 0; c < cuts; ++c) {
    base.cuts[c] = before.cuts[order[c]];
    if (ts.route == 1) {
      ts.held.varies[c] = varies[order[c]];
    }
  }
}

}  // namespace ik_types_detail

class ik_solver {
 public:
  static std::optional<ik_solver> build(const chain<rational>& robot, ik_type type,
                                        std::string* why = nullptr,
                                        const ik_type_options& options = {}) {
    namespace d = ik_types_detail;
    namespace k = six_r_kernel;
    const auto refuse = [&](const std::string& reason) -> std::optional<ik_solver> {
      if (why != nullptr) {
        *why = reason;
      }
      return std::nullopt;
    };
    const chain<rational> folded = robot.fold_fixed_joints();
    const std::size_t n = folded.joints().size();
    if (n != joints_for(type) + options.free_joints.size()) {
      return refuse(std::string(to_string(type)) + " needs " + std::to_string(joints_for(type)) +
                    " joints beyond those held; the arm has " + std::to_string(n) + " and " +
                    std::to_string(options.free_joints.size()) + " held");
    }
    if (n > static_cast<std::size_t>(k::max_joints)) {
      return refuse("too many joints");
    }
    const auto& dir = options.direction;
    if (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2] != 1) {
      return refuse("the tool's direction must be a unit vector");
    }

    ik_solver s;
    k::typed_solver& ts = s.typed_;
    ts.kind = type;
    s.free_ = options.free_joints;
    std::sort(s.free_.begin(), s.free_.end());
    for (std::size_t i = 0; i < 3; ++i) {
      ts.direction[i] = dir[i].get_d();
    }
    ts.real.joints = static_cast<int>(n);
    for (std::size_t i = 0; i < n; ++i) {
      const auto& j = folded.joints()[i];
      for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
          ts.real.rotation[i][3 * a + b] = j.origin.rotation()(a, b).get_d();
        }
        ts.real.translation[i][a] = j.origin.translation()[a].get_d();
        ts.real.axis[i][a] = j.axis[a].get_d();
      }
      ts.real.prismatic[i] = j.type == joint_type::prismatic;
    }
    for (std::size_t a = 0; a < 3; ++a) {
      for (std::size_t b = 0; b < 3; ++b) {
        ts.real.tool_rotation[3 * a + b] = folded.tool().rotation()(a, b).get_d();
      }
      ts.real.tool_translation[a] = folded.tool().translation()[a].get_d();
    }

    if (type == ik_type::rotation3d || type == ik_type::direction3d) {
      if (!options.free_joints.empty()) {
        return refuse(std::string(to_string(type)) + " is solved in closed form, with no joint held");
      }
      for (const auto& j : folded.joints()) {
        if (j.type != joint_type::revolute) {
          return refuse(std::string(to_string(type)) + " is for revolute joints");
        }
      }
      ts.route = 2;
      ts.rotation.joints = static_cast<int>(n);
      for (std::size_t i = 0; i < n; ++i) {
        ts.rotation.placement[i] = ts.real.rotation[i];
        ts.rotation.axis[i] = ts.real.axis[i];
      }
      ts.rotation.tool = ts.real.tool_rotation;
      ts.configurations = 2;
      return s;
    }

    // A planar arm or a SCARA, for the kinds measured about one world axis:
    // a closed form, tried before the padded arm.
    if (options.free_joints.empty()) {
      ts.flat = d::planar_form(folded, type, dir);
      // Lookat3D on two turns, in closed form (six_r_kernel::solve_lookat).
      ts.look = type == ik_type::lookat3d && n == 2 &&
                folded.joints()[0].type == joint_type::revolute &&
                folded.joints()[1].type == joint_type::revolute;
    }

    // The padded arm is solved by elimination, whatever its shape, so that a
    // header carries one kind of solver for every kind of target.
    const d::padded p = d::pad(folded, type, dir);
    std::vector<std::size_t> held = s.free_;
    held.insert(held.end(), p.held_virtual.begin(), p.held_virtual.end());
    std::string reason;
    ts.padded_joints = static_cast<int>(p.arm.joints().size());
    ts.user_free = static_cast<int>(s.free_.size());
    if (held.empty()) {
      const auto six = general_6r_solver::build(p.arm, &reason, options.solver);
      if (!six) {
        return refuse(std::string(to_string(type)) + ", padded to a pose: " + reason);
      }
      ts.route = 0;
      ts.six = six->data();
      ts.configurations = static_cast<int>(six->max_configurations());
      // A padded arm of six turns with a wrist at either end, the virtual
      // wrist of Translation3D among them, is tried in closed form first.
      const chain<rational> padded_arm = p.arm.fold_fixed_joints();
      bool all_turns = true;
      for (const auto& j : padded_arm.joints()) {
        all_turns = all_turns && j.type == joint_type::revolute;
      }
      if (all_turns) {
        auto shape = closed_shape_of(padded_arm);
        bool reversed = false;
        if (shape == k::closed_shape::none) {
          shape = closed_shape_of(parallel_detail::reversed(padded_arm));
          reversed = shape != k::closed_shape::none;
        }
        if (shape != k::closed_shape::none) {
          ts.closed = static_cast<int>(shape);
          ts.ends = k::make_closed(kernel_arm(padded_arm), shape, reversed);
        } else if (auto level = parallel_form(padded_arm, true)) {
          ts.level = true;
          ts.parallel = *level;
        }
      }
    } else {
      const auto many = redundant_solver::build(p.arm, held, &reason, options.solver);
      if (!many) {
        return refuse(std::string(to_string(type)) + ", padded to a pose: " + reason);
      }
      ts.route = 1;
      ts.held = many->kernel();
      ts.configurations = static_cast<int>(many->max_configurations());
    }
    d::rank_cuts_for_kind(ts, s.free_);
    return s;
  }

  ik_type type() const noexcept { return typed_.kind; }
  std::size_t num_joints() const noexcept { return static_cast<std::size_t>(typed_.real.joints); }
  // A bound on the configurations at a target, after the virtual joints are
  // dropped; the padded arm's own count, which counts some more than once.
  std::size_t max_configurations() const noexcept {
    return static_cast<std::size_t>(typed_.configurations);
  }
  const std::vector<std::size_t>& free_joints() const noexcept { return free_; }
  // What a query runs on, and what an emitted header carries.
  const six_r_kernel::typed_solver& kernel() const noexcept { return typed_; }

  // Every configuration of the arm, num_joints() values each, reaching the
  // target, with the free joints, if any, at `free_values`, in increasing
  // order of joint.
  int solve(const ik_target& t, const double* free_values, double* out, int capacity) const {
    return six_r_kernel::solve_typed(typed_, t, free_values, out, capacity);
  }

 private:
  ik_solver() = default;

  std::vector<std::size_t> free_;
  six_r_kernel::typed_solver typed_;
};

}  // namespace ik
}  // namespace varietas

#endif
