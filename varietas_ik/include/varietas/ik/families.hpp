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
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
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

// --- Families of any shape ----------------------------------------------
//
// Coincident axes are the commonest family but not the only one: an arm
// without a shoulder offset, with its wrist centre on its first axis, can
// turn that joint by t and keep the pose, its wrist making up the turn, and
// no two axes are on one line. The general test reads a family off the
// Jacobian. At a singular configuration J has a null direction v; a step
// along it, corrected back to the pose by minimum-norm Newton steps, which
// move across v and not along it, converges at once where the configurations
// reaching the pose form a curve through q, and stalls where q is an isolated
// solution at which two have merged, as with the elbow straight, since the
// pose then moves by h^2 in the one direction the arm cannot. Six joints
// only: an arm of more has a family at every configuration, its self-motion,
// which the held joints parametrise.

namespace family_detail {

// The pose error of x against the pose of q0, positions and the vee of the
// rotation difference, and the geometric Jacobian at x.
struct pose_gap {
  std::array<double, 6> e{};
  std::vector<std::array<double, 6>> jac;  // a column per joint
};

inline pose_gap gap(const chain<double>& arm, const std::vector<double>& x, const rigid_transform<double>& want) {
  const auto frames = link_frames(arm, x);
  const auto& t = frames.back();
  pose_gap g;
  for (int i = 0; i < 3; ++i) {
    g.e[i] = want.translation()[i] - t.translation()[i];
  }
  // want * t^-1: rows of want against rows of t.
  double d[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      d[i][j] = 0.0;
      for (int k = 0; k < 3; ++k) {
        d[i][j] += want.rotation()(i, k) * t.rotation()(j, k);
      }
    }
  }
  g.e[3] = 0.5 * (d[2][1] - d[1][2]);
  g.e[4] = 0.5 * (d[0][2] - d[2][0]);
  g.e[5] = 0.5 * (d[1][0] - d[0][1]);
  const auto& joints = arm.joints();
  for (std::size_t c = 0; c < joints.size(); ++c) {
    const auto& f = frames[c + 1];
    const auto w = f.rotation() * joints[c].axis;
    std::array<double, 6> col{};
    if (joints[c].type == joint_type::prismatic) {
      col = {w[0], w[1], w[2], 0.0, 0.0, 0.0};
    } else {
      const double l[3] = {t.translation()[0] - f.translation()[0], t.translation()[1] - f.translation()[1],
                           t.translation()[2] - f.translation()[2]};
      col = {w[1] * l[2] - w[2] * l[1], w[2] * l[0] - w[0] * l[2], w[0] * l[1] - w[1] * l[0], w[0], w[1], w[2]};
    }
    g.jac.push_back(col);
  }
  return g;
}

inline double norm6(const std::array<double, 6>& e) {
  double s = 0.0;
  for (const double v : e) {
    s += v * v;
  }
  return std::sqrt(s);
}

// The 6x6 Jacobian's singular values and right singular vectors, smallest
// last, by Jacobi rotations on J^T J: small, and enough here.
inline void svd6(const std::vector<std::array<double, 6>>& jac, std::array<double, 6>& sigma,
                 std::array<std::array<double, 6>, 6>& v) {
  double a[6][6];
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      a[i][j] = 0.0;
      for (int k = 0; k < 6; ++k) {
        a[i][j] += jac[i][k] * jac[j][k];
      }
    }
  }
  double vv[6][6] = {};
  for (int i = 0; i < 6; ++i) {
    vv[i][i] = 1.0;
  }
  for (int sweep = 0; sweep < 60; ++sweep) {
    double off = 0.0;
    for (int p = 0; p < 6; ++p) {
      for (int q = p + 1; q < 6; ++q) {
        off += a[p][q] * a[p][q];
      }
    }
    if (off < 1e-60) {
      break;
    }
    for (int p = 0; p < 6; ++p) {
      for (int q = p + 1; q < 6; ++q) {
        if (std::abs(a[p][q]) < 1e-300) {
          continue;
        }
        const double theta = 0.5 * std::atan2(2.0 * a[p][q], a[q][q] - a[p][p]);
        const double c = std::cos(theta), s = std::sin(theta);
        for (int k = 0; k < 6; ++k) {
          const double akp = a[k][p], akq = a[k][q];
          a[k][p] = c * akp - s * akq;
          a[k][q] = s * akp + c * akq;
        }
        for (int k = 0; k < 6; ++k) {
          const double apk = a[p][k], aqk = a[q][k];
          a[p][k] = c * apk - s * aqk;
          a[q][k] = s * apk + c * aqk;
        }
        for (int k = 0; k < 6; ++k) {
          const double vkp = vv[k][p], vkq = vv[k][q];
          vv[k][p] = c * vkp - s * vkq;
          vv[k][q] = s * vkp + c * vkq;
        }
      }
    }
  }
  std::array<int, 6> order{0, 1, 2, 3, 4, 5};
  std::sort(order.begin(), order.end(), [&](int x, int y) { return a[x][x] > a[y][y]; });
  for (int k = 0; k < 6; ++k) {
    sigma[k] = std::sqrt(std::max(0.0, a[order[k]][order[k]]));
    for (int i = 0; i < 6; ++i) {
      v[k][i] = vv[i][order[k]];
    }
  }
}

// Minimum-norm Newton steps from x back to `want`: each solves J dq = e in
// the span of the singular vectors whose values are not negligible. Returns
// whether the error fell below `tolerance`.
inline bool correct(const chain<double>& arm, std::vector<double>& x, const rigid_transform<double>& want,
                    double tolerance, int steps = 12) {
  for (int step = 0; step < steps; ++step) {
    const pose_gap g = gap(arm, x, want);
    if (norm6(g.e) < tolerance) {
      return true;
    }
    std::array<double, 6> sigma{};
    std::array<std::array<double, 6>, 6> v{};
    svd6(g.jac, sigma, v);
    // J^T e in the basis v, divided by sigma^2: the pseudo-inverse.
    for (int k = 0; k < 6; ++k) {
      if (sigma[k] < 1e-9 * std::max(1.0, sigma[0])) {
        continue;
      }
      // (J v_k) . e
      double proj = 0.0;
      for (int r = 0; r < 6; ++r) {
        double jvk = 0.0;
        for (int c = 0; c < 6; ++c) {
          jvk += g.jac[c][r] * v[k][c];
        }
        proj += jvk * g.e[r];
      }
      for (int c = 0; c < 6; ++c) {
        x[c] += proj / (sigma[k] * sigma[k]) * v[k][c];
      }
    }
  }
  return norm6(gap(arm, x, want).e) < tolerance;
}

}  // namespace family_detail

// The unit tangent of the family of configurations through q that reach
// q's own pose, if q lies on one: the Jacobian's null direction there, when a
// step along it can be carried back to the pose. Six joints only; nothing
// for an arm of another number, or at a configuration that is not singular.
inline std::optional<std::vector<double>> family_tangent(const chain<double>& arm, const std::vector<double>& q,
                                                         double singular_tolerance = 1e-7) {
  if (arm.joints().size() != 6 || q.size() != 6) {
    return std::nullopt;
  }
  const auto want = forward_kinematics(arm, q);
  const auto g = family_detail::gap(arm, q, want);
  std::array<double, 6> sigma{};
  std::array<std::array<double, 6>, 6> v{};
  family_detail::svd6(g.jac, sigma, v);
  if (sigma[5] > singular_tolerance * std::max(1.0, sigma[0])) {
    return std::nullopt;  // not singular: the solution is isolated
  }
  std::vector<double> tangent(v[5].begin(), v[5].end());
  // Steps of a hundredth of a radian each way, carried back to the pose: on a
  // family they converge to rounding and stay near where they were sent, the
  // family's curvature moving them by a few times h^2; at an isolated
  // solution the pose has moved by h^2 across what the arm can reach, and the
  // correction stalls or runs off.
  for (const double h : {0.01, -0.01}) {
    std::vector<double> x = q;
    for (int c = 0; c < 6; ++c) {
      x[c] += h * tangent[c];
    }
    const std::vector<double> sent = x;
    if (!family_detail::correct(arm, x, want, 1e-12)) {
      return std::nullopt;
    }
    double moved = 0.0;
    for (int c = 0; c < 6; ++c) {
      moved += (x[c] - sent[c]) * (x[c] - sent[c]);
    }
    if (std::sqrt(moved) > 0.25 * std::abs(h)) {
      return std::nullopt;
    }
  }
  return tangent;
}

// The configuration at arc length t along the family through q, from steps
// of at most `step` radians, each predicted along the family's tangent there,
// kept pointing the way the last went, and corrected to q's pose within
// 1e-12. What IKFast gives as a solution in a free parameter, here walked to.
// Nothing where q is on no family, or a step cannot be corrected.
inline std::optional<std::vector<double>> walk_family(const chain<double>& arm, const std::vector<double>& q,
                                                      double t, double step = 0.05) {
  auto tangent = family_tangent(arm, q);
  if (!tangent) {
    return std::nullopt;
  }
  const auto want = forward_kinematics(arm, q);
  const int count = std::max(1, static_cast<int>(std::ceil(std::abs(t) / step)));
  const double h = t / count;
  std::vector<double> x = q, dir = *tangent;
  for (int s = 0; s < count; ++s) {
    for (int c = 0; c < 6; ++c) {
      x[c] += h * dir[c];
    }
    if (!family_detail::correct(arm, x, want, 1e-12)) {
      return std::nullopt;
    }
    // The null direction at the new point, turned to agree with the last.
    const auto g = family_detail::gap(arm, x, want);
    std::array<double, 6> sigma{};
    std::array<std::array<double, 6>, 6> v{};
    family_detail::svd6(g.jac, sigma, v);
    double agree = 0.0;
    for (int c = 0; c < 6; ++c) {
      agree += v[5][c] * dir[c];
    }
    for (int c = 0; c < 6; ++c) {
      dir[c] = agree < 0.0 ? -v[5][c] : v[5][c];
    }
  }
  return x;
}

}  // namespace ik
}  // namespace varietas

#endif
