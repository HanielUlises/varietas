#ifndef VARIETAS_IK_GENERAL_6R_KERNEL_HPP
#define VARIETAS_IK_GENERAL_6R_KERNEL_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>
#include <Eigen/SVD>

// The run-time half of the elimination in varietas/ik/general_6r.hpp: from
// the arm's side of a few cuts, computed exactly over Q and held here in
// doubles, and a pose, every configuration of the arm that reaches it.
//
// Nothing here includes the rest of varietas, and nothing may: a generated
// header carries this arithmetic too, and must compile with Eigen alone. The
// exact side is the reference, and the tests hold the two together.
//
// A query is the right side of a cut at the pose, interpolated from nine
// evaluations at angles whose cosines and sines are exact in doubles; the six
// combinations of the fourteen equations that annihilate its nonconstant
// columns, from a QR factorisation; Sigma(x); and a 24 x 24 companion matrix
// whose real eigenvalues are the kept joint. The other two joints of the left
// side are read off the kernel of Sigma at each root, the right side's two
// from the linear system they were eliminated from, the removed joint from the
// loop, and a few Newton steps on the arm's own forward kinematics bring each
// configuration to the pose. A root that is no configuration, which some cuts
// have, does not reach the pose and is discarded by the same check.
//
// Every cut has poses where it degenerates: where the right side's eight
// columns are nearly dependent, at a set of poses of codimension one, the six
// combinations are ill determined and Sigma is nearly singular for every x. On
// random poses of the arms in the tests that is a few in ten thousand. So the
// arm carries more than one cut, with different joints on the right, and a
// query that finds the first badly conditioned solves by the next as well,
// keeping every configuration either finds.
namespace varietas {
namespace ik {
namespace six_r_kernel {

using matrix3 = Eigen::Matrix3d;
using vector3 = Eigen::Vector3d;

struct motion {
  matrix3 r = matrix3::Identity();
  vector3 t = vector3::Zero();

  motion operator*(const motion& o) const { return {r * o.r, r * o.t + t}; }
  motion inverse() const { return {r.transpose(), -(r.transpose() * t)}; }
};

// One cut of the loop and its left tensor, lhs[((m * 3 + t) * 3 + a) * 3 + b].
struct cut {
  // Whether every root of this cut's determinant is a configuration.
  bool exact = false;
  bool reversed = false;
  int stripped = 5;
  std::array<int, 3> kept{};  // loop joints: kept, multiplied, other
  std::array<int, 2> rhs{};   // loop joints, ascending
  std::array<double, 14 * 27> lhs{};
};

constexpr int max_cuts = 3;

// The arm, folded, and the cuts to solve it by, in order of preference.
struct data {
  std::array<std::array<double, 9>, 6> rotation{};  // joint placements, row-major
  std::array<std::array<double, 3>, 6> translation{};
  std::array<std::array<double, 3>, 6> axis{};
  std::array<double, 9> tool_rotation{};
  std::array<double, 3> tool_translation{};
  // Which joints slide rather than turn. A prismatic joint's value is a
  // displacement along its axis, expanded on (d, d^2, 1).
  std::array<bool, 6> prismatic{};

  std::array<cut, max_cuts> cuts{};
  int cut_count = 1;
};

inline matrix3 to_matrix(const std::array<double, 9>& m) {
  matrix3 r;
  r << m[0], m[1], m[2], m[3], m[4], m[5], m[6], m[7], m[8];
  return r;
}

inline vector3 to_vector(const std::array<double, 3>& v) { return {v[0], v[1], v[2]}; }

inline matrix3 rotation_about(const vector3& u, double c, double s) {
  const double d = 1.0 - c;
  matrix3 r;
  r << c + d * u[0] * u[0], d * u[0] * u[1] - s * u[2], d * u[0] * u[2] + s * u[1],
      d * u[1] * u[0] + s * u[2], c + d * u[1] * u[1], d * u[1] * u[2] - s * u[0],
      d * u[2] * u[0] - s * u[1], d * u[2] * u[1] + s * u[0], c + d * u[2] * u[2];
  return r;
}

// The arm as a loop, the same way round as a cut takes it.
struct loop {
  std::array<motion, 6> origin;
  std::array<vector3, 6> axis;
  std::array<bool, 6> prismatic{};
  motion tool;

  // Joint i turned to (c, s), or for a prismatic joint slid by c.
  motion turned(int i, double c, double s) const {
    if (prismatic[i]) {
      return origin[i] * motion{matrix3::Identity(), c * axis[i]};
    }
    return origin[i] * motion{rotation_about(axis[i], c, s), vector3::Zero()};
  }

  // Joint i at its value: an angle, or a displacement.
  motion at(int i, double value) const {
    return prismatic[i] ? turned(i, value, 0.0) : turned(i, std::cos(value), std::sin(value));
  }
};

inline loop loop_of(const data& d, bool reversed) {
  std::array<motion, 6> o;
  std::array<vector3, 6> a;
  for (int i = 0; i < 6; ++i) {
    o[i] = {to_matrix(d.rotation[i]), to_vector(d.translation[i])};
    a[i] = to_vector(d.axis[i]);
  }
  const motion tool{to_matrix(d.tool_rotation), to_vector(d.tool_translation)};
  loop l;
  for (int i = 0; i < 6; ++i) {
    l.prismatic[i] = d.prismatic[reversed ? 5 - i : i];
  }
  if (!reversed) {
    l.origin = o;
    l.axis = a;
    l.tool = tool;
    return l;
  }
  l.origin[0] = tool.inverse();
  for (int i = 1; i < 6; ++i) {
    l.origin[i] = o[6 - i].inverse();
  }
  for (int i = 0; i < 6; ++i) {
    l.axis[i] = -a[5 - i];
  }
  l.tool = o[0].inverse();
  return l;
}

using quantities = Eigen::Matrix<double, 14, 1>;

inline quantities quantities_of(const vector3& p, const vector3& l) {
  const double pp = p.dot(p);
  const double pl = p.dot(l);
  const vector3 c = p.cross(l);
  const vector3 e = pp * l - 2.0 * pl * p;
  quantities q;
  q << p, l, pp, pl, c, e;
  return q;
}

// The right side, its two turns in the order the loop meets them after the cut.
inline quantities rhs_values(const loop& l, int stripped, const motion& pose,
                             const std::array<std::array<double, 2>, 2>& turns) {
  motion rest;
  int used = 0;
  for (int i = stripped + 1; i < 6; ++i, ++used) {
    rest = rest * l.turned(i, turns[used][0], turns[used][1]);
  }
  rest = rest * l.tool * pose.inverse();
  for (int i = 0; i + 3 < stripped; ++i, ++used) {
    rest = rest * l.turned(i, turns[used][0], turns[used][1]);
  }
  const motion g = rest.inverse();
  return quantities_of(g.t, g.r * l.axis[stripped]);
}

// rhs(m, a * 3 + b), the right side's coefficients on (c, s, 1) of its two
// joints, ascending; column 8 is the constant.
using rhs_matrix = Eigen::Matrix<double, 14, 9>;

inline rhs_matrix rhs_tensor(const cut& c, const loop& l, const motion& pose) {
  static constexpr double grid[3][2] = {{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}};
  const bool wraps = c.rhs[0] < c.stripped && c.rhs[1] > c.stripped;
  std::array<std::array<quantities, 3>, 3> v;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const std::array<double, 2> gi{grid[i][0], grid[i][1]};
      const std::array<double, 2> gj{grid[j][0], grid[j][1]};
      v[i][j] = wraps ? rhs_values(l, c.stripped, pose, {gj, gi})
                      : rhs_values(l, c.stripped, pose, {gi, gj});
    }
  }
  // From values at 0, pi/2, pi to coefficients on (c, s, 1); for a prismatic
  // joint, from values at 1, 0, -1 to coefficients on (d, d^2, 1).
  const auto interpolate = [](const quantities& f0, const quantities& f1, const quantities& f2,
                              std::array<quantities, 3>& out, bool prismatic) {
    const quantities k = 0.5 * (f0 + f2);
    out[0] = 0.5 * (f0 - f2);
    out[1] = prismatic ? quantities(k - f1) : quantities(f1 - k);
    out[2] = prismatic ? f1 : k;
  };
  std::array<std::array<quantities, 3>, 3> coefficients;  // [a][j]
  for (int j = 0; j < 3; ++j) {
    std::array<quantities, 3> column;
    interpolate(v[0][j], v[1][j], v[2][j], column, l.prismatic[c.rhs[0]]);
    for (int a = 0; a < 3; ++a) {
      coefficients[a][j] = column[a];
    }
  }
  rhs_matrix out;
  for (int a = 0; a < 3; ++a) {
    std::array<quantities, 3> row;
    interpolate(coefficients[a][0], coefficients[a][1], coefficients[a][2], row,
                l.prismatic[c.rhs[1]]);
    for (int b = 0; b < 3; ++b) {
      out.col(a * 3 + b) = row[b];
    }
  }
  return out;
}

// The left side at the three joints before the cut, their turns in loop
// order: what varietas/ik/general_6r.hpp computes exactly over Q, in doubles.
inline quantities lhs_values(const loop& l, int stripped,
                             const std::array<std::array<double, 2>, 3>& turns) {
  const int first = stripped - 3;
  const motion m = l.turned(first, turns[0][0], turns[0][1]) *
                   l.turned(first + 1, turns[1][0], turns[1][1]) *
                   l.turned(first + 2, turns[2][0], turns[2][1]) * l.origin[stripped];
  return quantities_of(m.t, m.r * l.axis[stripped]);
}

// Fills a cut's left tensor from the arm in `d`, by the interpolation the
// exact side uses, from values at 0, pi/2 and pi of each joint. For an arm
// whose placements change from query to query, as a redundant arm's do with
// its free joints folded in, where the exact tensor cannot be computed ahead.
inline void compute_lhs(const data& d, cut& c) {
  static constexpr double grid[3][2] = {{1.0, 0.0}, {0.0, 1.0}, {-1.0, 0.0}};
  const loop l = loop_of(d, c.reversed);
  // values[i][j][k], the joints in loop order.
  std::array<std::array<std::array<quantities, 3>, 3>, 3> v;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      for (int k = 0; k < 3; ++k) {
        v[i][j][k] = lhs_values(l, c.stripped,
                                {{{grid[i][0], grid[i][1]}, {grid[j][0], grid[j][1]},
                                  {grid[k][0], grid[k][1]}}});
      }
    }
  }
  const auto interpolate = [](quantities& f0, quantities& f1, quantities& f2, bool prismatic) {
    const quantities k = 0.5 * (f0 + f2);
    const quantities odd = 0.5 * (f0 - f2);
    const quantities even = prismatic ? quantities(k - f1) : quantities(f1 - k);
    const quantities constant = prismatic ? f1 : k;
    f0 = odd;
    f1 = even;
    f2 = constant;
  };
  const int first = c.stripped - 3;
  for (int j = 0; j < 3; ++j) {
    for (int k = 0; k < 3; ++k) {
      interpolate(v[0][j][k], v[1][j][k], v[2][j][k], l.prismatic[first]);
    }
  }
  for (int i = 0; i < 3; ++i) {
    for (int k = 0; k < 3; ++k) {
      interpolate(v[i][0][k], v[i][1][k], v[i][2][k], l.prismatic[first + 1]);
    }
  }
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      interpolate(v[i][j][0], v[i][j][1], v[i][j][2], l.prismatic[first + 2]);
    }
  }
  // From loop order to kept, multiplied, other.
  std::array<int, 3> index{};
  for (int m = 0; m < 14; ++m) {
    for (int t = 0; t < 3; ++t) {
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          index[c.kept[0] - first] = t;
          index[c.kept[1] - first] = a;
          index[c.kept[2] - first] = b;
          c.lhs[((m * 3 + t) * 3 + a) * 3 + b] = v[index[0]][index[1]][index[2]][m];
        }
      }
    }
  }
}

inline quantities evaluate_lhs(const cut& c, const std::array<std::array<double, 3>, 3>& u) {
  quantities out = quantities::Zero();
  for (int m = 0; m < 14; ++m) {
    double v = 0.0;
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        for (int e = 0; e < 3; ++e) {
          v += c.lhs[((m * 3 + a) * 3 + b) * 3 + e] * u[0][a] * u[1][b] * u[2][e];
        }
      }
    }
    out[m] = v;
  }
  return out;
}

using sigma_matrix = Eigen::Matrix<double, 12, 12>;

// Sigma(x) = s[0] + s[1] x + s[2] x^2 from six rows annihilating the right
// side's nonconstant columns. Each row is scaled to unit size, which changes
// neither the roots nor the kernel.
inline std::array<sigma_matrix, 3> sigma(const cut& c, const rhs_matrix& rhs,
                                         const Eigen::Matrix<double, 6, 14>& w,
                                         const std::array<bool, 3>& prismatic = {}) {
  // c = 1 - x^2, s = 2x, 1 = 1 + x^2, over 1 + x^2; for a prismatic joint,
  // whose variable is d itself, d = x, d^2 = x^2, 1 = 1.
  static constexpr double revolute_powers[3][3] = {{1.0, 0.0, -1.0}, {0.0, 2.0, 0.0}, {1.0, 0.0, 1.0}};
  static constexpr double prismatic_powers[3][3] = {{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}};
  const auto powers = [&](int joint, int basis, int power) {
    return prismatic[joint] ? prismatic_powers[basis][power] : revolute_powers[basis][power];
  };
  std::array<sigma_matrix, 3> s;
  for (auto& m : s) {
    m.setZero();
  }
  for (int e = 0; e < 6; ++e) {
    double E[3][3][3];
    for (int t = 0; t < 3; ++t) {
      for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
          double v = 0.0;
          for (int m = 0; m < 14; ++m) {
            double entry = c.lhs[((m * 3 + t) * 3 + a) * 3 + b];
            if (t == 2 && a == 2 && b == 2) {
              entry -= rhs(m, 8);
            }
            v += w(e, m) * entry;
          }
          E[t][a][b] = v;
        }
      }
    }
    for (int k = 0; k < 3; ++k) {
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          double v = 0.0;
          for (int t = 0; t < 3; ++t) {
            for (int a = 0; a < 3; ++a) {
              for (int b = 0; b < 3; ++b) {
                v += E[t][a][b] * powers(0, t, k) * powers(1, a, i) * powers(2, b, j);
              }
            }
          }
          s[k](e, i * 3 + j) += v;
          s[k](e + 6, (i + 1) * 3 + j) += v;
        }
      }
    }
  }
  for (int r = 0; r < 12; ++r) {
    const double scale =
        std::max({s[0].row(r).cwiseAbs().maxCoeff(), s[1].row(r).cwiseAbs().maxCoeff(),
                  s[2].row(r).cwiseAbs().maxCoeff()});
    if (scale > 0.0) {
      for (auto& m : s) {
        m.row(r) /= scale;
      }
    }
  }
  return s;
}

// The pose of the arm, and the geometric Jacobian in the base frame.
inline motion forward(const data& d, const double* q, Eigen::Matrix<double, 6, 6>* jacobian) {
  std::array<vector3, 6> origin;
  std::array<vector3, 6> axis;
  motion m;
  for (int i = 0; i < 6; ++i) {
    m = m * motion{to_matrix(d.rotation[i]), to_vector(d.translation[i])};
    const vector3 a = to_vector(d.axis[i]);
    origin[i] = m.t;
    axis[i] = m.r * a;
    m = m * (d.prismatic[i] ? motion{matrix3::Identity(), q[i] * a}
                            : motion{rotation_about(a, std::cos(q[i]), std::sin(q[i])), vector3::Zero()});
  }
  m = m * motion{to_matrix(d.tool_rotation), to_vector(d.tool_translation)};
  if (jacobian != nullptr) {
    for (int i = 0; i < 6; ++i) {
      if (d.prismatic[i]) {
        jacobian->col(i) << axis[i], vector3::Zero();
      } else {
        jacobian->col(i) << axis[i].cross(m.t - origin[i]), axis[i];
      }
    }
  }
  return m;
}

// Position error, and orientation error as the rotation vector of a small
// rotation taking the arm's frame to the target's, both in the base frame.
// Half the sum of the cross products of the frames' columns is sin(angle)
// about the axis, which falls again past a quarter turn and vanishes at a
// half: there the angle itself is taken, so that a frame half a turn off is
// as far off as it is, and never accepted.
inline Eigen::Matrix<double, 6, 1> pose_error(const motion& at, const motion& target) {
  Eigen::Matrix<double, 6, 1> e;
  vector3 o = vector3::Zero();
  for (int k = 0; k < 3; ++k) {
    o += at.r.col(k).cross(target.r.col(k));
  }
  o *= 0.5;
  const double c = 0.5 * ((at.r.transpose() * target.r).trace() - 1.0);
  if (c < 0.0) {
    const double s = o.norm();
    const double angle = std::atan2(s, c);
    o = s > 0.0 ? vector3(o * (angle / s)) : vector3(angle, 0.0, 0.0);
  }
  e << target.t - at.t, o;
  return e;
}

inline double wrap(double a) {
  constexpr double pi = 3.14159265358979323846;
  if (a > -pi && a <= pi) {
    return a;  // most angles are already in range, from atan2
  }
  a = std::remainder(a, 2.0 * pi);
  return a <= -pi ? a + 2.0 * pi : a;
}

struct options {
  int newton_steps = 8;
  // A configuration is kept when it reaches the pose within these, the
  // position relative to the arm's reach.
  double position_tolerance = 1e-8;
  double orientation_tolerance = 1e-8;
  // An eigenvalue is taken as real when its imaginary part is at most this,
  // relative; whether it was is then settled by the pose it reaches.
  double real_tolerance = 1e-3;
  // A cut is solved by the next as well when the right side's columns are
  // nearer dependent than this, relative, or the companion's leading matrix
  // is worse conditioned than this.
  double column_tolerance = 1e-3;
  double leading_tolerance = 1e-7;
  // Real roots this close, relative, are taken to coincide.
  double cluster_tolerance = 1e-5;
  // A single root this close to another, relative, that reaches no
  // configuration is taken to nearly coincide with it, and the two are
  // solved again as a cluster.
  double near_tolerance = 1e-3;
  // Whether a pose no cut is clean at is solved at a nearby pose instead, and
  // how far off, in radians and in reaches.
  bool perturb = true;
  double perturbation = 1e-4;
  // Damped steps allowed in carrying a configuration back from a nearby pose,
  // or from a caller's seed. Near a singular pose a configuration there can be
  // the square root of the nudge away, and the steps converge only linearly.
  int singular_steps = 100;
};

// What a query did, for tests and for logs.
struct report {
  int cuts_tried = 0;
  // Of the last cut tried: how near dependent its right side's columns were,
  // relative, the chart used, tan(q0/2), and the conditioning of its leading
  // matrix, and how many charts were tried before one converged.
  double columns = 0.0;
  double tau = 0.0;
  double rcond = 0.0;
  int charts_tried = 0;
  bool converged = false;
  // Over every cut tried.
  int real_roots = 0;
  int rejected = 0;  // real roots that did not reach the pose
  int repeated = 0;  // configurations found twice
  // Whether no cut was clean, and the pose was solved by way of a nearby one.
  bool perturbed = false;
};

// How far the arm can be from its base, roughly: the sum of its offsets.
inline double reach(const data& d) {
  double r = to_vector(d.tool_translation).norm();
  for (const auto& t : d.translation) {
    r += to_vector(t).norm();
  }
  return std::max(r, 1.0);
}

// Newton's steps on the arm's own forward kinematics, from q towards the
// pose, each the minimum-norm least-squares step, so that at a singular pose,
// where the configurations form a curve, they land on it rather than blow up.
// There they converge only linearly, which is why the fallback allows more.
// True if q ends within the tolerances.
inline bool refine(const data& d, const motion& target, const options& opt, double tol_p,
                   double* q, int steps) {
  Eigen::Matrix<double, 6, 6> jac;
  Eigen::Matrix<double, 6, 1> err = pose_error(forward(d, q, &jac), target);
  for (int step = 0; step < steps; ++step) {
    if (err.head<3>().norm() <= 1e-3 * tol_p &&
        err.tail<3>().norm() <= 1e-3 * opt.orientation_tolerance) {
      break;
    }
    const Eigen::Matrix<double, 6, 1> dq = jac.completeOrthogonalDecomposition().solve(err);
    if (!dq.allFinite()) {
      break;
    }
    double trial[6];
    for (int i = 0; i < 6; ++i) {
      trial[i] = q[i] + dq[i];
    }
    Eigen::Matrix<double, 6, 6> trial_jac;
    const Eigen::Matrix<double, 6, 1> trial_err = pose_error(forward(d, trial, &trial_jac), target);
    // Stalled: a step that does not take a tenth off the error will not
    // reach the tolerance in the steps left.
    if (trial_err.norm() >= 0.9 * err.norm()) {
      if (trial_err.norm() < err.norm()) {
        std::copy(trial, trial + 6, q);
        err = trial_err;
      }
      break;
    }
    std::copy(trial, trial + 6, q);
    err = trial_err;
    jac = trial_jac;
  }
  return err.head<3>().norm() <= tol_p && err.tail<3>().norm() <= opt.orientation_tolerance;
}

// Levenberg and Marquardt's steps, for where Newton's do not serve: from a
// configuration far from the pose, or at a pose where the Jacobian loses rank
// and the minimum-norm step stalls, as it does at the corner where the elbow
// is straight and the wrist singular at once. The damping falls after a step
// that helps and rises after one that does not, so near a regular
// configuration the steps are Newton's. True if q ends within the tolerances.
inline bool refine_damped(const data& d, const motion& target, const options& opt, double tol_p,
                          double* q, int steps) {
  Eigen::Matrix<double, 6, 6> jac;
  Eigen::Matrix<double, 6, 1> err = pose_error(forward(d, q, &jac), target);
  double damping = 1e-6;
  for (int step = 0; step < steps; ++step) {
    if (err.head<3>().norm() <= 1e-3 * tol_p &&
        err.tail<3>().norm() <= 1e-3 * opt.orientation_tolerance) {
      break;
    }
    Eigen::Matrix<double, 6, 6> normal = jac.transpose() * jac;
    normal.diagonal().array() += damping;
    const Eigen::Matrix<double, 6, 1> dq = normal.ldlt().solve(jac.transpose() * err);
    if (!dq.allFinite()) {
      break;
    }
    double trial[6];
    for (int i = 0; i < 6; ++i) {
      trial[i] = q[i] + dq[i];
    }
    Eigen::Matrix<double, 6, 6> trial_jac;
    const Eigen::Matrix<double, 6, 1> trial_err = pose_error(forward(d, trial, &trial_jac), target);
    if (trial_err.norm() < err.norm()) {
      std::copy(trial, trial + 6, q);
      err = trial_err;
      jac = trial_jac;
      damping = std::max(0.3 * damping, 1e-15);
    } else {
      damping *= 10.0;
      if (damping > 1e10) {
        break;
      }
    }
  }
  return err.head<3>().norm() <= tol_p && err.tail<3>().norm() <= opt.orientation_tolerance;
}

// Appends q to out unless a configuration within rounding of it is there.
// Angles are wrapped into (-pi, pi]; displacements are not.
inline bool append_new(const data& d, double* q, double* out, int& written) {
  constexpr double pi = 3.14159265358979323846;
  for (int i = 0; i < 6; ++i) {
    q[i] = d.prismatic[i] ? q[i] : wrap(q[i]);
  }
  // Both in (-pi, pi], so a gap needs at most one turn taken off; and a
  // configuration differs from one seen as soon as one joint does.
  for (int seen = 0; seen < written; ++seen) {
    bool same = true;
    for (int i = 0; i < 6 && same; ++i) {
      double gap = std::abs(out[seen * 6 + i] - q[i]);
      if (!d.prismatic[i] && gap > pi) {
        gap = 2.0 * pi - gap;
      }
      same = gap < 1e-6 * pi;
    }
    if (same) {
      return false;
    }
  }
  std::copy(q, q + 6, out + written * 6);
  ++written;
  return true;
}

// Solves by one cut, appending to `out` the configurations not already there.
// The roots a cut rejected, where they had got to, kept for the last resort
// at a singular pose.
struct rejects {
  std::array<double, 6 * 72> q{};
  int count = 0;
};

// How a cut fared at a pose. Ill conditioned is the cut's own trouble, and
// another cut, with another right side, may not share it. Coinciding roots,
// or an exact cut's rejected one, are the pose's trouble: a symmetric or
// singular pose shows them to every cut, and only a nudged pose helps.
enum class cut_outcome { clean, ill_conditioned, unclean };

// The change of a cut's monomials x_a^i x_b^j, i <= 3, j <= 2, at index
// 3 i + j, that turns both tangents' charts. A tangent x = a / b, and x^i of
// degree n as the binary form a^i b^(n - i), becomes (c a - s b)^i
// (s a + c b)^(n - i): the joint's angle less twice the turn, so that a joint
// at pi, its tangent at infinity, has a finite one. The turns are angles no
// robot description favours.
inline const Eigen::Matrix<double, 12, 12>& turned_charts() {
  static const Eigen::Matrix<double, 12, 12> change = [] {
    // For one tangent of degree n: entry (k, i), the coefficient of a^k
    // b^(n - k) in the turned form i.
    const auto one = [](int n, double angle) {
      const double c = std::cos(angle);
      const double s = std::sin(angle);
      Eigen::Matrix<double, 4, 4> m = Eigen::Matrix<double, 4, 4>::Zero();
      for (int i = 0; i <= n; ++i) {
        std::array<double, 5> poly{1.0, 0.0, 0.0, 0.0, 0.0};  // by power of a
        for (int f = 0; f < n; ++f) {
          // Multiply by (c a - s b) for the first i factors, (s a + c b) after.
          const double in_a = f < i ? c : s;
          const double in_b = f < i ? -s : c;
          std::array<double, 5> next{};
          for (int k = 0; k < 4; ++k) {
            next[k + 1] += in_a * poly[k];
            next[k] += in_b * poly[k];
          }
          poly = next;
        }
        for (int k = 0; k <= n; ++k) {
          m(k, i) = poly[k];
        }
      }
      return m;
    };
    const Eigen::Matrix<double, 4, 4> ta = one(3, 0.3827);
    const Eigen::Matrix<double, 4, 4> tb = one(2, 0.7209);
    Eigen::Matrix<double, 12, 12> out;
    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 3; ++j) {
        for (int k = 0; k < 4; ++k) {
          for (int l = 0; l < 3; ++l) {
            out(i * 3 + j, k * 3 + l) = ta(k, i) * tb(l, j);
          }
        }
      }
    }
    return out;
  }();
  return change;
}

// Solves by one cut, appending to `out` the configurations not already there.
inline cut_outcome solve_cut(const data& d, const cut& c, const motion& target, const options& opt,
                      double* out, int& written, int capacity, double* unrefined, report& r,
                      rejects* kept = nullptr) {
  const loop l = loop_of(d, c.reversed);
  const motion pose = c.reversed ? target.inverse() : target;

  const rhs_matrix rhs = rhs_tensor(c, l, pose);
  const Eigen::ColPivHouseholderQR<Eigen::Matrix<double, 14, 8>> qr(rhs.leftCols<8>());
  const Eigen::Matrix<double, 14, 14> q = qr.householderQ();
  const Eigen::Matrix<double, 6, 14> w = q.rightCols<6>().transpose();
  const std::array<bool, 3> slides{l.prismatic[c.kept[0]], l.prismatic[c.kept[1]],
                                   l.prismatic[c.kept[2]]};
  const auto s = sigma(c, rhs, w, slides);
  const double r_first = std::abs(qr.matrixQR()(0, 0));
  r.columns = r_first > 0.0 ? std::abs(qr.matrixQR()(7, 7)) / r_first : 0.0;

  // Sigma(x) m = 0 as an ordinary eigenproblem, in the tangent of the kept
  // angle measured from some origin q0, y = tan((q - q0)/2) with
  // tan(q0/2) = tau. Then x = (y + tau) / (1 - tau y), and
  // (1 - tau y)^2 Sigma(x) = C0 + C1 y + L y^2 with
  //
  //   C0 = S0 + tau S1 + tau^2 S2,
  //   C1 = -2 tau S0 + (1 - tau^2) S1 + 2 tau S2,
  //   L  = tau^2 S0 - tau S1 + S2 = tau^2 Sigma(-1/tau),
  //
  // and the companion matrix needs L inverted. L is singular exactly when a
  // configuration has the kept joint at q0 + pi. So the origin is 0 unless L
  // is ill conditioned there, and otherwise the best conditioned of a few
  // others, at angles no robot description is likely to favour: at q0 = pi/2
  // the companion of an arm whose axes are coordinate axes has been seen to
  // defeat Eigen's QR iteration. An origin whose eigenproblem does not
  // converge gives way to the next. The generalised eigenproblem that would
  // avoid the inverse altogether costs three times as much in Eigen.
  using lu12 = Eigen::PartialPivLU<sigma_matrix>;
  using companion_matrix = Eigen::Matrix<double, 24, 24>;
  static constexpr double origins[] = {0.0, 0.41421356237309503, -0.61803398874989485,
                                       1.7320508075688772, -2.414213562373095};
  struct chart {
    double tau;
    double rcond;
  };
  std::array<chart, 5> charts{};
  for (int k = 0; k < 5; ++k) {
    const double t = origins[k];
    charts[k] = {t, lu12(t * t * s[0] - t * s[1] + s[2]).rcond()};
  }
  // The origin 0 first when it will do, then the rest best conditioned first.
  std::sort(charts.begin() + 1, charts.end(),
            [](const chart& a, const chart& b) { return a.rcond > b.rcond; });
  if (charts[0].rcond < 1e-6 && charts[1].rcond > charts[0].rcond) {
    std::swap(charts[0], charts[1]);
  }

  double tau = 0.0;
  lu12 lead;
  sigma_matrix c0, c1, leading;
  Eigen::Matrix<std::complex<double>, 24, 1> values;
  bool solved = false;
  r.charts_tried = 0;
  for (const chart& ch : charts) {
    ++r.charts_tried;
    tau = ch.tau;
    r.tau = tau;
    r.rcond = ch.rcond;
    leading = tau * tau * s[0] - tau * s[1] + s[2];
    lead.compute(leading);
    c0 = s[0] + tau * s[1] + tau * tau * s[2];
    c1 = -2.0 * tau * s[0] + (1.0 - tau * tau) * s[1] + 2.0 * tau * s[2];
    companion_matrix companion = companion_matrix::Zero();
    companion.topRightCorner<12, 12>().setIdentity();
    companion.bottomLeftCorner<12, 12>() = -lead.solve(c0);
    companion.bottomRightCorner<12, 12>() = -lead.solve(c1);
    if (!companion.allFinite()) {
      continue;
    }
    // Eigenvalues only: the eigenvectors would cost as much again, and each
    // real root's kernel vector is found from its own 12 x 12 matrix instead.
    const Eigen::EigenSolver<companion_matrix> eigen(companion, false);
    if (eigen.info() == Eigen::Success) {
      values = eigen.eigenvalues();
      solved = true;
      break;
    }
  }
  r.converged = solved;
  const bool well_conditioned =
      solved && r.columns >= opt.column_tolerance && r.rcond >= opt.leading_tolerance;
  if (!solved) {
    return cut_outcome::ill_conditioned;
  }

  const double tol_p = opt.position_tolerance * reach(d);

  // The real roots, in order, gathered into clusters of roots that coincide.
  // Several configurations can share the kept angle: by accident at the
  // symmetric poses robots are commanded to, a tool pointing straight down
  // say, and at every pose on an arm with a symmetry, as the wrist flip of a
  // spherical wrist leaves its arm's joints alone and the flip of a shoulder
  // whose axes meet leaves the wrist's. Then Sigma(y) has a kernel of that
  // dimension, holding each configuration's monomials, and no single vector of
  // it is any of them; they are separated inside it.
  std::array<double, 24> reals{};
  int real_count = 0;
  for (int k = 0; k < 24; ++k) {
    const std::complex<double> y = values[k];
    if (std::isfinite(y.real()) && std::isfinite(y.imag()) &&
        std::abs(y.imag()) <= opt.real_tolerance * (1.0 + std::abs(y))) {
      reals[real_count++] = y.real();
    }
  }
  std::sort(reals.begin(), reals.begin() + real_count);
  r.real_roots += real_count;
  const int rejected_before = r.rejected;
  bool coincide = false;

  // One root and its monomials, carried to a configuration and kept if it
  // reaches the pose and is new. True if it was.
  const auto carry = [&](double yr, const Eigen::Matrix<double, 12, 1>& mono) -> bool {
    // A cluster carries several roots at once, so the room left is checked
    // here, before anything is written to `out` or `unrefined`.
    if (written >= capacity) {
      return false;
    }
    // Each of the other two tangents is a ratio of monomials one power
    // apart; take the pair largest in size, as an angle, so that a joint at
    // pi is a zero denominator rather than an infinite tangent.
    // A prismatic joint's value is the ratio itself.
    const auto angle_from = [&](bool first) {
      const bool prismatic = slides[first ? 1 : 2];
      double num = 0.0, den = 0.0, size = -1.0;
      for (int i = 0; i < (first ? 3 : 4); ++i) {
        for (int j = 0; j < (first ? 3 : 2); ++j) {
          const double hi = first ? mono[(i + 1) * 3 + j] : mono[i * 3 + j + 1];
          const double lo = mono[i * 3 + j];
          if (hi * hi + lo * lo > size) {
            size = hi * hi + lo * lo;
            num = hi;
            den = lo;
          }
        }
      }
      return prismatic ? num / den : 2.0 * std::atan2(num, den);
    };
    std::array<double, 6> loop_q{};
    // tan(q/2) = (y + tau) / (1 - tau y), as an angle, so that q = pi is a
    // zero denominator and nothing worse.
    loop_q[c.kept[0]] = slides[0] ? (yr + tau) / (1.0 - tau * yr)
                                  : 2.0 * std::atan2(yr + tau, 1.0 - tau * yr);
    if (!std::isfinite(loop_q[c.kept[0]]) || !std::isfinite(loop_q[c.kept[1]]) ||
        !std::isfinite(loop_q[c.kept[2]])) {
      return false;  // a displacement at infinity
    }
    loop_q[c.kept[1]] = angle_from(true);
    loop_q[c.kept[2]] = angle_from(false);

    // The right side's joints, from the system they were eliminated from:
    // N X = lhs - constant, in least squares.
    std::array<std::array<double, 3>, 3> u;
    for (int j = 0; j < 3; ++j) {
      const double t = loop_q[c.kept[j]];
      u[j] = slides[j] ? std::array<double, 3>{t, t * t, 1.0}
                       : std::array<double, 3>{std::cos(t), std::sin(t), 1.0};
    }
    const quantities rhs_side = evaluate_lhs(c, u) - rhs.col(8);
    const Eigen::Matrix<double, 8, 1> products = qr.solve(rhs_side);
    // (c1, s1) at the products with the second joint's constant, (c2, s2) at
    // those with the first's; a displacement is its own coefficient there.
    loop_q[c.rhs[0]] = l.prismatic[c.rhs[0]] ? products[2] : std::atan2(products[5], products[2]);
    loop_q[c.rhs[1]] = l.prismatic[c.rhs[1]] ? products[6] : std::atan2(products[7], products[6]);

    // The removed joint, from the loop: O0 R0 ... O5 R5 Tool P^-1 = I.
    motion before;
    for (int i = 0; i < c.stripped; ++i) {
      before = before * l.at(i, loop_q[i]);
    }
    before = before * l.origin[c.stripped];
    motion after;
    for (int i = c.stripped + 1; i < 6; ++i) {
      after = after * l.at(i, loop_q[i]);
    }
    after = after * l.tool * pose.inverse();
    const matrix3 turn = (before.inverse() * after.inverse()).r;
    const vector3 axis = l.axis[c.stripped];
    const vector3 vee(turn(2, 1) - turn(1, 2), turn(0, 2) - turn(2, 0), turn(1, 0) - turn(0, 1));
    loop_q[c.stripped] = std::atan2(0.5 * axis.dot(vee), 0.5 * (turn.trace() - 1.0));

    double qv[6];
    for (int i = 0; i < 6; ++i) {
      qv[c.reversed ? 5 - i : i] = loop_q[i];
    }
    if (unrefined != nullptr) {
      for (int i = 0; i < 6; ++i) {
        unrefined[written * 6 + i] = d.prismatic[i] ? qv[i] : wrap(qv[i]);
      }
    }

    if (!refine(d, target, opt, tol_p, qv, opt.newton_steps)) {
      ++r.rejected;
      if (kept != nullptr && kept->count < 72) {
        std::copy(qv, qv + 6, kept->q.begin() + 6 * kept->count++);
      }
      return false;  // not a configuration: a root some cuts have beyond them
    }
    return append_new(d, qv, out, written);
  };

  // A cluster of `multiplicity` real roots at yr: the kernel of Sigma there,
  // and in it each configuration's monomials, carried; returns how many
  // configurations it gave.
  const auto cluster = [&](double yr, int multiplicity) -> int {
    // The kernel K from the smallest singular vectors, and in it the vectors
    // m = K c with m(i + 1, j) + lambda m(i, j + 1) = (x_a + lambda x_b) m(i, j)
    // for i < 3, j < 2: a k x k eigenproblem whose eigenvectors are the
    // configurations' monomials, lambda separating those that share x_a too.
    // The near-kernel by block inverse iteration: k vectors, two solves
    // each with the matrix shifted a little off the root, orthonormalised. As
    // with one root, the matrix being singular to rounding along exactly this
    // subspace is what makes two steps enough; an SVD would cost ten times as
    // much, and a symmetric arm has a cluster at every pose.
    const int k = std::min(multiplicity, 6);
    const double shift = yr + 1e-10 * (1.0 + std::abs(yr));
    const lu12 at(c0 + shift * c1 + shift * shift * leading);
    Eigen::Matrix<double, 12, Eigen::Dynamic> block(12, k);
    for (int col = 0; col < k; ++col) {
      for (int i = 0; i < 12; ++i) {
        block(i, col) = std::cos(1.0 + 0.7 * i + 2.3 * col);  // generic, fixed
      }
    }
    for (int step = 0; step < 2; ++step) {
      block = at.solve(block);
      const Eigen::HouseholderQR<Eigen::Matrix<double, 12, Eigen::Dynamic>> qr_block(block);
      block = qr_block.householderQ() * Eigen::Matrix<double, 12, Eigen::Dynamic>::Identity(12, k);
    }
    if (!block.allFinite()) {
      coincide = true;
      return 0;
    }
    const Eigen::Matrix<double, 12, Eigen::Dynamic> kernel = block;
    // The separation reads the other two kept joints' tangents off ratios of
    // monomials, and a joint at pi has its tangent at infinity: two
    // configurations of a cluster with that joint at pi both have an infinite
    // eigenvalue below, and are not separated. So the kernel is taken to
    // turned charts first, a change of the monomials under which no joint a
    // robot is commanded to has its tangent at infinity; the eigenvectors are
    // the same, and carry the kernel itself.
    const Eigen::Matrix<double, 12, Eigen::Dynamic> turned = turned_charts() * kernel;
    constexpr double lambda = 0.6180339887498949;
    Eigen::Matrix<double, 6, Eigen::Dynamic> lower(6, k), upper(6, k);
    int row = 0;
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 2; ++j, ++row) {
        lower.row(row) = turned.row(i * 3 + j);
        upper.row(row) = turned.row((i + 1) * 3 + j) + lambda * turned.row(i * 3 + j + 1);
      }
    }
    int carried = 0;
    const Eigen::MatrixXd reduced = lower.colPivHouseholderQr().solve(upper);
    const Eigen::EigenSolver<Eigen::MatrixXd> separate(reduced, true);
    if (separate.info() == Eigen::Success) {
      for (int e = 0; e < k; ++e) {
        const std::complex<double> v = separate.eigenvalues()[e];
        if (std::abs(v.imag()) > opt.real_tolerance * (1.0 + std::abs(v))) {
          continue;
        }
        Eigen::VectorXcd cv = separate.eigenvectors().col(e);
        Eigen::Index big = 0;
        cv.cwiseAbs().maxCoeff(&big);
        cv /= cv[big];
        const Eigen::Matrix<double, 12, 1> mono = kernel * cv.real();
        if (mono.allFinite() && mono.norm() > 0.0 && carry(yr, mono / mono.norm())) {
          ++carried;
        }
      }
    }
    return carried;
  };

  // Single roots that reached no configuration, by their place in `reals`.
  std::array<bool, 24> failed{};
  for (int first = 0; first < real_count && written < capacity;) {
    int last = first + 1;
    while (last < real_count &&
           reals[last] - reals[last - 1] <= opt.cluster_tolerance * (1.0 + std::abs(reals[last]))) {
      ++last;
    }
    const int multiplicity = last - first;
    const int index = first;
    double yr = 0.0;
    for (int k = first; k < last; ++k) {
      yr += reals[k];
    }
    yr /= multiplicity;
    first = last;

    if (multiplicity == 1) {
      // The kernel by two steps of inverse iteration, from a vector no kernel
      // is orthogonal to but by accident. The matrix is singular to rounding,
      // which makes the steps converge at once; it is shifted off the root by a
      // little more than that, or a pivot can be exactly zero.
      const double shift = yr + 1e-10 * (1.0 + std::abs(yr));
      const lu12 at(c0 + shift * c1 + shift * shift * leading);
      Eigen::Matrix<double, 12, 1> mono;
      for (int i = 0; i < 12; ++i) {
        mono[i] = 1.0 + 0.1 * i;
      }
      for (int step = 0; step < 2; ++step) {
        mono = at.solve(mono);
        const double norm = mono.norm();
        if (!(norm > 0.0) || !std::isfinite(norm)) {
          break;
        }
        mono /= norm;
      }
      failed[index] = !(mono.allFinite() && carry(yr, mono));
      continue;
    }

    const int carried = cluster(yr, multiplicity);
    // A cluster is accounted for when it gave a configuration for each of its
    // roots; otherwise the caller solves at a nearby pose as well.
    coincide = coincide || carried < multiplicity;
  }
  // A single root that reached no configuration, with another real root
  // within near_tolerance, may be one of two that nearly coincide, just
  // outside cluster_tolerance: its kernel vector then mixes the two
  // configurations' monomials and neither comes back. Its group of near roots
  // is taken again as a cluster, which separates them; roots of it that came
  // back alone come back again and are not repeated.
  std::array<bool, 24> regrouped{};
  for (int i = 0; i < real_count && written < capacity; ++i) {
    if (!failed[i] || regrouped[i]) {
      continue;
    }
    int lo = i, hi = i;
    while (lo > 0 && reals[lo] - reals[lo - 1] <= opt.near_tolerance * (1.0 + std::abs(reals[lo]))) {
      --lo;
    }
    while (hi + 1 < real_count && reals[hi + 1] - reals[hi] <= opt.near_tolerance * (1.0 + std::abs(reals[hi]))) {
      ++hi;
    }
    if (hi == lo) {
      continue;  // alone: a root that is no configuration, as some cuts have
    }
    double yr = 0.0;
    int before = 0;
    for (int k = lo; k <= hi; ++k) {
      yr += reals[k];
      regrouped[k] = true;
      before += failed[k] ? 0 : 1;
    }
    const int multiplicity = hi - lo + 1;
    yr /= multiplicity;
    coincide = coincide || before + cluster(yr, multiplicity) < multiplicity;
  }
  // Clean when nothing suggests a configuration was lost: every cluster gave
  // a configuration for each of its roots, and an exact cut rejected none.
  const bool clean = !coincide && (!c.exact || r.rejected == rejected_before);
  if (!well_conditioned) {
    return cut_outcome::ill_conditioned;
  }
  return clean ? cut_outcome::clean : cut_outcome::unclean;
}

// Damped steps from a configuration of the caller's, for the poses the
// elimination returns nothing at: the corner of the reachable poses where an
// arm of the Universal Robots shape has its elbow straight and its wrist
// singular at once, which every nudge leaves. It finds a configuration only
// when `seed` is near one, as a planner's current state often is. Writes the
// configuration, angles in (-pi, pi], to `out` and returns whether it reaches
// the pose.
inline bool refine_from(const data& d, const double* position, const double* rotation,
                        const double* seed, double* out, const options& opt = {}) {
  matrix3 target_r;
  target_r << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5],
      rotation[6], rotation[7], rotation[8];
  const motion target{target_r, vector3(position[0], position[1], position[2])};
  double q[6];
  std::copy(seed, seed + 6, q);
  if (!refine_damped(d, target, opt, opt.position_tolerance * reach(d), q, opt.singular_steps)) {
    return false;
  }
  for (int i = 0; i < 6; ++i) {
    out[i] = wrap(q[i]);
  }
  return true;
}

// Writes up to `capacity` configurations, six joint angles each in
// (-pi, pi], for the tool at `position` with orientation `rotation`, a
// row-major rotation matrix. Returns how many were written. `unrefined`, if
// given, receives each configuration of the first cut as the elimination
// produced it, before Newton's steps, for measuring the elimination itself.
inline int solve(const data& d, const double* position, const double* rotation, double* out,
                 int capacity, const options& opt = {}, double* unrefined = nullptr,
                 report* rep = nullptr) {
  report local;
  report& r = rep != nullptr ? *rep : local;
  r = report{};
  matrix3 target_r;
  target_r << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5],
      rotation[6], rotation[7], rotation[8];
  const motion target{target_r, vector3(position[0], position[1], position[2])};

  // The next cut is tried only while the last was ill conditioned; roots
  // that coincide go straight to a nudged pose, since every cut sees them.
  int written = 0;
  cut_outcome outcome = cut_outcome::ill_conditioned;
  rejects kept;
  for (int k = 0; k < d.cut_count && k < max_cuts && outcome == cut_outcome::ill_conditioned;
       ++k) {
    ++r.cuts_tried;
    outcome = solve_cut(d, d.cuts[k], target, opt, out, written, capacity,
                        k == 0 ? unrefined : nullptr, r, &kept);
  }
  if (outcome == cut_outcome::clean || !opt.perturb) {
    return written;
  }

  // No cut was clean here. Solve at a pose a little way off, which is
  // generic where this one is not, and carry each configuration found there
  // back to this pose by Newton's steps. From a ten-thousandth of a radian
  // they converge in two or three; at a singular pose they land on the curve
  // of configurations there, giving points of it. A pose on the boundary of
  // the workspace can be nudged out of it, and the elbow straight on an arm
  // of the Universal Robots shape, its zero configuration among them, is on
  // it. So a nudge that finds nothing gives way to the opposite one, then to
  // nudges towards the base and away from it, one of which is inward at an
  // outer boundary and the other at an inner one, then to one about another
  // axis.
  r.perturbed = true;
  const double size = opt.perturbation;
  const double tol_p = opt.position_tolerance * reach(d);
  const vector3 a1(0.48, -0.6, 0.64);
  const vector3 t1(-0.36, 0.48, 0.8);
  const vector3 a2(0.0, 0.8, 0.6);
  const vector3 t2(0.8, 0.0, -0.6);
  // Towards the base, in the tool's frame, since the nudge multiplies on the
  // right.
  vector3 inward = -(target.r.transpose() * target.t);
  inward = inward.norm() > 0.0 ? vector3(inward.normalized()) : t1;
  const double step = size * reach(d);
  const matrix3 small = Eigen::AngleAxisd(size, a1).toRotationMatrix();
  const motion nudges[5] = {{small, step * t1},
                            {small.transpose(), -step * t1},
                            {small, step * inward},
                            {small.transpose(), -step * inward},
                            {Eigen::AngleAxisd(size, a2).toRotationMatrix(), step * t2}};
  const int before = written;
  for (const motion& nudge : nudges) {
    const motion nearby = target * nudge;
    std::array<double, 6 * 32> found{};
    int found_count = 0;
    report ignored;
    for (int k = 0; k < d.cut_count && k < max_cuts; ++k) {
      if (solve_cut(d, d.cuts[k], nearby, opt, found.data(), found_count, 32, nullptr, ignored) !=
          cut_outcome::ill_conditioned) {
        break;
      }
    }
    for (int k = 0; k < found_count && written < capacity; ++k) {
      double q[6];
      std::copy(found.begin() + 6 * k, found.begin() + 6 * k + 6, q);
      if (refine_damped(d, target, opt, tol_p, q, opt.singular_steps)) {
        append_new(d, q, out, written);
      }
    }
    if (written > before) {
      break;
    }
  }

  // Where every nudge leaves the workspace, as at a pose with the elbow
  // straight and the wrist singular at once, which sits at a corner of the
  // reachable poses, the roots rejected here are what is left: near
  // configurations of the curve, but not near enough for the first steps.
  if (written == before) {
    for (int k = 0; k < kept.count && written < capacity; ++k) {
      double q[6];
      std::copy(kept.q.begin() + 6 * k, kept.q.begin() + 6 * k + 6, q);
      if (refine_damped(d, target, opt, tol_p, q, opt.singular_steps)) {
        append_new(d, q, out, written);
      }
    }
  }
  return written;
}

// An arm of more than six joints with some held, as IKFast holds its free
// joints: the whole arm, which joints are held, and the six-joint data the
// formulation chose cuts for, with the cuts whose left side a held joint's
// placement falls inside marked, to be recomputed at each query.
constexpr int max_joints = 9;

// Paden and Kahan's second subproblem: the angles (u, v) with
// Rot(a, u) Rot(b, v) p = t, for unit axes a and b through one point that are
// not parallel. Up to two solutions, written to `out` as pairs; returns how
// many.
inline int two_turns(const vector3& a, const vector3& b, const vector3& p, const vector3& t,
                     double* out, double* cs = nullptr) {
  const double c12 = a.dot(b);
  const double denominator = c12 * c12 - 1.0;
  if (std::abs(denominator) < 1e-12) {
    return 0;
  }
  const double alpha = (c12 * b.dot(p) - a.dot(t)) / denominator;
  const double beta = (c12 * a.dot(t) - b.dot(p)) / denominator;
  const vector3 n = a.cross(b);
  double gamma2 = (p.dot(p) - alpha * alpha - beta * beta - 2.0 * alpha * beta * c12) / n.dot(n);
  if (gamma2 < -1e-10 * (1.0 + p.dot(p))) {
    return 0;
  }
  gamma2 = std::max(gamma2, 0.0);
  // The angle, and with `cs` its cosine and sine, from the two arguments of
  // atan2 rather than from the angle again.
  const auto turn_between = [](const vector3& w, const vector3& from, const vector3& to, double* c_s) {
    const vector3 f = from - w * w.dot(from);
    const vector3 g = to - w * w.dot(to);
    const double y = w.dot(f.cross(g)), x = f.dot(g);
    if (c_s != nullptr) {
      const double r = std::sqrt(x * x + y * y);
      c_s[0] = r > 0.0 ? x / r : 1.0;
      c_s[1] = r > 0.0 ? y / r : 0.0;
    }
    return std::atan2(y, x);
  };
  int found = 0;
  for (const double sign : {1.0, -1.0}) {
    const vector3 z = alpha * a + beta * b + sign * std::sqrt(gamma2) * n;
    out[2 * found] = turn_between(a, z, t, cs != nullptr ? cs + 4 * found : nullptr);
    out[2 * found + 1] = turn_between(b, p, z, cs != nullptr ? cs + 4 * found + 2 : nullptr);
    ++found;
    if (gamma2 == 0.0) {
      break;
    }
  }
  return found;
}

// --- Closed forms with a spherical wrist ---------------------------------
//
// Shared by the closed forms below: the arm's axes and points at the zero
// configuration in the base frame, as a product of exponentials sees them,
// and the last three joints, which meet at the wrist centre, solved as a
// rotation once the first three are known.

// a cos q + b sin q = c: up to two solutions, one where they coincide.
inline int trig_solve(double a, double b, double c, double* q) {
  const double r = std::hypot(a, b);
  if (r < 1e-14 || std::abs(c) > r * (1.0 + 1e-9)) {
    return 0;
  }
  const double base = std::atan2(b, a), spread = std::acos(std::clamp(c / r, -1.0, 1.0));
  q[0] = base + spread;
  q[1] = base - spread;
  return spread < 1e-12 ? 1 : 2;
}

inline motion target_of(const double* position, const double* rotation) {
  matrix3 rm;
  rm << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5], rotation[6],
      rotation[7], rotation[8];
  return {rm, vector3(position[0], position[1], position[2])};
}

struct held_arm;
inline void hold_geometry(const held_arm& h, const double* free_values, data& d);

struct zero_frame {
  std::array<vector3, 6> w, p;
  // Set by solve_held between held joints, where the data passed to finish
  // carries the joints' kinds but not this query's geometry: the geometry is
  // then written only if an answer needs Newton's steps, which is rare.
  const held_arm* lazy_arm = nullptr;
  const double* lazy_values = nullptr;
  motion home;
  vector3 c = vector3::Zero();  // the wrist centre
  vector3 s = vector3::Zero();  // the nearest point of the first two axes
  double tolerance = 0.0;       // options' position tolerance, scaled by the reach

  zero_frame() = default;
  explicit zero_frame(const data& d) {
    motion f;
    for (int i = 0; i < 6; ++i) {
      f = f * motion{to_matrix(d.rotation[i]), to_vector(d.translation[i])};
      w[i] = (f.r * to_vector(d.axis[i])).normalized();
      p[i] = f.t;
    }
    home = f * motion{to_matrix(d.tool_rotation), to_vector(d.tool_translation)};
    c = meet(3, 5);
    s = meet(0, 1);
    tolerance = options{}.position_tolerance * reach(d);
  }

  // The point nearest the axes from `first` to `last`.
  vector3 meet(int first, int last) const {
    matrix3 a = matrix3::Zero();
    vector3 b = vector3::Zero();
    for (int k = first; k <= last; ++k) {
      const matrix3 off = matrix3::Identity() - w[k] * w[k].transpose();
      a += off;
      b += off * p[k];
    }
    return a.ldlt().solve(b);  // symmetric, and definite unless the axes are parallel
  }

  // Where the target puts the point C of the arm at its zero configuration,
  // which the last three joints do not move.
  vector3 centre_at(const motion& target, const vector3& c) const {
    return target.r * (home.r.transpose() * (c - home.t)) + target.t;
  }

  // With the first three joints known: the wrist, Paden and Kahan's second
  // subproblem and a last turn, and each configuration appended. One is
  // checked by where it puts the wrist centre and whether the last turn is a
  // turn at all, which costs far less than the arm's forward kinematics; only
  // one that fails, near a boundary of a subproblem, is taken through
  // Newton's steps and kept if they reach the pose.
  //
  // `cs`, if given, holds the cosines and sines of q0, q1 and q2, which the
  // closed forms mostly have already, so that they are not computed again.
  void finish(const data& d, const motion& target, const vector3& c, const vector3& centre,
              double q0, double q1, double q2, double* out, int& written, int capacity,
              const double* cs = nullptr) const {
    // A first joint that slides moves the rest along its axis by q0.
    const bool slide = d.prismatic[0];
    const matrix3 r0 = slide ? matrix3(matrix3::Identity())
                             : cs != nullptr ? rotation_about(w[0], cs[0], cs[1])
                                             : rotation_about(w[0], std::cos(q0), std::sin(q0));
    const matrix3 r1 = cs != nullptr ? rotation_about(w[1], cs[2], cs[3]) : rotation_about(w[1], std::cos(q1), std::sin(q1));
    const matrix3 r2 = cs != nullptr ? rotation_about(w[2], cs[4], cs[5]) : rotation_about(w[2], std::cos(q2), std::sin(q2));
    const vector3 placed = slide ? vector3(q0 * w[0] + p[1] + r1 * (p[2] - p[1] + r2 * (c - p[2])))
                                 : vector3(p[0] + r0 * (p[1] - p[0] + r1 * (p[2] - p[1] + r2 * (c - p[2]))));
    const bool placed_well = (placed - centre).norm() <= 1e-3 * tolerance;
    const matrix3 rest = (r0 * r1 * r2).transpose() * target.r * home.r.transpose();
    double wrist[4], wcs[8];
    const int n34 = two_turns(w[3], w[4], w[5], rest * w[5], wrist, wcs);
    for (int m = 0; m < n34 && written < capacity; ++m) {
      const double q3 = wrist[2 * m], q4 = wrist[2 * m + 1];
      const matrix3 last = (rotation_about(w[3], wcs[4 * m], wcs[4 * m + 1]) *
                            rotation_about(w[4], wcs[4 * m + 2], wcs[4 * m + 3]))
                               .transpose() *
                           rest;
      const vector3 vee(last(2, 1) - last(1, 2), last(0, 2) - last(2, 0), last(1, 0) - last(0, 1));
      const double sy = 0.5 * w[5].dot(vee), cx = 0.5 * (last.trace() - 1.0);
      const double q5 = std::atan2(sy, cx);
      const double r5 = std::sqrt(sy * sy + cx * cx);
      double q[6] = {q0, q1, q2, q3, q4, q5};
      const bool turned_well =
          r5 > 0.0 && (last - rotation_about(w[5], cx / r5, sy / r5)).norm() <= 1e-3 * options{}.orientation_tolerance;
      bool kept = placed_well && turned_well;
      if (!kept && lazy_arm != nullptr) {
        data fresh = d;
        hold_geometry(*lazy_arm, lazy_values, fresh);
        kept = refine(fresh, target, options{}, tolerance, q, 8);
      } else if (!kept) {
        kept = refine(d, target, options{}, tolerance, q, 8);
      }
      if (kept) {
        append_new(d, q, out, written);
      }
    }
  }
};

// --- A shoulder pair and a wrist ----------------------------------------
//
// An arm whose first two axes meet at a point S and whose last three meet at
// the wrist centre C, with the third axis through neither: the KUKA iiwa with
// its upper arm held, and any arm of seven joints of its shape. Written as a
// product of exponentials about the axes at the zero configuration, the wrist
// joints fix C, so the target fixes where C goes, W; the first two fix S, so
// |W - S| depends on the third alone, which turns C about its axis to a point
// at that distance from S: Paden and Kahan's third subproblem, two solutions.
// The first two then carry that point to W about S, their second, two more;
// and the wrist is a rotation about three meeting axes, their second again
// and a last turn. Eight at most, each taken to the pose by Newton's steps and
// checked by where it puts the wrist centre.
inline int solve_pieper(const data& d, const zero_frame& z, const double* position,
                        const double* rotation, double* out, int capacity) {
  const vector3 &s = z.s, &c = z.c;
  const motion target = target_of(position, rotation);
  const vector3 centre = z.centre_at(target, c);
  const vector3 v = centre - s;
  const auto& w = z.w;
  const auto& p = z.p;
  // The third joint: |p2 + Rot(w2, q)(C - p2) - S| = |v|, which is
  // a cos q + b sin q = e in the parts of C - p2 and S - p2 across w2.
  const vector3 u = c - p[2], g = s - p[2];
  const vector3 ua = u - w[2] * w[2].dot(u), ga = g - w[2] * w[2].dot(g);
  const double along = w[2].dot(u - g);
  double q2s[2];
  const int n2 = trig_solve(ga.dot(ua), ga.dot(w[2].cross(ua)),
                            0.5 * (ua.squaredNorm() + ga.squaredNorm() + along * along -
                                   v.squaredNorm()),
                            q2s);
  int written = 0;
  for (int i2 = 0; i2 < n2; ++i2) {
    const double q2 = q2s[i2];
    const double c2 = std::cos(q2), s2 = std::sin(q2);
    const matrix3 r2 = rotation_about(w[2], c2, s2);
    double pairs[4], pcs[8];
    const int n01 = two_turns(w[0], w[1], r2 * u + p[2] - s, v, pairs, pcs);
    for (int k = 0; k < n01 && written < capacity; ++k) {
      const double cs[6] = {pcs[4 * k], pcs[4 * k + 1], pcs[4 * k + 2], pcs[4 * k + 3], c2, s2};
      z.finish(d, target, c, centre, pairs[2 * k], pairs[2 * k + 1], q2, out, written, capacity, cs);
    }
  }
  return written;
}

// --- A spherical wrist after two parallel axes ----------------------------
//
// An arm whose second and third axes are parallel and whose last three meet,
// the shape of most industrial arms, KUKA's, ABB's and FANUC's: the wrist
// centre W is fixed by the target, and the parallel joints move nothing along
// their direction n, so the first joint alone sets n . W, one equation in its
// cosine and sine, two solutions. The parallel joints are then a planar arm
// placing C at W: the third from the distance to the second axis, two
// solutions, the second from the angle; the wrist as before. Eight at most.
inline int solve_wrist_parallel(const data& d, const zero_frame& z, const double* position,
                                const double* rotation, double* out, int capacity) {
  const auto& w = z.w;
  const auto& p = z.p;
  const vector3& c = z.c;
  const motion target = target_of(position, rotation);
  const vector3 centre = z.centre_at(target, c);
  const vector3 n = w[1];
  // n . (Rot(w0, -q0)(W - p0) + p0) = n . C: (Rot(w0, q0) n) . (W - p0) = n . (C - p0).
  const vector3 y = centre - p[0];
  const double nw = w[0].dot(n);
  double q0s[2];
  const int n0 = trig_solve((n - nw * w[0]).dot(y), w[0].cross(n).dot(y),
                            n.dot(c - p[0]) - nw * w[0].dot(y), q0s);
  int written = 0;
  for (int i0 = 0; i0 < n0; ++i0) {
    const double q0 = q0s[i0];
    const matrix3 r0 = rotation_about(w[0], std::cos(q0), std::sin(q0));
    // W brought back about the first axis; the parallel joints place C there.
    const vector3 back = r0.transpose() * y + p[0];
    // The third joint: the distance across n from the second axis.
    const vector3 u = c - p[2], e = p[1] - p[2], b = back - p[1];
    const vector3 ua = u - n * n.dot(u), ea = e - n * n.dot(e), ba = b - n * n.dot(b);
    double q2s[2];
    const int n2 = trig_solve(ea.dot(ua), ea.dot(w[2].cross(ua)),
                              0.5 * (ua.squaredNorm() + ea.squaredNorm() - ba.squaredNorm()), q2s);
    for (int i2 = 0; i2 < n2 && written < capacity; ++i2) {
      const double q2 = q2s[i2];
      const vector3 x = rotation_about(w[2], std::cos(q2), std::sin(q2)) * u + p[2] - p[1];
      const vector3 xa = x - n * n.dot(x);
      const double q1 = std::atan2(w[1].dot(xa.cross(ba)), xa.dot(ba));
      z.finish(d, target, c, centre, q0, q1, q2, out, written, capacity);
    }
  }
  return written;
}

// The angles q with v' F v = 0, v = (1, cos q, sin q), F symmetric: a
// quartic in the tangent of half the angle from an origin at which q = pi is
// as far from a root as one of four quarter turns makes it, solved as its
// companion matrix's eigenvalues, each real root polished by Newton's steps
// on the angle. At most four; returns how many.
inline int trig_quadratic_roots(const matrix3& form, double* roots) {
  const auto value = [&](double q) {
    const vector3 v(1.0, std::cos(q), std::sin(q));
    return v.dot(form * v);
  };
  constexpr double pi = 3.14159265358979323846;
  double origin = 0.0, far = -1.0;
  for (int k = 0; k < 4; ++k) {
    const double at = std::abs(value(k * 0.5 * pi + pi));
    if (at > far) {
      far = at;
      origin = k * 0.5 * pi;
    }
  }
  const double co = std::cos(origin), so = std::sin(origin);
  matrix3 turn;
  turn << 1.0, 0.0, 0.0, 0.0, co, -so, 0.0, so, co;
  const matrix3 m = turn.transpose() * form * turn;
  // (1 + t^2) v = a0 + a1 t + a2 t^2 at q = origin + 2 atan t.
  const vector3 a[3] = {vector3(1.0, 1.0, 0.0), vector3(0.0, 0.0, 2.0), vector3(1.0, -1.0, 0.0)};
  double e[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      e[i + j] += a[i].dot(m * a[j]);
    }
  }
  double scale = 0.0;
  for (const double c : e) {
    scale = std::max(scale, std::abs(c));
  }
  if (scale == 0.0) {
    return 0;
  }
  int found = 0;
  const auto keep = [&](double q) {
    for (int k = 0; k < 3; ++k) {
      const double s = std::sin(q), c = std::cos(q);
      const vector3 v(1.0, c, s), dv(0.0, -s, c);
      const double slope = 2.0 * dv.dot(form * v);
      if (std::abs(slope) < 1e-12 * scale) {
        break;
      }
      q -= v.dot(form * v) / slope;
    }
    roots[found++] = std::remainder(q, 2.0 * pi);
  };
  int degree = 4;
  while (degree > 0 && std::abs(e[degree]) <= 1e-13 * scale) {
    --degree;
  }
  if (degree < 4) {
    keep(origin + pi);  // the root the tangent sends to infinity
  }
  if (degree == 0) {
    return found;
  }
  const auto from_companion = [&](auto companion) {
    const int n = static_cast<int>(companion.rows());
    companion.setZero();
    for (int i = 1; i < n; ++i) {
      companion(i, i - 1) = 1.0;
    }
    for (int i = 0; i < n; ++i) {
      companion(i, n - 1) = -e[i] / e[n];
    }
    const Eigen::EigenSolver<decltype(companion)> eig(companion, false);
    for (int i = 0; i < n; ++i) {
      const std::complex<double> t = eig.eigenvalues()[i];
      if (std::abs(t.imag()) <= 1e-6 * (1.0 + std::abs(t))) {
        keep(origin + 2.0 * std::atan(t.real()));
      }
    }
  };
  switch (degree) {
    case 4: from_companion(Eigen::Matrix4d()); break;
    case 3: from_companion(Eigen::Matrix3d()); break;
    case 2: from_companion(Eigen::Matrix2d()); break;
    default: from_companion(Eigen::Matrix<double, 1, 1>()); break;
  }
  return found;
}

// --- A spherical wrist after any three turns ------------------------------
//
// The first three joints, of no special shape, place the wrist centre C at
// W, the point the target fixes: Pieper's quartic, without Denavit and
// Hartenberg's parameters. Take A and B the feet of the common perpendicular
// of the first two axes, w0 through A and u through B, and d = B - A, across
// both. The first joint moves neither a point's distance from its axis nor
// its height along it, so the second and third must put C at W's. With h the
// third joint's image of C, from B, and Z its part across u turned by the
// second joint, in a frame across u whose first direction is d's:
//
//   |d| Z_a = (|W - A|^2 - |h|^2 - |d|^2) / 2      the distance
//   s Z_b   = w0 . (W - A) - (w0 . u)(u . h)        the height
//
// s the sine of the twist between the axes. Then |Z| = |h across u| is an
// equation in the third angle alone, of degree two in its cosine and sine:
// four solutions at most. Where the axes meet, d = 0, or are parallel,
// s = 0, one of the two is an equation in the third angle alone, of degree
// one, and Z is where a line crosses a circle, two more. The second angle
// turns h's part across u to Z, the first carries the point to W, and the
// wrist is as before. Eight at most.
inline int solve_wrist_general(const data& d, const zero_frame& z, const double* position,
                               const double* rotation, double* out, int capacity) {
  const auto& w = z.w;
  const auto& p = z.p;
  const vector3& c = z.c;
  const motion target = target_of(position, rotation);
  const vector3 centre = z.centre_at(target, c);
  const vector3 &w0 = w[0], &u = w[1], &w2 = w[2];
  const vector3 r = p[1] - p[0];
  const double c01 = w0.dot(u), across = 1.0 - c01 * c01;
  const double length = reach(d);
  vector3 a = p[0], b = p[1] - u * u.dot(r);
  if (across > 1e-12) {
    a = p[0] + w0 * ((w0.dot(r) - c01 * u.dot(r)) / across);
    b = p[1] + u * ((c01 * w0.dot(r) - u.dot(r)) / across);
  }
  const vector3 dd = b - a;
  const double dn = dd.norm();
  const bool meet = dn <= 1e-9 * length, parallel = across <= 1e-12;
  if (meet && parallel) {
    return 0;
  }
  const vector3 ea = meet ? vector3((w0 - c01 * u).normalized()) : vector3(dd / dn);
  const vector3 eb = u.cross(ea);
  // h = h0 + hc cos q2 + hs sin q2; its parts as rows over (1, cos q2, sin q2).
  const vector3 x = c - p[2];
  const double x_along = w2.dot(x);
  const vector3 hc = x - x_along * w2, hs = w2.cross(x), h0 = p[2] - b + x_along * w2;
  const vector3 hh(h0.dot(h0) + hc.dot(hc), 2.0 * h0.dot(hc), 2.0 * h0.dot(hs));  // |h|^2
  const vector3 uh(u.dot(h0), u.dot(hc), u.dot(hs));                                 // u . h
  const vector3 wa = centre - a;
  const vector3 g1 = 0.5 * (vector3(wa.dot(wa) - dn * dn, 0.0, 0.0) - hh);
  const vector3 g2 = vector3(w0.dot(wa), 0.0, 0.0) - c01 * uh;
  const auto affine = [](const vector3& f) {
    matrix3 m = matrix3::Zero();
    m(0, 0) = f[0];
    m(0, 1) = m(1, 0) = 0.5 * f[1];
    m(0, 2) = m(2, 0) = 0.5 * f[2];
    return m;
  };
  double q2s[4];
  int n2 = 0;
  const double sigma = w0.dot(eb);
  if (meet) {
    n2 = trig_solve(g1[1], g1[2], -g1[0], q2s);
  } else if (parallel) {
    n2 = trig_solve(g2[1], g2[2], -g2[0], q2s);
  } else {
    const double s2 = sigma * sigma, d2 = dn * dn;
    const matrix3 form = s2 * g1 * g1.transpose() + d2 * g2 * g2.transpose() -
                         d2 * s2 * (affine(hh) - uh * uh.transpose());
    n2 = trig_quadratic_roots(form, q2s);
  }
  int written = 0;
  for (int i2 = 0; i2 < n2 && written < capacity; ++i2) {
    const double q2 = q2s[i2];
    const vector3 v(1.0, std::cos(q2), std::sin(q2));
    const vector3 h = h0 + hc * v[1] + hs * v[2];
    const double ha = h.dot(ea), hb = h.dot(eb);
    const double gamma1 = g1.dot(v), gamma2 = g2.dot(v);
    double zs[4];
    int nz = 0;
    if (meet || parallel) {
      const double za = meet ? gamma2 / w0.dot(ea) : gamma1 / dn;
      const double left = ha * ha + hb * hb - za * za;
      if (left < -1e-9 * length * length) {
        continue;
      }
      const double zb = std::sqrt(std::max(left, 0.0));
      zs[nz++] = za;
      zs[nz++] = zb;
      if (zb > 0.0) {
        zs[nz++] = za;
        zs[nz++] = -zb;
      }
    } else {
      zs[nz++] = gamma1 / dn;
      zs[nz++] = gamma2 / sigma;
    }
    for (int k = 0; 2 * k < nz && written < capacity; ++k) {
      const double za = zs[2 * k], zb = zs[2 * k + 1];
      const double q1 = std::atan2(ha * zb - hb * za, ha * za + hb * zb);
      const vector3 f = b + rotation_about(u, std::cos(q1), std::sin(q1)) * h - a;
      const vector3 fa = f - w0 * w0.dot(f), wa_across = wa - w0 * w0.dot(wa);
      const double q0 = std::atan2(w0.dot(fa.cross(wa_across)), fa.dot(wa_across));
      z.finish(d, target, c, centre, q0, q1, q2, out, written, capacity);
    }
  }
  return written;
}

// --- A slide along the first turn's axis, a second turn and a wrist -------
//
// The PR2's arm on its torso, with its shoulder lift and upper arm roll held:
// a slide along the axis the first turn is about, so that neither moves the
// wrist centre's distance from that axis, which the second turn alone must
// give it. With h the second turn's image of C, from a point of the first
// axis, |h across w1|^2 is of degree two in its cosine and sine: four
// solutions at most. The first turn takes h across the axis to W across it,
// the slide makes up the height, and the wrist is as before. Eight at most.
inline int solve_slide_wrist(const data& d, const zero_frame& z, const double* position,
                             const double* rotation, double* out, int capacity) {
  const auto& w = z.w;
  const auto& p = z.p;
  const vector3& c = z.c;
  const motion target = target_of(position, rotation);
  const vector3 centre = z.centre_at(target, c);
  const vector3 &u = w[0], &w1 = w[1], &w2 = w[2];
  const vector3 a1 = p[1];
  const vector3 x = c - p[2];
  const double x_along = w2.dot(x);
  const vector3 hc = x - x_along * w2, hs = w2.cross(x), h0 = p[2] - a1 + x_along * w2;
  const vector3 hh(h0.dot(h0) + hc.dot(hc), 2.0 * h0.dot(hc), 2.0 * h0.dot(hs));  // |h|^2
  const vector3 k(w1.dot(h0), w1.dot(hc), w1.dot(hs));                              // w1 . h
  const vector3 g = centre - a1;
  const vector3 ga = g - w1 * w1.dot(g);
  matrix3 form = -(k * k.transpose());
  form(0, 0) += hh[0] - ga.squaredNorm();
  form(0, 1) += 0.5 * hh[1];
  form(1, 0) += 0.5 * hh[1];
  form(0, 2) += 0.5 * hh[2];
  form(2, 0) += 0.5 * hh[2];
  double q2s[4];
  const int n2 = trig_quadratic_roots(form, q2s);
  int written = 0;
  for (int i = 0; i < n2 && written < capacity; ++i) {
    const vector3 h = h0 + std::cos(q2s[i]) * hc + std::sin(q2s[i]) * hs;
    const vector3 ha = h - w1 * w1.dot(h);
    const double q1 = std::atan2(w1.dot(ha.cross(ga)), ha.dot(ga));
    // w1 is along u, either way: the first turn keeps the part along u.
    const double q0 = u.dot(g - h);
    z.finish(d, target, c, centre, q0, q1, q2s[i], out, written, capacity);
  }
  return written;
}

// The closed forms by shape, the arm itself or, with `reversed`, the arm
// taken from its tool, which reaches the inverse pose at the same angles in
// the reverse order.
enum class closed_shape : int {
  none = 0,
  shoulder_pair = 1,
  parallel_pair = 2,
  general_arm = 3,
  slide_pair = 4,
};

// The arm taken from its tool, its geometry alone written into `r`.
inline void reverse_geometry(const data& d, data& r) {
  const loop l = loop_of(d, true);
  for (int i = 0; i < 6; ++i) {
    for (int a = 0; a < 3; ++a) {
      for (int b = 0; b < 3; ++b) {
        r.rotation[i][3 * a + b] = l.origin[i].r(a, b);
      }
      r.translation[i][a] = l.origin[i].t[a];
      r.axis[i][a] = l.axis[i][a];
    }
    r.prismatic[i] = l.prismatic[i];
  }
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      r.tool_rotation[3 * a + b] = l.tool.r(a, b);
    }
    r.tool_translation[a] = l.tool.t[a];
  }
}

inline data reversed_data(const data& d) {
  data r = d;
  reverse_geometry(d, r);
  return r;
}

// An arm ready for its closed form: the arm the form is taken on, reversed
// if need be, and its frame at the zero configuration, computed once.
struct closed_arm {
  closed_shape shape = closed_shape::none;
  bool reversed = false;
  data arm;
  zero_frame frame;
};

inline closed_arm make_closed(const data& d, closed_shape shape, bool reversed) {
  closed_arm a;
  a.shape = shape;
  a.reversed = reversed;
  a.arm = reversed ? reversed_data(d) : d;
  a.frame = zero_frame(a.arm);
  return a;
}

inline int solve_closed(const closed_arm& a, const double* position, const double* rotation,
                        double* out, int capacity) {
  double p[3], m[9];
  if (a.reversed) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        m[3 * i + j] = rotation[3 * j + i];
      }
    }
    for (int i = 0; i < 3; ++i) {
      p[i] = -(m[3 * i] * position[0] + m[3 * i + 1] * position[1] + m[3 * i + 2] * position[2]);
    }
    position = p;
    rotation = m;
  }
  const int n = a.shape == closed_shape::shoulder_pair
                    ? solve_pieper(a.arm, a.frame, position, rotation, out, capacity)
                : a.shape == closed_shape::parallel_pair
                    ? solve_wrist_parallel(a.arm, a.frame, position, rotation, out, capacity)
                : a.shape == closed_shape::general_arm
                    ? solve_wrist_general(a.arm, a.frame, position, rotation, out, capacity)
                : a.shape == closed_shape::slide_pair
                    ? solve_slide_wrist(a.arm, a.frame, position, rotation, out, capacity)
                    : 0;
  for (int k = 0; a.reversed && k < n; ++k) {
    std::reverse(out + 6 * k, out + 6 * k + 6);
  }
  return n;
}

inline int solve_closed(const data& d, closed_shape shape, bool reversed, const double* position,
                        const double* rotation, double* out, int capacity) {
  return solve_closed(make_closed(d, shape, reversed), position, rotation, out, capacity);
}

struct held_arm {
  int joints = 7;
  std::array<std::array<double, 9>, max_joints> rotation{};
  std::array<std::array<double, 3>, max_joints> translation{};
  std::array<std::array<double, 3>, max_joints> axis{};
  std::array<double, 9> tool_rotation{};
  std::array<double, 3> tool_translation{};
  std::array<bool, max_joints> prismatic{};
  int free_count = 1;
  std::array<int, max_joints - 6> free{};  // ascending
  data base;
  std::array<bool, max_cuts> varies{};
  // The closed form the six that are not held admit at every held value, if
  // any, and whether taken from the tool: see solve_closed.
  int closed = 0;
  bool closed_reversed = false;
  // Where the held joints are all before the six or after them, the first of
  // the six, whose shape the held values do not change; and their closed
  // form, prepared once by prepare_closed, the held joints moving only its
  // base and tool.
  int closed_first = -1;
  closed_arm ends;
  // Where they are not, the six's frame with every held joint at zero, and
  // each joint's axis and a point of it there, also prepared by
  // prepare_closed: the held values turn the frame rigidly at each query
  // rather than its being computed again.
  bool middle = false;
  zero_frame middle_frame;
  std::array<vector3, max_joints> zero_axis{}, zero_point{};
};

// The closed form of the six between held ends, from the arm's own joints,
// with no tool: once, when the arm is made.
inline void prepare_closed(held_arm& h) {
  if (h.closed != 0 && h.closed_first < 0 && !h.closed_reversed) {
    // The six's frame with the held joints at zero, and the arm's axes and
    // points at its zero configuration.
    const double zeros[max_joints] = {};
    data m = h.base;
    hold_geometry(h, zeros, m);
    h.middle_frame = zero_frame(m);
    motion f;
    for (int i = 0; i < h.joints; ++i) {
      f = f * motion{to_matrix(h.rotation[i]), to_vector(h.translation[i])};
      h.zero_axis[i] = (f.r * to_vector(h.axis[i])).normalized();
      h.zero_point[i] = f.t;
    }
    h.middle = true;
    return;
  }
  if (h.closed == 0 || h.closed_first < 0) {
    return;
  }
  data m = h.base;
  for (int k = 0; k < 6; ++k) {
    const int i = h.closed_first + k;
    m.rotation[k] = h.rotation[i];
    m.translation[k] = h.translation[i];
    m.axis[k] = h.axis[i];
    m.prismatic[k] = false;
  }
  m.tool_rotation = {1, 0, 0, 0, 1, 0, 0, 0, 1};
  m.tool_translation = {0, 0, 0};
  h.ends = make_closed(m, static_cast<closed_shape>(h.closed), h.closed_reversed);
}

inline bool is_held(const held_arm& h, int joint) {
  for (int k = 0; k < h.free_count; ++k) {
    if (h.free[k] == joint) {
      return true;
    }
  }
  return false;
}

// The six-joint data with the held joints at `free_values`, radians, each
// folded into the placement of the joint after it, or into the tool; the left
// sides of the cuts that vary recomputed unless `cuts` is false.
// The geometry alone, the placements, axes and tool, written into `d`;
// nothing else of d is read or written.
inline void hold_geometry(const held_arm& h, const double* free_values, data& d) {
  motion pending;
  int next = 0;
  int held = 0;
  for (int i = 0; i < h.joints; ++i) {
    const motion origin{to_matrix(h.rotation[i]), to_vector(h.translation[i])};
    if (is_held(h, i)) {
      const double v = free_values[held++];
      pending = pending * origin *
                (h.prismatic[i]
                     ? motion{matrix3::Identity(), v * to_vector(h.axis[i])}
                     : motion{rotation_about(to_vector(h.axis[i]), std::cos(v), std::sin(v)),
                              vector3::Zero()});
      continue;
    }
    d.prismatic[next] = h.prismatic[i];
    const motion placed = pending * origin;
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        d.rotation[next][3 * r + c] = placed.r(r, c);
      }
      d.translation[next][r] = placed.t[r];
      d.axis[next][r] = h.axis[i][r];
    }
    ++next;
    pending = motion{};
  }
  const motion tool = pending * motion{to_matrix(h.tool_rotation), to_vector(h.tool_translation)};
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      d.tool_rotation[3 * r + c] = tool.r(r, c);
    }
    d.tool_translation[r] = tool.t[r];
  }
}

inline data hold(const held_arm& h, const double* free_values, bool cuts = true) {
  data d = h.base;
  hold_geometry(h, free_values, d);
  for (int k = 0; k < d.cut_count && cuts; ++k) {
    if (h.varies[k]) {
      compute_lhs(d, d.cuts[k]);
    }
  }
  return d;
}


// Every configuration of the whole arm, h.joints angles each, with the held
// joints at `free_values`, into `out`, at most `capacity`.
inline int solve_held(const held_arm& h, const double* free_values, const double* position,
                      const double* rotation, double* out, int capacity, const options& opt = {},
                      report* rep = nullptr) {
  if (h.closed != 0 && h.closed_first >= 0) {
    // The held joints before the six move their base, those after their
    // tool: the six reach base^-1 pose tool^-1.
    double value[max_joints] = {};
    for (int f = 0; f < h.free_count; ++f) {
      value[h.free[f]] = free_values[f];
    }
    const auto link = [&](int i) {
      const vector3 a = to_vector(h.axis[i]);
      return motion{to_matrix(h.rotation[i]), to_vector(h.translation[i])} *
             (h.prismatic[i] ? motion{matrix3::Identity(), value[i] * a}
                             : motion{rotation_about(a, std::cos(value[i]), std::sin(value[i])),
                                      vector3::Zero()});
    };
    const int last = h.closed_first + 6;
    motion base, tool{to_matrix(h.tool_rotation), to_vector(h.tool_translation)};
    for (int i = 0; i < h.closed_first; ++i) {
      base = base * link(i);
    }
    for (int i = h.joints - 1; i >= last; --i) {
      tool = link(i) * tool;
    }
    const motion pose = base.inverse() * target_of(position, rotation) * tool.inverse();
    double p[3], m[9], six[8 * 6];
    for (int a = 0; a < 3; ++a) {
      p[a] = pose.t[a];
      for (int b = 0; b < 3; ++b) {
        m[3 * a + b] = pose.r(a, b);
      }
    }
    const int found = solve_closed(h.ends, p, m, six, 8);
    int written = 0;
    for (int c = 0; c < found && written < capacity; ++c, ++written) {
      for (int i = 0; i < h.joints; ++i) {
        out[written * h.joints + i] = i >= h.closed_first && i < last ? six[6 * c + i - h.closed_first]
                                      : h.prismatic[i]                 ? value[i]
                                                                       : wrap(value[i]);
      }
    }
    return written;
  }
  std::array<double, 6 * 32> six{};
  int found = 0;
  if (h.closed != 0) {
    // The six's closed form at these held values. It reads the geometry alone,
    // so only that is written, into arms kept for the thread, and the data's
    // cuts, the bulk of it, are not copied at every query.
    thread_local data held_six;
    thread_local closed_arm scratch;
    scratch.shape = static_cast<closed_shape>(h.closed);
    scratch.reversed = h.closed_reversed;
    if (h.closed_reversed) {
      hold_geometry(h, free_values, held_six);
      reverse_geometry(held_six, scratch.arm);
      scratch.frame = zero_frame(scratch.arm);
    } else {
      if (h.middle) {
        // The frame at zero turned by the held joints, each a motion about its
        // own axis at the zero configuration, products of exponentials: a
        // point of the six turns by those of the held joints before it.
        zero_frame& z = scratch.frame;
        z = h.middle_frame;
        motion g;
        std::array<motion, 6> at{};
        int held = 0, k = 0;
        for (int i = 0; i < h.joints; ++i) {
          if (is_held(h, i)) {
            const double v = free_values[held++];
            const vector3& a = h.zero_axis[i];
            const motion turn = h.prismatic[i] ? motion{matrix3::Identity(), v * a}
                                               : motion{rotation_about(a, std::cos(v), std::sin(v)), vector3::Zero()};
            const motion about{turn.r, h.zero_point[i] - turn.r * h.zero_point[i] + turn.t};
            g = g * about;
            continue;
          }
          at[k] = g;
          z.w[k] = g.r * h.middle_frame.w[k];
          z.p[k] = g.r * h.middle_frame.p[k] + g.t;
          ++k;
        }
        z.home = g * h.middle_frame.home;
        const auto same = [&](int first, int last) {
          return (at[first].r - at[last].r).cwiseAbs().maxCoeff() == 0.0 &&
                 (at[first].t - at[last].t).cwiseAbs().maxCoeff() == 0.0;
        };
        z.c = same(3, 5) ? vector3(at[3].r * h.middle_frame.c + at[3].t) : z.meet(3, 5);
        z.s = same(0, 1) ? vector3(at[0].r * h.middle_frame.s + at[0].t) : z.meet(0, 1);
        // The six's kinds, for finish; their geometry only if it needs it.
        for (int i = 0, k = 0; i < h.joints; ++i) {
          if (!is_held(h, i)) {
            scratch.arm.prismatic[k++] = h.prismatic[i];
          }
        }
        z.lazy_arm = &h;
        z.lazy_values = free_values;
      } else {
        hold_geometry(h, free_values, scratch.arm);
        scratch.frame = zero_frame(scratch.arm);
      }
    }
    found = solve_closed(scratch, position, rotation, six.data(), 8);
  } else {
    const data d = hold(h, free_values, true);
    found = solve(d, position, rotation, six.data(), 32, opt, nullptr, rep);
  }
  int written = 0;
  for (int k = 0; k < found && written < capacity; ++k, ++written) {
    double* row = out + written * h.joints;
    int next = 0;
    int held = 0;
    for (int i = 0; i < h.joints; ++i) {
      if (is_held(h, i)) {
        const double v = free_values[held++];
        row[i] = h.prismatic[i] ? v : wrap(v);
      } else {
        row[i] = six[6 * k + next++];
      }
    }
  }
  return written;
}

// --- Three parallel axes ------------------------------------------------
//
// An arm whose second, third and fourth axes are parallel and whose fifth and
// sixth meet, the shape Universal Robots build, has a closed form, and this
// is it, in the frames of its description. Let n be the direction of the
// parallel axes in the frame after the first joint, and C the point where the
// fifth and sixth axes meet. The parallel joints move nothing along n, so the
// component of C along n is a constant: one equation in the cosine and sine of
// the first joint, two solutions. The direction of the sixth axis along n is
// fixed by the fifth joint alone: two more. The sixth joint carries one vector
// to another about its axis, as in a spherical wrist. And the parallel joints
// are a planar arm placing a known point: the third from a distance, two
// solutions, the second and fourth after it. Eight at most, each taken to the
// pose by Newton's steps and checked, as the elimination's are. The mirror of
// the shape, joints three to five parallel and the first two meeting, is the
// same arm taken from the tool, and is solved as that.
struct parallel_arm {
  data arm;              // the arm, or taken from the tool if `reversed`
  bool reversed = false;
  std::array<double, 3> n{};    // the parallel axes' direction, in the frame after joint 1
  std::array<double, 3> c5{};   // C in the frame after the fifth joint's placement
  std::array<double, 3> c6{};   // C in the frame after the sixth joint's placement
  double kappa = 0.0;           // the component of C along n in the frame after joint 1
  double sign4 = 1.0;           // n is sign4 times the fourth axis, seen after the fourth joint
  // Whether the fifth and sixth axes meet at C. Where they do not, C is the
  // point of the sixth nearest the fifth, kappa is taken with the fifth joint
  // at zero, and the first and fifth joints are solved together.
  bool meets = true;
};

inline int solve_parallel(const parallel_arm& pa, const double* position, const double* rotation,
                          double* out, int capacity) {
  const data& d = pa.arm;
  matrix3 target_r;
  target_r << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5],
      rotation[6], rotation[7], rotation[8];
  motion target{target_r, vector3(position[0], position[1], position[2])};
  if (pa.reversed) {
    target = target.inverse();
  }
  std::array<motion, 6> o;
  std::array<vector3, 6> a;
  for (int i = 0; i < 6; ++i) {
    o[i] = {to_matrix(d.rotation[i]), to_vector(d.translation[i])};
    a[i] = to_vector(d.axis[i]);
  }
  const motion tool{to_matrix(d.tool_rotation), to_vector(d.tool_translation)};
  const vector3 n = to_vector(pa.n), c5 = to_vector(pa.c5), c6 = to_vector(pa.c6);
  const auto turn = [](const vector3& axis, double q) {
    return rotation_about(axis, std::cos(q), std::sin(q));
  };
  // a cos q + b sin q = c, two solutions at most.
  const auto trig = [](double a_, double b_, double c_, double* q) {
    const double r = std::hypot(a_, b_);
    if (r < 1e-14 || std::abs(c_) > r * (1.0 + 1e-12)) {
      return 0;
    }
    const double base = std::atan2(b_, a_);
    const double spread = std::acos(std::clamp(c_ / r, -1.0, 1.0));
    q[0] = base + spread;
    q[1] = base - spread;
    return spread < 1e-12 ? 1 : 2;
  };
  // The angle about w carrying u to v.
  const auto turn_between = [](const vector3& w, const vector3& u, const vector3& v) {
    const vector3 f = u - w * w.dot(u), g = v - w * w.dot(v);
    return std::atan2(w.dot(f.cross(g)), f.dot(g));
  };
  const auto angle_of = [](const matrix3& r, const vector3& axis) {
    const vector3 vee(r(2, 1) - r(1, 2), r(0, 2) - r(2, 0), r(1, 0) - r(0, 1));
    return std::atan2(0.5 * axis.dot(vee), 0.5 * (r.trace() - 1.0));
  };

  const motion to_six = target * tool.inverse();
  const vector3 c_world = to_six.r * c6 + to_six.t;
  const vector3 a6_world = to_six.r * a[5];  // the sixth axis does not turn itself

  // The first joint: (R1(q1) n) . v = kappa, v = O1^T (C - o1); and the fifth:
  // n . d6 = (O5^T s a4) . Rot(a5, q5) (O6 a6), d6 the sixth axis after joint 1.
  const vector3 v = o[0].r.transpose() * (c_world - o[0].t);
  const vector3 v6 = o[0].r.transpose() * a6_world;
  const double na = n.dot(a[0]);
  const vector3 u = o[4].r.transpose() * (pa.sign4 * a[3]);
  const vector3 w6 = o[5].r * a[5];
  const double aw = a[4].dot(w6);
  std::array<std::pair<double, double>, 8> pairs;
  int n15 = 0;
  if (pa.meets) {
    double q1s[2];
    const int n1 = trig((n - na * a[0]).dot(v), a[0].cross(n).dot(v), pa.kappa - na * a[0].dot(v), q1s);
    for (int i1 = 0; i1 < n1; ++i1) {
      const vector3 d6 = turn(a[0], q1s[i1]).transpose() * v6;
      double q5s[2];
      const int n5 = trig(u.dot(w6 - aw * a[4]), u.dot(a[4].cross(w6)), n.dot(d6) - aw * u.dot(a[4]), q5s);
      for (int i5 = 0; i5 < n5; ++i5) {
        pairs[n15++] = {q1s[i1], q5s[i5]};
      }
    }
  } else {
    // C turns with the fifth joint, so both equations hold the first and the
    // fifth: each is a cos q1 + b sin q1 + c on the left and of degree one in
    // the fifth's cosine and sine on the right. Solved for (cos q1, sin q1),
    // which must have length one, they leave an equation of degree two in the
    // fifth: four solutions at most.
    const double ac = a[4].dot(c5);
    const double a1 = (n - na * a[0]).dot(v6), b1 = a[0].cross(n).dot(v6), k1 = na * a[0].dot(v6);
    const double a2 = (n - na * a[0]).dot(v), b2 = a[0].cross(n).dot(v), k2 = na * a[0].dot(v);
    const vector3 r1(aw * u.dot(a[4]) - k1, u.dot(w6 - aw * a[4]), u.dot(a[4].cross(w6)));
    const vector3 r2(pa.kappa - u.dot(c5) + ac * u.dot(a[4]) - k2, u.dot(c5 - ac * a[4]), u.dot(a[4].cross(c5)));
    const double det = a1 * b2 - a2 * b1;
    if (std::abs(det) > 1e-12) {
      const vector3 cx = b2 * r1 - b1 * r2, sx = a1 * r2 - a2 * r1;  // det times (cos q1, sin q1)
      matrix3 form = cx * cx.transpose() + sx * sx.transpose();
      form(0, 0) -= det * det;
      double q5s[4];
      const int n5 = trig_quadratic_roots(form, q5s);
      for (int i5 = 0; i5 < n5; ++i5) {
        const vector3 e(1.0, std::cos(q5s[i5]), std::sin(q5s[i5]));
        pairs[n15++] = {std::atan2(sx.dot(e) / det, cx.dot(e) / det), q5s[i5]};
      }
    }
  }

  int written = 0;
  for (int i15 = 0; i15 < n15; ++i15) {
    const double q1 = pairs[i15].first;
    const motion f1 = o[0] * motion{turn(a[0], q1), vector3::Zero()};
    const motion w = f1.inverse() * target;          // M O5 R5 O6 R6 Tool
    const vector3 c1 = f1.inverse().r * (c_world - f1.t);
    {
      const double q5 = pairs[i15].second;
      // The sixth: Rot(a6, q6) y = x.
      const matrix3 r5 = turn(a[4], q5);
      const vector3 x = o[5].r.transpose() * r5.transpose() * o[4].r.transpose() * (pa.sign4 * a[3]);
      const vector3 y = tool.r * w.r.transpose() * n;
      // The point the planar arm places, with the sixth joint at q6, and in
      // `rm` the frame its last joint ends in.
      const auto placed = [&](double q6, matrix3& rm) {
        const matrix3 after = o[4].r * r5 * o[5].r * turn(a[5], q6) * tool.r;
        rm = w.r * after.transpose();
        const vector3 tm = c1 - rm * (o[4].t + o[4].r * (r5 * c5));
        return vector3(o[1].r.transpose() * (tm - o[1].t));
      };
      // The planar arm: Rot(a2, q2) X(q3) = Y, X(q3) = o3 + O3 Rot(a3, q3) o4,
      // which reaches Y when |Y|^2 - offset = p cos q3 + q sin q3.
      const vector3 o3 = o[2].t, o4 = o[3].t;
      const vector3 u3 = o[2].r.transpose() * o3;
      const double a3o4 = a[2].dot(o4);
      const double planar_c = 2.0 * u3.dot(o4 - a3o4 * a[2]);
      const double planar_s = 2.0 * u3.dot(a[2].cross(o4));
      const double offset = o3.squaredNorm() + o4.squaredNorm() + 2.0 * a3o4 * u3.dot(a[2]);

      double q6s[2] = {turn_between(a[5], y, x), 0.0};
      int n6 = 1;
      // With the wrist singular, the sixth axis along the parallel ones, y
      // lies along it and the sixth joint is free along a curve of
      // configurations; any value of it on the curve will do, but the one
      // turn_between picks need not be on it, and with the elbow straight
      // only one value is. |Y|^2 is A + B cos q6 + C sin q6, three samples
      // give it, and the sixth joint is taken where |Y|^2 is in the middle of
      // what both allow: a point of the curve, or its one point at the corner.
      if ((y - a[5] * a[5].dot(y)).norm() < 1e-9) {
        matrix3 unused;
        const double s0 = placed(0.0, unused).squaredNorm();
        const double s1 = placed(1.5707963267948966, unused).squaredNorm();
        const double s2 = placed(3.141592653589793, unused).squaredNorm();
        const double big_a = 0.5 * (s0 + s2), big_b = 0.5 * (s0 - s2), big_c = s1 - big_a;
        const double swing = std::hypot(big_b, big_c);
        const double planar = std::hypot(planar_c, planar_s);
        const double lo = std::max(big_a - swing, offset - planar);
        const double hi = std::min(big_a + swing, offset + planar);
        if (lo <= hi + 1e-12 * (1.0 + std::abs(offset))) {
          const int found = trig(big_b, big_c, 0.5 * (lo + hi) - big_a, q6s);
          n6 = found > 0 ? found : 1;
        }
      }
      for (int i6 = 0; i6 < n6; ++i6) {
        const double q6 = q6s[i6];
        matrix3 rm;
        const vector3 y2 = placed(q6, rm);
        double q3s[2];
        const int n3 = trig(planar_c, planar_s, y2.squaredNorm() - offset, q3s);
        for (int i3 = 0; i3 < n3 && written < capacity; ++i3) {
          const double q3 = q3s[i3];
          const vector3 x3 = o3 + o[2].r * turn(a[2], q3) * o4;
          const double q2 = turn_between(a[1], x3, y2);
          const matrix3 before4 = o[1].r * turn(a[1], q2) * o[2].r * turn(a[2], q3) * o[3].r;
          const double q4 = angle_of(before4.transpose() * rm, a[3]);
          double q[6] = {q1, q2, q3, q4, q5, q6};
          if (!refine(d, target, options{}, options{}.position_tolerance * reach(d), q, 8)) {
            continue;
          }
          double row[6];
          for (int k = 0; k < 6; ++k) {
            row[pa.reversed ? 5 - k : k] = q[k];
          }
          append_new(d, row, out, written);
        }
      }
    }
  }
  return written;
}

// --- IK types -----------------------------------------------------------
//
// IKFast's other kinds of target, a position with a direction, a ray, a cone
// about a world axis, and so on, constrain fewer than six coordinates of the
// tool's pose. varietas/ik/ik_types.hpp turns each into a full pose of the arm
// with virtual joints appended at its tool, which absorb exactly the freedom
// the target leaves; the conversions from a target to that pose are here, so
// that a generated header has them too. Rotation3D and Direction3D, where
// three virtual slides would leave every cut degenerate, are solved by the
// closed forms below instead.

// A rotation taking the unit vector a to the unit vector b: the shortest, or
// for b = -a, a half turn about an axis perpendicular to a.
inline matrix3 rotation_taking(const vector3& a, const vector3& b) {
  const vector3 v = a.cross(b);
  const double c = a.dot(b);
  if (v.norm() < 1e-12) {
    if (c > 0.0) {
      return matrix3::Identity();
    }
    vector3 perpendicular = a.cross(vector3::UnitX());
    if (perpendicular.norm() < 1e-6) {
      perpendicular = a.cross(vector3::UnitY());
    }
    return rotation_about(perpendicular.normalized(), -1.0, 0.0);
  }
  const double s = v.norm();
  return rotation_about(v / s, c, s);
}

// A rotation whose columns are x -> first, z -> normal: for a direction in the
// plane perpendicular to a world axis, with the tilt that would leave the
// plane about the third column.
inline matrix3 frame_with(const vector3& first, const vector3& normal) {
  matrix3 r;
  const vector3 x = first.normalized();
  const vector3 z = (normal - normal.dot(x) * x).normalized();
  r.col(0) = x;
  r.col(1) = z.cross(x);
  r.col(2) = z;
  return r;
}

// An arm whose orientation is all that is asked: the rotations of its joints'
// placements, its revolute axes, and the tool's rotation, for Rotation3D on
// three joints and Direction3D on two. Prismatic joints, which do not turn the
// tool, are not part of it.
struct rotation_arm {
  int joints = 3;
  std::array<std::array<double, 9>, 3> placement{};
  std::array<std::array<double, 3>, 3> axis{};
  std::array<double, 9> tool{};
};

// Rotation3D: every (q1, q2, q3) with O1 R1 O2 R2 O3 R3 Tool = R. Two at most.
inline int solve_rotation(const rotation_arm& a, const double* rotation, double* out, int capacity) {
  matrix3 target;
  target << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5],
      rotation[6], rotation[7], rotation[8];
  const matrix3 o1 = to_matrix(a.placement[0]), o2 = to_matrix(a.placement[1]),
                o3 = to_matrix(a.placement[2]), tool = to_matrix(a.tool);
  const vector3 a1 = to_vector(a.axis[0]), a2 = to_vector(a.axis[1]), a3 = to_vector(a.axis[2]);
  // M = O1^T R Tool^T = R1 O2 R2 O3 R3, and M a3 = Rot(a1, q1) Rot(O2 a2, q2) O2 O3 a3.
  const matrix3 m = o1.transpose() * target * tool.transpose();
  double pairs[4];
  const int found = two_turns(a1, o2 * a2, o2 * o3 * a3, m * a3, pairs);
  int written = 0;
  for (int k = 0; k < found && written < capacity; ++k) {
    const double q1 = pairs[2 * k], q2 = pairs[2 * k + 1];
    const matrix3 rest = (rotation_about(a1, std::cos(q1), std::sin(q1)) * o2 *
                          rotation_about(a2, std::cos(q2), std::sin(q2)) * o3)
                             .transpose() *
                         m;
    // rest = R3 about a3: its angle from the antisymmetric part and the trace.
    const vector3 vee(rest(2, 1) - rest(1, 2), rest(0, 2) - rest(2, 0), rest(1, 0) - rest(0, 1));
    const double q3 = std::atan2(0.5 * a3.dot(vee), 0.5 * (rest.trace() - 1.0));
    // The rest must be a turn about a3 at all; a wrist that cannot reach the
    // orientation leaves something else.
    if ((rest - rotation_about(a3, std::cos(q3), std::sin(q3))).norm() > 1e-8) {
      continue;
    }
    out[3 * written] = wrap(q1);
    out[3 * written + 1] = wrap(q2);
    out[3 * written + 2] = wrap(q3);
    ++written;
  }
  return written;
}

// Direction3D: every (q1, q2) with O1 R1 O2 R2 Tool d = target, for the
// tool's local direction d. Two at most.
inline int solve_direction(const rotation_arm& a, const double* local, const double* direction,
                           double* out, int capacity) {
  const matrix3 o1 = to_matrix(a.placement[0]), o2 = to_matrix(a.placement[1]),
                tool = to_matrix(a.tool);
  const vector3 a1 = to_vector(a.axis[0]), a2 = to_vector(a.axis[1]);
  const vector3 d(local[0], local[1], local[2]);
  const vector3 t(direction[0], direction[1], direction[2]);
  double pairs[4];
  const int found = two_turns(a1, o2 * a2, o2 * tool * d.normalized(), o1.transpose() * t.normalized(), pairs);
  int written = 0;
  for (int k = 0; k < found && written < capacity; ++k, ++written) {
    out[2 * written] = wrap(pairs[2 * k]);
    out[2 * written + 1] = wrap(pairs[2 * k + 1]);
  }
  return written;
}

// An arm whose turns all share one direction n and whose slides, if any, are
// along it: a planar arm or a SCARA, asked for a position across n, a
// heading about it, and a height along it (TranslationXY2D,
// TranslationXYOrientation3D, the three Norm4D kinds). The turns move the
// tool across n as a planar arm does, the heading is the sum of their angles,
// and a slide sets the height. With a heading, the last turn's centre is
// where the target and the heading put it; the first two turns place it, or
// the tool, by the law of cosines: two solutions.
struct planar_arm {
  int turns = 0;  // 2 or 3; 0 when the arm is not of this shape
  std::array<int, 3> turn{};          // which joints turn, in order
  std::array<double, 3> sign{};       // each turn's axis . n, +1 or -1
  int slide = -1;                     // which joint slides along n, if one does
  double slide_sign = 0.0;
  int joints = 0;
  std::array<std::array<double, 2>, 3> centre{};  // each turn's axis across n, at zero
  std::array<double, 2> tool{};       // the tool's point across n, at zero
  double height = 0.0;                // n . the tool's point, at zero
  double heading = 0.0;               // the heading at zero, with three turns
  std::array<double, 3> n{}, e1{}, e2{};  // the heading is measured from e1 toward e2 = n x e1
};

inline int solve_planar(const planar_arm& a, const double* position, double angle, double* out,
                        int capacity) {
  using v2 = Eigen::Vector2d;
  const vector3 p(position[0], position[1], position[2]);
  const v2 target(p.dot(to_vector(a.e1)), p.dot(to_vector(a.e2)));
  const auto at = [&](int k) { return v2(a.centre[k][0], a.centre[k][1]); };
  const auto turned = [](double q, const v2& v) {
    return v2(std::cos(q) * v[0] - std::sin(q) * v[1], std::sin(q) * v[0] + std::cos(q) * v[1]);
  };
  const auto cross = [](const v2& x, const v2& y) { return x[0] * y[1] - x[1] * y[0]; };
  // The point the first two turns place, and where.
  const double total = angle - a.heading;  // the turns' angles about n, summed
  const v2 placed = a.turns == 3 ? at(2) : v2(a.tool[0], a.tool[1]);
  const v2 goal = a.turns == 3 ? v2(target - turned(total, v2(a.tool[0], a.tool[1]) - at(2))) : target;
  const v2 u = at(1) - at(0), v = placed - at(1), g = goal - at(0);
  // |u + Rot(a2) v| = |g|: u . Rot(a2) v = (|g|^2 - |u|^2 - |v|^2) / 2.
  double second[2];
  const int n2 = trig_solve(u.dot(v), -cross(u, v), 0.5 * (g.squaredNorm() - u.squaredNorm() - v.squaredNorm()),
                            second);
  const double slide =
      a.slide >= 0 ? (p.dot(to_vector(a.n)) - a.height) / a.slide_sign : 0.0;
  int written = 0;
  for (int k = 0; k < n2 && written < capacity; ++k) {
    const v2 reached = u + turned(second[k], v);
    const double first = std::atan2(cross(reached, g), reached.dot(g));
    double* row = out + written * a.joints;
    row[a.turn[0]] = wrap(first * a.sign[0]);
    row[a.turn[1]] = wrap(second[k] * a.sign[1]);
    if (a.turns == 3) {
      row[a.turn[2]] = wrap((total - first - second[k]) * a.sign[2]);
    }
    if (a.slide >= 0) {
      row[a.slide] = slide;
    }
    ++written;
  }
  return written;
}

// The angles q with f(q) = 0 for a trigonometric polynomial of degree n <= 4,
// f(q) = sum_k a[k] cos kq + b[k] sin kq: through the tangent of half the
// angle from an origin at which f(origin + pi) is as far from zero as one of
// eight eighth turns makes it, a polynomial of degree 2n, solved as its
// companion matrix's eigenvalues, each real root polished by Newton's steps
// on the angle. At most 2n; returns how many.
inline int trig_poly_roots(const double* a, const double* b, int n, double* roots) {
  constexpr double pi = 3.14159265358979323846;
  const auto value = [&](double q, double* slope) {
    double f = 0.0, df = 0.0;
    for (int k = 0; k <= n; ++k) {
      const double c = std::cos(k * q), s = std::sin(k * q);
      f += a[k] * c + b[k] * s;
      df += k * (b[k] * c - a[k] * s);
    }
    if (slope != nullptr) {
      *slope = df;
    }
    return f;
  };
  double origin = 0.0, far = -1.0;
  for (int j = 0; j < 8; ++j) {
    const double at = std::abs(value(j * 0.25 * pi + pi, nullptr));
    if (at > far) {
      far = at;
      origin = j * 0.25 * pi;
    }
  }
  // The coefficients of f(origin + q), then of (1 + t^2)^n f in t = tan(q/2),
  // from (1 + t^2)^k cos kq = Re (1 + i t)^2k and sin kq likewise Im.
  double e[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  double scale = 0.0;
  for (int k = 0; k <= n; ++k) {
    const double c = std::cos(k * origin), s = std::sin(k * origin);
    const double ak = a[k] * c + b[k] * s, bk = b[k] * c - a[k] * s;
    // (1 + i t)^2k: coefficient of t^m is C(2k, m) i^m.
    double re[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, im[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    double binomial = 1.0;
    for (int m = 0; m <= 2 * k; ++m) {
      const int quarter = m % 4;
      (m % 2 == 0 ? re : im)[m] = binomial * (quarter < 2 ? 1.0 : -1.0);
      binomial = binomial * (2 * k - m) / (m + 1);
    }
    // times (1 + t^2)^(n - k)
    double part[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (int m = 0; m <= 2 * k; ++m) {
      part[m] = ak * re[m] + bk * im[m];
    }
    for (int r = 0; r < n - k; ++r) {
      for (int m = 8; m >= 2; --m) {
        part[m] += part[m - 2];
      }
    }
    for (int m = 0; m <= 2 * n; ++m) {
      e[m] += part[m];
    }
  }
  for (int m = 0; m <= 2 * n; ++m) {
    scale = std::max(scale, std::abs(e[m]));
  }
  if (scale == 0.0) {
    return 0;
  }
  int found = 0;
  const auto keep = [&](double q) {
    for (int step = 0; step < 4; ++step) {
      double slope = 0.0;
      const double f = value(q, &slope);
      if (std::abs(slope) < 1e-12 * scale) {
        break;
      }
      q -= f / slope;
    }
    roots[found++] = std::remainder(q, 2.0 * pi);
  };
  int degree = 2 * n;
  while (degree > 0 && std::abs(e[degree]) <= 1e-13 * scale) {
    --degree;
  }
  if (degree < 2 * n) {
    keep(origin + pi);
  }
  if (degree == 0) {
    return found;
  }
  // Fixed sizes, so that nothing is allocated.
  const auto from_companion = [&](auto companion) {
    const int size = static_cast<int>(companion.rows());
    companion.setZero();
    for (int i = 1; i < size; ++i) {
      companion(i, i - 1) = 1.0;
    }
    for (int i = 0; i < size; ++i) {
      companion(i, size - 1) = -e[i] / e[size];
    }
    const Eigen::EigenSolver<decltype(companion)> eig(companion, false);
    for (int i = 0; i < size; ++i) {
      const std::complex<double> t = eig.eigenvalues()[i];
      if (std::abs(t.imag()) <= 1e-6 * (1.0 + std::abs(t))) {
        keep(origin + 2.0 * std::atan(t.real()));
      }
    }
  };
  switch (degree) {
    case 8: from_companion(Eigen::Matrix<double, 8, 8>()); break;
    case 7: from_companion(Eigen::Matrix<double, 7, 7>()); break;
    case 6: from_companion(Eigen::Matrix<double, 6, 6>()); break;
    case 5: from_companion(Eigen::Matrix<double, 5, 5>()); break;
    case 4: from_companion(Eigen::Matrix4d()); break;
    case 3: from_companion(Eigen::Matrix3d()); break;
    case 2: from_companion(Eigen::Matrix2d()); break;
    default: from_companion(Eigen::Matrix<double, 1, 1>()); break;
  }
  return found;
}

// The kinds of target, in the order of varietas::ik::ik_type.
enum class ik_kind : int {
  transform6d,
  rotation3d,
  translation3d,
  direction3d,
  ray4d,
  lookat3d,
  translation_direction5d,
  translation_xy2d,
  translation_xy_orientation3d,
  translation_local_global6d,
  translation_x_axis_angle4d,
  translation_y_axis_angle4d,
  translation_z_axis_angle4d,
  translation_x_axis_angle_z_norm4d,
  translation_y_axis_angle_x_norm4d,
  translation_z_axis_angle_y_norm4d,
};

// A target; which fields are read depends on the kind (varietas/ik/ik_types.hpp).
struct ik_target {
  std::array<double, 3> position{};
  std::array<double, 9> rotation{1, 0, 0, 0, 1, 0, 0, 0, 1};
  std::array<double, 3> direction{0, 0, 1};
  double angle = 0.0;
  std::array<double, 3> local_point{};
};

// The arm itself, without virtual joints, for checking a configuration
// against a target as its kind states it.
struct real_arm {
  int joints = 6;
  std::array<std::array<double, 9>, max_joints> rotation{};
  std::array<std::array<double, 3>, max_joints> translation{};
  std::array<std::array<double, 3>, max_joints> axis{};
  std::array<bool, max_joints> prismatic{};
  std::array<double, 9> tool_rotation{};
  std::array<double, 3> tool_translation{};
};

inline motion forward(const real_arm& a, const double* q) {
  motion m;
  for (int i = 0; i < a.joints; ++i) {
    const vector3 axis = to_vector(a.axis[i]);
    m = m * motion{to_matrix(a.rotation[i]), to_vector(a.translation[i])} *
        (a.prismatic[i] ? motion{matrix3::Identity(), q[i] * axis}
                        : motion{rotation_about(axis, std::cos(q[i]), std::sin(q[i])), vector3::Zero()});
  }
  return m * motion{to_matrix(a.tool_rotation), to_vector(a.tool_translation)};
}

// A solver for one kind of target: the arm padded with virtual joints and
// solved as six joints or with some held, or in closed form.
struct typed_solver {
  ik_kind kind = ik_kind::transform6d;
  real_arm real;
  std::array<double, 3> direction{0, 0, 1};  // the tool's, in its frame
  // 0: the padded arm has six joints, solved by `six`; 1: it has more, some
  // held, solved by `held`; 2: closed form, by `rotation`.
  int route = 0;
  data six;
  held_arm held;
  rotation_arm rotation;
  int user_free = 0;  // free joints of the arm itself, held before the virtual ones
  int padded_joints = 6;
  int configurations = 16;
  // On route 0, the closed form the padded arm admits, if any, tried before
  // its elimination: three joints and a virtual wrist, for a position.
  int closed = 0;
  closed_arm ends;
  // On route 0 with no closed form, the closed form for three parallel axes
  // the padded arm may admit, as a five-joint arm of the Katana's shape
  // asked for a position and a direction does.
  bool level = false;
  parallel_arm parallel;
  // A planar arm or a SCARA, tried before anything padded.
  planar_arm flat;
  // Lookat3D on two revolute joints, in closed form before anything padded.
  bool look = false;
};

// The pose of the padded arm a target asks for, and the held virtual values
// it adds after the caller's free ones.
inline motion pose_for(const typed_solver& ts, const ik_target& t, double* held, int& held_count) {
  const vector3 d = to_vector(ts.direction).normalized();
  const vector3 target_direction = to_vector(t.direction).normalized();
  motion pose;
  pose.t = to_vector(t.position);
  const auto axis_frame = [](int axis) {
    matrix3 b = matrix3::Identity();
    if (axis == 0) {
      b << 0, 0, 1, 0, 1, 0, -1, 0, 0;
    } else if (axis == 1) {
      b << 1, 0, 0, 0, 0, 1, 0, -1, 0;
    }
    return b;
  };
  const auto turn = [](const vector3& axis, double angle) {
    return rotation_about(axis, std::cos(angle), std::sin(angle));
  };
  switch (ts.kind) {
    case ik_kind::transform6d:
      pose.r = to_matrix(t.rotation);
      break;
    case ik_kind::translation_direction5d:
    case ik_kind::ray4d:
      pose.r = rotation_taking(d, target_direction);
      break;
    case ik_kind::translation_local_global6d:
      for (int i = 0; i < 3; ++i) {
        held[held_count++] = t.local_point[i];
      }
      break;
    case ik_kind::translation_xy2d:
      pose.t[2] = 0.0;
      break;
    case ik_kind::translation_xy_orientation3d:
      pose.t[2] = 0.0;
      pose.r = turn(vector3::UnitZ(), t.angle);
      break;
    case ik_kind::translation_x_axis_angle4d:
      pose.r = axis_frame(0);
      held[held_count++] = t.angle;
      break;
    case ik_kind::translation_y_axis_angle4d:
      pose.r = axis_frame(1);
      held[held_count++] = t.angle;
      break;
    case ik_kind::translation_z_axis_angle4d:
      pose.r = axis_frame(2);
      held[held_count++] = t.angle;
      break;
    case ik_kind::translation_x_axis_angle_z_norm4d:
      pose.r = frame_with(turn(vector3::UnitZ(), t.angle) * vector3::UnitX(), vector3::UnitZ());
      break;
    case ik_kind::translation_y_axis_angle_x_norm4d:
      pose.r = frame_with(turn(vector3::UnitX(), t.angle) * vector3::UnitY(), vector3::UnitX());
      break;
    case ik_kind::translation_z_axis_angle_y_norm4d:
      pose.r = frame_with(turn(vector3::UnitY(), t.angle) * vector3::UnitZ(), vector3::UnitY());
      break;
    default:
      break;  // a position alone, or the point looked at: any orientation
  }
  return pose;
}

// Whether the arm at q strikes the target as its kind states it. Virtual
// joints can absorb more than the freedom they stand for, two turns about x
// and y making a half turn about z, and this is what keeps that out.
inline bool strikes(const typed_solver& ts, const double* q, const ik_target& t) {
  const motion at = forward(ts.real, q);
  const vector3 d = at.r * to_vector(ts.direction).normalized();
  const vector3 want = to_vector(t.direction).normalized();
  const vector3 p = to_vector(t.position);
  constexpr double tol = 1e-6;
  const auto close = [&](const vector3& a, const vector3& b) { return (a - b).cwiseAbs().maxCoeff() <= tol; };
  const auto turn = [](const vector3& axis, double angle) {
    return rotation_about(axis, std::cos(angle), std::sin(angle));
  };
  const auto planar = [&] { return std::abs(at.t[0] - p[0]) <= tol && std::abs(at.t[1] - p[1]) <= tol; };
  switch (ts.kind) {
    case ik_kind::translation_direction5d:
      return close(at.t, p) && close(d, want);
    case ik_kind::ray4d: {
      const vector3 w = at.t - p;
      return close(d, want) && close(w - w.dot(want) * want, vector3::Zero());
    }
    case ik_kind::lookat3d: {
      // The direction points to the target: on its line, and in front.
      const vector3 w = p - at.t;
      return close(w - w.dot(d) * d, vector3::Zero()) && w.dot(d) > 0.0;
    }
    case ik_kind::translation_xy2d:
      return planar();
    case ik_kind::translation_xy_orientation3d:
      return planar() &&
             std::abs(std::remainder(std::atan2(at.r(1, 0), at.r(0, 0)) - t.angle, 6.28318530717958647692)) <= tol;
    case ik_kind::translation_x_axis_angle4d:
      return close(at.t, p) && std::abs(d[0] - std::cos(t.angle)) <= tol;
    case ik_kind::translation_y_axis_angle4d:
      return close(at.t, p) && std::abs(d[1] - std::cos(t.angle)) <= tol;
    case ik_kind::translation_z_axis_angle4d:
      return close(at.t, p) && std::abs(d[2] - std::cos(t.angle)) <= tol;
    case ik_kind::translation_x_axis_angle_z_norm4d:
      return close(at.t, p) && close(d, turn(vector3::UnitZ(), t.angle) * vector3::UnitX());
    case ik_kind::translation_y_axis_angle_x_norm4d:
      return close(at.t, p) && close(d, turn(vector3::UnitX(), t.angle) * vector3::UnitY());
    case ik_kind::translation_z_axis_angle_y_norm4d:
      return close(at.t, p) && close(d, turn(vector3::UnitY(), t.angle) * vector3::UnitZ());
    default:
      return true;  // the padded arm's own check against its pose is the target's
  }
}

// Appends a configuration of the arm, n values of a padded row, to `out`
// unless one within rounding of it is there. Angles are wrapped.
inline bool append_typed(const typed_solver& ts, const double* row, double* out, int& written) {
  const int n = ts.real.joints;
  for (int seen = 0; seen < written; ++seen) {
    double far = 0.0;
    for (int i = 0; i < n; ++i) {
      const double gap = out[seen * n + i] - row[i];
      far = std::max(far, std::abs(ts.real.prismatic[i] ? gap : wrap(gap)));
    }
    if (far < 1e-7) {
      return false;
    }
  }
  for (int i = 0; i < n; ++i) {
    out[written * n + i] = ts.real.prismatic[i] ? row[i] : wrap(row[i]);
  }
  ++written;
  return true;
}

// The last resort of solve_typed, for a target where nothing the padded arm's
// solve returned strikes it. Three ways that happens, each at a target on the
// boundary of what the arm reaches or where it is singular:
//
// - The virtual joints' spurious configurations, two turns making a half
//   turn, form a curve there, and the nudges of `solve` stop at the first
//   that brings any configuration back, spurious or not. A planar arm of
//   three asked for x, y and an angle, at full reach with its last link
//   folded back, is one.
// - The padded arm is ill conditioned near the pose that represents the
//   target, while the target leaves a turn about the tool's direction free,
//   so another pose, turned about that direction, represents it as well.
//   The arm of the Universal Robots shape asked for a position and a
//   direction with its elbow straight is one.
// - A held virtual value makes the padded arm degenerate at every pose: a
//   cone of angle 0 or a half turn puts the spin and the turn about the
//   cone's axis on one line.
//
// So: poses turned about the direction, solved in full; then nudges of
// growing size, of the pose and of the held virtual values, each
// configuration found carried back to the target's pose by damped steps; and
// only configurations that strike count.
inline int solve_typed_last_resort(const typed_solver& ts, const ik_target& t, const double* free_values,
                                   double* out, int capacity) {
  std::array<double, max_joints> held{};
  int held_count = 0;
  for (int k = 0; k < ts.user_free; ++k) {
    held[held_count++] = free_values[k];
  }
  const motion pose = pose_for(ts, t, held.data(), held_count);
  const data d = ts.route == 0 ? ts.six : hold(ts.held, held.data());
  const options opt;
  options plain;
  plain.perturb = false;
  const double tol_p = opt.position_tolerance * reach(d);
  const auto to_arrays = [](const motion& m, double* position, double* rotation) {
    for (int a = 0; a < 3; ++a) {
      position[a] = m.t[a];
      for (int b = 0; b < 3; ++b) {
        rotation[3 * a + b] = m.r(a, b);
      }
    }
  };
  int written = 0;

  if (ts.route == 0 &&
      (ts.kind == ik_kind::translation_direction5d || ts.kind == ik_kind::ray4d)) {
    const vector3 along = to_vector(ts.direction).normalized();
    for (const double angle : {0.7, 1.9, 2.9, -1.3}) {
      const motion turned{pose.r * rotation_about(along, std::cos(angle), std::sin(angle)), pose.t};
      double position[3];
      double rotation[9];
      to_arrays(turned, position, rotation);
      std::array<double, 6 * 64> six{};
      const int found = solve(d, position, rotation, six.data(), 64, opt);
      for (int c = 0; c < found && written < capacity; ++c) {
        if (strikes(ts, &six[6 * c], t)) {
          append_typed(ts, &six[6 * c], out, written);
        }
      }
    }
    if (written > 0) {
      return written;
    }
  }

  const vector3 a1(0.48, -0.6, 0.64);
  const vector3 t1(-0.36, 0.48, 0.8);
  const vector3 a2(0.0, 0.8, 0.6);
  const vector3 t2(0.8, 0.0, -0.6);
  vector3 inward = -(pose.r.transpose() * pose.t);
  inward = inward.norm() > 0.0 ? vector3(inward.normalized()) : t1;
  const bool virtual_held = held_count > ts.user_free;
  for (const double size : {1e-4, 1e-3, 1e-2}) {
    const double step = size * reach(d);
    const matrix3 small = Eigen::AngleAxisd(size, a1).toRotationMatrix();
    const motion nudges[5] = {{small, step * t1},
                              {small.transpose(), -step * t1},
                              {small, step * inward},
                              {small.transpose(), -step * inward},
                              {Eigen::AngleAxisd(size, a2).toRotationMatrix(), step * t2}};
    for (int m = 0; m < (virtual_held ? 7 : 5); ++m) {
      motion nearby = pose;
      std::array<double, max_joints> moved = held;
      if (m < 5) {
        nearby = pose * nudges[m];
      } else {
        for (int k = ts.user_free; k < held_count; ++k) {
          moved[k] += m == 5 ? size : -size;
        }
      }
      double position[3];
      double rotation[9];
      to_arrays(nearby, position, rotation);
      // What was found there, as configurations of the six of d.
      std::array<double, 6 * 64> six{};
      int found = 0;
      if (ts.route == 0) {
        found = solve(d, position, rotation, six.data(), 64, plain);
      } else {
        std::array<double, 64 * max_joints> rows{};
        found = solve_held(ts.held, moved.data(), position, rotation, rows.data(), 64, plain);
        for (int c = 0; c < found; ++c) {
          int next = 0;
          for (int i = 0; i < ts.held.joints; ++i) {
            if (!is_held(ts.held, i)) {
              six[6 * c + next++] = rows[static_cast<std::size_t>(c) * ts.held.joints + i];
            }
          }
        }
      }
      for (int c = 0; c < found && written < capacity; ++c) {
        double q[6];
        std::copy(six.begin() + 6 * c, six.begin() + 6 * c + 6, q);
        if (!refine_damped(d, pose, opt, tol_p, q, opt.singular_steps)) {
          continue;
        }
        // The padded row, with the held values the target asks for.
        std::array<double, max_joints> row{};
        if (ts.route == 0) {
          std::copy(q, q + 6, row.begin());
        } else {
          int next = 0;
          int h = 0;
          for (int i = 0; i < ts.held.joints; ++i) {
            row[i] = is_held(ts.held, i) ? held[h++] : q[next++];
          }
        }
        if (strikes(ts, row.data(), t)) {
          append_typed(ts, row.data(), out, written);
        }
      }
    }
    if (written > 0) {
      break;
    }
  }
  return written;
}

// Lookat3D on two revolute joints. The tool's line L at the zero
// configuration, o + s d, turned about the second axis sweeps a hyperboloid
// of revolution about it: a point at height u along that axis lies on it
// when its squared distance from the axis is A + B u + C u^2, which L's
// distance from the axis at the parameter s = (u - u0) / (w2 . d) gives. The
// target P turned back about the first axis traces a circle, affine in the
// cosine and sine of the first angle, so lying on the hyperboloid is an
// equation of degree two in them: a circle meets a quadric in four points at
// most. At each, the point of L at the same height, turned about the second
// axis, reaches it, which gives the second angle, and the target is in front
// when its parameter s is positive. A line across the second axis, w2 . d =
// 0, sweeps a plane instead, and is solved by the polynomial in the second
// angle below, of degree four, read off exactly by the discrete Fourier
// transform from nine values.
inline int solve_lookat(const typed_solver& ts, const double* point, double* out, int capacity,
                        bool* exact = nullptr) {
  const real_arm& arm = ts.real;
  const matrix3 r0 = to_matrix(arm.rotation[0]);
  const vector3 w1 = (r0 * to_vector(arm.axis[0])).normalized();
  const vector3 a1 = to_vector(arm.translation[0]);
  const vector3 p(point[0], point[1], point[2]);
  const vector3 local = to_vector(ts.direction).normalized();
  const double h = w1.dot(p - a1);
  const double r2 = (p - a1).squaredNorm() - h * h;
  const auto line = [&](double q2, vector3& o, vector3& d) {
    const double q[2] = {0.0, q2};
    const motion m = forward(arm, q);
    o = m.t;
    d = m.r * local;
  };
  // The hyperboloid, where the line is not across the second axis.
  {
    vector3 o0, d0;
    line(0.0, o0, d0);
    const matrix3 r1 = to_matrix(arm.rotation[1]);
    const motion second = motion{r0, a1} * motion{r1, to_vector(arm.translation[1])};
    const vector3 w2 = (second.r * to_vector(arm.axis[1])).normalized();
    const vector3 a2 = second.t;
    const double wd = w2.dot(d0);
    const vector3 oo = o0 - a2;
    const double u0 = w2.dot(oo);
    // P turned back about the first axis, from a2: y0 + yc cos q1 + ys sin q1.
    const vector3 v = p - a1;
    const vector3 y0 = a1 + w1.dot(v) * w1 - a2, yc = v - w1.dot(v) * w1, ys = -w1.cross(v);
    const vector3 heights(w2.dot(y0), w2.dot(yc), w2.dot(ys));
    if (std::abs(wd) <= 1e-6 && std::abs(w2.dot(d0)) <= 1e-6) {
      // A line across the second axis, as a pan and tilt head's is: it sweeps
      // the plane at height u0, which the circle crosses at two first angles;
      // in that plane, the line through the point at the distance it has from
      // the axis is reached at two second angles, where |o + s d| is that
      // distance. Nothing here is approximate, so the answers need no check.
      if (exact != nullptr) {
        *exact = true;
      }
      double firsts[2];
      const int n1 = trig_solve(heights[1], heights[2], u0 - heights[0], firsts);
      const vector3 oa = oo - u0 * w2;
      const double dd = d0.squaredNorm(), od = oa.dot(d0);
      int written = 0;
      for (int i = 0; i < n1; ++i) {
        const vector3 yk = y0 + std::cos(firsts[i]) * yc + std::sin(firsts[i]) * ys;
        const vector3 ya = yk - w2 * w2.dot(yk);
        const double disc = od * od - dd * (oa.squaredNorm() - ya.squaredNorm());
        if (disc < 0.0) {
          continue;
        }
        for (const double sign : {1.0, -1.0}) {
          const double s = (-od + sign * std::sqrt(disc)) / dd;
          if (s <= 0.0 || written >= capacity) {
            continue;  // behind the tool
          }
          const vector3 za = oa + s * d0;
          const double row[2] = {firsts[i], std::atan2(w2.dot(za.cross(ya)), za.dot(ya))};
          append_typed(ts, row, out, written);
          if (disc == 0.0) {
            break;
          }
        }
      }
      return written;
    }
    if (std::abs(wd) > 1e-6) {
      const vector3 oa = oo - u0 * w2, da = d0 - wd * w2;
      const double alpha = oa.squaredNorm(), beta = oa.dot(da), gamma = da.squaredNorm();
      const double cc = gamma / (wd * wd);
      const double bb = 2.0 * beta / wd - 2.0 * gamma * u0 / (wd * wd);
      const double aa = alpha - 2.0 * beta * u0 / wd + gamma * u0 * u0 / (wd * wd);
      const vector3 y[3] = {y0, yc, ys};
      matrix3 form;
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          form(i, j) = y[i].dot(y[j]) - (1.0 + cc) * heights[i] * heights[j];
        }
      }
      form(0, 0) -= aa + bb * heights[0];
      form(0, 1) -= 0.5 * bb * heights[1];
      form(1, 0) -= 0.5 * bb * heights[1];
      form(0, 2) -= 0.5 * bb * heights[2];
      form(2, 0) -= 0.5 * bb * heights[2];
      double firsts[4];
      const int n = trig_quadratic_roots(form, firsts);
      int written = 0;
      for (int k = 0; k < n && written < capacity; ++k) {
        const vector3 yk = y0 + std::cos(firsts[k]) * yc + std::sin(firsts[k]) * ys;
        const double s = (w2.dot(yk) - u0) / wd;
        if (s <= 0.0) {
          continue;  // behind the tool
        }
        const vector3 z = oo + s * d0;
        const vector3 za = z - w2 * w2.dot(z), ya = yk - w2 * w2.dot(yk);
        const double row[2] = {firsts[k], std::atan2(w2.dot(za.cross(ya)), za.dot(ya))};
        append_typed(ts, row, out, written);
      }
      return written;
    }
  }
  const auto g = [&](double q2) {
    vector3 o, d;
    line(q2, o, d);
    const double wd = w1.dot(d);
    const vector3 v = o - a1;
    const vector3 n = wd * v + (h - w1.dot(v)) * d;
    return n.squaredNorm() - (h * h + r2) * wd * wd;
  };
  constexpr double pi = 3.14159265358979323846;
  double samples[9];
  for (int j = 0; j < 9; ++j) {
    samples[j] = g(2.0 * pi * j / 9.0);
  }
  double a[5], b[5];
  for (int k = 0; k <= 4; ++k) {
    double c = 0.0, s = 0.0;
    for (int j = 0; j < 9; ++j) {
      c += samples[j] * std::cos(2.0 * pi * j * k / 9.0);
      s += samples[j] * std::sin(2.0 * pi * j * k / 9.0);
    }
    a[k] = (k == 0 ? 1.0 : 2.0) * c / 9.0;
    b[k] = (k == 0 ? 0.0 : 2.0) * s / 9.0;
  }
  // The polynomial's own degree: a pan and tilt whose axes meet, the commonest
  // head, gives one of degree two, and a smaller matrix.
  double size = 0.0;
  for (int k = 0; k <= 4; ++k) {
    size = std::max(size, std::abs(a[k]) + std::abs(b[k]));
  }
  int degree = 4;
  while (degree > 0 && std::abs(a[degree]) + std::abs(b[degree]) <= 1e-11 * size) {
    --degree;
  }
  double roots[8];
  const int n = trig_poly_roots(a, b, degree, roots);
  int written = 0;
  for (int k = 0; k < n && written < capacity; ++k) {
    vector3 o, d;
    line(roots[k], o, d);
    const double wd = w1.dot(d);
    if (std::abs(wd) < 1e-12) {
      continue;
    }
    const double t = (h - w1.dot(o - a1)) / wd;
    if (t <= 0.0) {
      continue;
    }
    const vector3 x = o + t * d - a1, y = p - a1;
    const vector3 xa = x - w1 * w1.dot(x), ya = y - w1 * w1.dot(y);
    const double row[2] = {std::atan2(w1.dot(xa.cross(ya)), xa.dot(ya)), roots[k]};
    append_typed(ts, row, out, written);
  }
  return written;
}

// Every configuration of the arm, ts.real.joints values each, striking the
// target, with the arm's free joints, if any, at `free_values`.
inline int solve_typed(const typed_solver& ts, const ik_target& t, const double* free_values,
                       double* out, int capacity) {
  if (ts.route == 2) {
    return ts.kind == ik_kind::rotation3d
               ? solve_rotation(ts.rotation, t.rotation.data(), out, capacity)
               : solve_direction(ts.rotation, ts.direction.data(), t.direction.data(), out, capacity);
  }
  if (ts.look) {
    // Each answer checked against the target; none passes on to the padded
    // arm, which also finds the boundary's.
    double rows[2 * 8];
    bool exact = false;
    const int found = solve_lookat(ts, t.position.data(), rows, 8, &exact);
    int written = 0;
    for (int c = 0; c < found && written < capacity; ++c) {
      if (exact || strikes(ts, rows + 2 * c, t)) {
        append_typed(ts, rows + 2 * c, out, written);
      }
    }
    if (written > 0) {
      return written;
    }
  }
  if (ts.flat.turns != 0) {
    // The arm's shape was decided over Q, and the law of cosines finds every
    // configuration, at most two: none means out of reach, as IKFast too
    // returns at once.
    double rows[2 * max_joints];
    const int found = solve_planar(ts.flat, t.position.data(), t.angle, rows, 2);
    int written = 0;
    for (int c = 0; c < found && written < capacity; ++c) {
      append_typed(ts, rows + c * ts.real.joints, out, written);
    }
    return written;
  }
  std::array<double, max_joints> held{};
  int held_count = 0;
  for (int k = 0; k < ts.user_free; ++k) {
    held[held_count++] = free_values[k];
  }
  const motion pose = pose_for(ts, t, held.data(), held_count);
  double position[3] = {pose.t[0], pose.t[1], pose.t[2]};
  double rotation[9];
  for (int a = 0; a < 3; ++a) {
    for (int b = 0; b < 3; ++b) {
      rotation[3 * a + b] = pose.r(a, b);
    }
  }
  // Room for more than the padded arm's count: the configurations that differ
  // only in their virtual joints all come back, and at a special pose the
  // nudges that settle coinciding roots can bring back more before repeats go.
  constexpr int room = 64;
  std::array<double, room * max_joints> all{};
  const int found = ts.route != 0 ? solve_held(ts.held, held.data(), position, rotation, all.data(), room)
                    : ts.closed != 0 ? solve_closed(ts.ends, position, rotation, all.data(), room)
                    : ts.level       ? solve_parallel(ts.parallel, position, rotation, all.data(), room)
                                     : solve(ts.six, position, rotation, all.data(), room);
  const int n = ts.real.joints;
  int written = 0;
  for (int c = 0; c < found && written < capacity; ++c) {
    const double* row = &all[static_cast<std::size_t>(c) * ts.padded_joints];
    bool repeated = false;
    for (int seen = 0; seen < written && !repeated; ++seen) {
      double far = 0.0;
      for (int i = 0; i < n; ++i) {
        const double gap = out[seen * n + i] - row[i];
        far = std::max(far, std::abs(ts.real.prismatic[i] ? gap : wrap(gap)));
      }
      repeated = far < 1e-7;
    }
    if (repeated || !strikes(ts, row, t)) {
      continue;
    }
    std::copy(row, row + n, out + written * n);
    ++written;
  }
  if (written == 0) {
    written = solve_typed_last_resort(ts, t, free_values, out, capacity);
  }
  return written;
}

}  // namespace six_r_kernel
}  // namespace ik
}  // namespace varietas

#endif
