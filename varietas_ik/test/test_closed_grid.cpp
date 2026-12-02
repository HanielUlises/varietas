// The closed forms of six_joint_solver and redundant_solver on configurations
// chosen rather than drawn: every joint at -1/4, 0, 1/4 or 1/2 of a turn. The
// grid puts the wrist singular, its middle joint at 0 or a half turn, and the
// elbow straight or folded, where the closed forms' trigonometric equations
// sit at the boundaries of their solutions; random configurations miss those
// with probability one. The elimination, on arms with no closed form, is the
// control.
//
// At each configuration the claim is that the pose it reaches is solved, and
// that every configuration returned reaches that pose, by the library's own
// forward kinematics. At a singular configuration those reaching its pose form
// a curve, and the solver returns points of it, so the configuration itself
// need not come back; how often it does is printed, not checked.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <optional>
#include <string>
#include <vector>

#include <Eigen/SVD>
#include <gtest/gtest.h>

#include "varietas/ik/parallel_6r.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

using varietas::chain;
using varietas::rational;
using varietas::ik::redundant_solver;
using varietas::ik::six_joint_solver;
constexpr double pi = 3.14159265358979323846;
constexpr double quarter_turns[] = {-pi / 2, 0.0, pi / 2, pi};

struct pose {
  std::array<double, 3> position;
  std::array<double, 9> rotation;  // row-major
};

pose pose_of(const chain<double>& arm, const double* q) {
  const auto t = varietas::forward_kinematics(arm, std::vector<double>(q, q + arm.degrees_of_freedom()));
  pose out;
  for (int i = 0; i < 3; ++i) {
    out.position[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      out.rotation[3 * i + j] = t.rotation()(i, j);
    }
  }
  return out;
}

// The largest difference of position, in metres, or of rotation entries.
double miss(const pose& a, const pose& b) {
  double worst = 0.0;
  for (int i = 0; i < 3; ++i) worst = std::max(worst, std::abs(a.position[i] - b.position[i]));
  for (int i = 0; i < 9; ++i) worst = std::max(worst, std::abs(a.rotation[i] - b.rotation[i]));
  return worst;
}

std::string describe(const std::vector<double>& q) {
  std::string out = "(";
  for (std::size_t i = 0; i < q.size(); ++i) {
    out += (i ? ", " : "") + std::to_string(static_cast<int>(std::lround(q[i] / (pi / 2)))) + "/4";
  }
  return out + ")";
}

// Whether the arm is regular at q, with the joint `held`, if any, kept still:
// the smallest singular value of the derivative of its pose, by central
// differences of position and rotation entries, is not near zero. At a regular
// configuration the configurations reaching its pose are isolated, so the
// configuration itself has to come back.
bool regular(const chain<double>& arm, const std::vector<double>& q, int held) {
  const std::size_t n = q.size();
  Eigen::MatrixXd jacobian(12, n - (held >= 0 ? 1 : 0));
  constexpr double h = 1e-6;
  for (std::size_t i = 0, column = 0; i < n; ++i) {
    if (static_cast<int>(i) == held) {
      continue;
    }
    std::vector<double> up = q, down = q;
    up[i] += h;
    down[i] -= h;
    const pose a = pose_of(arm, up.data()), b = pose_of(arm, down.data());
    for (int k = 0; k < 3; ++k) jacobian(k, column) = (a.position[k] - b.position[k]) / (2 * h);
    for (int k = 0; k < 9; ++k) jacobian(3 + k, column) = (a.rotation[k] - b.rotation[k]) / (2 * h);
    ++column;
  }
  const Eigen::JacobiSVD<Eigen::MatrixXd> svd(jacobian);
  return svd.singularValues().minCoeff() > 1e-4 * svd.singularValues().maxCoeff();
}

// A configuration returned is taken to reach the pose within this: the
// solvers accept within 1e-8 of the arm's reach, and the arms here reach a
// little over a metre.
constexpr double reach_tolerance = 5e-8;

// How many poses of the grid a solver is known to leave unsolved, to answer
// with a configuration that misses, or to solve without the configuration
// itself at a regular one: gaps to close, not claims, so each may fall but
// must not rise.
struct known_gaps {
  int unsolved = 0;
  int astray = 0;
  int dropped = 0;
};

// Sweeps every configuration of the grid through `solve`, which writes the
// configurations at a pose and returns how many, or -1.
template <typename Solve>
void sweep(const std::string& what, const chain<rational>& robot, std::size_t capacity, int held,
           const known_gaps& known, Solve solve) {
  const auto arm = varietas::chain_cast<double>(robot.fold_fixed_joints());
  const std::size_t n = arm.degrees_of_freedom();
  std::vector<double> out(capacity * n);
  std::vector<std::size_t> digit(n, 0);
  int configurations = 0, unsolved = 0, astray = 0, recovered = 0, refused = 0, regulars = 0, dropped = 0;
  double worst = 0.0;
  std::string unsolved_at, astray_at, dropped_at;
  for (bool more = true; more;) {
    std::vector<double> q(n);
    for (std::size_t i = 0; i < n; ++i) {
      q[i] = quarter_turns[digit[i]];
    }
    ++configurations;
    const pose at = pose_of(arm, q.data());
    const int found = solve(q, at, out.data(), static_cast<int>(capacity));
    if (found < 0) {
      ++refused;
    }
    double nearest = 1e300, furthest = 0.0;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        far = std::max(far, std::abs(std::remainder(out[k * n + i] - q[i], 2 * pi)));
      }
      nearest = std::min(nearest, far);
      furthest = std::max(furthest, miss(pose_of(arm, &out[k * n]), at));
    }
    worst = std::max(worst, furthest);
    recovered += nearest < 1e-6 ? 1 : 0;
    if (regular(arm, q, held)) {
      ++regulars;
      if (found > 0 && nearest >= 1e-6 && dropped++ < 20) {
        dropped_at += " " + describe(q);
      }
    }
    if (found <= 0 && unsolved++ < 20) {
      unsolved_at += " " + describe(q);
    }
    if (furthest > reach_tolerance && astray++ < 20) {
      char by[32];
      std::snprintf(by, sizeof by, " by %.1e", furthest);
      astray_at += " " + describe(q) + by;
    }
    more = false;
    for (std::size_t i = 0; i < n && !more; ++i) {
      if (++digit[i] < std::size(quarter_turns)) {
        more = true;
      } else {
        digit[i] = 0;
      }
    }
  }
  EXPECT_EQ(refused, 0) << what << ": " << refused << " poses where the solver did not describe its arm";
  EXPECT_LE(unsolved, known.unsolved) << what << ": " << unsolved << " of " << configurations
                         << " poses unsolved, at (the first 20)" << unsolved_at;
  EXPECT_LE(astray, known.astray) << what << ": " << astray << " of " << configurations
                       << " poses with a configuration returned that misses, at (the first 20)" << astray_at;
  EXPECT_LE(dropped, known.dropped) << what << ": " << dropped << " of " << regulars
                        << " regular configurations solved without themselves among the configurations returned, at "
                           "(the first 20)"
                        << dropped_at;
  std::printf("%-58s %6d configurations, %5d regular, %6d recovered, worst miss %.1e\n", what.c_str(),
              configurations, regulars, recovered, worst);
}

void six_on_grid(const chain<rational>& robot, bool closed, const known_gaps& known = {}) {
  std::string why;
  const auto solver = six_joint_solver::build(robot, &why);
  ASSERT_TRUE(solver) << robot.name() << ": " << why;
  const bool is_closed = solver->closed_form() != varietas::ik::six_r_kernel::closed_shape::none ||
                         solver->kind() == six_joint_solver::route::parallel;
  EXPECT_EQ(is_closed, closed) << robot.name() << ": " << solver->description();
  sweep(robot.name() + ", " + solver->description(), robot, solver->max_configurations(), -1, known,
        [&](const std::vector<double>&, const pose& at, double* out, int capacity) {
          return solver->solve(at.position.data(), at.rotation.data(), out, capacity);
        });
}

void held_on_grid(const chain<rational>& robot, std::size_t held) {
  std::string why;
  const auto solver = redundant_solver::build(robot, {held}, &why);
  ASSERT_TRUE(solver) << robot.name() << ": " << why;
  EXPECT_TRUE(solver->closed_form()) << robot.name() << " held at " << held << ": " << solver->description();
  sweep(robot.name() + " held at " + std::to_string(held) + ", " + solver->description(), robot,
        solver->max_configurations(), static_cast<int>(held), known_gaps{}, [&](const std::vector<double>& q, const pose& at, double* out, int capacity) {
          return solver->solve(&q[held], at.position.data(), at.rotation.data(), out, capacity);
        });
}

TEST(ClosedGrid, TwoParallelAxesAndAWrist) { six_on_grid(varietas_test::industrial_six(), true); }

TEST(ClosedGrid, TwoParallelAxesAndAWristTakenFromTheTool) {
  six_on_grid(varietas::ik::parallel_detail::reversed(varietas_test::industrial_six().fold_fixed_joints()), true);
}

TEST(ClosedGrid, ThreeParallelAxes) {
  // Among them the corner where the elbow is straight and the wrist singular
  // at once, where the sixth joint is free along a curve and only one value
  // of it leaves the planar arm in reach.
  six_on_grid(varietas_test::ur_style_six(), true);
}

TEST(ClosedGrid, ThreeParallelAxesTakenFromTheTool) {
  six_on_grid(varietas::ik::parallel_detail::reversed(varietas_test::ur_style_six().fold_fixed_joints()), true);
}

TEST(ClosedGrid, ShoulderPairAndASkewedWrist) { six_on_grid(varietas_test::skewed_wrist_six(), true); }

TEST(ClosedGrid, EliminationAsTheControl) {
  // Where the first and last axes line up, a configuration half a turn off in
  // orientation was once accepted, the kernel's orientation error being
  // sin(angle); and configurations of a cluster with a joint at pi, its
  // tangent at infinity, were once not separated, and came back as one.
  six_on_grid(varietas_test::broken_wrist_six(), false);
  six_on_grid(varietas_test::general_six(), false);
}

TEST(ClosedGrid, ShoulderPairsOfTheIiwa) {
  held_on_grid(varietas_test::iiwa_shaped_seven(), 0);
  held_on_grid(varietas_test::iiwa_shaped_seven(), 2);
  held_on_grid(varietas_test::iiwa_shaped_seven(), 6);
}

TEST(ClosedGrid, ShoulderPairOfThePandaFromTheTool) { held_on_grid(varietas_test::panda(), 6); }

}  // namespace
