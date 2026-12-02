// Six joints solved in process by elimination, in doubles.
//
// What is claimed. At poses of random configurations the solver returns the
// configuration that made the pose, on a general arm, an arm of the Universal
// Robots shape, the industrial arm and a skewed spherical wrist, and every
// configuration it returns reaches the pose, by the library's own forward
// kinematics rather than the solver's. At a rational pose it returns the same
// configurations as the exact path, which solves the arm's ideal over Q and
// reads its real points off an action matrix. At the symmetric poses robots
// are sent to, every joint at a multiple of a right angle, where several
// configurations share an angle and the elimination alone cannot tell them
// apart, it still returns the pose's own configuration wherever the pose is
// not singular; and where it is, it returns points of the curve of
// configurations there, every one reaching the pose. A pose out of reach
// returns nothing, without the fallback that a singular pose takes.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include <Eigen/SVD>
#include <gtest/gtest.h>

#include "varietas/core/order/grevlex.hpp"
#include "varietas/core/solve/spectral.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/lifted_ideal.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

using varietas::ik::general_6r_solver;
namespace kernel = varietas::ik::six_r_kernel;

constexpr double pi = 3.14159265358979323846;

// What the solver accepts a configuration within: 1e-8, in position relative
// to the arm's reach, a little under two metres for these arms, and in
// orientation. A configuration near a singular one converges slowly, and can
// stop anywhere inside it.
constexpr double within = 2e-8;

struct pose {
  double position[3];
  double rotation[9];
};

// The pose of a configuration, by the library's forward kinematics.
pose pose_of(const varietas::chain<double>& arm, const std::array<double, 6>& q) {
  const auto t = varietas::forward_kinematics(arm, std::vector<double>(q.begin(), q.end()));
  pose p{};
  for (int i = 0; i < 3; ++i) {
    p.position[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      p.rotation[3 * i + j] = t.rotation()(i, j);
    }
  }
  return p;
}

// How far a configuration's pose is from another, position and orientation.
double distance(const varietas::chain<double>& arm, const double* q, const pose& target) {
  const pose at = pose_of(arm, {q[0], q[1], q[2], q[3], q[4], q[5]});
  double d = 0.0;
  for (int i = 0; i < 3; ++i) {
    d = std::max(d, std::abs(at.position[i] - target.position[i]));
  }
  for (int i = 0; i < 9; ++i) {
    d = std::max(d, std::abs(at.rotation[i] - target.rotation[i]));
  }
  return d;
}

double angular_gap(const double* a, const std::array<double, 6>& b) {
  double far = 0.0;
  for (int i = 0; i < 6; ++i) {
    far = std::max(far, std::abs(kernel::wrap(a[i] - b[i])));
  }
  return far;
}

struct outcome {
  int poses = 0;
  int own_missed = 0;   // the configuration that made the pose was not returned
  int none = 0;         // nothing was returned
  double worst = 0.0;   // the furthest any returned configuration was from its pose
  std::vector<double> microseconds;
};

template <class Draw>
outcome run(const general_6r_solver& solver, const varietas::chain<double>& arm, int poses,
            Draw draw, bool skip_singular = false, bool only_singular = false) {
  outcome o;
  std::vector<double> out(solver.max_configurations() * 6);
  for (int k = 0; k < poses; ++k) {
    const std::array<double, 6> q = draw();
    if (skip_singular || only_singular) {
      Eigen::Matrix<double, 6, 6> jac;
      kernel::forward(solver.data(), q.data(), &jac);
      const bool singular =
          Eigen::JacobiSVD<Eigen::Matrix<double, 6, 6>>(jac).singularValues()[5] < 1e-9;
      if ((skip_singular && singular) || (only_singular && !singular)) {
        continue;
      }
    }
    ++o.poses;
    const pose target = pose_of(arm, q);
    const auto start = std::chrono::steady_clock::now();
    const int found = solver.solve(target.position, target.rotation, out.data(),
                                   static_cast<int>(solver.max_configurations()));
    o.microseconds.push_back(
        1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    double nearest = 1e300;
    for (int m = 0; m < found; ++m) {
      nearest = std::min(nearest, angular_gap(&out[6 * m], q));
      o.worst = std::max(o.worst, distance(arm, &out[6 * m], target));
    }
    o.own_missed += nearest > 1e-6 ? 1 : 0;
    o.none += found == 0 ? 1 : 0;
  }
  return o;
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[v.size() / 2];
}

struct built {
  general_6r_solver solver;
  varietas::chain<double> arm;
};

built build(const varietas::chain<varietas::rational>& robot) {
  std::string why;
  auto solver = general_6r_solver::build(robot, &why);
  EXPECT_TRUE(solver.has_value()) << why;
  return {*solver, varietas::chain_cast<double>(robot)};
}

std::array<double, 6> random_configuration(std::mt19937& random) {
  std::uniform_real_distribution<double> angle(-pi, pi);
  std::array<double, 6> q;
  for (double& v : q) {
    v = angle(random);
  }
  return q;
}

std::array<double, 6> right_angles(std::mt19937& random) {
  std::uniform_int_distribution<int> quarter(-1, 2);
  std::array<double, 6> q;
  for (double& v : q) {
    v = quarter(random) * (pi / 2);
  }
  return q;
}

void finds_every_pose_own_configuration(const varietas::chain<varietas::rational>& robot) {
  const built b = build(robot);
  std::mt19937 random(2026);
  const outcome o = run(b.solver, b.arm, 2000, [&] { return random_configuration(random); });
  EXPECT_EQ(o.own_missed, 0) << robot.name();
  EXPECT_LT(o.worst, within) << robot.name();
  std::printf("[ %-15s ] %d random poses, median %.0f us a query\n", robot.name().c_str(), o.poses,
              median(o.microseconds));
}

TEST(GeneralSixRSolver, FindsThePoseOwnConfigurationOnAGeneralArm) {
  finds_every_pose_own_configuration(varietas_test::general_six());
}

TEST(GeneralSixRSolver, FindsThePoseOwnConfigurationOnAnArmOfUniversalRobotsShape) {
  finds_every_pose_own_configuration(varietas_test::ur_style_six());
}

TEST(GeneralSixRSolver, FindsThePoseOwnConfigurationOnASphericalWrist) {
  finds_every_pose_own_configuration(varietas_test::industrial_six());
}

// No cut of this arm is exact: the solver must discard the roots that are no
// configuration.
TEST(GeneralSixRSolver, FindsThePoseOwnConfigurationWhereEveryCutHasExtraRoots) {
  finds_every_pose_own_configuration(varietas_test::skewed_wrist_six());
}

// The exact path at a rational configuration: the arm's saturated pose ideal
// over Q, lifted from Z/p, and its real points from an action matrix.
TEST(GeneralSixRSolver, ReturnsWhatTheExactPathReturnsAtARationalPose) {
  const auto robot = varietas_test::ur_style_six().fold_fixed_joints();
  const built b = build(robot);
  const std::array<varietas::rational, 6> t{
      varietas::make_rational(1, 3),  varietas::make_rational(-1, 2), varietas::make_rational(2, 5),
      varietas::make_rational(-1, 4), varietas::make_rational(3, 5),  varietas::make_rational(1, 7)};
  const auto exact_pose = varietas::ik::six_r::forward(robot, t);
  const auto basis = varietas::ik::lifted_pose_ideal_generators<6, varietas::grevlex>(robot, exact_pose);
  const auto points = varietas::solve_zero_dimensional(basis);
  ASSERT_TRUE(points.ok());
  const auto real = points.real_points(1e-6);

  pose target{};
  for (int i = 0; i < 3; ++i) {
    target.position[i] = exact_pose.translation()[i].get_d();
    for (int j = 0; j < 3; ++j) {
      target.rotation[3 * i + j] = exact_pose.rotation()(i, j).get_d();
    }
  }
  std::vector<double> out(b.solver.max_configurations() * 6);
  const int found = b.solver.solve(target.position, target.rotation, out.data(),
                                   static_cast<int>(b.solver.max_configurations()));
  ASSERT_EQ(static_cast<std::size_t>(found), real.size());
  for (const auto& point : real) {
    std::array<double, 6> q;
    for (int i = 0; i < 6; ++i) {
      q[i] = 2.0 * std::atan(point[i]);
    }
    double nearest = 1e300;
    for (int m = 0; m < found; ++m) {
      nearest = std::min(nearest, angular_gap(&out[6 * m], q));
    }
    EXPECT_LT(nearest, 1e-7);
  }
}

// Every joint at a multiple of a right angle: configurations share angles,
// and on the two arms with special structure most such poses are singular.
TEST(GeneralSixRSolver, FindsTheOwnConfigurationOfASymmetricPoseThatIsNotSingular) {
  for (const auto& robot : {varietas_test::general_six(), varietas_test::ur_style_six(),
                            varietas_test::industrial_six()}) {
    const built b = build(robot);
    std::mt19937 random(7);
    const outcome o = run(b.solver, b.arm, 1000, [&] { return right_angles(random); }, true);
    EXPECT_GT(o.poses, 100) << robot.name();
    EXPECT_EQ(o.own_missed, 0) << robot.name();
    EXPECT_LT(o.worst, within) << robot.name();
  }
}

// At a singular pose the configurations form a curve, and what is returned
// are points of it, always something. On the industrial arm the singular poses
// here are its wrist's; on the arm of the Universal Robots shape they include
// the elbow straight with the wrist singular at once, a corner of the
// reachable poses that most nudges leave, where only the damped steps from
// the roots rejected at the pose itself reach the curve.
TEST(GeneralSixRSolver, ReturnsPointsThatReachASingularPose) {
  for (const auto& robot : {varietas_test::industrial_six(), varietas_test::ur_style_six()}) {
    const built b = build(robot);
    std::mt19937 random(11);
    const outcome o =
        run(b.solver, b.arm, 1000, [&] { return right_angles(random); }, false, true);
    EXPECT_GT(o.poses, 100) << robot.name();
    EXPECT_EQ(o.none, 0) << robot.name();
    EXPECT_LT(o.worst, within) << robot.name();
  }
}

TEST(GeneralSixRSolver, ReturnsNothingForAPoseOutOfReach) {
  const built b = build(varietas_test::ur_style_six());
  const double position[3] = {3.0, -2.0, 1.0};
  const double rotation[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
  std::vector<double> out(b.solver.max_configurations() * 6);
  kernel::report report;
  EXPECT_EQ(kernel::solve(b.solver.data(), position, rotation, out.data(),
                          static_cast<int>(b.solver.max_configurations()), {}, nullptr, &report),
            0);
  EXPECT_FALSE(report.perturbed);
}

}  // namespace
