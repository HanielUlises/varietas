// The closed form for three parallel axes and the last two meeting, against
// the elimination: on the arm of the Universal Robots shape and on its mirror,
// taken from the tool, the same configurations at every pose, the one that
// made the pose among them, and an arm of no special shape refused.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/parallel_6r.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

constexpr double pi = 3.14159265358979323846;
namespace kernel = varietas::ik::six_r_kernel;

double gap(const double* a, const double* b) {
  double far = 0.0;
  for (int i = 0; i < 6; ++i) {
    far = std::max(far, std::abs(kernel::wrap(a[i] - b[i])));
  }
  return far;
}

void agrees_with_the_elimination(const varietas::chain<varietas::rational>& robot, bool mirrored) {
  const auto form = varietas::ik::parallel_form(robot);
  ASSERT_TRUE(form.has_value()) << robot.name();
  EXPECT_EQ(form->reversed, mirrored);
  std::string why;
  const auto elimination = varietas::ik::general_6r_solver::build(robot, &why);
  ASSERT_TRUE(elimination) << why;
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(19);
  std::uniform_real_distribution<double> angle(-pi, pi);
  double a[48], b[48];
  int missed = 0, disagreed = 0;
  std::vector<double> times;
  for (int trial = 0; trial < 2000; ++trial) {
    std::vector<double> q(6);
    for (double& v : q) {
      v = angle(random);
    }
    const auto t = varietas::forward_kinematics(arm, q);
    double p[3], r[9];
    for (int i = 0; i < 3; ++i) {
      p[i] = t.translation()[i];
      for (int j = 0; j < 3; ++j) {
        r[3 * i + j] = t.rotation()(i, j);
      }
    }
    const auto start = std::chrono::steady_clock::now();
    const int closed = kernel::solve_parallel(*form, p, r, a, 8);
    times.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    const int eliminated = elimination->solve(p, r, b, 8);
    bool own = false;
    for (int k = 0; k < closed; ++k) {
      own = own || gap(&a[6 * k], q.data()) < 1e-6;
    }
    missed += own ? 0 : 1;
    // The same configurations, in some order. Near a singular configuration
    // two answers that both reach the pose within 1e-8 can differ in their
    // angles by more than 1e-6, as they do at one of these poses, so the sets
    // are compared to 1e-4.
    bool same = closed == eliminated;
    for (int k = 0; k < closed && same; ++k) {
      bool found = false;
      for (int m = 0; m < eliminated && !found; ++m) {
        found = gap(&a[6 * k], &b[6 * m]) < 1e-4;
      }
      same = found;
    }
    disagreed += same ? 0 : 1;
  }
  std::sort(times.begin(), times.end());
  std::printf("[ %-15s ] closed form, median %.1f us a pose\n", robot.name().c_str(), times[1000]);
  EXPECT_EQ(missed, 0) << robot.name();
  EXPECT_EQ(disagreed, 0) << robot.name();
}

// The same arm described from its tool, so that its first three axes after
// the base are the ones that meet and its parallel axes come last.
varietas::chain<varietas::rational> mirrored_ur() {
  return varietas::ik::parallel_detail::reversed(varietas_test::ur_style_six().fold_fixed_joints());
}

TEST(Parallel, AnArmOfUniversalRobotsShapeInClosedForm) {
  agrees_with_the_elimination(varietas_test::ur_style_six(), false);
}

TEST(Parallel, ItsMirrorTakenFromTheTool) { agrees_with_the_elimination(mirrored_ur(), true); }

// An arm whose first three axes meet, a spherical shoulder: the industrial
// arm taken from its tool. Split there by the wrist's route on the reversed
// arm, and the same configurations as the elimination at every pose.
TEST(Parallel, ASphericalShoulderSplitFromTheTool) {
  const auto robot =
      varietas::ik::parallel_detail::reversed(varietas_test::industrial_six().fold_fixed_joints());
  std::string why;
  const auto six = varietas::ik::six_joint_solver::build(robot, &why);
  ASSERT_TRUE(six) << why;
  EXPECT_EQ(six->kind(), varietas::ik::six_joint_solver::route::wrist);
  EXPECT_TRUE(six->from_tool());
  const auto elimination = varietas::ik::general_6r_solver::build(robot, &why);
  ASSERT_TRUE(elimination) << why;
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(23);
  std::uniform_real_distribution<double> angle(-pi, pi);
  double a[96], b[48];
  int missed = 0, disagreed = 0;
  for (int trial = 0; trial < 2000; ++trial) {
    std::vector<double> q(6);
    for (double& v : q) {
      v = angle(random);
    }
    const auto t = varietas::forward_kinematics(arm, q);
    double p[3], r[9];
    for (int i = 0; i < 3; ++i) {
      p[i] = t.translation()[i];
      for (int j = 0; j < 3; ++j) {
        r[3 * i + j] = t.rotation()(i, j);
      }
    }
    const int closed = six->solve(p, r, a, 16);
    const int eliminated = elimination->solve(p, r, b, 8);
    bool own = false;
    for (int k = 0; k < closed; ++k) {
      own = own || gap(&a[6 * k], q.data()) < 1e-6;
    }
    missed += own ? 0 : 1;
    bool same = closed == eliminated;
    for (int k = 0; k < closed && same; ++k) {
      bool found = false;
      for (int m = 0; m < eliminated && !found; ++m) {
        found = gap(&a[6 * k], &b[6 * m]) < 1e-4;
      }
      same = found;
    }
    disagreed += same ? 0 : 1;
  }
  EXPECT_EQ(missed, 0);
  EXPECT_EQ(disagreed, 0);
}

// Any three turns before a spherical wrist, by Pieper's quartic, against the
// elimination: the arm itself, its first pair parallel, and the general arm
// taken from its tool, a spherical shoulder before three turns.
void the_quartic_agrees(const varietas::chain<varietas::rational>& robot, bool from_tool,
                        kernel::closed_shape shape = kernel::closed_shape::general_arm) {
  std::string why;
  const auto six = varietas::ik::six_joint_solver::build(robot, &why);
  ASSERT_TRUE(six) << why;
  EXPECT_EQ(six->closed_form(), shape) << robot.name();
  EXPECT_EQ(six->from_tool(), from_tool);
  const auto elimination = varietas::ik::general_6r_solver::build(robot, &why);
  ASSERT_TRUE(elimination) << why;
  const auto arm = varietas::chain_cast<double>(robot.fold_fixed_joints());
  std::mt19937 random(29);
  std::uniform_real_distribution<double> angle(-pi, pi);
  double a[6 * 16], b[6 * 16];
  int missed = 0, disagreed = 0;
  std::vector<double> times;
  for (int trial = 0; trial < 2000; ++trial) {
    std::vector<double> q(6);
    for (std::size_t i = 0; i < 6; ++i) {
      q[i] = arm.joints()[i].type == varietas::joint_type::prismatic ? 0.3 * angle(random) / pi : angle(random);
    }
    const auto t = varietas::forward_kinematics(arm, q);
    double p[3], r[9];
    for (int i = 0; i < 3; ++i) {
      p[i] = t.translation()[i];
      for (int j = 0; j < 3; ++j) {
        r[3 * i + j] = t.rotation()(i, j);
      }
    }
    const auto start = std::chrono::steady_clock::now();
    const int closed = six->solve(p, r, a, 16);
    times.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    const int eliminated = elimination->solve(p, r, b, 16);
    bool own = false;
    for (int k = 0; k < closed; ++k) {
      own = own || gap(&a[6 * k], q.data()) < 1e-6;
    }
    missed += own ? 0 : 1;
    bool same = closed == eliminated;
    for (int k = 0; k < closed && same; ++k) {
      bool found = false;
      for (int m = 0; m < eliminated && !found; ++m) {
        found = gap(&a[6 * k], &b[6 * m]) < 1e-4;
      }
      same = found;
    }
    disagreed += same ? 0 : 1;
  }
  std::sort(times.begin(), times.end());
  std::printf("[ %-15s ] the quartic, median %.1f us a pose\n", robot.name().c_str(), times[1000]);
  EXPECT_EQ(missed, 0) << robot.name();
  EXPECT_EQ(disagreed, 0) << robot.name();
}

TEST(Parallel, AnyThreeTurnsBeforeAWristByTheQuartic) {
  the_quartic_agrees(varietas_test::general_three_and_wrist(), false);
}

TEST(Parallel, AParallelFirstPairBeforeAWristByTheQuartic) {
  the_quartic_agrees(varietas_test::parallel_first_pair_and_wrist(), false);
}

// A slide along the axis the first turn is about, as the PR2's torso is to
// its shoulder's pan, before a turn and a wrist.
TEST(Parallel, ASlideAlongTheFirstTurnsAxisBeforeATurnAndAWrist) {
  the_quartic_agrees(varietas_test::slide_pan_and_wrist(), false, kernel::closed_shape::slide_pair);
}

TEST(Parallel, AShoulderBeforeAnyThreeTurnsByTheQuarticFromTheTool) {
  the_quartic_agrees(
      varietas::ik::parallel_detail::reversed(varietas_test::general_three_and_wrist().fold_fixed_joints()), true);
}

TEST(Parallel, TheRouteIsTakenAndOtherArmsAreNot) {
  std::string why;
  const auto ur = varietas::ik::six_joint_solver::build(varietas_test::ur_style_six(), &why);
  ASSERT_TRUE(ur);
  EXPECT_EQ(ur->kind(), varietas::ik::six_joint_solver::route::parallel);
  EXPECT_FALSE(varietas::ik::parallel_form(varietas_test::general_six()).has_value());
  EXPECT_FALSE(varietas::ik::parallel_form(varietas_test::skewed_wrist_six()).has_value());
}

}  // namespace
