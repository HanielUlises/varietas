// Seven-joint arms with a joint held, as IKFast holds its free joints.
//
// The left side of a cut computed in doubles at each query agrees with the
// exact one; at poses of random configurations, the configuration that made
// the pose is returned when the free joint is held at its value there, on an
// arm of the iiwa's shape and on one of no special shape, and everything
// returned reaches the pose, by the library's own forward kinematics; and the
// arms the construction does not apply to are refused.

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

constexpr double pi = 3.14159265358979323846;
namespace kernel = varietas::ik::six_r_kernel;

TEST(Redundant, TheLeftSideInDoublesIsTheExactOne) {
  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(varietas_test::general_six(), &why);
  ASSERT_TRUE(solver) << why;
  kernel::data d = solver->data();
  for (int k = 0; k < d.cut_count; ++k) {
    kernel::cut recomputed = d.cuts[k];
    kernel::compute_lhs(d, recomputed);
    double worst = 0.0;
    for (std::size_t i = 0; i < recomputed.lhs.size(); ++i) {
      worst = std::max(worst, std::abs(recomputed.lhs[i] - d.cuts[k].lhs[i]));
    }
    EXPECT_LT(worst, 1e-12) << "cut " << k;
  }
}

void holds_and_solves(const varietas::chain<varietas::rational>& robot, std::size_t free_joint) {
  std::string why;
  const auto solver = varietas::ik::redundant_solver::build(robot, {free_joint}, &why);
  ASSERT_TRUE(solver) << robot.name() << ": " << why;
  EXPECT_EQ(solver->num_joints(), 7u);
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(5);
  std::uniform_real_distribution<double> angle(-pi, pi);
  std::vector<double> out(solver->max_configurations() * 7);
  int missed = 0;
  double worst = 0.0;
  for (int trial = 0; trial < 1000; ++trial) {
    std::vector<double> q(7);
    for (double& v : q) {
      v = angle(random);
    }
    const auto target = varietas::forward_kinematics(arm, q);
    double position[3], rotation[9];
    for (int i = 0; i < 3; ++i) {
      position[i] = target.translation()[i];
      for (int j = 0; j < 3; ++j) {
        rotation[3 * i + j] = target.rotation()(i, j);
      }
    }
    const double held = q[free_joint];
    const int found = solver->solve(&held, position, rotation, out.data(),
                                    static_cast<int>(solver->max_configurations()));
    double nearest = 1e300;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (int i = 0; i < 7; ++i) {
        far = std::max(far, std::abs(kernel::wrap(out[7 * k + i] - q[i])));
      }
      nearest = std::min(nearest, far);
      const auto reached =
          varietas::forward_kinematics(arm, std::vector<double>(&out[7 * k], &out[7 * k] + 7));
      for (int i = 0; i < 3; ++i) {
        worst = std::max(worst, std::abs(reached.translation()[i] - position[i]));
      }
      EXPECT_NEAR(out[7 * k + free_joint], kernel::wrap(held), 1e-12);
    }
    missed += nearest > 1e-6 ? 1 : 0;
  }
  EXPECT_EQ(missed, 0) << robot.name();
  EXPECT_LT(worst, 2e-8) << robot.name();
}

TEST(Redundant, AnArmOfTheIiwasShapeWithItsUpperArmHeld) {
  holds_and_solves(varietas_test::iiwa_shaped_seven(), 2);
}

// The Franka Panda with its last joint held, as IKFast's Panda solver holds it.
TEST(Redundant, TheFrankaPandaWithItsLastJointHeld) { holds_and_solves(varietas_test::panda(), 6); }

// Held at an end, an arm's other six keep their shape and take a closed form
// where they admit one: the Panda's and the iiwa's shoulders where the last
// joint is held, the iiwa's wrist where the first is; held at its upper arm,
// its first two axes and its last three still meet, and the six take the
// closed form for a shoulder pair and a wrist. With no closed form for the
// six, the elimination.
TEST(Redundant, HeldAtAnEndTheSixBetweenTakeAClosedForm) {
  const auto route = [](const varietas::chain<varietas::rational>& robot, std::size_t free_joint) {
    std::string why;
    const auto solver = varietas::ik::redundant_solver::build(robot, {free_joint}, &why);
    EXPECT_TRUE(solver) << why;
    return solver && solver->closed_form();
  };
  EXPECT_TRUE(route(varietas_test::panda(), 6));
  EXPECT_TRUE(route(varietas_test::iiwa_shaped_seven(), 6));
  EXPECT_TRUE(route(varietas_test::iiwa_shaped_seven(), 0));
  // Held between, the iiwa's upper arm leaves its shoulder pair and its wrist.
  EXPECT_TRUE(route(varietas_test::iiwa_shaped_seven(), 2));
  EXPECT_FALSE(route(varietas_test::general_seven(), 0));
  holds_and_solves(varietas_test::iiwa_shaped_seven(), 6);
  holds_and_solves(varietas_test::iiwa_shaped_seven(), 0);
}

TEST(Redundant, AGeneralArmWithAnyOfItsJointsHeld) {
  holds_and_solves(varietas_test::general_seven(), 3);
  holds_and_solves(varietas_test::general_seven(), 0);
  holds_and_solves(varietas_test::general_seven(), 6);
}

TEST(Redundant, RefusesWhatHasNothingToHoldOrTheWrongNumberHeld) {
  std::string why;
  EXPECT_FALSE(varietas::ik::redundant_solver::build(varietas_test::general_six(), {}, &why));
  EXPECT_FALSE(varietas::ik::redundant_solver::build(varietas_test::general_seven(), {1, 2}, &why));
  EXPECT_FALSE(varietas::ik::redundant_solver::build(varietas_test::general_seven(), {9}, &why));
}

}  // namespace
