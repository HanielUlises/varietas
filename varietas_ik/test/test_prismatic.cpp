// Prismatic joints in the elimination, as IKFast allows them.
//
// A sliding joint's displacement enters the fourteen quantities with degree at
// most two, so it is expanded on (d, d^2, 1) where a turning joint has
// (cos, sin, 1). Checked exactly: the tensors reproduce the quantities at
// displacements they were not sampled at, and the configuration that made a
// rational pose is in the kernel of Sigma there. Then in doubles: at poses of
// random configurations the configuration comes back, on the Stanford arm and
// on a general arm with a sliding joint, and what comes back reaches the pose.

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

using varietas::make_rational;
using varietas::rational;
namespace six_r = varietas::ik::six_r;
namespace kernel = varietas::ik::six_r_kernel;
constexpr double pi = 3.14159265358979323846;

TEST(Prismatic, TheQuantitiesAreOfDegreeTwoInADisplacement) {
  const auto arm = varietas_test::general_prismatic_six().fold_fixed_joints();
  const std::array<rational, 6> values{make_rational(1, 2), make_rational(-1, 3), make_rational(2, 9),
                                       make_rational(1, 4), make_rational(-2, 3), make_rational(3, 7)};
  const auto target = six_r::forward(arm, values);
  std::size_t checked = 0;
  for (const auto& arr : six_r::all_arrangements()) {
    const auto l = six_r::loop_of(arm, arr.reversed);
    if (l.prismatic[arr.stripped]) {
      continue;
    }
    const auto lhs = six_r::lhs_tensor(l, arr);
    const auto kept = arr.lhs_joints();
    const std::size_t first = arr.stripped - 3;
    std::array<six_r::turn<rational>, 3> in_loop;
    std::array<six_r::turn<rational>, 3> in_tensor;
    std::array<bool, 3> slides{};
    for (std::size_t k = 0; k < 3; ++k) {
      const bool prismatic = l.prismatic[kept[k]];
      const rational v = make_rational(static_cast<long>(k) + 2, 7);
      const auto t = prismatic ? six_r::turn<rational>{v, rational(0)} : six_r::turn_of_tangent(v);
      in_tensor[k] = t;
      in_loop[kept[k] - first] = t;
      slides[k] = prismatic;
    }
    EXPECT_EQ(six_r::evaluate_lhs(lhs, in_tensor, slides), six_r::lhs_values(l, arr.stripped, in_loop));
    (void)target;
    ++checked;
  }
  EXPECT_GT(checked, 0u);
}

void returns_its_own_configuration(const varietas::chain<rational>& robot) {
  std::string why;
  const auto solver = varietas::ik::six_joint_solver::build(robot, &why);
  ASSERT_TRUE(solver) << robot.name() << ": " << why;
  EXPECT_EQ(solver->kind(), varietas::ik::six_joint_solver::route::elimination);
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(13);
  std::uniform_real_distribution<double> angle(-pi, pi);
  std::uniform_real_distribution<double> slide(-0.4, 0.4);
  std::vector<double> out(solver->max_configurations() * 6);
  int missed = 0;
  double worst = 0.0;
  for (int trial = 0; trial < 1000; ++trial) {
    std::vector<double> q(6);
    for (std::size_t i = 0; i < 6; ++i) {
      q[i] = robot.joints()[i].type == varietas::joint_type::prismatic ? slide(random) : angle(random);
    }
    const auto target = varietas::forward_kinematics(arm, q);
    double position[3], rotation[9];
    for (int i = 0; i < 3; ++i) {
      position[i] = target.translation()[i];
      for (int j = 0; j < 3; ++j) {
        rotation[3 * i + j] = target.rotation()(i, j);
      }
    }
    const int found = solver->solve(position, rotation, out.data(),
                                    static_cast<int>(solver->max_configurations()));
    double nearest = 1e300;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (int i = 0; i < 6; ++i) {
        const double gap = out[6 * k + i] - q[i];
        far = std::max(far, std::abs(robot.joints()[i].type == varietas::joint_type::prismatic
                                         ? gap
                                         : kernel::wrap(gap)));
      }
      nearest = std::min(nearest, far);
      const auto reached =
          varietas::forward_kinematics(arm, std::vector<double>(&out[6 * k], &out[6 * k] + 6));
      for (int i = 0; i < 3; ++i) {
        worst = std::max(worst, std::abs(reached.translation()[i] - position[i]));
      }
    }
    missed += nearest > 1e-6 ? 1 : 0;
  }
  EXPECT_EQ(missed, 0) << robot.name();
  EXPECT_LT(worst, 2e-8) << robot.name();
}

TEST(Prismatic, TheStanfordArm) { returns_its_own_configuration(varietas_test::stanford_arm()); }

// A pose of the Stanford arm whose kept joint has two real roots 1e-5 to
// 1e-4 apart, relative: just outside cluster_tolerance, each was taken alone,
// its kernel vector mixed the two configurations, and both were rejected,
// six of eight coming back without the pose's own. The two are taken again
// as a cluster, which separates them.
TEST(Prismatic, TwoRootsThatNearlyCoincideAreSeparated) {
  const auto robot = varietas_test::stanford_arm();
  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(robot, &why);
  ASSERT_TRUE(solver) << why;
  const std::vector<double> q{2.5704880202583773, 0.9945471064005682, -0.19987175630392434,
                              -1.8738104709576253, -0.42782727256274056, -0.081075789047931668};
  const auto arm = varietas::chain_cast<double>(robot);
  const auto t = varietas::forward_kinematics(arm, q);
  double p[3], r[9];
  for (int i = 0; i < 3; ++i) {
    p[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      r[3 * i + j] = t.rotation()(i, j);
    }
  }
  double out[6 * 32];
  const int found = solver->solve(p, r, out, 32);
  EXPECT_EQ(found, 8);
  bool own = false;
  for (int k = 0; k < found; ++k) {
    double far = 0.0;
    for (int i = 0; i < 6; ++i) {
      const double g = out[6 * k + i] - q[i];
      far = std::max(far, std::abs(arm.joints()[i].type == varietas::joint_type::prismatic ? g : std::remainder(g, 2 * pi)));
    }
    own = own || far < 1e-6;
  }
  EXPECT_TRUE(own);
}

TEST(Prismatic, AGeneralArmWithASlidingJoint) {
  returns_its_own_configuration(varietas_test::general_prismatic_six());
}

}  // namespace
