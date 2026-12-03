// Families of configurations at a singular pose: the pairs of joints whose
// axes lie on one line, and that moving along the family leaves the pose
// where it was.

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/families.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

constexpr double pi = 3.14159265358979323846;

double pose_gap(const varietas::chain<double>& arm, const std::vector<double>& a, const std::vector<double>& b) {
  const auto x = varietas::forward_kinematics(arm, a), y = varietas::forward_kinematics(arm, b);
  double gap = 0.0;
  for (int i = 0; i < 3; ++i) {
    gap = std::max(gap, std::abs(x.translation()[i] - y.translation()[i]));
    for (int j = 0; j < 3; ++j) {
      gap = std::max(gap, std::abs(x.rotation()(i, j) - y.rotation()(i, j)));
    }
  }
  return gap;
}

// The industrial arm with its wrist's middle joint at zero: the fourth and
// sixth axes on one line. Of the configurations reaching that pose, those on
// the pose's own arm branch have the wrist singular, and the two flips of the
// wrist there have merged into the family; the other branches reach the wrist
// centre otherwise, and their wrists are not singular.
TEST(Families, AWristAtItsSingularityIsAFamilyOfOneParameter) {
  const auto robot = varietas_test::industrial_six();
  const auto arm = varietas::chain_cast<double>(robot);
  std::string why;
  const auto solver = varietas::ik::six_joint_solver::build(robot, &why);
  ASSERT_TRUE(solver) << why;
  std::mt19937 random(5);
  std::uniform_real_distribution<double> angle(-pi, pi);
  for (int trial = 0; trial < 50; ++trial) {
    std::vector<double> q(6);
    for (double& v : q) {
      v = angle(random);
    }
    q[4] = 0.0;  // the wrist singular
    const auto t = varietas::forward_kinematics(arm, q);
    double p[3], r[9];
    for (int i = 0; i < 3; ++i) {
      p[i] = t.translation()[i];
      for (int j = 0; j < 3; ++j) {
        r[3 * i + j] = t.rotation()(i, j);
      }
    }
    double out[6 * 16];
    const int found = solver->solve(p, r, out, 16);
    ASSERT_GT(found, 0);
    int on_family = 0;
    for (int k = 0; k < found; ++k) {
      const std::vector<double> c(out + 6 * k, out + 6 * k + 6);
      const auto families = varietas::ik::coincident_axes(arm, c, 1e-7);
      if (families.empty()) {
        continue;
      }
      ++on_family;
      ASSERT_EQ(families.size(), 1u);
      EXPECT_EQ(families[0].first, 3u);
      EXPECT_EQ(families[0].second, 5u);
      // Along the family, the pose stays.
      for (const double step : {0.3, -1.1, 2.5}) {
        std::vector<double> moved = c;
        moved[3] += step;
        moved[5] -= families[0].sign * step;
        EXPECT_LT(pose_gap(arm, c, moved), 1e-9);
      }
    }
    EXPECT_GE(on_family, 1);  // the pose's own branch
  }
}

// A configuration of no special kind has no family, and the general arm,
// whose axes never meet, none at any configuration tried.
TEST(Families, AGeneralConfigurationHasNone) {
  const auto industrial = varietas::chain_cast<double>(varietas_test::industrial_six());
  const auto general = varietas::chain_cast<double>(varietas_test::general_six());
  std::mt19937 random(7);
  std::uniform_real_distribution<double> angle(-pi, pi);
  for (int trial = 0; trial < 200; ++trial) {
    std::vector<double> q(6);
    for (double& v : q) {
      v = angle(random);
    }
    EXPECT_TRUE(varietas::ik::coincident_axes(industrial, q).empty());
    EXPECT_TRUE(varietas::ik::coincident_axes(general, q).empty());
  }
}

}  // namespace
