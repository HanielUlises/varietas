// IKFast's kinds of target, every one: for each, an arm of the joints the kind
// needs, a random configuration, the target that configuration strikes, and
// the claim that the configuration is among those returned and that every
// configuration returned strikes the same target, by the library's own
// forward kinematics.

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/ik_types.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace {

using namespace ik_type_targets;

void solves(ik_type type, const chain<rational>& robot, const varietas::vector3<rational>& direction,
            int trials = 300) {
  varietas::ik::ik_type_options options;
  options.direction = direction;
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(robot, type, &why, options);
  ASSERT_TRUE(solver) << varietas::ik::to_string(type) << ": " << why;
  const auto arm = varietas::chain_cast<double>(robot.fold_fixed_joints());
  const std::size_t n = solver->num_joints();
  const vec local{direction[0].get_d(), direction[1].get_d(), direction[2].get_d()};
  std::mt19937 random(3);
  std::uniform_real_distribution<double> angle(-pi, pi), slide(-0.3, 0.3);
  std::vector<double> out(solver->max_configurations() * n);
  int missed = 0;
  double worst = 0.0;
  for (int trial = 0; trial < trials; ++trial) {
    std::vector<double> q(n);
    for (std::size_t i = 0; i < n; ++i) {
      q[i] = arm.joints()[i].type == varietas::joint_type::prismatic ? slide(random) : angle(random);
    }
    const pose at = pose_of(arm, q.data());
    const ik_target t = target_of(type, at, local, random);
    const int found = solver->solve(t, nullptr, out.data(), static_cast<int>(solver->max_configurations()));
    double nearest = 1e300;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double g = out[k * n + i] - q[i];
        far = std::max(far, std::abs(arm.joints()[i].type == varietas::joint_type::prismatic ? g : std::remainder(g, 2 * pi)));
      }
      nearest = std::min(nearest, far);
      worst = std::max(worst, miss(type, pose_of(arm, &out[k * n]), local, t));
    }
    missed += nearest > 1e-6 ? 1 : 0;
  }
  EXPECT_EQ(missed, 0) << varietas::ik::to_string(type);
  EXPECT_LT(worst, 1e-7) << varietas::ik::to_string(type);
}

const varietas::vector3<rational> z_dir = varietas::vector3<rational>::unit(2);
const varietas::vector3<rational> x_dir = varietas::vector3<rational>::unit(0);

TEST(IkTypes, Transform6D) { solves(ik_type::transform6d, varietas_test::general_six(), z_dir); }
TEST(IkTypes, TranslationDirection5D) {
  solves(ik_type::translation_direction5d, first(varietas_test::general_six(), 5), z_dir);
}
TEST(IkTypes, Ray4D) { solves(ik_type::ray4d, first(varietas_test::general_six(), 4), z_dir); }
TEST(IkTypes, Translation3D) { solves(ik_type::translation3d, first(varietas_test::general_six(), 3), z_dir); }
TEST(IkTypes, TranslationLocalGlobal6D) {
  solves(ik_type::translation_local_global6d, first(varietas_test::general_six(), 3), z_dir, 100);
}
TEST(IkTypes, Rotation3D) { solves(ik_type::rotation3d, first(varietas_test::general_six(), 3), z_dir); }
TEST(IkTypes, Direction3D) { solves(ik_type::direction3d, first(varietas_test::general_six(), 2), z_dir); }
TEST(IkTypes, Lookat3D) { solves(ik_type::lookat3d, first(varietas_test::general_six(), 2), z_dir); }
TEST(IkTypes, TranslationXY2D) { solves(ik_type::translation_xy2d, varietas_test::planar_two_link(), z_dir); }
TEST(IkTypes, TranslationXYOrientation3D) {
  solves(ik_type::translation_xy_orientation3d, varietas_test::planar_three_link(), z_dir);
}
TEST(IkTypes, TranslationAxisAngle4D) {
  const auto arm = first(varietas_test::general_six(), 4);
  solves(ik_type::translation_x_axis_angle4d, arm, z_dir, 100);
  solves(ik_type::translation_y_axis_angle4d, arm, z_dir, 100);
  solves(ik_type::translation_z_axis_angle4d, arm, z_dir, 100);
}
TEST(IkTypes, TranslationAxisAngleNorm4DOnScaras) {
  solves(ik_type::translation_x_axis_angle_z_norm4d, scara({0, 1, 2}), x_dir);
  solves(ik_type::translation_y_axis_angle_x_norm4d, scara({1, 2, 0}), x_dir);
  solves(ik_type::translation_z_axis_angle_y_norm4d, scara({2, 0, 1}), x_dir);
}

// The closed forms each kind takes where the arm admits one: three turns and
// a virtual wrist by Pieper's quartic, for a position, and planar arms and
// SCARAs as planar arms; arms of no such shape are padded.
TEST(IkTypes, TakesTheClosedFormsTheArmAdmits) {
  const auto build = [](ik_type type, const chain<rational>& robot, const varietas::vector3<rational>& d) {
    varietas::ik::ik_type_options o;
    o.direction = d;
    std::string why;
    auto s = varietas::ik::ik_solver::build(robot, type, &why, o);
    EXPECT_TRUE(s) << why;
    return s;
  };
  const auto g = varietas_test::general_six();
  EXPECT_EQ(build(ik_type::translation3d, first(g, 3), z_dir)->kernel().closed,
            static_cast<int>(varietas::ik::six_r_kernel::closed_shape::general_arm));
  EXPECT_EQ(build(ik_type::translation_xy2d, varietas_test::planar_two_link(), z_dir)->kernel().flat.turns, 2);
  EXPECT_EQ(build(ik_type::translation_xy_orientation3d, varietas_test::planar_three_link(), z_dir)->kernel().flat.turns,
            3);
  EXPECT_EQ(build(ik_type::translation_x_axis_angle_z_norm4d, scara({0, 1, 2}), x_dir)->kernel().flat.turns, 3);
  EXPECT_EQ(build(ik_type::translation_y_axis_angle_x_norm4d, scara({1, 2, 0}), x_dir)->kernel().flat.turns, 3);
  EXPECT_EQ(build(ik_type::translation_z_axis_angle_y_norm4d, scara({2, 0, 1}), x_dir)->kernel().flat.turns, 3);
  EXPECT_EQ(build(ik_type::translation_direction5d, first(g, 5), z_dir)->kernel().closed, 0);
  EXPECT_EQ(build(ik_type::translation_x_axis_angle4d, first(g, 4), z_dir)->kernel().flat.turns, 0);
}

// A five-joint arm of the youBot's shape, its tool a millimetre off its roll,
// asked for a position and a direction: three parallel axes whose fifth and
// sixth do not meet, solved in closed form for the first and fifth joints
// together.
TEST(IkTypes, TranslationDirection5DOnAYoubotShapeByTheParallelForm) {
  varietas::ik::ik_type_options o;
  std::string why;
  const auto robot = varietas_test::yaw_three_pitches_and_roll();
  const auto s = varietas::ik::ik_solver::build(robot, ik_type::translation_direction5d, &why, o);
  ASSERT_TRUE(s) << why;
  EXPECT_TRUE(s->kernel().level);
  EXPECT_FALSE(s->kernel().parallel.meets);
  solves(ik_type::translation_direction5d, robot, z_dir);
}

TEST(IkTypes, RefusesAnArmWithTheWrongNumberOfJoints) {
  std::string why;
  EXPECT_FALSE(varietas::ik::ik_solver::build(varietas_test::general_six(), ik_type::translation_direction5d, &why));
  EXPECT_FALSE(varietas::ik::ik_solver::build(varietas_test::planar_two_link(), ik_type::translation3d, &why));
}

}  // namespace
