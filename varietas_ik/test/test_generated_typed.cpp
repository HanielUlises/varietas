// Typed solvers whose closed forms are emitted in headers: Translation3D on
// three general joints, by Pieper's quartic with a virtual wrist, and a Norm4D
// kind on a SCARA, as a planar arm. Kept apart from test_generated_general_6r,
// whose headers already make it one of the heaviest units to compile.

#include "scara_4d_ik.hpp"
#include "translation_3d_ik.hpp"
#include "youbot_shape_5d_ik.hpp"

#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/ik_types.hpp"

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace {

constexpr double pi = 3.14159265358979323846;

// A kind of target whose solver takes a closed form, the header against
// ik_solver, answer for answer, at random configurations' targets.
template <class header>
void typed_header_is_the_solver(const varietas::chain<varietas::rational>& robot, varietas::ik::ik_type type,
                                const varietas::vector3<varietas::rational>& direction) {
  varietas::ik::ik_type_options o;
  o.direction = direction;
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(robot, type, &why, o);
  ASSERT_TRUE(solver.has_value()) << why;
  const auto arm = varietas::chain_cast<double>(robot.fold_fixed_joints());
  const std::size_t n = header::num_joints;
  ASSERT_EQ(n, arm.joints().size());
  const ik_type_targets::vec local{direction[0].get_d(), direction[1].get_d(), direction[2].get_d()};
  std::mt19937 random(47);
  std::uniform_real_distribution<double> angle(-pi, pi), slide(-0.3, 0.3);
  const int capacity = static_cast<int>(header::max_configurations);
  std::vector<double> a(capacity * n), b(capacity * n);
  for (int trial = 0; trial < 300; ++trial) {
    std::vector<double> q(n);
    for (std::size_t i = 0; i < n; ++i) {
      q[i] = arm.joints()[i].type == varietas::joint_type::prismatic ? slide(random) : angle(random);
    }
    const auto t = ik_type_targets::target_of(type, ik_type_targets::pose_of(arm, q.data()), local, random);
    const int from_header = header::solve(t, nullptr, a.data(), capacity);
    const int in_process = solver->solve(t, nullptr, b.data(), capacity);
    ASSERT_EQ(from_header, in_process);
    ASSERT_GT(from_header, 0);
    ASSERT_EQ(std::memcmp(a.data(), b.data(), sizeof(double) * n * from_header), 0);
  }
}

TEST(GeneratedTyped, IsTheSolverInProcessForAPositionByTheQuartic) {
  typed_header_is_the_solver<varietas_generated::translation_ik>(
      ik_type_targets::first(varietas_test::general_six(), 3), varietas::ik::ik_type::translation3d,
      varietas::vector3<varietas::rational>::unit(2));
}

TEST(GeneratedTyped, IsTheSolverInProcessForAScaraAsAPlanarArm) {
  typed_header_is_the_solver<varietas_generated::scara_ik>(
      ik_type_targets::scara({0, 1, 2}), varietas::ik::ik_type::translation_x_axis_angle_z_norm4d,
      varietas::vector3<varietas::rational>::unit(0));
}

TEST(GeneratedTyped, IsTheSolverInProcessForAYoubotShapeByTheParallelForm) {
  typed_header_is_the_solver<varietas_generated::youbot_shape_ik>(
      varietas_test::yaw_three_pitches_and_roll(), varietas::ik::ik_type::translation_direction5d,
      varietas::vector3<varietas::rational>::unit(2));
}

}  // namespace
