// Six-joint headers written at build time, compiled as ordinary source.
//
// The generated headers are included before anything else, so that one which
// needed more than Eigen and the standard library would not compile; and two
// are included together, so that one which carried its own copy of the kernel
// rather than sharing one would not either. Then the claim is that a header
// is the solver in process: at every pose the same configurations, to the
// last bit, since it holds the same doubles and does the same arithmetic. And
// a header's joint ranges are kept: what solve_within_limits returns is inside
// them and reaches the pose, and a configuration inside them is returned.

#include "five_5d_ik.hpp"
#include "general_6r_ik.hpp"
#include "iiwa_7r_ik.hpp"
#include "panda_7r_ik.hpp"
#include "scara_4d_ik.hpp"
#include "translation_3d_ik.hpp"
#include "ur_6r_ik.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace {

constexpr double pi = 3.14159265358979323846;

struct pose {
  double position[3];
  double rotation[9];
};

pose pose_of(const varietas::chain<double>& arm, const std::vector<double>& q) {
  const auto t = varietas::forward_kinematics(arm, q);
  pose p{};
  for (int i = 0; i < 3; ++i) {
    p.position[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      p.rotation[3 * i + j] = t.rotation()(i, j);
    }
  }
  return p;
}

template <class Header>
void is_the_solver_in_process(const varietas::chain<varietas::rational>& robot) {
  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(robot, &why);
  ASSERT_TRUE(solver.has_value()) << why;
  ASSERT_EQ(Header::max_configurations, solver->max_configurations());
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(31);
  std::uniform_real_distribution<double> angle(-pi, pi);
  const int capacity = static_cast<int>(Header::max_configurations);
  std::vector<double> a(capacity * 6), b(capacity * 6);
  for (int trial = 0; trial < 1000; ++trial) {
    std::vector<double> q(6);
    for (double& v : q) {
      v = angle(random);
    }
    const pose target = pose_of(arm, q);
    const int from_header = Header::solve(target.position, target.rotation, a.data(), capacity);
    const int in_process = solver->solve(target.position, target.rotation, b.data(), capacity);
    ASSERT_EQ(from_header, in_process);
    ASSERT_EQ(std::memcmp(a.data(), b.data(), sizeof(double) * 6 * from_header), 0);
  }
}

TEST(GeneratedGeneralSixR, IsTheSolverInProcessOnAGeneralArm) {
  is_the_solver_in_process<varietas_generated::general_ik>(varietas_test::general_six());
}

TEST(GeneratedGeneralSixR, IsTheSolverInProcessOnAnArmOfUniversalRobotsShape) {
  is_the_solver_in_process<varietas_generated::ur_ik>(varietas_test::ur_style_six_limited());
}

TEST(GeneratedGeneralSixR, KeepsTheJointRanges) {
  using ur = varietas_generated::ur_ik;
  const auto arm = varietas::chain_cast<double>(varietas_test::ur_style_six_limited());
  std::mt19937 random(37);
  int inside = 0;
  for (int trial = 0; trial < 1000; ++trial) {
    // Configurations inside the ranges, so the one that made the pose must
    // come back, fitted by whole turns.
    std::vector<double> q(6);
    for (std::size_t i = 0; i < 6; ++i) {
      std::uniform_real_distribution<double> within(ur::lower[i], ur::upper[i]);
      q[i] = within(random);
    }
    const pose target = pose_of(arm, q);
    double out[ur::max_configurations * 6];
    const int found = ur::solve_within_limits(target.position, target.rotation, out,
                                              static_cast<int>(ur::max_configurations));
    bool own = false;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (std::size_t i = 0; i < 6; ++i) {
        const double v = out[6 * k + i];
        EXPECT_GE(v, ur::lower[i] - 1e-9);
        EXPECT_LE(v, ur::upper[i] + 1e-9);
        far = std::max(far, std::abs(std::remainder(v - q[i], 2.0 * pi)));
      }
      own = own || far < 1e-6;
      const pose reached = pose_of(arm, std::vector<double>(out + 6 * k, out + 6 * k + 6));
      for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(reached.position[i], target.position[i], 2e-8);
      }
    }
    EXPECT_TRUE(own) << "trial " << trial;
    inside += found;
  }
  EXPECT_GT(inside, 1000);
}

// Seven joints with one held, as IKFast's free joint: the header against the
// solver in process, at the held value of each configuration.
template <class Header>
void held_header_is_the_solver(const varietas::chain<varietas::rational>& robot, int free) {
  std::string why;
  const auto solver =
      varietas::ik::redundant_solver::build(robot, {static_cast<std::size_t>(free)}, &why);
  ASSERT_TRUE(solver.has_value()) << why;
  ASSERT_EQ(Header::num_joints, 7u);
  ASSERT_EQ(Header::free_joints[0], free);
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(41);
  std::uniform_real_distribution<double> angle(-pi, pi);
  const int capacity = static_cast<int>(Header::max_configurations);
  std::vector<double> a(capacity * 7), b(capacity * 7);
  for (int trial = 0; trial < 500; ++trial) {
    std::vector<double> q(7);
    for (double& v : q) {
      v = angle(random);
    }
    const pose target = pose_of(arm, q);
    const int from_header =
        Header::solve(&q[free], target.position, target.rotation, a.data(), capacity);
    const int in_process =
        solver->solve(&q[free], target.position, target.rotation, b.data(), capacity);
    ASSERT_EQ(from_header, in_process);
    ASSERT_EQ(std::memcmp(a.data(), b.data(), sizeof(double) * 7 * from_header), 0);
  }
}

// The iiwa's shape with its upper arm held: a shoulder pair and a wrist.
TEST(GeneratedGeneralSixR, IsTheSolverInProcessWithAJointHeld) {
  held_header_is_the_solver<varietas_generated::iiwa_ik>(varietas_test::iiwa_shaped_seven(), 2);
}

// The Panda with its last joint held: the same closed form, taken from the
// tool.
TEST(GeneratedGeneralSixR, IsTheSolverInProcessOnThePandaWithItsLastJointHeld) {
  held_header_is_the_solver<varietas_generated::panda_ik>(varietas_test::panda(), 6);
}

// TranslationDirection5D on five joints: the header against ik_solver, at
// the position and tool direction of each configuration.
TEST(GeneratedGeneralSixR, IsTheSolverInProcessForAPositionAndADirection) {
  using header = varietas_generated::five_ik;
  const auto six = varietas_test::general_six();
  varietas::chain<varietas::rational> robot("general_5r");
  for (std::size_t i = 0; i < 5; ++i) {
    robot.add_joint(six.joints()[i]);
  }
  robot.set_tool(six.tool());
  std::string why;
  const auto solver =
      varietas::ik::ik_solver::build(robot, varietas::ik::ik_type::translation_direction5d, &why);
  ASSERT_TRUE(solver.has_value()) << why;
  ASSERT_EQ(header::num_joints, 5u);
  const auto arm = varietas::chain_cast<double>(robot);
  std::mt19937 random(43);
  std::uniform_real_distribution<double> angle(-pi, pi);
  const int capacity = static_cast<int>(header::max_configurations);
  std::vector<double> a(capacity * 5), b(capacity * 5);
  for (int trial = 0; trial < 300; ++trial) {
    std::vector<double> q(5);
    for (double& v : q) {
      v = angle(random);
    }
    const pose at = pose_of(arm, q);
    header::target t;
    for (int i = 0; i < 3; ++i) {
      t.position[i] = at.position[i];
      t.direction[i] = at.rotation[3 * i + 2];  // the tool's z
    }
    const int from_header = header::solve(t, nullptr, a.data(), capacity);
    const int in_process = solver->solve(t, nullptr, b.data(), capacity);
    ASSERT_EQ(from_header, in_process);
    ASSERT_GT(from_header, 0);
    ASSERT_EQ(std::memcmp(a.data(), b.data(), sizeof(double) * 5 * from_header), 0);
  }
}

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

TEST(GeneratedGeneralSixR, IsTheSolverInProcessForAPositionByTheQuartic) {
  typed_header_is_the_solver<varietas_generated::translation_ik>(
      ik_type_targets::first(varietas_test::general_six(), 3), varietas::ik::ik_type::translation3d,
      varietas::vector3<varietas::rational>::unit(2));
}

TEST(GeneratedGeneralSixR, IsTheSolverInProcessForAScaraAsAPlanarArm) {
  typed_header_is_the_solver<varietas_generated::scara_ik>(
      ik_type_targets::scara({0, 1, 2}), varietas::ik::ik_type::translation_x_axis_angle_z_norm4d,
      varietas::vector3<varietas::rational>::unit(0));
}

}  // namespace
