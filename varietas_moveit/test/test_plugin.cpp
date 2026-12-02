// The plugin as MoveIt uses it: loaded by name, initialised for a group, and
// asked for poses that the arm's own forward kinematics produced. Every test
// runs on two arms: the industrial one, which the plugin splits at its wrist
// centre, and one of the Universal Robots shape, which has no wrist centre and
// is solved by elimination.

#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Geometry>
#include <gtest/gtest.h>
#include <moveit/kinematics_base/kinematics_base.h>
#include <moveit/robot_state/robot_state.h>
#include <pluginlib/class_loader.hpp>
#include <rclcpp/rclcpp.hpp>

#include "robot.hpp"
#include "varietas_moveit/varietas_kinematics_plugin.hpp"

namespace {

struct arm {
  std::string name;
  std::string tip;
  // What a returned configuration is allowed to miss its pose by. The wrist
  // route is closed form after the arm; elimination stops Newton's steps
  // within 1e-8 of the arm's reach, which near a singular configuration it
  // can take all of.
  double tolerance;
};

class Plugin : public ::testing::TestWithParam<arm> {
 protected:
  void SetUp() override {
    tip_ = GetParam().tip;
    tolerance_ = GetParam().tolerance;
    model_ = robot_model(GetParam().name, tip_);
    ASSERT_TRUE(model_) << GetParam().name << ": the URDF or SRDF did not load";
    node_ = std::make_shared<rclcpp::Node>("test_varietas_plugin");
    loader_ = std::make_unique<pluginlib::ClassLoader<kinematics::KinematicsBase>>(
        "moveit_core", "kinematics::KinematicsBase");
    solver_ = loader_->createSharedInstance("varietas_moveit/VarietasKinematicsPlugin");
    ASSERT_TRUE(solver_->initialize(node_, *model_, "manipulator", "base_link", {tip_}, 0.1));
    group_ = model_->getJointModelGroup("manipulator");
  }

  // A configuration inside the joint ranges, and the pose it puts the flange at.
  std::vector<double> random_configuration(std::mt19937& rng) const {
    moveit::core::RobotState state(model_);
    random_numbers::RandomNumberGenerator generator(rng());
    state.setToRandomPositions(group_, generator);
    std::vector<double> q;
    state.copyJointGroupPositions(group_, q);
    return q;
  }

  geometry_msgs::msg::Pose pose_of(const std::vector<double>& q) const {
    std::vector<geometry_msgs::msg::Pose> poses;
    EXPECT_TRUE(solver_->getPositionFK({tip_}, q, poses));
    return poses.front();
  }

  static double pose_error(const geometry_msgs::msg::Pose& a, const geometry_msgs::msg::Pose& b) {
    const double dp = std::sqrt(std::pow(a.position.x - b.position.x, 2) +
                                std::pow(a.position.y - b.position.y, 2) +
                                std::pow(a.position.z - b.position.z, 2));
    const double dot = std::abs(a.orientation.w * b.orientation.w + a.orientation.x * b.orientation.x +
                                a.orientation.y * b.orientation.y + a.orientation.z * b.orientation.z);
    return std::max(dp, 1.0 - std::min(1.0, dot));
  }

  bool within_limits(const std::vector<double>& q) const {
    const auto bounds = group_->getActiveJointModelsBounds();
    for (std::size_t i = 0; i < q.size(); ++i) {
      const auto& b = bounds[i]->front();
      if (b.position_bounded_ && (q[i] < b.min_position_ - 1e-9 || q[i] > b.max_position_ + 1e-9)) {
        return false;
      }
    }
    return true;
  }

  std::string tip_;
  double tolerance_ = 1e-9;
  moveit::core::RobotModelPtr model_;
  rclcpp::Node::SharedPtr node_;
  std::unique_ptr<pluginlib::ClassLoader<kinematics::KinematicsBase>> loader_;
  kinematics::KinematicsBasePtr solver_;
  const moveit::core::JointModelGroup* group_ = nullptr;
};

TEST_P(Plugin, EveryReachablePoseIsSolvedFromAnySeed) {
  std::mt19937 rng(42u);
  int solved = 0;
  double worst = 0.0;
  const int trials = 2000;
  for (int trial = 0; trial < trials; ++trial) {
    const auto pose = pose_of(random_configuration(rng));
    const auto seed = random_configuration(rng);
    std::vector<double> solution;
    moveit_msgs::msg::MoveItErrorCodes code;
    if (solver_->getPositionIK(pose, seed, solution, code)) {
      ++solved;
      EXPECT_TRUE(within_limits(solution));
      worst = std::max(worst, pose_error(pose_of(solution), pose));
    }
  }
  EXPECT_EQ(solved, trials) << "a pose struck by a configuration inside the ranges went unsolved";
  EXPECT_LT(worst, tolerance_);
}

TEST_P(Plugin, AllConfigurationsAreReturnedAndTheOriginalIsAmongThem) {
  std::mt19937 rng(7u);
  for (int trial = 0; trial < 500; ++trial) {
    const auto original = random_configuration(rng);
    const auto pose = pose_of(original);
    std::vector<std::vector<double>> solutions;
    kinematics::KinematicsResult result;
    ASSERT_TRUE(solver_->getPositionIK({pose}, original, solutions, result,
                                       kinematics::KinematicsQueryOptions()));
    EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::OK);
    ASSERT_LE(solutions.size(), 8u);
    bool found = false;
    for (const auto& s : solutions) {
      EXPECT_LT(pose_error(pose_of(s), pose), tolerance_);
      EXPECT_TRUE(within_limits(s));
      double d = 0.0;
      for (std::size_t i = 0; i < s.size(); ++i) {
        d = std::max(d, std::abs(s[i] - original[i]));
      }
      found = found || d < 1e-6;
    }
    EXPECT_TRUE(found) << "trial " << trial;
  }
}

// The seed decides which configuration comes first, not whether one is found:
// seeded at the configuration a pose came from, that configuration is returned.
TEST_P(Plugin, TheConfigurationNearestTheSeedComesFirst) {
  std::mt19937 rng(3u);
  for (int trial = 0; trial < 500; ++trial) {
    const auto original = random_configuration(rng);
    std::vector<double> solution;
    moveit_msgs::msg::MoveItErrorCodes code;
    ASSERT_TRUE(solver_->getPositionIK(pose_of(original), original, solution, code));
    for (std::size_t i = 0; i < original.size(); ++i) {
      EXPECT_NEAR(solution[i], original[i], 1e-6) << "trial " << trial << " joint " << i;
    }
  }
}

// A callback that rejects a configuration, as a collision check does, sends
// the search on to the next one rather than ending it.
TEST_P(Plugin, ARejectedConfigurationGivesWayToTheNext) {
  std::mt19937 rng(9u);
  const auto original = random_configuration(rng);
  const auto pose = pose_of(original);
  int calls = 0;
  const kinematics::KinematicsBase::IKCallbackFn reject_first =
      [&calls](const geometry_msgs::msg::Pose&, const std::vector<double>&,
               moveit_msgs::msg::MoveItErrorCodes& verdict) {
        verdict.val = calls++ == 0 ? moveit_msgs::msg::MoveItErrorCodes::GOAL_IN_COLLISION
                                   : moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
      };
  std::vector<double> solution;
  moveit_msgs::msg::MoveItErrorCodes code;
  ASSERT_TRUE(solver_->searchPositionIK(pose, original, 0.1, solution, reject_first, code));
  EXPECT_EQ(calls, 2);
  double d = 0.0;
  for (std::size_t i = 0; i < solution.size(); ++i) {
    d = std::max(d, std::abs(solution[i] - original[i]));
  }
  EXPECT_GT(d, 1e-6) << "the rejected configuration was returned";
}

TEST_P(Plugin, AnUnreachablePoseIsReportedAtOnce) {
  geometry_msgs::msg::Pose far;
  far.position.x = 5.0;
  far.orientation.w = 1.0;
  std::vector<double> solution;
  moveit_msgs::msg::MoveItErrorCodes code;
  EXPECT_FALSE(solver_->getPositionIK(far, std::vector<double>(6, 0.0), solution, code));
  EXPECT_EQ(code.val, moveit_msgs::msg::MoveItErrorCodes::NO_IK_SOLUTION);
}

INSTANTIATE_TEST_SUITE_P(Arms, Plugin,
                         ::testing::Values(arm{"industrial_6r", "flange", 1e-9},
                                           arm{"ur_style_6r", "tool0", 2e-8}),
                         [](const ::testing::TestParamInfo<arm>& info) {
                           return info.param.name;
                         });

// The route each arm takes.
TEST(PluginRoutes, AnArmWithAWristCentreIsSplitAndOneWithParallelAxesIsInClosedForm) {
  auto node = std::make_shared<rclcpp::Node>("test_varietas_routes");
  for (const bool ur : {false, true}) {
    const auto model = ur ? ur_style_robot_model() : industrial_robot_model();
    ASSERT_TRUE(model);
    varietas_moveit::VarietasKinematicsPlugin plugin;
    ASSERT_TRUE(plugin.initialize(node, *model, "manipulator", "base_link",
                                  {ur ? "tool0" : "flange"}, 0.1));
    // An arm of the Universal Robots shape has three parallel axes and its
    // last two meeting, and the industrial arm two parallel axes and a
    // spherical wrist: each is solved in closed form.
    EXPECT_EQ(plugin.parallel(), ur);
    EXPECT_EQ(plugin.wrist_in_closed_form(), !ur);
  }
}

// The corner of the reachable poses where an arm of the Universal Robots
// shape has its elbow straight and its wrist singular at once, which
// elimination does not reach: seeded at the configuration, it is returned.
TEST(PluginRoutes, TheElbowStraightAndTheWristSingularAreReachedFromANearSeed) {
  auto node = std::make_shared<rclcpp::Node>("test_varietas_corner");
  const auto model = ur_style_robot_model();
  ASSERT_TRUE(model);
  varietas_moveit::VarietasKinematicsPlugin plugin;
  ASSERT_TRUE(plugin.initialize(node, *model, "manipulator", "base_link", {"tool0"}, 0.1));
  const double h = 1.5707963267948966;
  const std::vector<std::vector<double>> corners = {
      {-h, h, 0.0, 0.0, 0.0, 2 * h}, {-h, -h, 0.0, 0.0, 2 * h, 0.0}, {0.0, -h, 0.0, 0.0, 0.0, h}};
  for (const auto& q : corners) {
    std::vector<geometry_msgs::msg::Pose> poses;
    ASSERT_TRUE(plugin.getPositionFK({"tool0"}, q, poses));
    std::vector<double> seed = q;
    for (double& v : seed) {
      v += 0.01;
    }
    const auto solutions = plugin.solve_all(poses.front(), seed);
    ASSERT_FALSE(solutions.empty());
    std::vector<geometry_msgs::msg::Pose> reached;
    ASSERT_TRUE(plugin.getPositionFK({"tool0"}, solutions.front(), reached));
    EXPECT_NEAR(reached.front().position.x, poses.front().position.x, 2e-8);
    EXPECT_NEAR(reached.front().position.y, poses.front().position.y, 2e-8);
    EXPECT_NEAR(reached.front().position.z, poses.front().position.z, 2e-8);
  }
}

// The KUKA iiwa: seven joints, one held. Seeded at the configuration a pose
// came from, that configuration comes back, with its held joint where the
// seed had it. From a random seed, searchPositionIK sweeps the held joint
// outward until it finds a configuration inside the ranges.
class Redundant : public ::testing::Test {
 protected:
  void SetUp() override {
    model_ = iiwa_robot_model();
    ASSERT_TRUE(model_) << "the iiwa's URDF or SRDF did not load";
    node_ = std::make_shared<rclcpp::Node>("test_varietas_redundant");
    ASSERT_TRUE(plugin_.initialize(node_, *model_, "manipulator", "lbr_iiwa_link_0",
                                   {"lbr_iiwa_link_7"}, 0.05));
    group_ = model_->getJointModelGroup("manipulator");
  }

  std::vector<double> random_configuration(random_numbers::RandomNumberGenerator& generator) const {
    moveit::core::RobotState state(model_);
    state.setToRandomPositions(group_, generator);
    std::vector<double> q;
    state.copyJointGroupPositions(group_, q);
    return q;
  }

  geometry_msgs::msg::Pose pose_of(const std::vector<double>& q) {
    std::vector<geometry_msgs::msg::Pose> poses;
    EXPECT_TRUE(plugin_.getPositionFK({"lbr_iiwa_link_7"}, q, poses));
    return poses.front();
  }

  moveit::core::RobotModelPtr model_;
  rclcpp::Node::SharedPtr node_;
  varietas_moveit::VarietasKinematicsPlugin plugin_;
  const moveit::core::JointModelGroup* group_ = nullptr;
};

TEST_F(Redundant, OneJointIsHeldAndItIsAMoveItRedundantJoint) {
  EXPECT_EQ(plugin_.held_joints().size(), 1u);
  // Its upper arm, which the elbow's circle turns through, rather than an end,
  // whose sweep can step over a narrow band of held values inside the ranges.
  // Its first two axes and its last three still meet, a closed form.
  EXPECT_EQ(plugin_.held_joints().front(), 2u);
  EXPECT_TRUE(plugin_.held_in_closed_form());
  std::vector<unsigned int> redundant;
  plugin_.getRedundantJoints(redundant);
  EXPECT_EQ(redundant.size(), 1u);
}

TEST_F(Redundant, SeededAtTheConfigurationItIsReturned) {
  random_numbers::RandomNumberGenerator generator(17u);
  for (int trial = 0; trial < 500; ++trial) {
    const auto original = random_configuration(generator);
    std::vector<double> solution;
    moveit_msgs::msg::MoveItErrorCodes code;
    ASSERT_TRUE(plugin_.getPositionIK(pose_of(original), original, solution, code))
        << "trial " << trial;
    for (std::size_t i = 0; i < original.size(); ++i) {
      EXPECT_NEAR(solution[i], original[i], 1e-6) << "trial " << trial << " joint " << i;
    }
  }
}

TEST_F(Redundant, FromAnySeedTheSearchFindsAConfiguration) {
  random_numbers::RandomNumberGenerator generator(23u);
  int solved = 0;
  const int trials = 300;
  for (int trial = 0; trial < trials; ++trial) {
    const auto pose = pose_of(random_configuration(generator));
    const auto seed = random_configuration(generator);
    std::vector<double> solution;
    moveit_msgs::msg::MoveItErrorCodes code;
    if (plugin_.searchPositionIK(pose, seed, 1.0, solution, code)) {
      ++solved;
      const auto reached = pose_of(solution);
      EXPECT_NEAR(reached.position.x, pose.position.x, 2e-8);
      EXPECT_NEAR(reached.position.y, pose.position.y, 2e-8);
      EXPECT_NEAR(reached.position.z, pose.position.z, 2e-8);
    }
  }
  EXPECT_EQ(solved, trials);
}

// A group of five joints, the industrial arm to its fifth link, is solved for
// a position and the direction of the tool's z, IKFast's
// TranslationDirection5D, by default.
TEST(PluginRoutes, AGroupOfFiveJointsIsSolvedForAPositionAndADirection) {
  auto node = std::make_shared<rclcpp::Node>("test_varietas_five");
  const auto model = robot_model("industrial_6r", "link_5");
  ASSERT_TRUE(model);
  varietas_moveit::VarietasKinematicsPlugin plugin;
  ASSERT_TRUE(plugin.initialize(node, *model, "manipulator", "base_link", {"link_5"}, 0.1));
  EXPECT_EQ(plugin.kind(), varietas::ik::ik_type::translation_direction5d);
  const auto* group = model->getJointModelGroup("manipulator");
  random_numbers::RandomNumberGenerator generator(29u);
  for (int trial = 0; trial < 300; ++trial) {
    moveit::core::RobotState state(model);
    state.setToRandomPositions(group, generator);
    std::vector<double> original;
    state.copyJointGroupPositions(group, original);
    std::vector<geometry_msgs::msg::Pose> poses;
    ASSERT_TRUE(plugin.getPositionFK({"link_5"}, original, poses));
    const auto solutions = plugin.solve_all(poses.front(), original);
    ASSERT_FALSE(solutions.empty()) << "trial " << trial;
    for (std::size_t i = 0; i < original.size(); ++i) {
      EXPECT_NEAR(solutions.front()[i], original[i], 1e-6) << "trial " << trial;
    }
    const auto direction = [](const geometry_msgs::msg::Pose& p) {
      const Eigen::Quaterniond q(p.orientation.w, p.orientation.x, p.orientation.y, p.orientation.z);
      return Eigen::Vector3d(q.normalized().toRotationMatrix().col(2));
    };
    for (const auto& s : solutions) {
      std::vector<geometry_msgs::msg::Pose> reached;
      ASSERT_TRUE(plugin.getPositionFK({"link_5"}, s, reached));
      EXPECT_NEAR(reached.front().position.x, poses.front().position.x, 2e-8);
      EXPECT_NEAR(reached.front().position.y, poses.front().position.y, 2e-8);
      EXPECT_NEAR(reached.front().position.z, poses.front().position.z, 2e-8);
      EXPECT_LT((direction(reached.front()) - direction(poses.front())).norm(), 1e-7);
    }
  }
}

}  // namespace

int main(int argc, char** argv) {
  rclcpp::init(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  const int result = RUN_ALL_TESTS();
  rclcpp::shutdown();
  return result;
}
