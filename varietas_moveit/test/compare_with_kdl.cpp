// varietas beside MoveIt's default kinematics solver, on three arms: the
// industrial one, which varietas splits at its wrist centre, one of the
// Universal Robots shape, which it solves by elimination, and the KUKA iiwa,
// seven joints, solved with one held and swept.
//
// Both plugins are loaded by name and initialised for the same group, and
// asked for the same poses from the same seeds. A pose is made by sending a
// random configuration inside the joint ranges through the forward map, so
// every pose is reachable. Reported: how often each finds a configuration,
// what a call costs, and how far the answer lands from the pose.
//
//   ros2 run varietas_moveit compare_with_kdl     (built with the tests)
//   ros2 run varietas_moveit compare_with_kdl arm.urdf base_link tool
//
// With a URDF, its base and its tip, that arm alone: the arms of real robots
// OpenRAVE ships are written as URDFs by tools/vs_ikfast/arm_to_urdf.py.

#include <chrono>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include <moveit/kinematics_base/kinematics_base.h>
#include <moveit/robot_state/robot_state.h>
#include <pluginlib/class_loader.hpp>
#include <rclcpp/rclcpp.hpp>

#include "robot.hpp"

namespace {

struct tally {
  int solved = 0;
  std::vector<double> microseconds;
  double worst = 0.0;
};

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[v.size() / 2];
}

double percentile(std::vector<double> v, double p) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[static_cast<std::size_t>(p * (v.size() - 1))];
}

int compare(const std::string& name, const std::string& tip,
            const std::string& base = "base_link") {
  auto model = robot_model(name, tip, base);
  auto node = std::make_shared<rclcpp::Node>("compare_with_kdl");
  pluginlib::ClassLoader<kinematics::KinematicsBase> loader("moveit_core",
                                                           "kinematics::KinematicsBase");
  auto varietas = loader.createSharedInstance("varietas_moveit/VarietasKinematicsPlugin");
  // varietas, KDL, and TRAC-IK where pluginlib finds it: it is not released
  // for every distribution, and is built from source where it is not.
  std::vector<std::pair<std::string, kinematics::KinematicsBasePtr>> solvers = {
      {"varietas", varietas}, {"KDL", loader.createSharedInstance("kdl_kinematics_plugin/KDLKinematicsPlugin")}};
  try {
    solvers.emplace_back("TRAC-IK", loader.createSharedInstance("trac_ik_kinematics_plugin/TRAC_IKKinematicsPlugin"));
  } catch (const pluginlib::PluginlibException&) {
  }
  if (!model) {
    std::fprintf(stderr, "%s: no robot model\n", name.c_str());
    return 1;
  }
  for (const auto& [label, solver] : solvers) {
    if (!solver->initialize(node, *model, "manipulator", base, {tip}, 0.05)) {
      std::fprintf(stderr, "%s: %s did not initialise\n", name.c_str(), label.c_str());
      return 1;
    }
  }
  const auto* group = model->getJointModelGroup("manipulator");

  random_numbers::RandomNumberGenerator generator(1234u);
  moveit::core::RobotState state(model);
  const int trials = 2000;
  const double timeout = 0.05;
  std::vector<tally> tallies(solvers.size());
  for (int t = 0; t < trials; ++t) {
    state.setToRandomPositions(group, generator);
    std::vector<double> target_q;
    state.copyJointGroupPositions(group, target_q);
    std::vector<geometry_msgs::msg::Pose> poses;
    varietas->getPositionFK({tip}, target_q, poses);
    state.setToRandomPositions(group, generator);
    std::vector<double> seed;
    state.copyJointGroupPositions(group, seed);

    for (std::size_t which = 0; which < solvers.size(); ++which) {
      auto& solver = solvers[which].second;
      tally& out = tallies[which];
      std::vector<double> solution;
      moveit_msgs::msg::MoveItErrorCodes code;
      const auto start = std::chrono::steady_clock::now();
      const bool ok = solver->searchPositionIK(poses.front(), seed, timeout, solution, code);
      out.microseconds.push_back(
          std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count());
      if (!ok && which == 0 && std::getenv("VARIETAS_SHOW_MISSES")) {
        std::fprintf(stderr, "miss %d target", t);
        for (const double v : target_q) std::fprintf(stderr, " %.4f", v);
        std::fprintf(stderr, " seed");
        for (const double v : seed) std::fprintf(stderr, " %.4f", v);
        std::fprintf(stderr, "\n");
      }
      if (ok) {
        ++out.solved;
        std::vector<geometry_msgs::msg::Pose> reached;
        varietas->getPositionFK({tip}, solution, reached);
        const auto& a = reached.front().position;
        const auto& b = poses.front().position;
        out.worst = std::max(out.worst, std::sqrt(std::pow(a.x - b.x, 2) + std::pow(a.y - b.y, 2) +
                                                  std::pow(a.z - b.z, 2)));
      }
    }
  }
  std::printf("%s: %d reachable poses, random seeds, timeout %.0f ms for the numerical solvers\n\n", name.c_str(),
              trials, timeout * 1000.0);
  std::printf("%-10s %10s %14s %14s %16s\n", "", "solved", "median", "99th centile",
              "worst position");
  for (std::size_t which = 0; which < solvers.size(); ++which) {
    const tally& t = tallies[which];
    std::printf("%-10s %9.1f%% %11.1f us %11.1f us %14.1e m\n", solvers[which].first.c_str(),
                100.0 * t.solved / trials, median(t.microseconds), percentile(t.microseconds, 0.99),
                t.worst);
  }
  std::printf("\n");
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const auto args = rclcpp::init_and_remove_ros_arguments(argc, argv);
  const int failed = args.size() >= 4 ? compare(args[1], args[3], args[2])
                                      : compare("industrial_6r", "flange") + compare("ur_style_6r", "tool0") +
                                            compare("lbr_iiwa14", "lbr_iiwa_link_7", "lbr_iiwa_link_0");
  rclcpp::shutdown();
  return failed;
}
