#ifndef VARIETAS_MOVEIT_VARIETAS_KINEMATICS_PLUGIN_HPP
#define VARIETAS_MOVEIT_VARIETAS_KINEMATICS_PLUGIN_HPP

#include <optional>
#include <string>
#include <vector>

#include <moveit/kinematics_base/kinematics_base.h>
#include <moveit/robot_model/joint_model_group.h>

#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"

namespace varietas_moveit {

// A MoveIt kinematics plugin for arms of six revolute joints or more.
//
// Everything expensive happens in initialize(), once, when MoveIt loads the
// plugin for a group: the group's chain is read from the URDF MoveIt already
// holds and recovered exactly, and solved by the best route it admits
// (varietas/ik/six_joint_solver.hpp). An arm whose last three axes meet is
// split at its wrist centre, and the arm that places the centre solved, by the
// decoupling in milliseconds or by reconstruction in seconds. Any other arm,
// an arm of the Universal Robots shape or one of no special shape, is solved
// by elimination, a second or two to judge the cuts of its loop. A query is
// then the solver evaluated at the pose: every configuration that reaches it,
// fitted by whole turns into the joint ranges MoveIt knows, which may come
// from joint_limits.yaml rather than the URDF, ordered by distance from the
// seed.
//
// So a query never searches and never depends on its seed for whether it
// succeeds, only for which answer comes first, with one exception: at the
// corner of the reachable poses where the elbow is straight and the wrist
// singular at once, where elimination finds nothing, Newton's steps from the
// seed are tried. A pose with no configuration inside the ranges is reported
// as having none, at once, rather than after a timeout.
//
// Other kinds of target than a full pose are IKFast's (varietas/ik/ik_types.hpp),
// named by the parameter ik_type with the tool's direction in direction, as
// "x,y,z" in its own frame: a group of five joints is solved for a position
// and the direction of its tool's z unless told otherwise. The target is read
// from the pose MoveIt gives.
//
// An arm of more than six joints is solved with the joints beyond six held,
// as IKFast's free joints are: named by the parameter free_joints, or else the
// first that works, the turn of the upper arm first on an arm of seven. They
// are MoveIt's redundant joints. getPositionIK holds them at the seed's
// values; searchPositionIK sweeps them outward from there, a discretisation
// step at a time, until a configuration passes or the timeout ends.
class VarietasKinematicsPlugin : public kinematics::KinematicsBase {
 public:
  bool initialize(const rclcpp::Node::SharedPtr& node, const moveit::core::RobotModel& robot_model,
                  const std::string& group_name, const std::string& base_frame,
                  const std::vector<std::string>& tip_frames, double search_discretization) override;

  bool getPositionIK(const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state,
                     std::vector<double>& solution, moveit_msgs::msg::MoveItErrorCodes& error_code,
                     const kinematics::KinematicsQueryOptions& options =
                         kinematics::KinematicsQueryOptions()) const override;

  // Every configuration, which is what this plugin is for.
  bool getPositionIK(const std::vector<geometry_msgs::msg::Pose>& ik_poses,
                     const std::vector<double>& ik_seed_state,
                     std::vector<std::vector<double>>& solutions,
                     kinematics::KinematicsResult& result,
                     const kinematics::KinematicsQueryOptions& options) const override;

  bool searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                        const std::vector<double>& ik_seed_state, double timeout,
                        std::vector<double>& solution, moveit_msgs::msg::MoveItErrorCodes& error_code,
                        const kinematics::KinematicsQueryOptions& options =
                            kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                        const std::vector<double>& ik_seed_state, double timeout,
                        const std::vector<double>& consistency_limits,
                        std::vector<double>& solution, moveit_msgs::msg::MoveItErrorCodes& error_code,
                        const kinematics::KinematicsQueryOptions& options =
                            kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                        const std::vector<double>& ik_seed_state, double timeout,
                        std::vector<double>& solution, const IKCallbackFn& solution_callback,
                        moveit_msgs::msg::MoveItErrorCodes& error_code,
                        const kinematics::KinematicsQueryOptions& options =
                            kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                        const std::vector<double>& ik_seed_state, double timeout,
                        const std::vector<double>& consistency_limits,
                        std::vector<double>& solution, const IKCallbackFn& solution_callback,
                        moveit_msgs::msg::MoveItErrorCodes& error_code,
                        const kinematics::KinematicsQueryOptions& options =
                            kinematics::KinematicsQueryOptions()) const override;

  bool getPositionFK(const std::vector<std::string>& link_names,
                     const std::vector<double>& joint_angles,
                     std::vector<geometry_msgs::msg::Pose>& poses) const override;

  const std::vector<std::string>& getJointNames() const override { return joint_names_; }
  const std::vector<std::string>& getLinkNames() const override { return link_names_; }

  // Every configuration that reaches `pose`, in the group's joint order,
  // fitted into the ranges and nearest `seed` first; for an arm of more than
  // six joints, with the held joints at the seed's values. Public so that it
  // can be called without the MoveIt plumbing around it.
  std::vector<std::vector<double>> solve_all(const geometry_msgs::msg::Pose& pose,
                                             const std::vector<double>& seed) const;

  // Whether the arm was split at its wrist and its positioning arm decoupled,
  // and which route it was solved by, for logs and tests.
  bool decoupled() const {
    return solver_ && solver_->wrist() && solver_->wrist()->arm().is_decoupled();
  }
  // Whether it was solved by a closed form with a spherical wrist in the kernel.
  bool wrist_in_closed_form() const {
    return solver_ && solver_->closed_form() != varietas::ik::six_r_kernel::closed_shape::none;
  }
  // The joints held on an arm of more than six, of the chain, and how many
  // configurations a pose can have.
  const std::vector<std::size_t>& held_joints() const { return free_; }

  // Whether the six joints that are not held are solved in closed form.
  bool held_in_closed_form() const { return redundant_ && redundant_->closed_form(); }
  std::size_t max_configurations() const;

  // The kind of target the group is solved for.
  varietas::ik::ik_type kind() const { return kind_; }

  bool eliminated() const {
    return solver_ && solver_->kind() == varietas::ik::six_joint_solver::route::elimination;
  }
  // Whether it was solved in closed form for three parallel axes.
  bool parallel() const {
    return solver_ && solver_->kind() == varietas::ik::six_joint_solver::route::parallel;
  }

 private:
  // With a timeout greater than zero, an arm with held joints is solved at
  // held values swept outward from the seed's until a configuration passes.
  bool search(const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state,
              const std::vector<double>* consistency_limits, std::vector<double>& solution,
              const IKCallbackFn* solution_callback,
              moveit_msgs::msg::MoveItErrorCodes& error_code, double timeout) const;

  // Every configuration with the held joints, if any, at `held`. Where the
  // exact solve finds none, damped steps from the seed follow when
  // `from_seed`, for the corner where the elbow is straight and the wrist
  // singular at once; the search over held values, at which the seed is near
  // nothing, passes false.
  std::vector<std::vector<double>> solve_all_held(const geometry_msgs::msg::Pose& pose,
                                                  const std::vector<double>& seed,
                                                  const std::vector<double>& held,
                                                  bool from_seed = true) const;

  const moveit::core::JointModelGroup* group_ = nullptr;
  std::optional<varietas::ik::six_joint_solver> solver_;
  // An arm of more than six joints, with the joints in free_, of the chain,
  // held; the search steps them by discretization_.
  std::optional<varietas::ik::redundant_solver> redundant_;
  // Another of IKFast's kinds of target than a full pose, by the parameter
  // ik_type, or for a group of five joints.
  std::optional<varietas::ik::ik_solver> typed_;
  varietas::ik::ik_type kind_ = varietas::ik::ik_type::transform6d;
  std::vector<std::size_t> free_;
  // The chain in doubles, folded, for the iteration that picks where held
  // joints are swept from.
  varietas::chain<double> chain_;
  double discretization_ = 0.1;
  varietas::ik::joint_limits limits_;  // in chain order
  // group_index_[k] is the position in the group's joint vector of the chain's
  // k-th joint.
  std::vector<std::size_t> group_index_;
  // Whether the chain's k-th joint slides, its value a displacement.
  std::vector<bool> prismatic_;
  std::vector<std::string> joint_names_;
  std::vector<std::string> link_names_;
};

}  // namespace varietas_moveit

#endif
