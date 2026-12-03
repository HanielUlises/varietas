#include "varietas_moveit/varietas_kinematics_plugin.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <random>

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <moveit/robot_model/robot_model.h>
#include <moveit/robot_state/robot_state.h>
#include <pluginlib/class_list_macros.hpp>

#include "varietas/kinematics/evaluate.hpp"
#include "varietas/urdf/urdf_chain.hpp"

namespace varietas_moveit {

namespace {

// Not LOGGER: KinematicsBase has a static member of that name, which would
// shadow this one inside the member functions.
const rclcpp::Logger kLogger = rclcpp::get_logger("varietas_moveit");

constexpr double kTurn = 6.28318530717958647692;

std::string without_leading_slash(const std::string& frame) {
  return !frame.empty() && frame.front() == '/' ? frame.substr(1) : frame;
}

}  // namespace

bool VarietasKinematicsPlugin::initialize(const rclcpp::Node::SharedPtr& node,
                                          const moveit::core::RobotModel& robot_model,
                                          const std::string& group_name,
                                          const std::string& base_frame,
                                          const std::vector<std::string>& tip_frames,
                                          double search_discretization) {
  node_ = node;
  storeValues(robot_model, group_name, base_frame, tip_frames, search_discretization);

  group_ = robot_model.getJointModelGroup(group_name);
  if (group_ == nullptr) {
    RCLCPP_ERROR(kLogger, "group '%s' does not exist", group_name.c_str());
    return false;
  }
  if (tip_frames.size() != 1) {
    RCLCPP_ERROR(kLogger, "group '%s': one tip frame is supported, %zu were given",
                 group_name.c_str(), tip_frames.size());
    return false;
  }
  // The kind of target, as IKFast names it: a full pose unless the parameter
  // ik_type says otherwise, or the group has five joints, for which a
  // position and the direction of the tool's z is the usual target. Read from
  // the node directly, in the places MoveIt's own lookup looked.
  const auto parameter = [&](const std::string& key, std::string& value) {
    for (const std::string& name : {group_name + "." + key, key,
                                    "robot_description_kinematics." + group_name + "." + key}) {
      if (node->has_parameter(name)) {
        node->get_parameter(name, value);
        return true;
      }
    }
    return false;
  };
  const auto& active = group_->getActiveJointModels();
  std::string kind_name;
  if (!parameter("ik_type", kind_name)) {
    kind_name = active.size() == 5 ? "TranslationDirection5D" : "Transform6D";
  }
  std::string direction_text = "0,0,1";
  parameter("direction", direction_text);
  std::optional<varietas::ik::ik_type> kind;
  for (int k = 0; k <= static_cast<int>(varietas::ik::ik_type::translation_z_axis_angle_y_norm4d); ++k) {
    if (kind_name == varietas::ik::to_string(static_cast<varietas::ik::ik_type>(k))) {
      kind = static_cast<varietas::ik::ik_type>(k);
    }
  }
  if (!kind) {
    RCLCPP_ERROR(kLogger, "group '%s': ik_type %s is not one of IKFast's kinds of target",
                 group_name.c_str(), kind_name.c_str());
    return false;
  }
  kind_ = *kind;
  if (active.size() < varietas::ik::joints_for(kind_)) {
    RCLCPP_ERROR(kLogger, "group '%s' has %zu active joints; %s needs %zu", group_name.c_str(),
                 active.size(), kind_name.c_str(), varietas::ik::joints_for(kind_));
    return false;
  }

  // The chain between the group's base and tip, from the URDF MoveIt holds,
  // recovered exactly.
  const auto urdf = robot_model.getURDF();
  if (!urdf) {
    RCLCPP_ERROR(kLogger, "the robot model carries no URDF");
    return false;
  }
  const std::string base = without_leading_slash(base_frame);
  const std::string tip = without_leading_slash(tip_frames.front());
  varietas::chain<varietas::rational> exact;
  const auto imported = varietas::urdf_import::chain_from_model(*urdf, base, tip, exact);
  if (!imported.ok()) {
    RCLCPP_ERROR(kLogger, "the chain from '%s' to '%s' could not be recovered exactly: %s (%s)",
                 base.c_str(), tip.c_str(), varietas::urdf_import::to_string(imported.status),
                 imported.detail.c_str());
    return false;
  }

  // Held in a variable: iterating fold_fixed_joints().joints() directly would
  // walk the joints of a temporary chain destroyed before the loop begins.
  const varietas::chain<varietas::rational> folded = exact.fold_fixed_joints();
  const std::size_t joints = folded.joints().size();
  const auto start = std::chrono::steady_clock::now();
  std::string why;
  std::string route;
  solver_.reset();
  redundant_.reset();
  typed_.reset();
  free_.clear();
  if (kind_ != varietas::ik::ik_type::transform6d) {
    // Another kind of target: the arm padded with virtual joints, and any
    // joints beyond the kind's held, the first that work unless named.
    std::vector<std::string> named;
    for (const std::string& name :
         {group_name + ".free_joints", std::string("free_joints"),
          "robot_description_kinematics." + group_name + ".free_joints"}) {
      if (node->has_parameter(name)) {
        node->get_parameter(name, named);
        break;
      }
    }
    varietas::ik::ik_type_options settings;
    std::vector<varietas::rational> entries;
    std::string rest = direction_text;
    while (!rest.empty()) {
      const std::size_t comma = rest.find(',');
      entries.push_back(varietas::rational_from_string(rest.substr(0, comma)));
      rest = comma == std::string::npos ? "" : rest.substr(comma + 1);
    }
    if (entries.size() == 3) {
      settings.direction = varietas::vector3<varietas::rational>(entries[0], entries[1], entries[2]);
    }
    const std::size_t held = joints - varietas::ik::joints_for(kind_);
    for (const auto& name : named) {
      for (std::size_t i = 0; i < joints; ++i) {
        if (folded.joints()[i].name == name) {
          settings.free_joints.push_back(i);
        }
      }
    }
    if (settings.free_joints.empty() && held > 0) {
      for (std::size_t i = 0; settings.free_joints.size() < held && i < joints; ++i) {
        settings.free_joints.push_back(joints - 1 - i);
      }
    }
    typed_ = varietas::ik::ik_solver::build(exact, kind_, &why, settings);
    if (typed_) {
      free_ = typed_->free_joints();
      route = std::string("padded for ") + kind_name + ", solved by elimination";
    }
  } else if (joints == 6) {
    solver_ = varietas::ik::six_joint_solver::build(exact, &why);
    if (solver_) {
      route = solver_->description();
    }
  } else {
    // The joints held, as IKFast's free joints: named by the parameter
    // free_joints, or else the first that works, trying the joints of an arm
    // of seven in the order the turn of the upper arm comes first.
    // Read from the node directly: MoveIt's lookupParam is on Humble's
    // KinematicsBase and not on Jazzy's. The same places it looked, in order.
    std::vector<std::string> named;
    for (const std::string& name :
         {group_name + ".free_joints", std::string("free_joints"),
          "robot_description_kinematics." + group_name + ".free_joints"}) {
      if (node->has_parameter(name)) {
        node->get_parameter(name, named);
        break;
      }
    }
    std::vector<std::vector<std::size_t>> tries;
    if (!named.empty()) {
      std::vector<std::size_t> chosen;
      for (const auto& name : named) {
        for (std::size_t i = 0; i < joints; ++i) {
          if (folded.joints()[i].name == name) {
            chosen.push_back(i);
          }
        }
      }
      tries.push_back(chosen);
    } else {
      // Every choice of joints to hold, those with sliding joints first, whose
      // short travel is swept in a few steps, then in the order the turn of
      // the upper arm comes first; of those that build, the first whose six
      // take a closed form, else the first.
      std::vector<std::size_t> order;
      for (const std::size_t i : {2u, 3u, 1u, 4u, 5u, 0u, 6u}) {
        if (i < joints) {
          order.push_back(i);
        }
      }
      for (std::size_t i = 7; i < joints; ++i) {
        order.push_back(i);
      }
      std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return folded.joints()[a].type == varietas::joint_type::prismatic &&
               folded.joints()[b].type != varietas::joint_type::prismatic;
      });
      // The first choice whose six take a closed form, decided from the
      // geometry without building, goes first; then the windows of the order,
      // as before, the first of which that builds is taken.
      std::vector<std::vector<std::size_t>> closed;
      for (const auto& t : varietas::ik::redundant_detail::choices(order, joints - 6)) {
        if (varietas::ik::redundant_detail::closed_when_held(folded, t)) {
          closed.push_back(t);
          break;
        }
      }
      const std::size_t held = joints - 6;
      tries = closed;
      for (std::size_t s = 0; s + held <= order.size(); ++s) {
        tries.emplace_back(order.begin() + static_cast<std::ptrdiff_t>(s),
                           order.begin() + static_cast<std::ptrdiff_t>(s + held));
      }
    }
    for (const auto& t : tries) {
      redundant_ = varietas::ik::redundant_solver::build(exact, t, &why);
      if (redundant_) {
        free_ = redundant_->free_joints();
        break;
      }
    }
    if (redundant_) {
      route = std::string(redundant_->closed_form() ? "solved in closed form" : "solved by elimination") +
              " with " + std::to_string(free_.size()) + " joint" + (free_.size() == 1 ? "" : "s") +
              " held:";
      for (const std::size_t f : free_) {
        route += " " + folded.joints()[f].name;
      }
    }
  }
  if (!solver_ && !redundant_ && !typed_) {
    RCLCPP_ERROR(kLogger, "group '%s' was refused: %s", group_name.c_str(), why.c_str());
    return false;
  }
  chain_ = varietas::chain_cast<double>(folded);
  discretization_ = search_discretization > 0.0 ? search_discretization : 0.1;
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

  // The chain's joints, in its order, matched to the group's by name, with the
  // ranges MoveIt knows, which may override the URDF's.
  const auto& group_names = group_->getActiveJointModelNames();
  const auto bounds = group_->getActiveJointModelsBounds();
  limits_ = varietas::ik::joint_limits{};
  group_index_.clear();
  prismatic_.clear();
  for (const auto& j : folded.joints()) {
    if (!j.is_actuated()) {
      continue;
    }
    const auto it = std::find(group_names.begin(), group_names.end(), j.name);
    if (it == group_names.end()) {
      RCLCPP_ERROR(kLogger, "joint '%s' of the chain is not an active joint of group '%s'",
                   j.name.c_str(), group_name.c_str());
      solver_.reset();
      redundant_.reset();
      typed_.reset();
      return false;
    }
    const auto index = static_cast<std::size_t>(it - group_names.begin());
    group_index_.push_back(index);
    prismatic_.push_back(j.type == varietas::joint_type::prismatic);
    const auto& variable = bounds[index]->front();
    limits_.limited.push_back(variable.position_bounded_);
    limits_.lower.push_back(variable.min_position_);
    limits_.upper.push_back(variable.max_position_);
  }

  joint_names_ = group_names;
  link_names_ = {tip};
  if (redundant_ || (typed_ && !free_.empty())) {
    std::vector<unsigned int> held;
    for (const std::size_t f : free_) {
      held.push_back(static_cast<unsigned int>(group_index_[f]));
    }
    setRedundantJoints(held);
  }
  RCLCPP_INFO(kLogger, "group '%s': %s, in %.3f s; up to %zu configurations a pose",
              group_name.c_str(), route.c_str(), seconds, max_configurations());
  return true;
}

std::size_t VarietasKinematicsPlugin::max_configurations() const {
  return solver_      ? solver_->max_configurations()
         : redundant_ ? redundant_->max_configurations()
         : typed_     ? typed_->max_configurations()
                      : 0;
}

std::vector<std::vector<double>> VarietasKinematicsPlugin::solve_all(
    const geometry_msgs::msg::Pose& pose, const std::vector<double>& seed) const {
  std::vector<double> held;
  for (const std::size_t f : free_) {
    const std::size_t g = group_index_[f];
    held.push_back(g < seed.size() ? seed[g] : 0.0);
  }
  return solve_all_held(pose, seed, held);
}

std::vector<std::vector<double>> VarietasKinematicsPlugin::solve_all_held(
    const geometry_msgs::msg::Pose& pose, const std::vector<double>& seed,
    const std::vector<double>& held, bool from_seed) const {
  std::vector<std::vector<double>> out;
  if (!solver_ && !redundant_ && !typed_) {
    return out;
  }
  const Eigen::Quaterniond q(pose.orientation.w, pose.orientation.x, pose.orientation.y,
                             pose.orientation.z);
  const Eigen::Matrix3d r = q.normalized().toRotationMatrix();
  const double position[3] = {pose.position.x, pose.position.y, pose.position.z};
  double rotation[9];
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      rotation[3 * i + j] = r(i, j);
    }
  }

  const std::size_t n = group_index_.size();
  const std::size_t capacity = max_configurations();
  std::vector<double> raw(capacity * n);
  int found = 0;
  if (typed_) {
    // The target of the kind, read from the pose MoveIt gives.
    varietas::ik::ik_target t;
    for (int i = 0; i < 3; ++i) {
      t.position[i] = position[i];
    }
    for (int i = 0; i < 9; ++i) {
      t.rotation[i] = rotation[i];
    }
    const auto& d = typed_->kernel().direction;
    for (int i = 0; i < 3; ++i) {
      t.direction[i] = rotation[3 * i] * d[0] + rotation[3 * i + 1] * d[1] + rotation[3 * i + 2] * d[2];
    }
    using varietas::ik::ik_type;
    switch (kind_) {
      case ik_type::translation_xy_orientation3d: t.angle = std::atan2(rotation[3], rotation[0]); break;
      case ik_type::translation_x_axis_angle4d: t.angle = std::acos(std::clamp(t.direction[0], -1.0, 1.0)); break;
      case ik_type::translation_y_axis_angle4d: t.angle = std::acos(std::clamp(t.direction[1], -1.0, 1.0)); break;
      case ik_type::translation_z_axis_angle4d: t.angle = std::acos(std::clamp(t.direction[2], -1.0, 1.0)); break;
      case ik_type::translation_x_axis_angle_z_norm4d: t.angle = std::atan2(t.direction[1], t.direction[0]); break;
      case ik_type::translation_y_axis_angle_x_norm4d: t.angle = std::atan2(t.direction[2], t.direction[1]); break;
      case ik_type::translation_z_axis_angle_y_norm4d: t.angle = std::atan2(t.direction[0], t.direction[2]); break;
      default: break;
    }
    found = typed_->solve(t, held.data(), raw.data(), static_cast<int>(capacity));
  } else {
    found = solver_ ? solver_->solve(position, rotation, raw.data(), static_cast<int>(capacity))
                    : redundant_->solve(held.data(), position, rotation, raw.data(),
                                        static_cast<int>(capacity));
  }
  if (found <= 0 && from_seed && !typed_ && seed.size() == joint_names_.size()) {
    // Nothing at a pose that may yet be reachable: the corner where the elbow
    // is straight and the wrist singular at once. Damped steps from the seed,
    // which find a configuration when the seed is near one.
    std::vector<double> from(n);
    for (std::size_t c = 0; c < n; ++c) {
      from[c] = seed[group_index_[c]];
    }
    if (solver_) {
      found = solver_->refine_from(from.data(), position, rotation, raw.data()) ? 1 : 0;
    } else {
      std::vector<double> six;
      for (std::size_t c = 0; c < n; ++c) {
        if (std::find(free_.begin(), free_.end(), c) == free_.end()) {
          six.push_back(from[c]);
        }
      }
      double reached[6];
      found = varietas::ik::six_r_kernel::refine_from(redundant_->held(held.data()), position,
                                                      rotation, six.data(), reached)
                  ? 1
                  : 0;
      if (found == 1) {
        std::size_t next = 0;
        std::size_t h = 0;
        for (std::size_t c = 0; c < n; ++c) {
          const bool is_free = std::find(free_.begin(), free_.end(), c) != free_.end();
          raw[c] = is_free ? held[h++] : reached[next++];
        }
      }
    }
  }
  for (int k = 0; k < found; ++k) {
    std::vector<double> configuration(n, 0.0);
    bool reachable = true;
    for (std::size_t c = 0; c < n && reachable; ++c) {
      const std::size_t g = group_index_[c];
      const double angle = raw[static_cast<std::size_t>(k) * n + c];
      const double near = g < seed.size() ? seed[g] : 0.0;
      if (prismatic_[c]) {
        // A displacement: inside its range or not, with no turns to add.
        if (limits_.limited[c] && (angle < limits_.lower[c] - 1e-9 || angle > limits_.upper[c] + 1e-9)) {
          reachable = false;
          break;
        }
        configuration[g] = angle;
        continue;
      }
      // Of the angle's representatives a whole turn apart, the one inside the
      // range nearest the seed, so that a joint that can reach an angle two
      // ways is not sent round a full turn to get there.
      double best = std::numeric_limits<double>::quiet_NaN();
      double best_distance = std::numeric_limits<double>::infinity();
      const double centre = angle + kTurn * std::round((near - angle) / kTurn);
      for (int turns = -2; turns <= 2; ++turns) {
        const double v = centre + kTurn * turns;
        if (limits_.limited[c] && (v < limits_.lower[c] - 1e-9 || v > limits_.upper[c] + 1e-9)) {
          continue;
        }
        if (std::abs(v - near) < best_distance) {
          best_distance = std::abs(v - near);
          best = v;
        }
      }
      if (std::isnan(best)) {
        reachable = false;
        break;
      }
      configuration[g] = best;
    }
    if (reachable) {
      out.push_back(std::move(configuration));
    }
  }

  const auto distance = [&](const std::vector<double>& a) {
    double d = 0.0;
    for (std::size_t i = 0; i < a.size() && i < seed.size(); ++i) {
      d += (a[i] - seed[i]) * (a[i] - seed[i]);
    }
    return d;
  };
  std::stable_sort(out.begin(), out.end(), [&](const std::vector<double>& a,
                                               const std::vector<double>& b) {
    return distance(a) < distance(b);
  });
  return out;
}

bool VarietasKinematicsPlugin::search(const geometry_msgs::msg::Pose& ik_pose,
                                      const std::vector<double>& ik_seed_state,
                                      const std::vector<double>* consistency_limits,
                                      std::vector<double>& solution,
                                      const IKCallbackFn* solution_callback,
                                      moveit_msgs::msg::MoveItErrorCodes& error_code,
                                      double timeout) const {
  if (!solver_ && !redundant_ && !typed_) {
    error_code.val = moveit_msgs::msg::MoveItErrorCodes::FAILURE;
    return false;
  }
  const auto accept = [&](const std::vector<double>& candidate) {
    if (consistency_limits != nullptr && !consistency_limits->empty()) {
      for (std::size_t i = 0; i < candidate.size() && i < consistency_limits->size(); ++i) {
        if (std::abs(candidate[i] - ik_seed_state[i]) > (*consistency_limits)[i]) {
          return false;
        }
      }
    }
    if (solution_callback != nullptr && *solution_callback) {
      moveit_msgs::msg::MoveItErrorCodes verdict;
      (*solution_callback)(ik_pose, candidate, verdict);
      if (verdict.val != moveit_msgs::msg::MoveItErrorCodes::SUCCESS) {
        return false;  // rejected, say for a collision; the next configuration may do
      }
    }
    return true;
  };

  // The held values to try: the seed's, and with a timeout, those around it,
  // a discretisation step at a time outward, in rings, within the held
  // joints' ranges, as MoveIt sweeps a redundant joint.
  std::vector<double> centre;
  for (const std::size_t f : free_) {
    const std::size_t g = group_index_[f];
    centre.push_back(g < ik_seed_state.size() ? ik_seed_state[g] : 0.0);
  }
  // Where to sweep from. The seed's held values are unrelated to the pose's,
  // and with two held joints or more the sweep may go far before it finds
  // values the pose is reachable at. So a damped least-squares iteration on
  // the whole arm, as a numerical solver would run, goes first, from the
  // seed; where it converges, its held values are ones the pose is reachable
  // at, and the exact solve there returns every configuration, its own among
  // them. Where it does not, the sweep starts from the seed as before.
  if (redundant_ && timeout > 0.0) {
    // The seed's own held values first, which is all most queries need.
    for (const auto& candidate : solve_all_held(ik_pose, ik_seed_state, centre)) {
      if (accept(candidate)) {
        solution = candidate;
        error_code.val = moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
        return true;
      }
    }
    const std::size_t n = chain_.joints().size();
    std::vector<double> q(n);
    for (std::size_t c = 0; c < n; ++c) {
      q[c] = group_index_[c] < ik_seed_state.size() ? ik_seed_state[group_index_[c]] : 0.0;
    }
    const Eigen::Vector3d want_t(ik_pose.position.x, ik_pose.position.y, ik_pose.position.z);
    const Eigen::Matrix3d want_r =
        Eigen::Quaterniond(ik_pose.orientation.w, ik_pose.orientation.x, ik_pose.orientation.y,
                           ik_pose.orientation.z)
            .normalized()
            .toRotationMatrix();
    const auto error = [&](const std::vector<double>& x) {
      const auto t = varietas::forward_kinematics(chain_, x);
      Eigen::Matrix3d r;
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          r(i, j) = t.rotation()(i, j);
        }
      }
      const Eigen::Matrix3d d = want_r * r.transpose();
      Eigen::Matrix<double, 6, 1> e;
      e << want_t.x() - t.translation()[0], want_t.y() - t.translation()[1], want_t.z() - t.translation()[2],
          0.5 * (d(2, 1) - d(1, 2)), 0.5 * (d(0, 2) - d(2, 0)), 0.5 * (d(1, 0) - d(0, 1));
      return e;
    };
    // The geometric Jacobian, from one pass over the frames: a turning
    // joint's column is its axis crossed with the lever to the tool, and its
    // axis; a sliding joint's, its axis, and nothing. Near convergence it is
    // the derivative of the pose the error measures, which is all the
    // iteration needs.
    const auto jacobian = [&](const std::vector<double>& x) {
      const auto frames = varietas::link_frames(chain_, x);
      const auto& tool = frames.back().translation();
      Eigen::MatrixXd jac(6, static_cast<Eigen::Index>(n));
      for (std::size_t c = 0; c < n; ++c) {
        const auto& f = frames[c + 1];
        const auto w = f.rotation() * chain_.joints()[c].axis;
        const Eigen::Vector3d axis(w[0], w[1], w[2]);
        const Eigen::Vector3d lever(tool[0] - f.translation()[0], tool[1] - f.translation()[1],
                                    tool[2] - f.translation()[2]);
        if (prismatic_[c]) {
          jac.col(static_cast<Eigen::Index>(c)) << axis, Eigen::Vector3d::Zero();
        } else {
          jac.col(static_cast<Eigen::Index>(c)) << axis.cross(lever), axis;
        }
      }
      return jac;
    };
    // The exact solve needs only held values at which the pose is reachable,
    // which an iteration on its way may have long before it converges, and at
    // held values where the pose is not reachable it returns nothing in about
    // a microsecond: so it is tried every ten steps, and once the error is
    // below a millimetre, and the iteration goes on only where that finds
    // nothing.
    bool tried_near = false;
    const auto try_near = [&](const std::vector<double>& x) {
      tried_near = true;
      std::vector<double> at(free_.size());
      for (std::size_t k = 0; k < free_.size(); ++k) {
        at[k] = x[free_[k]];
      }
      for (const auto& candidate : solve_all_held(ik_pose, ik_seed_state, at, false)) {
        if (accept(candidate)) {
          solution = candidate;
          return true;
        }
      }
      return false;
    };
    // From the seed first, then, as KDL does, from random configurations
    // inside the ranges, until one converges or a quarter of the timeout is
    // spent; the rest is left for the sweep.
    const auto iteration_deadline =
        std::chrono::steady_clock::now() +
        std::chrono::duration_cast<std::chrono::steady_clock::duration>(std::chrono::duration<double>(0.75 * timeout));
    std::mt19937 restarts(12345u);
    bool converged = false;
    for (int attempt = 0; !converged && std::chrono::steady_clock::now() < iteration_deadline; ++attempt) {
      if (attempt > 0) {
        tried_near = false;
        for (std::size_t c = 0; c < n; ++c) {
          const double lo = limits_.limited[c] ? limits_.lower[c] : -M_PI;
          const double hi = limits_.limited[c] ? limits_.upper[c] : M_PI;
          q[c] = std::uniform_real_distribution<double>(lo, hi)(restarts);
        }
      }
    for (int step = 0; step < 40 && !converged; ++step) {
      const Eigen::Matrix<double, 6, 1> e = error(q);
      if (e.norm() < 1e-7) {
        converged = true;
        break;
      }
      if ((e.norm() < 1e-3 && !tried_near) || step % 10 == 9) {
        if (try_near(q)) {
          error_code.val = moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
          return true;
        }
      }
      const Eigen::MatrixXd jac = jacobian(q);
      const Eigen::Matrix<double, 6, 6> jjt =
          jac * jac.transpose() + 1e-4 * Eigen::Matrix<double, 6, 6>::Identity();
      const Eigen::VectorXd dq = jac.transpose() * jjt.ldlt().solve(e);
      for (std::size_t c = 0; c < n; ++c) {
        q[c] += dq[static_cast<Eigen::Index>(c)];
        if (limits_.limited[c]) {
          q[c] = std::clamp(q[c], limits_.lower[c], limits_.upper[c]);
        }
      }
    }
    }
    if (converged) {
      for (std::size_t k = 0; k < free_.size(); ++k) {
        centre[k] = q[free_[k]];
      }
      for (const auto& candidate : solve_all_held(ik_pose, ik_seed_state, centre, false)) {
        if (accept(candidate)) {
          solution = candidate;
          error_code.val = moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
          return true;
        }
      }
      // The exact solve at these held values found nothing the caller takes,
      // as where the six left are nearly singular there; the iteration's own
      // configuration reaches the pose, so it is refined by Newton steps to
      // within 1e-12 and returned if the caller takes it.
      for (int step = 0; step < 10; ++step) {
        const Eigen::Matrix<double, 6, 1> e = error(q);
        if (e.norm() < 1e-12) {
          break;
        }
        const Eigen::VectorXd dq = jacobian(q).completeOrthogonalDecomposition().solve(e);
        for (std::size_t c = 0; c < n; ++c) {
          q[c] += dq[static_cast<Eigen::Index>(c)];
        }
      }
      bool inside = error(q).norm() < 1e-9;
      for (std::size_t c = 0; c < n && inside; ++c) {
        inside = !limits_.limited[c] || (q[c] >= limits_.lower[c] - 1e-9 && q[c] <= limits_.upper[c] + 1e-9);
      }
      if (inside) {
        std::vector<double> candidate = ik_seed_state;
        for (std::size_t c = 0; c < n; ++c) {
          candidate[group_index_[c]] = q[c];
        }
        if (accept(candidate)) {
          solution = candidate;
          error_code.val = moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
          return true;
        }
      }
    }
  }
  const auto deadline = std::chrono::steady_clock::now() +
                        std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                            std::chrono::duration<double>(timeout > 0.0 ? timeout : 0.0));
  const auto in_range = [&](std::size_t k, double v) {
    const std::size_t c = free_[k];
    return limits_.limited[c] ? v >= limits_.lower[c] - 1e-9 && v <= limits_.upper[c] + 1e-9
                              : std::abs(v - centre[k]) <= kTurn / 2.0;
  };
  const int reach = free_.empty() || timeout <= 0.0
                        ? 0
                        : static_cast<int>(std::ceil(kTurn / discretization_));
  std::vector<double> held(free_.size());
  for (int ring = 0; ring <= reach; ++ring) {
    bool any = false;
    // Every offset vector whose largest entry in size is `ring`.
    std::vector<int> offset(free_.size(), -ring);
    while (true) {
      int largest = 0;
      for (const int o : offset) {
        largest = std::max(largest, std::abs(o));
      }
      bool inside = largest == ring;
      for (std::size_t k = 0; k < free_.size() && inside; ++k) {
        held[k] = centre[k] + offset[k] * discretization_;
        inside = in_range(k, held[k]);
        // The step that first passes a limit stops at the limit, so the ends
        // of a held joint's range are tried too: a pose at the edge of what
        // the arm reaches is reached only near them.
        const std::size_t c = free_[k];
        if (!inside && limits_.limited[c]) {
          const double edge = offset[k] < 0 ? limits_.lower[c] : limits_.upper[c];
          const double before = centre[k] + (offset[k] - (offset[k] < 0 ? -1 : 1)) * discretization_;
          if (in_range(k, before) && std::abs(before - edge) > 1e-9) {
            held[k] = edge;
            inside = true;
          }
        }
      }
      if (inside) {
        any = true;
        for (const auto& candidate : solve_all_held(ik_pose, ik_seed_state, held, ring == 0)) {
          if (accept(candidate)) {
            solution = candidate;
            error_code.val = moveit_msgs::msg::MoveItErrorCodes::SUCCESS;
            return true;
          }
        }
      }
      std::size_t k = 0;
      while (k < offset.size() && ++offset[k] > ring) {
        offset[k] = -ring;
        ++k;
      }
      if (k == offset.size()) {
        break;
      }
    }
    if (free_.empty() || (!any && ring > 0) || std::chrono::steady_clock::now() > deadline) {
      break;
    }
  }
  error_code.val = moveit_msgs::msg::MoveItErrorCodes::NO_IK_SOLUTION;
  return false;
}

bool VarietasKinematicsPlugin::getPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                                             const std::vector<double>& ik_seed_state,
                                             std::vector<double>& solution,
                                             moveit_msgs::msg::MoveItErrorCodes& error_code,
                                             const kinematics::KinematicsQueryOptions&) const {
  return search(ik_pose, ik_seed_state, nullptr, solution, nullptr, error_code, 0.0);
}

bool VarietasKinematicsPlugin::getPositionIK(const std::vector<geometry_msgs::msg::Pose>& ik_poses,
                                             const std::vector<double>& ik_seed_state,
                                             std::vector<std::vector<double>>& solutions,
                                             kinematics::KinematicsResult& result,
                                             const kinematics::KinematicsQueryOptions&) const {
  solutions.clear();
  if (ik_poses.empty()) {
    result.kinematic_error = kinematics::KinematicErrors::EMPTY_TIP_POSES;
    return false;
  }
  if (ik_poses.size() != 1) {
    result.kinematic_error = kinematics::KinematicErrors::MULTIPLE_TIPS_NOT_SUPPORTED;
    return false;
  }
  solutions = solve_all(ik_poses.front(), ik_seed_state);  // at the seed's held values
  result.kinematic_error = solutions.empty() ? kinematics::KinematicErrors::NO_SOLUTION
                                             : kinematics::KinematicErrors::OK;
  // Every configuration there is was examined, so the search was complete.
  result.solution_percentage = 1.0;
  return !solutions.empty();
}

bool VarietasKinematicsPlugin::searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                                                const std::vector<double>& ik_seed_state,
                                                double timeout, std::vector<double>& solution,
                                                moveit_msgs::msg::MoveItErrorCodes& error_code,
                                                const kinematics::KinematicsQueryOptions&) const {
  return search(ik_pose, ik_seed_state, nullptr, solution, nullptr, error_code, timeout);
}

bool VarietasKinematicsPlugin::searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                                                const std::vector<double>& ik_seed_state,
                                                double timeout,
                                                const std::vector<double>& consistency_limits,
                                                std::vector<double>& solution,
                                                moveit_msgs::msg::MoveItErrorCodes& error_code,
                                                const kinematics::KinematicsQueryOptions&) const {
  return search(ik_pose, ik_seed_state, &consistency_limits, solution, nullptr, error_code, timeout);
}

bool VarietasKinematicsPlugin::searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                                                const std::vector<double>& ik_seed_state,
                                                double timeout, std::vector<double>& solution,
                                                const IKCallbackFn& solution_callback,
                                                moveit_msgs::msg::MoveItErrorCodes& error_code,
                                                const kinematics::KinematicsQueryOptions&) const {
  return search(ik_pose, ik_seed_state, nullptr, solution, &solution_callback, error_code, timeout);
}

bool VarietasKinematicsPlugin::searchPositionIK(const geometry_msgs::msg::Pose& ik_pose,
                                                const std::vector<double>& ik_seed_state,
                                                double timeout,
                                                const std::vector<double>& consistency_limits,
                                                std::vector<double>& solution,
                                                const IKCallbackFn& solution_callback,
                                                moveit_msgs::msg::MoveItErrorCodes& error_code,
                                                const kinematics::KinematicsQueryOptions&) const {
  return search(ik_pose, ik_seed_state, &consistency_limits, solution, &solution_callback,
                error_code, timeout);
}

bool VarietasKinematicsPlugin::getPositionFK(const std::vector<std::string>& link_names,
                                             const std::vector<double>& joint_angles,
                                             std::vector<geometry_msgs::msg::Pose>& poses) const {
  if (!group_ || joint_angles.size() != joint_names_.size()) {
    return false;
  }
  moveit::core::RobotState state(robot_model_);
  state.setToDefaultValues();
  state.setJointGroupPositions(group_, joint_angles);
  state.update();
  const Eigen::Isometry3d base_inverse = state.getGlobalLinkTransform(base_frame_).inverse();
  poses.clear();
  for (const auto& name : link_names) {
    const Eigen::Isometry3d t = base_inverse * state.getGlobalLinkTransform(name);
    const Eigen::Quaterniond q(t.rotation());
    geometry_msgs::msg::Pose pose;
    pose.position.x = t.translation().x();
    pose.position.y = t.translation().y();
    pose.position.z = t.translation().z();
    pose.orientation.w = q.w();
    pose.orientation.x = q.x();
    pose.orientation.y = q.y();
    pose.orientation.z = q.z();
    poses.push_back(pose);
  }
  return true;
}

}  // namespace varietas_moveit

PLUGINLIB_EXPORT_CLASS(varietas_moveit::VarietasKinematicsPlugin, kinematics::KinematicsBase)
