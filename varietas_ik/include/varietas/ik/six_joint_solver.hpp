#ifndef VARIETAS_IK_SIX_JOINT_SOLVER_HPP
#define VARIETAS_IK_SIX_JOINT_SOLVER_HPP

#include <cstddef>
#include <optional>
#include <string>
#include <utility>

#include "varietas/codegen/rational.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/parallel_6r.hpp"
#include "varietas/ik/runtime.hpp"
#include "varietas/kinematics/chain.hpp"

// Any arm of six revolute joints at a full pose, by the best route it admits.
//
// An arm whose last three axes meet is split at its wrist centre (Pieper's
// decomposition, varietas/ik/spherical_wrist.hpp): the arm that places the
// centre is solved by the decoupling in milliseconds or by reconstruction in
// seconds, and a query is that solver and a closed form for the wrist, tens
// of microseconds. Any other arm, an arm of the Universal Robots shape or one
// of no special shape at all, is solved by elimination
// (varietas/ik/general_6r_solver.hpp): a second or two to judge the cuts of
// its loop, and a tenth of a millisecond a query. An arm with a wrist centre
// whose positioning arm resists the split goes to elimination too.
//
// Both routes return every configuration at a pose. Where they return none at
// a pose that is reachable, the corner of the reachable poses where the elbow
// is straight and the wrist singular at once, refine_from offers Newton's
// steps from a configuration the caller supplies.
namespace varietas {
namespace ik {

class six_joint_solver {
 public:
  enum class route { wrist, parallel, elimination };

  // The solver for the arm, or nothing, with `why` saying what each route
  // found wrong.
  static std::optional<six_joint_solver> build(const chain<rational>& robot,
                                               std::string* why = nullptr,
                                               const general_6r_solver_options& options = {}) {
    const chain<rational> folded = robot.fold_fixed_joints();
    bool moving = folded.joints().size() == 6 && folded.degrees_of_freedom() == 6;
    bool revolute = true;
    for (const auto& j : folded.joints()) {
      moving = moving && (j.type == joint_type::revolute || j.type == joint_type::prismatic);
      revolute = revolute && j.type == joint_type::revolute;
    }
    if (!moving) {
      if (why != nullptr) {
        *why = "this solver is for six moving joints";
      }
      return std::nullopt;
    }

    six_joint_solver s;
    s.arm_ = kernel_arm(folded);
    std::string wrist_why = "a prismatic joint has no wrist to split at";
    if (revolute) {
      s.wrist_ = build_wrist_solver(robot, &wrist_why);
    }
    if (s.wrist_) {
      s.route_ = route::wrist;
      return s;
    }
    // Three parallel axes and the last two meeting, or the mirror: a closed
    // form, as fast as the wrist's.
    s.parallel_ = parallel_form(robot);
    if (s.parallel_) {
      s.route_ = route::parallel;
      s.why_not_wrist_ = wrist_why;
      return s;
    }
    std::string general_why;
    s.general_ = general_6r_solver::build(robot, &general_why, options);
    if (s.general_) {
      s.route_ = route::elimination;
      s.why_not_wrist_ = wrist_why;
      return s;
    }
    if (why != nullptr) {
      *why = "not split at the wrist, since " + wrist_why + "; and not by elimination, since " +
             general_why;
    }
    return std::nullopt;
  }

  route kind() const noexcept { return route_; }

  // For logs: which route, and for the wrist, how its arm was solved.
  std::string description() const {
    if (route_ == route::wrist) {
      return std::string("split at the wrist, arm ") +
             (wrist_->arm().is_decoupled() ? "decoupled" : "reconstructed");
    }
    if (route_ == route::parallel) {
      return std::string("closed form for three parallel axes") +
             (parallel_->reversed ? ", taken from the tool" : "");
    }
    return "solved by elimination (" + why_not_wrist_ + "), " +
           std::to_string(general_->cuts().size()) + " cuts";
  }

  std::size_t max_configurations() const {
    return route_ == route::wrist      ? wrist_->max_configurations()
           : route_ == route::parallel ? 8
                                       : general_->max_configurations();
  }

  // Every configuration at the pose, six angles each, into `out`, at most
  // `capacity`; `rotation` is row-major. Returns how many, or -1 where the
  // wrist route's arm solver does not describe the wrist centre's position.
  int solve(const double* position, const double* rotation, double* out, int capacity) const {
    if (route_ == route::parallel) {
      return six_r_kernel::solve_parallel(*parallel_, position, rotation, out, capacity);
    }
    return route_ == route::wrist ? wrist_->solve(position, rotation, out, capacity)
                                  : general_->solve(position, rotation, out, capacity);
  }

  // Newton's steps from `seed` to the pose; true, with the configuration in
  // `out`, if they reach it.
  bool refine_from(const double* seed, const double* position, const double* rotation,
                   double* out) const {
    return six_r_kernel::refine_from(arm_, position, rotation, seed, out);
  }

  const std::optional<runtime_wrist_solver>& wrist() const noexcept { return wrist_; }
  const std::optional<general_6r_solver>& general() const noexcept { return general_; }

 private:
  six_joint_solver() = default;

  route route_ = route::wrist;
  six_r_kernel::data arm_;
  std::optional<runtime_wrist_solver> wrist_;
  std::optional<general_6r_solver> general_;
  std::optional<six_r_kernel::parallel_arm> parallel_;
  std::string why_not_wrist_;
};

}  // namespace ik
}  // namespace varietas

#endif
