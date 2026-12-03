#ifndef VARIETAS_IK_SIX_JOINT_SOLVER_HPP
#define VARIETAS_IK_SIX_JOINT_SOLVER_HPP

#include <algorithm>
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
// of microseconds. An arm whose first three axes meet, a spherical shoulder,
// is split the same way taken from its tool: the reversed arm reaches the
// inverse pose at the same angles in the reverse order. Any other arm, an arm of the Universal Robots shape or one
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
    return build_routes(robot, why, options, true);
  }

  // The solver by a closed form, a wrist, a shoulder or three parallel axes,
  // or nothing, without formulating the elimination.
  static std::optional<six_joint_solver> build_closed_form(const chain<rational>& robot,
                                                           std::string* why = nullptr) {
    return build_routes(robot, why, {}, false);
  }
  route kind() const noexcept { return route_; }

  // For logs: which route, and for the wrist, how its arm was solved.
  std::string description() const {
    if (closed_ != six_r_kernel::closed_shape::none) {
      return std::string(closed_ == six_r_kernel::closed_shape::shoulder_pair
                             ? "closed form for a shoulder pair and a wrist"
                         : closed_ == six_r_kernel::closed_shape::parallel_pair
                             ? "closed form for two parallel axes and a wrist"
                             : "closed form for three turns and a wrist, by a quartic") +
             (from_tool_ ? ", taken from the tool" : "");
    }
    if (route_ == route::wrist) {
      return std::string(from_tool_ ? "split at the shoulder, taken from the tool, arm "
                                    : "split at the wrist, arm ") +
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
    return closed_ != six_r_kernel::closed_shape::none ? 8
           : route_ == route::wrist                     ? wrist_->max_configurations()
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
    if (closed_ != six_r_kernel::closed_shape::none) {
      return six_r_kernel::solve_closed(closed_arm_, position, rotation, out, capacity);
    }
    if (route_ == route::wrist) {
      const int n = from_tool_ ? solve_from_tool(position, rotation, out, capacity)
                               : wrist_->solve(position, rotation, out, capacity);
      polish(position, rotation, out, n);
      return n;
    }
    return general_->solve(position, rotation, out, capacity);
  }

  // Whether the wrist route splits the arm at its shoulder, taken from the tool.
  bool from_tool() const noexcept { return from_tool_; }

  // The kernel's closed form the arm takes, if it takes one.
  six_r_kernel::closed_shape closed_form() const noexcept { return closed_; }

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

  static std::optional<six_joint_solver> build_routes(const chain<rational>& robot,
                                                      std::string* why,
                                                      const general_6r_solver_options& options,
                                                      bool eliminate) {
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
    // A spherical wrist or shoulder with a shoulder pair or two parallel axes
    // before it: a closed form in the kernel, nothing to build.
    if (revolute) {
      using shape = six_r_kernel::closed_shape;
      s.closed_ = closed_shape_of(folded);
      if (s.closed_ == shape::none) {
        s.closed_ = closed_shape_of(parallel_detail::reversed(folded));
        s.from_tool_ = s.closed_ != shape::none;
      }
      if (s.closed_ != shape::none) {
        s.route_ = route::wrist;
        s.closed_arm_ = six_r_kernel::make_closed(s.arm_, s.closed_, s.from_tool_);
        return s;
      }
    }
    std::string wrist_why = "a prismatic joint has no wrist to split at";
    if (revolute) {
      s.wrist_ = build_wrist_solver(robot, &wrist_why);
      if (!s.wrist_) {
        std::string shoulder_why;
        s.wrist_ = build_wrist_solver(parallel_detail::reversed(folded), &shoulder_why);
        s.from_tool_ = s.wrist_.has_value();
        if (!s.wrist_) {
          wrist_why += "; taken from the tool, " + shoulder_why;
        }
      }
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
    if (!eliminate) {
      if (why != nullptr) {
        *why = "no closed form: not split at the wrist, since " + wrist_why +
               "; and no three parallel axes";
      }
      return std::nullopt;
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

  // Newton's steps on each of the wrist route's configurations, as the other
  // routes take: its arm's solver, by the decoupling or reconstruction, can
  // leave one a micrometre off near a singular pose. They only ever bring a
  // configuration nearer.
  void polish(const double* position, const double* rotation, double* out, int n) const {
    six_r_kernel::matrix3 r;
    r << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5], rotation[6],
        rotation[7], rotation[8];
    const six_r_kernel::motion target{r, six_r_kernel::vector3(position[0], position[1], position[2])};
    const double tolerance = six_r_kernel::options{}.position_tolerance * six_r_kernel::reach(arm_);
    for (int k = 0; k < n; ++k) {
      six_r_kernel::refine(arm_, target, six_r_kernel::options{}, tolerance, out + 6 * k, 8);
      for (int i = 0; i < 6; ++i) {
        out[6 * k + i] = six_r_kernel::wrap(out[6 * k + i]);
      }
    }
  }

  // The reversed arm at the inverse pose; its configurations in reverse order.
  int solve_from_tool(const double* position, const double* rotation, double* out,
                      int capacity) const {
    double p[3], r[9];
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        r[3 * i + j] = rotation[3 * j + i];
      }
    }
    for (int i = 0; i < 3; ++i) {
      p[i] = -(r[3 * i] * position[0] + r[3 * i + 1] * position[1] + r[3 * i + 2] * position[2]);
    }
    const int n = wrist_->solve(p, r, out, capacity);
    for (int k = 0; k < n; ++k) {
      std::reverse(out + 6 * k, out + 6 * k + 6);
    }
    return n;
  }

  route route_ = route::wrist;
  bool from_tool_ = false;
  six_r_kernel::closed_shape closed_ = six_r_kernel::closed_shape::none;
  six_r_kernel::closed_arm closed_arm_;
  six_r_kernel::data arm_;
  std::optional<runtime_wrist_solver> wrist_;
  std::optional<general_6r_solver> general_;
  std::optional<six_r_kernel::parallel_arm> parallel_;
  std::string why_not_wrist_;
};

}  // namespace ik
}  // namespace varietas

#endif
