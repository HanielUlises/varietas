#ifndef VARIETAS_IK_REDUNDANT_HPP
#define VARIETAS_IK_REDUNDANT_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <string>
#include <vector>

#include "varietas/codegen/rational.hpp"
#include "varietas/core/config.hpp"
#include "varietas/ik/general_6r.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rigid_transform.hpp"

// Arms of more than six revolute joints at a full pose, with the joints beyond
// six held at values the caller gives: what IKFast calls free joints.
//
// A pose is six equations, so an arm of seven joints reaches it along a curve
// of configurations, and one of eight along a surface. Fix all but six, and the
// other six are an arm of six revolute joints, solved by elimination
// (varietas/ik/general_6r_solver.hpp): a held joint is a placement like any
// other, folded into the origin of the joint after it, or into the tool if it
// is the last. A planner then chooses the held values, by sweeping them as
// MoveIt sweeps a redundant joint, or by holding the elbow where it wants it.
//
// The number of configurations and the cuts of the loop are decided once, for
// the arm with its free joints at random values, which is the general case.
// What changes with the held values is the arm's side of each cut, and only
// where a folded placement falls inside it; that side is then interpolated at
// each query from the arm in doubles, as the pose's side always is, and
// otherwise kept exactly as the formulation computed it over Q.
namespace varietas {
namespace ik {

namespace redundant_detail {

// The arm with the free joints held at the given turns, folded into the
// placement after each. Works over any field.
template <class Coeff>
chain<Coeff> hold(const chain<Coeff>& folded, const std::vector<std::size_t>& free_joints,
                  const std::vector<six_r::turn<Coeff>>& turns) {
  chain<Coeff> out(folded.name() + "_held");
  rigid_transform<Coeff> pending = rigid_transform<Coeff>::identity();
  for (std::size_t i = 0; i < folded.joints().size(); ++i) {
    const auto& j = folded.joints()[i];
    const auto at = std::find(free_joints.begin(), free_joints.end(), i);
    if (at != free_joints.end()) {
      const auto& t = turns[static_cast<std::size_t>(at - free_joints.begin())];
      pending = pending * j.origin *
                (j.type == joint_type::prismatic
                     ? rigid_transform<Coeff>::translation_only(t.c * j.axis)
                     : rigid_transform<Coeff>::rotation_only(rotation_about_axis(j.axis, t.c, t.s)));
      continue;
    }
    auto held = j;
    held.origin = pending * j.origin;
    out.add_joint(held);
    pending = rigid_transform<Coeff>::identity();
  }
  out.set_tool(pending * folded.tool());
  return out;
}

}  // namespace redundant_detail

class redundant_solver {
 public:
  // The solver for an arm of 6 + k revolute joints with the k joints listed
  // held, or nothing, with `why` saying what was wrong.
  static std::optional<redundant_solver> build(const chain<rational>& robot,
                                               std::vector<std::size_t> free_joints,
                                               std::string* why = nullptr,
                                               const general_6r_solver_options& options = {}) {
    const chain<rational> folded = robot.fold_fixed_joints();
    const std::size_t n = folded.joints().size();
    bool moving = folded.degrees_of_freedom() == n;
    for (const auto& j : folded.joints()) {
      moving = moving && (j.type == joint_type::revolute || j.type == joint_type::prismatic);
    }
    std::sort(free_joints.begin(), free_joints.end());
    free_joints.erase(std::unique(free_joints.begin(), free_joints.end()), free_joints.end());
    const auto refuse = [&](const std::string& reason) -> std::optional<redundant_solver> {
      if (why != nullptr) {
        *why = reason;
      }
      return std::nullopt;
    };
    if (!moving) {
      return refuse("this solver is for revolute and prismatic joints");
    }
    if (n < 7) {
      return refuse("an arm of six joints or fewer has no joints to hold");
    }
    if (n > static_cast<std::size_t>(six_r_kernel::max_joints)) {
      return refuse("at most " + std::to_string(six_r_kernel::max_joints) + " joints are held this way");
    }
    if (free_joints.size() != n - 6 || free_joints.back() >= n) {
      return refuse("an arm of " + std::to_string(n) + " joints needs " + std::to_string(n - 6) +
                    " distinct free joints among them");
    }

    // Two random held values, rational so that the held arms are exact.
    std::mt19937_64 random(options.formulation.seed ^ 0x5bd1e995u);
    const auto draw = [&] {
      std::vector<six_r::turn<rational>> turns;
      for (std::size_t k = 0; k < free_joints.size(); ++k) {
        const long a = static_cast<long>(random() % 199) - 99;
        const long b = static_cast<long>(1 + random() % 97);
        turns.push_back(six_r::turn_of_tangent(make_rational(a, b)));
      }
      return turns;
    };
    const chain<rational> held = redundant_detail::hold(folded, free_joints, draw());
    std::string reason;
    auto solver = general_6r_solver::build(held, &reason, options);
    if (!solver) {
      return refuse("with the free joints held: " + reason);
    }

    redundant_solver s;
    s.free_ = free_joints;
    s.configurations_ = solver->max_configurations();
    six_r_kernel::held_arm& h = s.held_;
    h.joints = static_cast<int>(n);
    h.free_count = static_cast<int>(free_joints.size());
    for (std::size_t k = 0; k < free_joints.size(); ++k) {
      h.free[k] = static_cast<int>(free_joints[k]);
    }
    for (std::size_t i = 0; i < n; ++i) {
      const auto& j = folded.joints()[i];
      for (std::size_t r = 0; r < 3; ++r) {
        for (std::size_t c = 0; c < 3; ++c) {
          h.rotation[i][r * 3 + c] = j.origin.rotation()(r, c).get_d();
        }
        h.translation[i][r] = j.origin.translation()[r].get_d();
        h.axis[i][r] = j.axis[r].get_d();
      }
      h.prismatic[i] = j.type == joint_type::prismatic;
    }
    for (std::size_t r = 0; r < 3; ++r) {
      for (std::size_t c = 0; c < 3; ++c) {
        h.tool_rotation[r * 3 + c] = folded.tool().rotation()(r, c).get_d();
      }
      h.tool_translation[r] = folded.tool().translation()[r].get_d();
    }
    h.base = solver->data();
    // A cut's left side is the same at other held values exactly when no
    // folded placement falls inside it; compared exactly, at a second value.
    const chain<rational> other = redundant_detail::hold(folded, free_joints, draw());
    for (std::size_t k = 0; k < solver->cuts().size(); ++k) {
      const auto& arr = solver->formulation().admissible[solver->cuts()[k]];
      const auto there = six_r::lhs_tensor(six_r::loop_of(other, arr.reversed), arr);
      h.varies[k] = there != solver->formulation().lhs[solver->cuts()[k]];
    }
    return s;
  }

  std::size_t num_joints() const noexcept { return static_cast<std::size_t>(held_.joints); }
  const std::vector<std::size_t>& free_joints() const noexcept { return free_; }

  // At most this many at a pose for given held values.
  std::size_t max_configurations() const noexcept { return configurations_; }

  // Whether some cut's left side has to be recomputed at each query.
  bool recomputes() const {
    for (int k = 0; k < held_.base.cut_count; ++k) {
      if (held_.varies[k]) {
        return true;
      }
    }
    return false;
  }

  // What the kernel solves by, and what an emitted header carries.
  const six_r_kernel::held_arm& kernel() const noexcept { return held_; }

  // The kernel's six-joint data with the free joints held at `free_values`,
  // radians, one for each free joint in increasing order.
  six_r_kernel::data held(const double* free_values) const {
    return six_r_kernel::hold(held_, free_values);
  }

  // Every configuration of the whole arm at the pose with the free joints at
  // `free_values`, num_joints() angles each, into `out`, at most `capacity`.
  int solve(const double* free_values, const double* position, const double* rotation,
            double* out, int capacity, six_r_kernel::report* report = nullptr) const {
    return six_r_kernel::solve_held(held_, free_values, position, rotation, out, capacity, {},
                                    report);
  }

 private:
  redundant_solver() = default;

  std::vector<std::size_t> free_;
  six_r_kernel::held_arm held_;
  std::size_t configurations_ = 0;
};

}  // namespace ik
}  // namespace varietas

#endif
