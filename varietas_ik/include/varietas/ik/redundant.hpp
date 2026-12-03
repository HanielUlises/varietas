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
#include "varietas/ik/six_joint_solver.hpp"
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
//
// Where the held joints are all at the ends of the chain, before the six or
// after them, holding them only moves the base or the tool of the six between,
// whose shape is then fixed. Those six take the best route they admit
// (varietas/ik/six_joint_solver.hpp): a wrist or a shoulder where three axes
// meet, the closed form for three parallel axes, tens of microseconds rather
// than a tenth of a millisecond. The Franka Panda with its last joint held, as
// IKFast holds it, has its first three axes meeting at the shoulder. The
// elimination is formulated all the same, since it is what an emitted header
// carries.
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

// Every choice of k of `order`, the earliest in `order` first: the pairs
// (0, 1), (0, 2), ... of positions, and so on.
inline std::vector<std::vector<std::size_t>> choices(const std::vector<std::size_t>& order, std::size_t k) {
  std::vector<std::vector<std::size_t>> out;
  std::vector<std::size_t> at(k);
  for (std::size_t i = 0; i < k; ++i) {
    at[i] = i;
  }
  while (k > 0 && k <= order.size()) {
    std::vector<std::size_t> pick;
    for (const std::size_t i : at) {
      pick.push_back(order[i]);
    }
    out.push_back(pick);
    std::size_t i = k;
    while (i > 0 && at[i - 1] == order.size() - k + (i - 1)) {
      --i;
    }
    if (i == 0) {
      break;
    }
    ++at[i - 1];
    for (std::size_t j = i; j < k; ++j) {
      at[j] = at[j - 1] + 1;
    }
  }
  return out;
}

inline bool all_revolute(const chain<rational>& six) {
  for (const auto& j : six.joints()) {
    if (j.type != joint_type::revolute) {
      return false;
    }
  }
  return true;
}

// Whether the six left with `free_joints` held take a closed form, as
// redundant_solver::build decides it: the same shape at two held values,
// either way round, without building anything. Cheap, so a caller choosing
// which joints to hold can try every choice.
inline bool closed_when_held(const chain<rational>& folded, const std::vector<std::size_t>& free_joints) {
  if (folded.joints().size() != 6 + free_joints.size()) {
    return false;
  }
  // Two fixed held values, of tangents of no special size.
  const auto at = [&](long a, long b) {
    std::vector<six_r::turn<rational>> turns;
    for (std::size_t k = 0; k < free_joints.size(); ++k) {
      turns.push_back(six_r::turn_of_tangent(make_rational(a + static_cast<long>(k), b)));
    }
    return hold(folded, free_joints, turns).fold_fixed_joints();
  };
  const chain<rational> one = at(2, 7), two = at(-5, 11);
  const auto here = closed_shape_of(one);
  if (here != six_r_kernel::closed_shape::none && here == closed_shape_of(two)) {
    return true;
  }
  if (!all_revolute(one)) {
    return false;
  }
  const auto there = closed_shape_of(parallel_detail::reversed(one));
  return there != six_r_kernel::closed_shape::none && there == closed_shape_of(parallel_detail::reversed(two));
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

    // A closed form with a spherical wrist, either way round, which emitted
    // headers carry too. The six's shape may change with the held values, so
    // it is taken only where it is the same at two random values, as it then
    // is at all but finitely many.
    const auto shape_of = [](const chain<rational>& six) {
      return closed_shape_of(six.fold_fixed_joints());
    };
    const auto turned = [](const chain<rational>& six) {
      return parallel_detail::reversed(six.fold_fixed_joints());
    };
    using shape = six_r_kernel::closed_shape;
    if (const shape here = shape_of(held); here != shape::none && here == shape_of(other)) {
      h.closed = static_cast<int>(here);
    } else if (redundant_detail::all_revolute(held)) {
      const shape there = shape_of(turned(held));
      if (there != shape::none && there == shape_of(turned(other))) {
        h.closed = static_cast<int>(there);
        h.closed_reversed = true;
      }
    }
    if (h.closed != 0) {
      // Held at the ends only, the six keep their shape: their closed form
      // prepared once, the held values moving only its base and tool.
      std::size_t first = 0;
      while (first < free_joints.size() && free_joints[first] == first) {
        ++first;
      }
      bool ends = true;
      for (std::size_t k = first; k < free_joints.size(); ++k) {
        ends = ends && free_joints[k] >= first + 6;
      }
      if (ends) {
        h.closed_first = static_cast<int>(first);
      }
      // Prepared once: at the ends, the six's closed form itself; between,
      // its frame with the held joints at zero, which each query turns.
      six_r_kernel::prepare_closed(h);
      return s;
    }
    // Held at the ends only, the six between keep their shape, and take a
    // wrist, a shoulder or three parallel axes where they admit one.
    std::size_t first = 0;
    if (auto six = between(folded, free_joints, &first)) {
      s.first_ = static_cast<int>(first);
      s.six_.emplace(std::move(*six));
    }
    return s;
  }

  // Whether holding these joints leaves six that take a closed form: they are
  // all before the six or after them, and the six admit one. Milliseconds,
  // without the elimination, for choosing which joints to hold.
  static bool closed_form_holding(const chain<rational>& robot,
                                  std::vector<std::size_t> free_joints) {
    std::sort(free_joints.begin(), free_joints.end());
    const chain<rational> folded = robot.fold_fixed_joints();
    if (free_joints.empty() || folded.joints().size() != free_joints.size() + 6 ||
        free_joints.back() >= folded.joints().size()) {
      return false;
    }
    std::size_t first = 0;
    return between(folded, free_joints, &first).has_value();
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
    if (six_) {
      return solve_between(free_values, position, rotation, out, capacity);
    }
    return six_r_kernel::solve_held(held_, free_values, position, rotation, out, capacity, {},
                                    report);
  }

  // How the six joints that are not held are solved, for logs.
  std::string description() const {
    return six_     ? "held joints at the ends, the six between " + six_->description()
           : held_.closed != 0
               ? closed_shape_name(static_cast<six_r_kernel::closed_shape>(held_.closed)) +
                     (held_.closed_reversed ? ", taken from the tool" : "")
                     : std::string("solved by elimination with the free joints held");
  }

  // Whether the six that are not held are solved in closed form.
  bool closed_form() const noexcept { return six_.has_value() || held_.closed != 0; }

 private:
  redundant_solver() = default;


  // The held joints all before the six or after them: the six between, with
  // their own first placement and no tool, by a closed form, and in `first`
  // the index of the first of them. Nothing otherwise.
  static std::optional<six_joint_solver> between(const chain<rational>& folded,
                                                 const std::vector<std::size_t>& free_joints,
                                                 std::size_t* first) {
    std::size_t f = 0;
    while (f < free_joints.size() && free_joints[f] == f) {
      ++f;
    }
    for (std::size_t k = f; k < free_joints.size(); ++k) {
      if (free_joints[k] < f + 6) {
        return std::nullopt;
      }
    }
    chain<rational> middle(folded.name() + "_between");
    for (std::size_t i = f; i < f + 6; ++i) {
      middle.add_joint(folded.joints()[i]);
    }
    *first = f;
    return six_joint_solver::build_closed_form(middle);
  }

  // The held joints before the six move their base, those after their tool:
  // the six reach base^-1 * pose * tool^-1.
  int solve_between(const double* free_values, const double* position, const double* rotation,
                    double* out, int capacity) const {
    namespace k = six_r_kernel;
    const int n = held_.joints;
    const int last = first_ + 6;
    double value[k::max_joints] = {};
    for (int f = 0; f < held_.free_count; ++f) {
      value[held_.free[f]] = free_values[f];
    }
    const auto link = [&](int i) {
      const k::vector3 axis = k::to_vector(held_.axis[i]);
      const k::motion move = held_.prismatic[i]
                                 ? k::motion{k::matrix3::Identity(), value[i] * axis}
                                 : k::motion{k::rotation_about(axis, std::cos(value[i]),
                                                               std::sin(value[i])),
                                             k::vector3::Zero()};
      return k::motion{k::to_matrix(held_.rotation[i]), k::to_vector(held_.translation[i])} * move;
    };
    k::motion base, tool{k::to_matrix(held_.tool_rotation), k::to_vector(held_.tool_translation)};
    for (int i = 0; i < first_; ++i) {
      base = base * link(i);
    }
    for (int i = n - 1; i >= last; --i) {
      tool = link(i) * tool;
    }
    k::matrix3 r;
    r << rotation[0], rotation[1], rotation[2], rotation[3], rotation[4], rotation[5], rotation[6],
        rotation[7], rotation[8];
    const k::motion pose =
        base.inverse() * k::motion{r, k::vector3(position[0], position[1], position[2])} *
        tool.inverse();
    double p[3], m[9], six[48 * 6];
    for (int i = 0; i < 3; ++i) {
      p[i] = pose.t[i];
      for (int j = 0; j < 3; ++j) {
        m[3 * i + j] = pose.r(i, j);
      }
    }
    const int found = six_->solve(p, m, six, std::min(capacity, 48));
    for (int c = 0; c < found; ++c) {
      for (int i = 0; i < n; ++i) {
        out[n * c + i] = i >= first_ && i < last ? six[6 * c + i - first_]
                         : held_.prismatic[i]       ? value[i]
                                                    : k::wrap(value[i]);
      }
    }
    return std::max(found, 0);
  }

  std::vector<std::size_t> free_;
  six_r_kernel::held_arm held_;
  std::size_t configurations_ = 0;
  int first_ = 0;
  std::optional<six_joint_solver> six_;
};

}  // namespace ik
}  // namespace varietas

#endif
