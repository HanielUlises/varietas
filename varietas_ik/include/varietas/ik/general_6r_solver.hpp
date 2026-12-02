#ifndef VARIETAS_IK_GENERAL_6R_SOLVER_HPP
#define VARIETAS_IK_GENERAL_6R_SOLVER_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <random>
#include <utility>
#include <string>
#include <vector>

#include "varietas/codegen/rational.hpp"
#include "varietas/ik/general_6r.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/kinematics/chain.hpp"

// A six-joint arm solved in process by elimination: the formulation of
// varietas/ik/general_6r.hpp, computed once, and the kernel of
// varietas/ik/general_6r_kernel.hpp at every query.
//
// Of the cuts the formulation finds complete, the ones used are chosen by
// trying them, since that is a question about floating point and not about the
// arm. Each is run alone on poses of random configurations and ranked: first
// by how often it misses the configuration that made the pose, then by how
// often it needs the fallback for coinciding roots, then by its number of
// roots, since a root that is no configuration costs Newton steps to
// reject, then by how close its eigenproblem lands before any Newton step. The
// best is the first cut a query solves by. The backups, solved by only where
// the first is badly conditioned, are the best ranked whose right side differs
// from that of every cut chosen before them, since it is the right side's
// degeneracy they are there to cover. The right side is fixed by the joint
// removed and the direction the loop is taken in; on an arm of the Universal
// Robots shape every complete cut has the same two joints on its right, and
// it is the direction that tells them apart.
namespace varietas {
namespace ik {

// The kernel's cut for one admissible cut of a formulation.
inline six_r_kernel::cut kernel_cut(const general_6r_formulation& f, std::size_t k) {
  VARIETAS_ASSERT(f.ok() && k < f.admissible.size());
  six_r_kernel::cut c;
  const six_r::arrangement& a = f.admissible[k];
  c.reversed = a.reversed;
  c.stripped = static_cast<int>(a.stripped);
  const auto kept = a.lhs_joints();
  const auto rhs = a.rhs_joints();
  for (std::size_t j = 0; j < 3; ++j) {
    c.kept[j] = static_cast<int>(kept[j]);
  }
  for (std::size_t j = 0; j < 2; ++j) {
    c.rhs[j] = static_cast<int>(rhs[j]);
  }
  for (std::size_t j = 0; j < six_r::lhs_size; ++j) {
    c.lhs[j] = f.lhs[k][j].get_d();
  }
  c.exact = f.exact(k);
  return c;
}

// The kernel's data for an arm of six revolute joints, folded, with no cuts:
// enough for its forward kinematics and for refine_from.
inline six_r_kernel::data kernel_arm(const chain<rational>& folded) {
  VARIETAS_ASSERT(folded.joints().size() == 6);
  six_r_kernel::data d;
  const auto& joints = folded.joints();
  for (std::size_t i = 0; i < 6; ++i) {
    const auto& o = joints[i].origin;
    for (std::size_t r = 0; r < 3; ++r) {
      for (std::size_t c = 0; c < 3; ++c) {
        d.rotation[i][r * 3 + c] = o.rotation()(r, c).get_d();
      }
      d.translation[i][r] = o.translation()[r].get_d();
      d.axis[i][r] = joints[i].axis[r].get_d();
    }
    d.prismatic[i] = joints[i].type == joint_type::prismatic;
  }
  for (std::size_t r = 0; r < 3; ++r) {
    for (std::size_t c = 0; c < 3; ++c) {
      d.tool_rotation[r * 3 + c] = folded.tool().rotation()(r, c).get_d();
    }
    d.tool_translation[r] = folded.tool().translation()[r].get_d();
  }
  d.cut_count = 0;
  return d;
}

// The kernel's data: the arm, and the given admissible cuts in that order.
inline six_r_kernel::data kernel_data(const general_6r_formulation& f,
                                      const std::vector<std::size_t>& cuts) {
  VARIETAS_ASSERT(f.ok() && !cuts.empty() &&
                  cuts.size() <= static_cast<std::size_t>(six_r_kernel::max_cuts));
  six_r_kernel::data d = kernel_arm(f.arm);
  for (std::size_t k = 0; k < cuts.size(); ++k) {
    d.cuts[k] = kernel_cut(f, cuts[k]);
  }
  d.cut_count = static_cast<int>(cuts.size());
  return d;
}

// How one cut did on the trial poses.
struct cut_trial {
  std::size_t cut = 0;
  std::size_t missed = 0;        // poses whose own configuration was not returned
  std::size_t fallbacks = 0;     // poses the cut was not clean at, solved by way of a nudge
  double median_error = 0.0;     // of the elimination's nearest answer, before Newton
  double worst_error = 0.0;
};

struct general_6r_solver_options {
  general_6r_options formulation;
  std::size_t trial_poses = 64;
  std::uint32_t trial_seed = 7;
  six_r_kernel::options kernel;
};

class general_6r_solver {
 public:
  // Formulates the arm and chooses a cut, or explains why there is none.
  static std::optional<general_6r_solver> build(const chain<rational>& robot,
                                                std::string* why = nullptr,
                                                const general_6r_solver_options& options = {}) {
    general_6r_solver s;
    s.formulation_ = formulate_general_6r(robot, options.formulation);
    if (!s.formulation_.ok()) {
      if (why != nullptr) {
        *why = to_string(s.formulation_.status);
      }
      return std::nullopt;
    }
    s.options_ = options.kernel;

    // The trial poses, from configurations drawn the same way on every run.
    std::mt19937 random(options.trial_seed);
    std::uniform_real_distribution<double> angle(-3.14159265358979323846, 3.14159265358979323846);
    std::vector<std::array<double, 6>> configurations(options.trial_poses);
    for (auto& q : configurations) {
      for (std::size_t i = 0; i < 6; ++i) {
        const auto& j = s.formulation_.arm.joints()[i];
        if (j.type == joint_type::prismatic) {
          // Within the joint's range if it has one, else half a metre either way.
          const double lo = j.has_limits ? j.lower : -0.5;
          const double hi = j.has_limits ? j.upper : 0.5;
          q[i] = lo + (hi - lo) * (0.5 + angle(random) / (2.0 * 3.14159265358979323846));
        } else {
          q[i] = angle(random);
        }
      }
    }

    for (std::size_t cut = 0; cut < s.formulation_.admissible.size(); ++cut) {
      const six_r_kernel::data d = kernel_data(s.formulation_, {cut});
      s.trials_.push_back(trial(d, cut, configurations, s.formulation_.configurations, s.options_));
    }
    std::vector<cut_trial> ranked = s.trials_;
    std::stable_sort(ranked.begin(), ranked.end(), [&](const cut_trial& a, const cut_trial& b) {
      if (a.missed != b.missed) {
        return a.missed < b.missed;
      }
      // A cut that needs the fallback at many poses costs several solves at
      // each: on a skewed wrist some cuts have roots that coincide at every
      // pose. Counted in sixteenths of the poses, so that a pose or two does
      // not outweigh the roots.
      const std::size_t fa = 16 * a.fallbacks / configurations.size();
      const std::size_t fb = 16 * b.fallbacks / configurations.size();
      if (fa != fb) {
        return fa < fb;
      }
      const std::size_t ra = s.formulation_.roots[a.cut];
      const std::size_t rb = s.formulation_.roots[b.cut];
      if (ra != rb) {
        return ra < rb;
      }
      return a.median_error < b.median_error;
    });
    const auto right_side = [&](std::size_t cut) {
      const auto& a = s.formulation_.admissible[cut];
      return std::make_pair(a.reversed, a.stripped);
    };
    for (const auto& t : ranked) {
      if (s.cuts_.size() == static_cast<std::size_t>(six_r_kernel::max_cuts)) {
        break;
      }
      bool fresh = true;
      for (const std::size_t chosen : s.cuts_) {
        fresh = fresh && right_side(chosen) != right_side(t.cut);
      }
      if (fresh) {
        s.cuts_.push_back(t.cut);
      }
    }
    s.data_ = kernel_data(s.formulation_, s.cuts_);
    return s;
  }

  // Every configuration that reaches the pose, six angles each in (-pi, pi],
  // into `out`, at most `capacity`. `rotation` is row-major.
  int solve(const double* position, const double* rotation, double* out, int capacity) const {
    return six_r_kernel::solve(data_, position, rotation, out, capacity, options_);
  }

  std::size_t max_configurations() const { return formulation_.configurations; }
  const general_6r_formulation& formulation() const { return formulation_; }
  const six_r_kernel::data& data() const { return data_; }
  // The admissible cuts solved by, of the formulation, the first first.
  const std::vector<std::size_t>& cuts() const { return cuts_; }
  const six_r::arrangement& arrangement() const { return formulation_.admissible[cuts_.front()]; }
  const std::vector<cut_trial>& trials() const { return trials_; }

 private:
  general_6r_solver() = default;

  static cut_trial trial(const six_r_kernel::data& d, std::size_t cut,
                         const std::vector<std::array<double, 6>>& configurations,
                         std::size_t capacity, const six_r_kernel::options& options) {
    cut_trial t;
    t.cut = cut;
    std::vector<double> errors;
    std::vector<double> out(capacity * 6);
    std::vector<double> raw(capacity * 6);
    for (const auto& q : configurations) {
      const auto pose = six_r_kernel::forward(d, q.data(), nullptr);
      double r[9];
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          r[3 * i + j] = pose.r(i, j);
        }
      }
      const double p[3] = {pose.t[0], pose.t[1], pose.t[2]};
      six_r_kernel::report report;
      const int found = six_r_kernel::solve(d, p, r, out.data(), static_cast<int>(capacity),
                                            options, raw.data(), &report);
      t.fallbacks += report.perturbed ? 1 : 0;
      double nearest = 1e300;
      double nearest_raw = 1e300;
      for (int k = 0; k < found; ++k) {
        double far = 0.0;
        double far_raw = 0.0;
        for (int i = 0; i < 6; ++i) {
          const double gap = out[k * 6 + i] - q[i];
          const double gap_raw = raw[k * 6 + i] - q[i];
          far = std::max(far, std::abs(d.prismatic[i] ? gap : six_r_kernel::wrap(gap)));
          far_raw = std::max(far_raw, std::abs(d.prismatic[i] ? gap_raw : six_r_kernel::wrap(gap_raw)));
        }
        nearest = std::min(nearest, far);
        nearest_raw = std::min(nearest_raw, far_raw);
      }
      if (nearest > 1e-6) {
        ++t.missed;
      } else {
        errors.push_back(nearest_raw);
      }
    }
    if (!errors.empty()) {
      std::sort(errors.begin(), errors.end());
      t.median_error = errors[errors.size() / 2];
      t.worst_error = errors.back();
    } else {
      t.median_error = t.worst_error = 1e300;
    }
    return t;
  }

  general_6r_formulation formulation_;
  six_r_kernel::options options_;
  six_r_kernel::data data_;
  std::vector<std::size_t> cuts_;
  std::vector<cut_trial> trials_;
};

}  // namespace ik
}  // namespace varietas

#endif
