// Writes the measurements the paper's tables and figures are drawn from.
//
// Every number in paper/general_6r/main.tex that is not quoted from the
// IKFast comparison in docs/guide/ik_types.rst comes from a file this program
// writes, into the directory given as its argument:
//
//   arms.dat           per arm: configurations at a general pose, complete
//                      and exact cuts, build time, and the solve at random
//                      and at symmetric poses
//   cuts_<arm>.dat     per cut: the roots of det Sigma beyond the
//                      substitution's factors, or -1 where the cut degenerates
//   times_<arm>.dat    the solve times at random poses, sorted
//   counts_<arm>.dat   how many configurations a random pose returned
//   accuracy.dat       per arm, the pose error of the configurations as the
//                      elimination gave them and after Newton's steps
//   accuracy_<arm>.dat a histogram of the same, by decades
//   held.dat, prismatic.dat   the same solve for held and sliding joints
//   eigen.dat          Eigen's QZ against its ordinary eigensolver, 24 x 24
//
// Each arm is solved by general_6r_solver, the elimination alone, as the
// guide's table does; six_joint_solver would take a closed form for three of
// them. Times are of one call, on one core, by steady_clock.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Eigenvalues>
#include <Eigen/SVD>

#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"

namespace {

using varietas::chain;
using varietas::rational;
using varietas::ik::general_6r_solver;
namespace kernel = varietas::ik::six_r_kernel;
namespace six_r = varietas::ik::six_r;

constexpr double pi = 3.14159265358979323846;

struct pose {
  double position[3];
  double rotation[9];
};

pose pose_of(const chain<double>& arm, const double* q, std::size_t n) {
  const auto t = varietas::forward_kinematics(arm, std::vector<double>(q, q + n));
  pose p{};
  for (int i = 0; i < 3; ++i) {
    p.position[i] = t.translation()[i];
    for (int j = 0; j < 3; ++j) {
      p.rotation[3 * i + j] = t.rotation()(i, j);
    }
  }
  return p;
}

// The largest entry of the difference of the two poses, position and
// rotation matrix, as the tests measure it.
double distance(const chain<double>& arm, const double* q, std::size_t n, const pose& target) {
  const pose at = pose_of(arm, q, n);
  double d = 0.0;
  for (int i = 0; i < 3; ++i) {
    d = std::max(d, std::abs(at.position[i] - target.position[i]));
  }
  for (int i = 0; i < 9; ++i) {
    d = std::max(d, std::abs(at.rotation[i] - target.rotation[i]));
  }
  return d;
}

double gap(const chain<double>& arm, const double* a, const double* b, std::size_t n) {
  double far = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const bool slides = arm.joints()[i].type == varietas::joint_type::prismatic;
    const double d = slides ? a[i] - b[i] : kernel::wrap(a[i] - b[i]);
    far = std::max(far, std::abs(d));
  }
  return far;
}

double centile(std::vector<double> v, double c) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[std::min(v.size() - 1, static_cast<std::size_t>(c * v.size()))];
}

double seconds_since(std::chrono::steady_clock::time_point start) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

std::vector<double> draw(std::mt19937& random, const chain<double>& arm, bool right_angles) {
  std::uniform_real_distribution<double> angle(-pi, pi);
  std::uniform_real_distribution<double> slide(-0.3, 0.3);
  std::uniform_int_distribution<int> quarter(-1, 2);
  std::vector<double> q;
  for (const auto& j : arm.joints()) {
    if (j.type == varietas::joint_type::fixed) {
      continue;
    }
    if (j.type == varietas::joint_type::prismatic) {
      q.push_back(right_angles ? 0.2 * quarter(random) : slide(random));
    } else {
      q.push_back(right_angles ? quarter(random) * (pi / 2) : angle(random));
    }
  }
  return q;
}

struct outcome {
  int poses = 0;
  int own_missed = 0;
  int none = 0;
  int singular = 0;
  double worst = 0.0;
  int backup = 0;     // a second cut was tried, the first ill conditioned
  int nudged = 0;     // no cut was clean, and the pose was solved nudged
  std::vector<double> microseconds;
  std::vector<int> counts;
};

bool singular_at(const general_6r_solver& s, const std::vector<double>& q) {
  Eigen::Matrix<double, 6, 6> jac;
  kernel::forward(s.data(), q.data(), &jac);
  return Eigen::JacobiSVD<Eigen::Matrix<double, 6, 6>>(jac).singularValues()[5] < 1e-9;
}

// `which`: 0 every pose, 1 regular only, 2 singular only.
outcome run(const general_6r_solver& s, const chain<double>& arm, int poses, bool right_angles,
            int which, std::uint32_t seed) {
  outcome o;
  std::mt19937 random(seed);
  const int cap = static_cast<int>(s.max_configurations());
  std::vector<double> out(6 * cap);
  while (o.poses < poses) {
    const std::vector<double> q = draw(random, arm, right_angles);
    if (which != 0) {
      const bool sing = singular_at(s, q);
      if ((which == 1 && sing) || (which == 2 && !sing)) {
        continue;
      }
      o.singular += sing ? 1 : 0;
    }
    ++o.poses;
    const pose target = pose_of(arm, q.data(), 6);
    const auto start = std::chrono::steady_clock::now();
    const int found = s.solve(target.position, target.rotation, out.data(), cap);
    o.microseconds.push_back(1e6 * seconds_since(start));
    o.counts.push_back(found);
    double nearest = 1e300;
    for (int m = 0; m < found; ++m) {
      nearest = std::min(nearest, gap(arm, &out[6 * m], q.data(), 6));
      o.worst = std::max(o.worst, distance(arm, &out[6 * m], 6, target));
    }
    o.own_missed += nearest > 1e-6 ? 1 : 0;
    o.none += found == 0 ? 1 : 0;
    // What the query did, by a second, untimed call that reports it.
    kernel::report rep;
    kernel::solve(s.data(), target.position, target.rotation, out.data(), cap, kernel::options{},
                  nullptr, &rep);
    o.backup += rep.cuts_tried > 1 ? 1 : 0;
    o.nudged += rep.perturbed ? 1 : 0;
  }
  return o;
}

struct arm_case {
  const char* key;
  const char* name;
  chain<rational> robot;
};

}  // namespace

int main(int argc, char** argv) {
  const std::string dir = argc > 1 ? argv[1] : ".";
  const int random_poses = 20000;
  const int symmetric_poses = 2000;

  const std::vector<arm_case> arms = {
      {"general", "general", varietas_test::general_six()},
      {"ur", "Universal Robots shape", varietas_test::ur_style_six()},
      {"industrial", "industrial, spherical wrist", varietas_test::industrial_six()},
      {"skewed", "spherical wrist, skewed axes", varietas_test::skewed_wrist_six()},
  };

  std::ofstream summary(dir + "/arms.dat");
  summary << "# key configurations complete exact build_s"
             " random_median_us random_p99_us random_missed random_none random_worst"
             " regular_poses regular_median_us regular_missed regular_worst"
             " singular_poses singular_median_us singular_none singular_worst"
             " random_backup random_nudged regular_nudged\n";
  std::ofstream accuracy(dir + "/accuracy.dat");
  accuracy << "# key configurations elimination_median elimination_p99 elimination_worst"
              " refined_median refined_worst\n";

  for (const auto& a : arms) {
    const auto start = std::chrono::steady_clock::now();
    std::string why;
    const auto s = general_6r_solver::build(a.robot, &why);
    const double build_s = seconds_since(start);
    if (!s) {
      std::fprintf(stderr, "%s: %s\n", a.key, why.c_str());
      return 1;
    }
    const chain<double> arm = varietas::chain_cast<double>(a.robot);
    const auto& f = s->formulation();
    std::size_t exact = 0;
    for (std::size_t k = 0; k < f.roots.size(); ++k) {
      exact += f.exact(k) ? 1 : 0;
    }

    // Every cut at the formulation's first pose, modulo its prime, as
    // formulate_general_6r judges it.
    {
      varietas::residue::select(varietas::ik::general_6r_options{}.prime);
      const auto image = varietas::ik::cast_chain<varietas::residue>(a.robot.fold_fixed_joints());
      std::uint64_t state = varietas::ik::general_6r_options{}.seed;
      std::array<varietas::residue, 6> t;
      for (auto& v : t) {
        v = six_r::detail::random_tangent(state);
      }
      const auto p0 = six_r::forward(image, t);
      std::ofstream cuts(dir + "/cuts_" + a.key + ".dat");
      cuts << "cut reversed stripped eigen swapped roots\n";
      int index = 0;
      for (const auto& arr : six_r::all_arrangements()) {
        const auto l = six_r::loop_of(image, arr.reversed);
        const std::size_t roots =
            six_r::root_count(l, arr, six_r::loop_pose(p0, arr.reversed));
        cuts << index++ << ' ' << arr.reversed << ' ' << arr.stripped << ' '
             << arr.eigen << ' ' << arr.swapped << ' '
             << (roots == six_r::degenerate ? -1 : static_cast<long>(roots)) << '\n';
      }
    }

    const outcome r = run(*s, arm, random_poses, false, 0, 2026);
    const outcome reg = run(*s, arm, symmetric_poses, true, 1, 7);
    const outcome sing = a.key == std::string("general") || a.key == std::string("skewed")
                             ? outcome{}
                             : run(*s, arm, symmetric_poses / 2, true, 2, 11);
    char line[512];
    std::snprintf(line, sizeof line,
                  "%s %zu %zu %zu %.2f %.1f %.1f %d %d %.1e %d %.1f %d %.1e %d %.1f %d %.1e %d %d %d\n",
                  a.key, f.configurations, f.roots.size(), exact, build_s,
                  centile(r.microseconds, 0.5), centile(r.microseconds, 0.99), r.own_missed,
                  r.none, r.worst, reg.poses, centile(reg.microseconds, 0.5), reg.own_missed,
                  reg.worst, sing.poses, centile(sing.microseconds, 0.5), sing.none, sing.worst,
                  r.backup, r.nudged, reg.nudged);
    summary << line;
    std::fprintf(stderr, "%s", line);

    {
      std::vector<double> sorted = r.microseconds;
      std::sort(sorted.begin(), sorted.end());
      std::ofstream times(dir + "/times_" + a.key + ".dat");
      times << "# microseconds fraction, " << sorted.size() << " random poses\n";
      for (std::size_t k = 0; k < sorted.size(); k += 20) {
        times << sorted[k] << ' ' << static_cast<double>(k + 1) / sorted.size() << '\n';
      }
      times << sorted.back() << " 1\n";
    }
    {
      std::vector<int> histogram(s->max_configurations() + 1, 0);
      for (const int c : r.counts) {
        ++histogram[c];
      }
      std::ofstream counts(dir + "/counts_" + a.key + ".dat");
      counts << "# configurations poses, of " << r.counts.size() << " random poses\n";
      for (std::size_t c = 0; c < histogram.size(); ++c) {
        counts << c << ' ' << histogram[c] << '\n';
      }
    }

    // The elimination's own accuracy: each configuration of the first cut as
    // the eigenproblem and back-substitution gave it, and after Newton's
    // steps, at poses the first cut solved cleanly.
    {
      std::mt19937 random(99);
      const int cap = static_cast<int>(s->max_configurations());
      std::vector<double> out(6 * cap), raw(6 * cap);
      std::vector<double> before, after;
      for (int k = 0; k < 2000; ++k) {
        const std::vector<double> q = draw(random, arm, false);
        const pose target = pose_of(arm, q.data(), 6);
        kernel::report rep;
        const int found = kernel::solve(s->data(), target.position, target.rotation, out.data(),
                                        cap, kernel::options{}, raw.data(), &rep);
        if (rep.perturbed || rep.cuts_tried != 1) {
          continue;
        }
        for (int m = 0; m < found; ++m) {
          before.push_back(distance(arm, &raw[6 * m], 6, target));
          after.push_back(distance(arm, &out[6 * m], 6, target));
        }
      }
      char line[256];
      std::snprintf(line, sizeof line, "%s %zu %.2e %.2e %.2e %.2e %.2e\n", a.key, before.size(),
                    centile(before, 0.5), centile(before, 0.99), centile(before, 1.0),
                    centile(after, 0.5), centile(after, 1.0));
      accuracy << line;
      // Counts by quarter decades of the error, from 1e-17 to 1.
      std::vector<int> hb(68, 0), ha(68, 0);
      const auto bin = [](double e) {
        const double l = std::log10(std::max(e, 1e-17));
        return std::min(67, std::max(0, static_cast<int>(std::floor((l + 17.0) * 4.0))));
      };
      for (const double e : before) ++hb[bin(e)];
      for (const double e : after) ++ha[bin(e)];
      std::ofstream hist(dir + "/accuracy_" + a.key + ".dat");
      hist << "# log10_error_from elimination refined, counts of " << before.size()
           << " configurations\n";
      for (int b = 0; b < 68; ++b) {
        hist << -17.0 + 0.25 * b << ' ' << hb[b] << ' ' << ha[b] << '\n';
      }
    }
  }

  // The eigenproblem: Eigen's QZ on a 24 x 24 pencil against its ordinary
  // eigensolver, without eigenvectors, on one 24 x 24 matrix, both random.
  {
    std::mt19937 random(3);
    std::normal_distribution<double> normal;
    std::vector<double> qz, ordinary;
    for (int k = 0; k < 2000; ++k) {
      Eigen::Matrix<double, 24, 24> a, b;
      for (int i = 0; i < 24; ++i) {
        for (int j = 0; j < 24; ++j) {
          a(i, j) = normal(random);
          b(i, j) = normal(random);
        }
      }
      auto t0 = std::chrono::steady_clock::now();
      Eigen::GeneralizedEigenSolver<Eigen::MatrixXd> g(a, b, false);
      qz.push_back(1e6 * seconds_since(t0));
      t0 = std::chrono::steady_clock::now();
      Eigen::EigenSolver<Eigen::MatrixXd> e(a, false);
      ordinary.push_back(1e6 * seconds_since(t0));
      if (g.info() != Eigen::Success || e.info() != Eigen::Success) {
        --k;
      }
    }
    std::ofstream eig(dir + "/eigen.dat");
    eig << "# qz_median_us ordinary_median_us, 2000 random 24 x 24\n"
        << centile(qz, 0.5) << ' ' << centile(ordinary, 0.5) << '\n';
  }

  // Held joints: a general arm of seven, one held at a time, where the six
  // between are of no special shape and so are eliminated.
  {
    std::ofstream held(dir + "/held.dat");
    held << "# held build_s median_us p99_us poses missed worst description\n";
    const auto robot = varietas_test::general_seven();
    const chain<double> arm = varietas::chain_cast<double>(robot);
    for (const std::size_t h : {std::size_t{0}, std::size_t{3}, std::size_t{6}}) {
      const auto start = std::chrono::steady_clock::now();
      std::string why;
      const auto s = varietas::ik::redundant_solver::build(robot, {h}, &why);
      const double build_s = seconds_since(start);
      if (!s) {
        std::fprintf(stderr, "held %zu: %s\n", h, why.c_str());
        return 1;
      }
      std::mt19937 random(5);
      std::vector<double> times;
      int missed = 0;
      double worst = 0.0;
      std::vector<double> out(7 * 16);
      for (int k = 0; k < 2000; ++k) {
        const std::vector<double> q = draw(random, arm, false);
        const pose target = pose_of(arm, q.data(), 7);
        const auto t0 = std::chrono::steady_clock::now();
        const int found = s->solve(&q[h], target.position, target.rotation, out.data(), 16);
        times.push_back(1e6 * seconds_since(t0));
        double nearest = 1e300;
        for (int m = 0; m < found; ++m) {
          nearest = std::min(nearest, gap(arm, &out[7 * m], q.data(), 7));
          worst = std::max(worst, distance(arm, &out[7 * m], 7, target));
        }
        missed += nearest > 1e-6 ? 1 : 0;
      }
      char line[512];
      std::snprintf(line, sizeof line, "%zu %.2f %.1f %.1f %d %d %.1e \"%s\"\n", h + 1, build_s,
                    centile(times, 0.5), centile(times, 0.99), 2000, missed, worst,
                    s->description().c_str());
      held << line;
      std::fprintf(stderr, "held %s", line);
    }
  }

  // Sliding joints.
  {
    std::ofstream prismatic(dir + "/prismatic.dat");
    prismatic << "# key configurations build_s median_us p99_us poses missed worst\n";
    for (const auto& a : {arm_case{"stanford", "Stanford arm", varietas_test::stanford_arm()},
                          arm_case{"general_slide", "general, one slide",
                                   varietas_test::general_prismatic_six()}}) {
      const auto start = std::chrono::steady_clock::now();
      std::string why;
      const auto s = general_6r_solver::build(a.robot, &why);
      const double build_s = seconds_since(start);
      if (!s) {
        std::fprintf(stderr, "%s: %s\n", a.key, why.c_str());
        return 1;
      }
      const chain<double> arm = varietas::chain_cast<double>(a.robot);
      const outcome r = run(*s, arm, 2000, false, 0, 13);
      char line[256];
      std::snprintf(line, sizeof line, "%s %zu %.2f %.1f %.1f %d %d %.1e\n", a.key,
                    s->max_configurations(), build_s, centile(r.microseconds, 0.5),
                    centile(r.microseconds, 0.99), r.poses, r.own_missed, r.worst);
      prismatic << line;
      std::fprintf(stderr, "%s", line);
    }
  }
  return 0;
}
