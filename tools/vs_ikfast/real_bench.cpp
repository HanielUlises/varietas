// varietas beside IKFast on an arm of a real robot OpenRAVE ships: the arm as
// real_arms.py wrote it, snapped to exact rationals, solved by the route the
// MoveIt plugin takes for it, and IKFast's solver OpenRAVE generated for the
// same manipulator and kind, both asked the same random targets. Without
// ROBOT_CPP, for an arm IKFast made no solver for, varietas alone.
#ifdef ROBOT_CPP
#define IKFAST_HAS_LIBRARY
#define IKFAST_NO_MAIN
#include ROBOT_CPP
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "ik_type_targets.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

using namespace varietas;
using namespace ik_type_targets;
using vec3 = vector3<rational>;

static rational snap(double v, long den = 100000000) { return make_rational(std::lround(v * den), den); }

// A unit axis over Q: a coordinate axis exactly, any other through the
// stereographic projection of a rational point, which is a unit vector.
static vec3 unit_axis(const double* a) {
  bool coordinate = true;
  for (int i = 0; i < 3; ++i) coordinate = coordinate && std::abs(a[i] - std::round(a[i])) < 1e-9;
  if (coordinate) return vec3(snap(a[0], 1), snap(a[1], 1), snap(a[2], 1));
  const double sign = a[2] < 0 ? -1.0 : 1.0;  // project from the pole away from the axis
  const rational u = snap(a[0] / (1 + sign * a[2])), v = snap(a[1] / (1 + sign * a[2]));
  const rational n = rational(1) + u * u + v * v;
  return vec3(rational(2 * u / n), rational(2 * v / n), rational(sign * (rational(1) - u * u - v * v) / n));
}

// An exactly orthogonal rotation over Q near r: entries snapped where they are
// 0 or 1 already, otherwise through a rational quaternion.
static matrix3<rational> rotation_near(const Eigen::Matrix3d& r) {
  bool coordinate = true;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) coordinate = coordinate && std::abs(r(i, j) - std::round(r(i, j))) < 1e-9;
  if (coordinate) {
    matrix3<rational> m;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) m(i, j) = snap(r(i, j), 1);
    return m;
  }
  const Eigen::Quaterniond q(r);
  return rotation_from_quaternion(snap(q.w()), snap(q.x()), snap(q.y()), snap(q.z()));
}

int main(int argc, char** argv) {
  std::ifstream in(argv[1]);
  std::string line, kind_name;
  std::vector<std::size_t> free;
  chain<rational> robot(CASE_NAME);
  vec3 previous(rational(0), rational(0), rational(0));
  rigid_transform<rational> tool = rigid_transform<rational>::identity();
  vec3 direction = vec3::unit(2);
  int count = 0;
  while (std::getline(in, line)) {
    std::istringstream s(line);
    std::string word;
    s >> word;
    if (word == "kind") {
      s >> kind_name;
    } else if (word == "free") {
      std::size_t f;
      while (s >> f) free.push_back(f);
    } else if (word == "joint") {
      std::string type;
      double a[3], p[3];
      s >> type >> a[0] >> a[1] >> a[2] >> p[0] >> p[1] >> p[2];
      const vec3 point(snap(p[0]), snap(p[1]), snap(p[2]));
      const auto origin = rigid_transform<rational>::translation_only(point - previous);
      const std::string name = "j" + std::to_string(++count);
      if (type == "P") robot.add_joint(prismatic_joint<rational>(name, unit_axis(a), origin));
      else robot.add_joint(revolute_joint<rational>(name, unit_axis(a), origin));
      previous = point;
    } else if (word == "tool") {
      Eigen::Matrix3d r;
      double t[3];
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) s >> r(i, j);
      s >> t[0] >> t[1] >> t[2];
      tool = rigid_transform<rational>(rotation_near(r), vec3(snap(t[0]), snap(t[1]), snap(t[2])) - previous);
    } else if (word == "direction") {
      double d[3];
      s >> d[0] >> d[1] >> d[2];
      direction = unit_axis(d);
    }
  }
  robot.set_tool(tool);
  const int n = static_cast<int>(robot.joints().size());
  ik::ik_type kind = ik::ik_type::transform6d;
  for (int k = 0; k < 16; ++k)
    if (kind_name == ik::to_string(static_cast<ik::ik_type>(k))) kind = static_cast<ik::ik_type>(k);
  const auto arm = chain_cast<double>(robot);

#ifdef ROBOT_CPP
  if (::GetNumJoints() != n || ::GetNumFreeParameters() != static_cast<int>(free.size())) {
    std::printf("%s: IKFast's solver has %d joints and %d free, the arm %d and %zu\n", CASE_NAME, ::GetNumJoints(),
                ::GetNumFreeParameters(), n, free.size());
    return 1;
  }
#endif

  // The route the MoveIt plugin takes: six joints, held joints, or a kind.
  std::string why, route;
  std::optional<ik::six_joint_solver> six;
  std::optional<ik::redundant_solver> held;
  std::optional<ik::ik_solver> typed;
  if (kind == ik::ik_type::transform6d && free.empty()) {
    six = ik::six_joint_solver::build(robot, &why);
    if (six) route = six->description();
  } else if (kind == ik::ik_type::transform6d) {
    held = ik::redundant_solver::build(robot, free, &why);
    if (held) route = held->description();
  } else {
    ik::ik_type_options o;
    o.direction = direction;
    o.free_joints = free;
    typed = ik::ik_solver::build(robot, kind, &why, o);
    if (typed) {
      const auto& ts = typed->kernel();
      route = ts.flat.turns ? "closed form, as a planar arm"
              : ts.closed   ? "closed form, three turns and the virtual wrist"
              : ts.route == 2 ? "closed form, by subproblems"
                              : "padded and eliminated";
    }
  }
  if (!six && !held && !typed) {
    std::printf("%s: varietas refused: %s\n", CASE_NAME, why.c_str());
    return 1;
  }

  const vec local{direction[0].get_d(), direction[1].get_d(), direction[2].get_d()};
  std::mt19937 rng(13);
  std::uniform_real_distribution<double> angle(-pi, pi), slide(0.0, 0.3);
  const int trials = 2000;
  std::vector<double> t_ikfast, t_varietas;
  int ik_own = 0, va_own = 0, same = 0;
  std::size_t ik_total = 0, va_total = 0;
  double worst_ik = 0, worst_va = 0;
  std::vector<double> out(64 * n);
  const auto gap = [&](const std::vector<double>& x, const std::vector<double>& y) {
    double far = 0;
    for (int i = 0; i < n; ++i)
      far = std::max(far, robot.joints()[i].type == joint_type::prismatic ? std::abs(x[i] - y[i])
                                                                           : std::abs(std::remainder(x[i] - y[i], 2 * pi)));
    return far;
  };
  const auto contains = [&](const std::vector<std::vector<double>>& set, const std::vector<double>& x) {
    return std::any_of(set.begin(), set.end(), [&](const auto& y) { return gap(x, y) < 1e-4; });
  };
  for (int k = 0; k < trials; ++k) {
    std::vector<double> q(n);
    for (int i = 0; i < n; ++i) q[i] = robot.joints()[i].type == joint_type::prismatic ? slide(rng) : angle(rng);
    const pose at = pose_of(arm, q.data());
    const ik_target t = typed ? ik::ik_types_detail::target_at(typed->kernel(), q.data(), rng)
                              : target_of(ik::ik_type::transform6d, at, local, rng);
    std::vector<double> freev;
    for (std::size_t f : free) freev.push_back(q[f]);

    std::vector<std::vector<double>> a;
#ifdef ROBOT_CPP
    double tr[3] = {t.position[0], t.position[1], t.position[2]}, rot[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    if (kind == ik::ik_type::transform6d)
      for (int i = 0; i < 9; ++i) rot[i] = t.rotation[i];
    else if (kind == ik::ik_type::translation_direction5d || kind == ik::ik_type::ray4d || kind == ik::ik_type::direction3d)
      for (int i = 0; i < 3; ++i) rot[i] = t.direction[i];
    ikfast::IkSolutionList<IkReal> sols;
    const auto s0 = std::chrono::steady_clock::now();
    ::ComputeIk(tr, rot, freev.empty() ? nullptr : freev.data(), sols);
    t_ikfast.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count());
    for (std::size_t s = 0; s < sols.GetNumSolutions(); ++s) {
      const auto& sol = sols.GetSolution(s);
      std::vector<double> v(n), fv(sol.GetFree().size(), 0.0);
      sol.GetSolution(v.data(), fv.empty() ? nullptr : fv.data());
      if (!contains(a, v)) a.push_back(v);
    }
#else
    t_ikfast.push_back(0.0);
#endif

    const auto s1 = std::chrono::steady_clock::now();
    const int found = six     ? six->solve(t.position.data(), t.rotation.data(), out.data(), 64)
                      : held ? held->solve(freev.data(), t.position.data(), t.rotation.data(), out.data(), 64)
                             : typed->solve(t, freev.empty() ? nullptr : freev.data(), out.data(), 64);
    t_varietas.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s1).count());
    std::vector<std::vector<double>> b;
    for (int s = 0; s < found; ++s) b.emplace_back(&out[s * n], &out[s * n] + n);

    for (const auto& x : a) worst_ik = std::max(worst_ik, miss(kind, pose_of(arm, x.data()), local, t));
    for (const auto& x : b) worst_va = std::max(worst_va, miss(kind, pose_of(arm, x.data()), local, t));
    ik_own += contains(a, q);
    va_own += contains(b, q);
    ik_total += a.size();
    va_total += b.size();
    bool agree = a.size() == b.size();
    for (const auto& x : a) agree = agree && contains(b, x);
    same += agree;
  }
  std::sort(t_ikfast.begin(), t_ikfast.end());
  std::sort(t_varietas.begin(), t_varietas.end());
  std::printf("%s, %s, %d joints, %zu held; varietas: %s\n", CASE_NAME, kind_name.c_str(), n, free.size(), route.c_str());
#ifdef ROBOT_CPP
  std::printf("  IKFast    own configuration found %d, %.2f solutions a target, median %.1f us, 99th %.1f us, worst error %.1e\n",
              ik_own, double(ik_total) / trials, t_ikfast[trials / 2], t_ikfast[trials * 99 / 100], worst_ik);
#else
  std::printf("  IKFast    made no solver\n");
#endif
  std::printf("  varietas  own configuration found %d, %.2f solutions a target, median %.1f us, 99th %.1f us, worst error %.1e\n",
              va_own, double(va_total) / trials, t_varietas[trials / 2], t_varietas[trials * 99 / 100], worst_va);
#ifdef ROBOT_CPP
  std::printf("  the same solution set at %d of %d targets\n", same, trials);
#else
  (void)same;
#endif
}
