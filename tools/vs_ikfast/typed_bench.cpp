// varietas beside IKFast on one of IKFast's kinds of target: the arm and kind
// of a case of typed_cases.hpp, IKFast's solver OpenRAVE generated for it
// (generate_typed.sh), and the same random targets asked of both. Each
// answer is measured by varietas's forward kinematics of the arm as built,
// over the rationals, against the target as its kind states it; IKFast reads
// the arm's numbers to a few digits, which its answers' error shows.
// Without ROBOT_CPP, for a case IKFast made no solver for, varietas alone.
#ifdef ROBOT_CPP
#define IKFAST_HAS_LIBRARY
#define IKFAST_NO_MAIN
#include ROBOT_CPP
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "typed_cases.hpp"

using namespace varietas;
using namespace ik_type_targets;

// The target as IKFast's ComputeIk reads it.
static void encode(ik_type type, const ik_target& t, double* tr, double* rot) {
  for (int i = 0; i < 3; ++i) tr[i] = t.position[i];
  for (int i = 0; i < 9; ++i) rot[i] = 0.0;
  switch (type) {
    case ik_type::transform6d:
    case ik_type::rotation3d:
      for (int i = 0; i < 9; ++i) rot[i] = t.rotation[i];
      break;
    case ik_type::direction3d:
    case ik_type::ray4d:
    case ik_type::translation_direction5d:
      for (int i = 0; i < 3; ++i) rot[i] = t.direction[i];
      break;
    case ik_type::translation_local_global6d:
      rot[0] = t.local_point[0];
      rot[4] = t.local_point[1];
      rot[8] = t.local_point[2];
      break;
    case ik_type::translation_xy_orientation3d:
      tr[2] = t.angle;
      rot[0] = t.angle;
      break;
    case ik_type::translation_x_axis_angle4d:
    case ik_type::translation_y_axis_angle4d:
    case ik_type::translation_z_axis_angle4d:
    case ik_type::translation_x_axis_angle_z_norm4d:
    case ik_type::translation_y_axis_angle_x_norm4d:
    case ik_type::translation_z_axis_angle_y_norm4d:
      rot[0] = t.angle;
      break;
    default:
      break;
  }
}

int main() {
  const auto cases = vs_ikfast::typed_cases();
  const auto it = std::find_if(cases.begin(), cases.end(), [](const auto& c) { return c.name == CASE_NAME; });
  if (it == cases.end()) {
    std::printf("no case %s\n", CASE_NAME);
    return 1;
  }
  const vs_ikfast::typed_case& c = *it;
  const chain<rational> robot = c.arm.fold_fixed_joints();
  const auto arm = chain_cast<double>(robot);
  const int n = static_cast<int>(robot.joints().size());
#ifdef ROBOT_CPP
  if (::GetNumJoints() != n || ::GetNumFreeParameters() != 0) {
    std::printf("%s: IKFast's solver has %d joints and %d free, the arm %d\n", CASE_NAME, ::GetNumJoints(),
                ::GetNumFreeParameters(), n);
    return 1;
  }
#endif
  ik::ik_type_options options;
  options.direction = c.direction;
  std::string why;
  const auto solver = ik::ik_solver::build(robot, c.type, &why, options);
  if (!solver) {
    std::printf("%s: varietas refused: %s\n", CASE_NAME, why.c_str());
    return 1;
  }
  const vec local{c.direction[0].get_d(), c.direction[1].get_d(), c.direction[2].get_d()};

  std::mt19937 rng(11);
  std::uniform_real_distribution<double> angle(-pi, pi), slide(-0.3, 0.3);
  const int trials = 2000;
  std::vector<double> t_ikfast, t_varietas;
  int ik_own = 0, va_own = 0, same = 0, ik_families = 0;
  std::size_t ik_total = 0, va_total = 0;
  double worst_ik = 0, worst_va = 0;
  const int capacity = static_cast<int>(solver->max_configurations());
  std::vector<double> out(capacity * n);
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
    const ik_target t = target_of(c.type, at, local, rng);
    double tr[3], rot[9];
    encode(c.type, t, tr, rot);

    std::vector<std::vector<double>> a;
#ifdef ROBOT_CPP
    ikfast::IkSolutionList<IkReal> sols;
    const auto s0 = std::chrono::steady_clock::now();
    ::ComputeIk(tr, rot, nullptr, sols);
    t_ikfast.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count());
    for (std::size_t s = 0; s < sols.GetNumSolutions(); ++s) {
      const auto& sol = sols.GetSolution(s);
      std::vector<double> v(n), fv(sol.GetFree().size(), 0.0);
      ik_families += fv.empty() ? 0 : 1;
      sol.GetSolution(v.data(), fv.empty() ? nullptr : fv.data());
      if (!contains(a, v)) a.push_back(v);
    }
#else
    t_ikfast.push_back(0.0);
    (void)tr;
    (void)rot;
#endif

    const auto s1 = std::chrono::steady_clock::now();
    const int found = solver->solve(t, nullptr, out.data(), capacity);
    t_varietas.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s1).count());
    std::vector<std::vector<double>> b;
    for (int s = 0; s < found; ++s) b.emplace_back(&out[s * n], &out[s * n] + n);

    for (const auto& x : a) worst_ik = std::max(worst_ik, miss(c.type, pose_of(arm, x.data()), local, t));
    for (const auto& x : b) worst_va = std::max(worst_va, miss(c.type, pose_of(arm, x.data()), local, t));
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
  std::printf("%s, %s, %d joints:\n", CASE_NAME, ik::to_string(c.type), n);
#ifndef ROBOT_CPP
  std::printf("  IKFast    made no solver\n");
  if (false)
#endif
  std::printf("  IKFast    own configuration found %d, %.2f solutions a target, median %.1f us, 99th %.1f us, worst error %.1e%s\n",
              ik_own, double(ik_total) / trials, t_ikfast[trials / 2], t_ikfast[trials * 99 / 100], worst_ik,
              ik_families ? (", " + std::to_string(ik_families) + " with a free parameter").c_str() : "");
  std::printf("  varietas  own configuration found %d, %.2f solutions a target, median %.1f us, 99th %.1f us, worst error %.1e\n",
              va_own, double(va_total) / trials, t_varietas[trials / 2], t_varietas[trials * 99 / 100], worst_va);
#ifdef ROBOT_CPP
  std::printf("  the same solution set at %d of %d targets\n", same, trials);
#else
  (void)same;
#endif
}
