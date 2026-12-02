// varietas beside IKFast's own generated solver, on the same arm. The varietas
// chain is rebuilt from IKFast's ComputeFk: each joint's axis and a point on it
// from the motion of one joint at a time, snapped to exact rationals.
#define IKFAST_HAS_LIBRARY
#define IKFAST_NO_MAIN
#include ROBOT_CPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>
#include <random>
#include <string>
#include <vector>
#include <Eigen/Dense>
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"

using namespace varietas;
using Mat = Eigen::Matrix3d;
using Vec = Eigen::Vector3d;

static rational snap(double v, long den = 10000) { return make_rational(std::lround(v * den), den); }

static void fk(const std::vector<double>& q, Vec& t, Mat& r) {
  double tr[3], rot[9];
  ::ComputeFk(q.data(), tr, rot);
  t = Vec(tr[0], tr[1], tr[2]);
  r << rot[0], rot[1], rot[2], rot[3], rot[4], rot[5], rot[6], rot[7], rot[8];
}

int main() {
  const int n = ::GetNumJoints();
  const int nfree = ::GetNumFreeParameters();
  std::vector<int> freeidx;
  for (int k = 0; k < nfree; ++k) freeidx.push_back(::GetFreeParameters()[k]);
  std::vector<double> zero(n, 0.0);
  Vec mt;
  Mat mr;
  fk(zero, mt, mr);
  chain<rational> robot("from_ikfast");
  vector3<rational> previous(rational(0), rational(0), rational(0));
  for (int i = 0; i < n; ++i) {
    std::vector<double> q = zero;
    // A joint that leaves the rotation as it was slides: its axis is the
    // direction a unit displacement moves the tool.
    q[i] = 0.5;
    Vec ts;
    Mat rs;
    fk(q, ts, rs);
    if ((rs - mr).cwiseAbs().maxCoeff() < 1e-12) {
      const Vec d = (ts - mt) / 0.5;
      const vector3<rational> axis(snap(d[0], 1), snap(d[1], 1), snap(d[2], 1));
      robot.add_joint(prismatic_joint<rational>("j" + std::to_string(i + 1), axis,
                                                rigid_transform<rational>::identity()));
      continue;
    }
    q[i] = M_PI / 2;
    Vec t;
    Mat r;
    fk(q, t, r);
    const Mat a = r * mr.transpose();  // the turn about joint i
    const Vec at = t - a * mt;
    Vec w(a(2, 1) - a(1, 2), a(0, 2) - a(2, 0), a(1, 0) - a(0, 1));
    w *= 0.5;  // sin(pi/2) = 1
    Vec p = (Mat::Identity() - a).completeOrthogonalDecomposition().solve(at);
    const vector3<rational> axis(snap(w[0], 1), snap(w[1], 1), snap(w[2], 1));
    // The point on the axis nearest the last joint's: a URDF's rounded
    // quarter turns tilt an axis slightly, and the point nearest the origin
    // then lands off the design's.
    const Vec u = w.normalized();
    const Vec last(previous[0].get_d(), previous[1].get_d(), previous[2].get_d());
    p += u * u.dot(last - p);
    const vector3<rational> point(snap(p[0]), snap(p[1]), snap(p[2]));
    robot.add_joint(revolute_joint<rational>("j" + std::to_string(i + 1), axis,
                                             rigid_transform<rational>::translation_only(point - previous)));
    previous = point;
  }
  matrix3<rational> m;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) m(i, j) = snap(mr(i, j), 1);
  robot.set_tool(rigid_transform<rational>(
      m, vector3<rational>(snap(mt[0]), snap(mt[1]), snap(mt[2])) - previous));
  const auto arm = chain_cast<double>(robot);

  std::mt19937 rng(7);
  std::uniform_real_distribution<double> ang(-M_PI, M_PI);
  double worst_fk = 0;
  for (int k = 0; k < 200; ++k) {
    std::vector<double> q(n);
    for (double& v : q) v = ang(rng);
    Vec t;
    Mat r;
    fk(q, t, r);
    const auto x = forward_kinematics(arm, q);
    for (int i = 0; i < 3; ++i) {
      worst_fk = std::max(worst_fk, std::abs(x.translation()[i] - t[i]));
      for (int j = 0; j < 3; ++j) worst_fk = std::max(worst_fk, std::abs(x.rotation()(i, j) - r(i, j)));
    }
  }
  std::printf("%s: %d joints, %d free; rebuilt chain matches ComputeFk to %.1e\n", ROBOT_NAME, n, nfree,
              worst_fk);

  std::string why;
  std::optional<ik::six_joint_solver> six;
  std::optional<ik::redundant_solver> held;
  if (nfree == 0)
    six = ik::six_joint_solver::build(robot, &why);
  else
    held = ik::redundant_solver::build(robot, std::vector<std::size_t>(freeidx.begin(), freeidx.end()), &why);
  if (!six && !held) {
    std::printf("varietas refused: %s\n", why.c_str());
    return 1;
  }
  std::printf("varietas route: %s\n", six ? six->description().c_str() : held->description().c_str());

  const int trials = 2000;
  std::vector<double> t_ikfast, t_varietas;
  int ik_own = 0, va_own = 0, same = 0;
  std::size_t ik_total = 0, va_total = 0;
  double worst_ik = 0, worst_va = 0;
  std::vector<double> out(64 * n);
  for (int k = 0; k < trials; ++k) {
    std::vector<double> q(n);
    for (double& v : q) v = ang(rng);
    Vec t;
    Mat r;
    fk(q, t, r);
    double tr[3] = {t[0], t[1], t[2]}, rot[9];
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) rot[3 * i + j] = r(i, j);
    std::vector<double> freev;
    for (int f : freeidx) freev.push_back(q[f]);

    ikfast::IkSolutionList<IkReal> sols;
    auto s0 = std::chrono::steady_clock::now();
    ::ComputeIk(tr, rot, freev.empty() ? nullptr : freev.data(), sols);
    t_ikfast.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s0).count());
    std::vector<std::vector<double>> a;
    for (std::size_t s = 0; s < sols.GetNumSolutions(); ++s) {
      std::vector<double> v(n), fv(sols.GetSolution(s).GetFree().size());
      sols.GetSolution(s).GetSolution(v.data(), fv.empty() ? nullptr : fv.data());
      a.push_back(v);
    }

    auto s1 = std::chrono::steady_clock::now();
    const int found =
        six ? six->solve(tr, rot, out.data(), 64) : held->solve(freev.data(), tr, rot, out.data(), 64);
    t_varietas.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - s1).count());
    std::vector<std::vector<double>> b;
    for (int s = 0; s < found; ++s) b.emplace_back(&out[s * n], &out[s * n] + n);

    // How far each answer's pose is from the target, by IKFast's own ComputeFk.
    const auto miss = [&](const std::vector<double>& x) {
      Vec tt;
      Mat rr;
      fk(x, tt, rr);
      return std::max((tt - t).cwiseAbs().maxCoeff(), (rr - r).cwiseAbs().maxCoeff());
    };
    for (const auto& x : a) worst_ik = std::max(worst_ik, miss(x));
    for (const auto& x : b) worst_va = std::max(worst_va, miss(x));
    const auto gap = [&](const std::vector<double>& x, const std::vector<double>& y) {
      double far = 0;
      for (int i = 0; i < n; ++i)
        far = std::max(far, robot.joints()[i].type == joint_type::prismatic ? std::abs(x[i] - y[i])
                                                                             : std::abs(std::remainder(x[i] - y[i], 2 * M_PI)));
      return far;
    };
    const auto contains = [&](const std::vector<std::vector<double>>& set, const std::vector<double>& x) {
      return std::any_of(set.begin(), set.end(), [&](const auto& y) { return gap(x, y) < 1e-4; });
    };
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
  std::printf("%d random poses:\n", trials);
  std::printf("  IKFast    own configuration found %d, %.2f solutions a pose, median %.1f us, 99th %.1f us, worst pose error %.1e\n",
              ik_own, double(ik_total) / trials, t_ikfast[trials / 2], t_ikfast[trials * 99 / 100], worst_ik);
  std::printf("  varietas  own configuration found %d, %.2f solutions a pose, median %.1f us, 99th %.1f us, worst pose error %.1e\n",
              va_own, double(va_total) / trials, t_varietas[trials / 2], t_varietas[trials * 99 / 100], worst_va);
  std::printf("  the same solution set at %d of %d poses\n", same, trials);
}
