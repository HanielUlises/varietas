// Figure data export. Runs the same pipeline the tests run and writes what it
// computes in a form gnuplot can read, so that every figure in the README is a
// picture of the library's output rather than of an equation typed by hand.
//
// Not part of the distributed library: built by hand, against the headers.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "varietas/codegen/rational.hpp"
#include "varietas/core/order/grevlex.hpp"
#include "varietas/core/solve/spectral.hpp"
#include "varietas/core/quotient/quotient_basis.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rationalize.hpp"
#include "varietas/kinematics/singular.hpp"
#include "varietas/kinematics/workspace.hpp"

namespace {

using varietas::chain;
using varietas::grevlex;
using varietas::rational;
using varietas::revolute_joint;
using varietas::rigid_transform;
using varietas::vector3;

rational q(std::int64_t n, std::int64_t d = 1) { return varietas::make_rational(n, d); }

vector3<rational> point(std::int64_t x, std::int64_t y, std::int64_t z) {
  return vector3<rational>(q(x), q(y), q(z));
}

// A polynomial as a gnuplot arithmetic expression in the given variable names.
template <class Poly>
std::string as_expression(const Poly& p, const std::vector<std::string>& names) {
  if (p.is_zero()) {
    return "0";
  }
  std::string out;
  for (const auto& t : p.terms()) {
    const std::string coeff = t.coeff.get_str();
    const bool negative = !coeff.empty() && coeff.front() == '-';
    out += out.empty() ? (negative ? "-" : "") : (negative ? " - " : " + ");
    const std::string magnitude = negative ? coeff.substr(1) : coeff;

    std::string factors;
    for (std::size_t i = 0; i < names.size(); ++i) {
      const int e = t.mon[i];
      for (int k = 0; k < e; ++k) {
        factors += (factors.empty() ? "" : "*") + names[i];
      }
    }
    if (factors.empty()) {
      out += magnitude;
    } else if (magnitude == "1") {
      out += factors;
    } else {
      out += magnitude + "*" + factors;
    }
  }
  return out;
}

chain<rational> planar_two_link() {
  chain<rational> robot("planar_2r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>(
      "q2", vector3<rational>::unit(2),
      rigid_transform<rational>::translation_only(point(1, 0, 0))));
  robot.set_tool(rigid_transform<rational>::translation_only(point(1, 0, 0)));
  return robot;
}

chain<rational> torus_arm(std::int64_t offset) {
  chain<rational> robot("torus_2r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>(
      "q2", vector3<rational>::unit(1),
      rigid_transform<rational>::translation_only(point(offset, 0, 0))));
  robot.set_tool(rigid_transform<rational>::translation_only(point(1, 0, 0)));
  return robot;
}

// Trace the zero set of a relation in three variables as a closed surface.
//
// gnuplot's isosurface style fills its facets from neither fc nor the palette
// on the build here, so rather than fight it the surface is traced directly: at
// each point of a polar grid the real roots in z of the library's polynomial
// are found numerically, and the smallest and largest of them are the lower and
// upper sheets. Walking out along one sheet and back along the other closes the
// cross-section into a loop, so the result is an ordinary quadrilateral mesh
// that gnuplot shades and colours like any other surface.
template <class Relation>
void write_surface(const Relation& f, const std::string& path, double r_limit,
                   double z_limit) {
  struct dterm {
    double coeff;
    int ex, ey, ez;
  };
  std::vector<dterm> compiled;
  for (const auto& t : f.terms()) {
    compiled.push_back(dterm{t.coeff.get_d(), t.mon[0], t.mon[1], t.mon[2]});
  }
  const auto value = [&compiled](double x, double y, double z) {
    double acc = 0.0;
    for (const dterm& t : compiled) {
      double v = t.coeff;
      for (int i = 0; i < t.ex; ++i) v *= x;
      for (int i = 0; i < t.ey; ++i) v *= y;
      for (int i = 0; i < t.ez; ++i) v *= z;
      acc += v;
    }
    return acc;
  };

  // The real roots in z at a given (x, y), by sign change and bisection.
  const auto roots = [&](double x, double y, double& lo, double& hi) {
    const int steps = 600;
    bool found = false;
    double previous_z = -z_limit;
    double previous = value(x, y, previous_z);
    for (int i = 1; i <= steps; ++i) {
      const double z = -z_limit + 2.0 * z_limit * i / steps;
      const double current = value(x, y, z);
      if ((previous <= 0.0 && current >= 0.0) || (previous >= 0.0 && current <= 0.0)) {
        double a = previous_z, b = z;
        for (int k = 0; k < 60; ++k) {
          const double m = 0.5 * (a + b);
          if ((value(x, y, a) <= 0.0) == (value(x, y, m) <= 0.0)) {
            a = m;
          } else {
            b = m;
          }
        }
        const double root = 0.5 * (a + b);
        if (!found) {
          lo = hi = root;
          found = true;
        } else {
          lo = std::min(lo, root);
          hi = std::max(hi, root);
        }
      }
      previous_z = z;
      previous = current;
    }
    return found;
  };

  const int n_theta = 160;
  const int n_r = 60;

  std::ofstream surface(path);
  surface << "# closed cross-sections of the zero set, traced from the relation\n";
  for (int a = 0; a <= n_theta; ++a) {
    const double theta = 2.0 * M_PI * a / n_theta;
    const double ct = std::cos(theta), st = std::sin(theta);

    double r_min = -1.0, r_max = -1.0;
    for (int i = 0; i <= 1200; ++i) {
      const double r = r_limit * i / 1200;
      double lo, hi;
      if (roots(r * ct, r * st, lo, hi)) {
        if (r_min < 0.0) r_min = r;
        r_max = r;
      }
    }
    if (r_min < 0.0) continue;

    for (int i = 0; i <= n_r; ++i) {
      const double r = r_min + (r_max - r_min) * i / n_r;
      double lo = 0.0, hi = 0.0;
      roots(r * ct, r * st, lo, hi);
      surface << r * ct << " " << r * st << " " << hi << "\n";
    }
    for (int i = n_r; i >= 0; --i) {
      const double r = r_min + (r_max - r_min) * i / n_r;
      double lo = 0.0, hi = 0.0;
      roots(r * ct, r * st, lo, hi);
      surface << r * ct << " " << r * st << " " << lo << "\n";
    }
    surface << "\n";
  }
}

}  // namespace

int main() {
  const std::vector<std::string> xyz = {"x", "y", "z"};

  // Figure: the torus quartic, from workspace implicitization.
  {
    const auto relations = varietas::workspace_relations<4>(torus_arm(2));
    std::ofstream out("data/torus_relation.gp");
    out << "# workspace_relations<4> on the torus arm: " << relations.size()
        << " relation(s)\n";
    for (std::size_t i = 0; i < relations.size(); ++i) {
      out << "F" << i << "(x,y,z) = " << as_expression(relations[i], xyz) << "\n";
    }
    std::cout << "torus: " << relations.size() << " relation(s), degree "
              << int(relations.front().degree()) << "\n";
  }

  // The workspace surface of the torus arm, and of the pinched arm whose inner
  // circle has closed to a point.
  {
    write_surface(varietas::workspace_relations<4>(torus_arm(2)).front(),
                  "data/torus_surface.dat", 4.0, 2.5);
    write_surface(varietas::workspace_relations<4>(torus_arm(1)).front(),
                  "data/pinched_surface.dat", 3.0, 2.5);
    std::cout << "surfaces: torus and pinched torus traced\n";
  }

  // Figure: the singular image of the planar two-link arm, which is the
  // boundary of its annulus.
  {
    const auto relations = varietas::singular_workspace_relations<4>(
        planar_two_link(), varietas::position_rows());
    std::ofstream out("data/singular_planar_2r.gp");
    out << "# singular_workspace_relations<4> on the planar 2R arm: "
        << relations.size() << " relation(s)\n";
    for (std::size_t i = 0; i < relations.size(); ++i) {
      out << "S" << i << "(x,y,z) = " << as_expression(relations[i], xyz) << "\n";
    }
    std::cout << "singular image: " << relations.size() << " relation(s)\n";
    for (const auto& r : relations) {
      std::cout << "  " << as_expression(r, xyz) << "\n";
    }

    // The image drawn as the points that actually realise it. The arm is
    // singular where the elbow is straight or folded, so sweeping the shoulder
    // over those two branches and pushing each configuration through the
    // forward kinematics lands on the image by construction — and every point
    // is then checked against the relations, exactly, over the rationals.
    const chain<rational> robot = planar_two_link();
    const auto map = varietas::trigonometric_forward_kinematics<4, grevlex>(robot);

    std::ofstream points("data/singular_points.dat");
    points << "# tool positions at the singular configurations of the planar 2R arm\n";
    std::size_t checked = 0;
    double first_x = 0.0;
    double first_y = 0.0;
    for (const int elbow : {1, -1}) {
      // A rational point of the shoulder circle for each rational t, via
      // c = (1-t^2)/(1+t^2), s = 2t/(1+t^2): the sweep never leaves Q.
      for (int k = -400; k <= 400; ++k) {
        const rational t = q(k, 40);
        const rational d = rational(1) + t * t;
        const rational c1 = (rational(1) - t * t) / d;
        const rational s1 = (rational(2) * t) / d;

        const std::vector<rational> point = varietas::trigonometric_point<rational>(
            robot, {c1, q(elbow)}, {s1, q(0)});
        std::array<rational, 4> at{};
        for (std::size_t i = 0; i < 4; ++i) {
          at[i] = point[i];
        }
        const vector3<rational> tool = map.evaluate(at).translation();

        const std::array<rational, 3> pose = {tool[0], tool[1], tool[2]};
        for (const auto& r : relations) {
          if (!varietas::coefficient_traits<rational>::is_zero(r.evaluate(pose))) {
            std::cerr << "a singular tool position failed a relation\n";
            return 1;
          }
        }
        if (k == -400) {
          first_x = tool[0].get_d();
          first_y = tool[1].get_d();
        }
        ++checked;
        points << tool[0].get_d() << " " << tool[1].get_d() << " " << elbow << "\n";
      }
      // The half-angle sweep approaches q1 = pi without reaching it — the one
      // configuration the substitution sends to infinity — so it is appended
      // exactly, and the first point repeated, to close the branch.
      {
        const std::vector<rational> point = varietas::trigonometric_point<rational>(
            robot, {q(-1), q(elbow)}, {q(0), q(0)});
        std::array<rational, 4> at{};
        for (std::size_t i = 0; i < 4; ++i) {
          at[i] = point[i];
        }
        const vector3<rational> tool = map.evaluate(at).translation();
        points << tool[0].get_d() << " " << tool[1].get_d() << " " << elbow << "\n";
      }
      points << first_x << " " << first_y << " " << elbow << "\n";
      points << "\n\n";
    }
    std::cout << "  " << checked
              << " singular tool positions, each satisfying every relation exactly\n";
  }

  // Figure: the two elbow branches of the inverse kinematics.
  //
  // The pose is built by evaluating the rational map at a rational point, so
  // the whole problem stays in the exact field; the ideal is zero-dimensional
  // with dim_k A = 2, and the spectral solver returns both configurations. The
  // figure draws the arm in each of them.
  {
    const chain<rational> robot = planar_two_link();
    const auto map = varietas::rational_forward_kinematics<2, grevlex>(robot);

    const std::array<rational, 2> known = {q(1, 2), q(1, 3)};
    const vector3<rational> target = map.evaluate(known).translation();

    const auto generators =
        varietas::position_ideal_generators<2, grevlex>(robot, target);
    const varietas::ideal<rational, 2, grevlex> solutions(generators);
    if (!solutions.is_zero_dimensional()) {
      std::cerr << "the inverse kinematics ideal is not zero-dimensional\n";
      return 1;
    }
    const std::size_t certified = solutions.quotient().monomials.size();

    const auto solved = varietas::solve_zero_dimensional(solutions.basis());
    if (!solved.ok()) {
      std::cerr << "the solver failed\n";
      return 1;
    }
    const auto real = solved.real_points();

    std::ofstream arms("data/ik_branches.dat");
    arms << "# the arm drawn in each configuration the solver returned\n";
    for (const auto& t : real) {
      // t = tan(q/2), so the joint angles come back by the arctangent, and the
      // link endpoints are the shoulder, the elbow and the tool.
      const double q1 = 2.0 * std::atan(t[0]);
      const double q2 = 2.0 * std::atan(t[1]);
      arms << 0.0 << " " << 0.0 << "\n";
      arms << std::cos(q1) << " " << std::sin(q1) << "\n";
      arms << std::cos(q1) + std::cos(q1 + q2) << " "
           << std::sin(q1) + std::sin(q1 + q2) << "\n";
      arms << "\n\n";
    }

    std::ofstream mark("data/ik_target.dat");
    mark << "# the prescribed tool position\n";
    mark << target[0].get_d() << " " << target[1].get_d() << "\n";

    std::cout << "inverse kinematics: dim_k A = " << certified << ", "
              << real.size() << " real branch(es) recovered\n";
  }

  return 0;
}
