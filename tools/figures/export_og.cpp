// Data for the social preview image (og.gp): every configuration of the
// six-joint arm of the Universal Robots shape at one full pose, drawn from the
// arm's own frames.
//
// The arm is varietas_urdf/test/data/ur_style_6r.urdf, which is also
// ur_style_six() in varietas_ik/test/arms.hpp; it is written out again here so
// that the exporter needs no test header and no URDF parser. The pose is that
// of one configuration pushed through the forward kinematics, and the solver
// is asked for everything that reaches it. Each answer is put back through the
// forward kinematics and checked against the pose before it is drawn.
//
// Not part of the distributed library: built by hand, against the headers.
// From the repository root:
//
//   g++ -std=c++17 -O2 -Ivarietas_core/include -Ivarietas_codegen/include \
//       -Ivarietas_kinematics/include -Ivarietas_ik/include -I/usr/include/eigen3 \
//       tools/figures/export_og.cpp -o tools/figures/export_og -lgmpxx -lgmp -lpthread
//   cd tools/figures && mkdir -p data && ./export_og && gnuplot og.gp
//
// Six angles on the command line replace the configuration the pose is made
// from, which is how this one was chosen.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "varietas/codegen/rational.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/evaluate.hpp"

namespace {

using varietas::chain;
using varietas::rational;
using varietas::revolute_joint;
using varietas::rigid_transform;
using varietas::vector3;

rational q(long n, long d = 1) { return varietas::make_rational(n, d); }

rigid_transform<rational> at(rational x, rational y, rational z) {
  return rigid_transform<rational>::translation_only(vector3<rational>(x, y, z));
}

// ur_style_6r.urdf: lengths in metres, as exact rationals.
chain<rational> ur_style_six() {
  chain<rational> robot("ur_style_6r");
  robot.add_joint(revolute_joint<rational>("u1", vector3<rational>::unit(2), at(q(0), q(0), q(89, 1000))));
  robot.add_joint(revolute_joint<rational>("u2", vector3<rational>::unit(1), at(q(0), q(17, 125), q(0))));
  robot.add_joint(revolute_joint<rational>("u3", vector3<rational>::unit(1), at(q(0), q(-3, 25), q(17, 40))));
  robot.add_joint(revolute_joint<rational>("u4", vector3<rational>::unit(1), at(q(0), q(0), q(49, 125))));
  robot.add_joint(revolute_joint<rational>("u5", vector3<rational>::unit(2), at(q(0), q(93, 1000), q(0))));
  robot.add_joint(revolute_joint<rational>("u6", vector3<rational>::unit(1), at(q(0), q(0), q(19, 200))));
  robot.set_tool(at(q(0), q(41, 500), q(0)));
  return robot;
}

using frame = rigid_transform<double>;

std::array<double, 3> apply(const frame& f, const vector3<double>& v) {
  const vector3<double> w = f.rotation() * v + f.translation();
  return {w[0], w[1], w[2]};
}

void put(std::ostream& out, const std::array<double, 3>& p) {
  out << p[0] << " " << p[1] << " " << p[2] << "\n";
}

}  // namespace

int main(int argc, char** argv) {
  // The configuration the pose is made from. Chosen by sampling for a pose
  // that all eight configurations reach, with none of them through the floor
  // the base stands on, the two shoulder angles within fifteen degrees of each
  // other so that all eight arms can be seen nearly flat from one side, and
  // their elbows and wrists well apart in that view.
  std::vector<double> known = {-2.8575, -0.767247, 1.42982, 1.68575, 0.12691, -2.23156};
  if (argc == 7) {
    for (int i = 0; i < 6; ++i) {
      known[i] = std::atof(argv[i + 1]);
    }
  }

  const chain<rational> exact = ur_style_six();
  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(exact, &why);
  if (!solver) {
    std::cerr << "no solver for the arm: " << why << "\n";
    return 1;
  }
  const chain<double> robot = varietas::chain_cast<double>(exact);

  const frame pose = varietas::forward_kinematics(robot, known);
  double position[3];
  double rotation[9];
  for (int i = 0; i < 3; ++i) {
    position[i] = pose.translation()[i];
    for (int j = 0; j < 3; ++j) {
      rotation[3 * i + j] = pose.rotation()(i, j);
    }
  }

  const int capacity = 16;
  std::vector<double> out(capacity * 6);
  const int found = solver->solve(position, rotation, out.data(), capacity);

  struct answer {
    std::vector<double> q;
    std::vector<frame> frames;
    int side = 0;   // which of the two shoulder angles
    int wrist = 0;  // sign of the middle wrist joint
    int elbow = 0;  // sign of the elbow
  };
  std::vector<answer> answers;
  double worst = 0.0;
  for (int k = 0; k < found; ++k) {
    answer a;
    a.q.assign(out.begin() + 6 * k, out.begin() + 6 * k + 6);
    a.frames = varietas::link_frames(robot, a.q);
    const frame& tip = a.frames.back();
    for (int i = 0; i < 3; ++i) {
      worst = std::max(worst, std::abs(tip.translation()[i] - position[i]));
      for (int j = 0; j < 3; ++j) {
        worst = std::max(worst, std::abs(tip.rotation()(i, j) - rotation[3 * i + j]));
      }
    }
    a.wrist = a.q[4] >= 0.0 ? 1 : 0;
    a.elbow = a.q[2] >= 0.0 ? 1 : 0;
    answers.push_back(a);
  }
  if (answers.empty() || worst > 1e-9) {
    std::cerr << "the solver's answers do not reach the pose (worst " << worst << ")\n";
    return 1;
  }

  // The two shoulder angles, told apart by the first answer's.
  for (answer& a : answers) {
    const double d = std::remainder(a.q[0] - answers.front().q[0], 2.0 * M_PI);
    a.side = std::abs(d) < 1e-6 ? 0 : 1;
  }
  std::stable_sort(answers.begin(), answers.end(), [](const answer& a, const answer& b) {
    return std::make_tuple(a.side, a.wrist, a.elbow) < std::make_tuple(b.side, b.wrist, b.elbow);
  });

  // Each link is drawn as the arm is built: from a joint, first along that
  // joint's own axis by the part of the next origin that lies on it, then the
  // rest of the way. On this arm only the upper arm turns a corner, at the
  // 120 mm step back from the shoulder.
  std::ofstream links("data/og_links.dat");
  std::ofstream joints("data/og_joints.dat");
  links << "# x y z, one block per configuration; columns 4-6: side wrist elbow\n";
  joints << "# the joint origins of each configuration\n";
  for (const answer& a : answers) {
    const std::size_t n = robot.joints().size();
    for (std::size_t i = 0; i <= n; ++i) {
      // frames[i] is the frame of link i (frames[0] the base); the origin of
      // joint i, or the tool for i == n, is placed relative to it.
      const frame& from = a.frames[i];
      const vector3<double> offset =
          i < n ? robot.joints()[i].origin.translation() : robot.tool().translation();
      vector3<double> along(0.0, 0.0, 0.0);
      if (i > 0) {
        const vector3<double>& axis = robot.joints()[i - 1].axis;
        along = (axis[0] * offset[0] + axis[1] * offset[1] + axis[2] * offset[2]) * axis;
      }
      const auto tag = [&](std::ostream& s) {
        s << " " << a.side << " " << a.wrist << " " << a.elbow << "\n";
      };
      const auto p0 = apply(from, vector3<double>(0.0, 0.0, 0.0));
      const auto p1 = apply(from, along);
      const auto p2 = apply(from, offset);
      links << p0[0] << " " << p0[1] << " " << p0[2];
      tag(links);
      links << p1[0] << " " << p1[1] << " " << p1[2];
      tag(links);
      links << p2[0] << " " << p2[1] << " " << p2[2];
      tag(links);
      if (i > 0) {
        put(joints, p0);
      }
    }
    links << "\n\n";
    joints << "\n\n";
  }

  // The pose itself: the tool point and its frame's axes.
  std::ofstream tool("data/og_tool.dat");
  tool << "# tool point, then x y z of its frame as dx dy dz\n";
  for (int c = 0; c < 3; ++c) {
    tool << position[0] << " " << position[1] << " " << position[2] << " "
         << rotation[0 + c] << " " << rotation[3 + c] << " " << rotation[6 + c] << "\n";
  }

  // The side the arms are seen from: square to the mean of their planes,
  // which on this arm are the vertical planes the shoulder angles turn to.
  {
    double c = 0.0, s = 0.0;
    for (const answer& a : answers) {
      c += std::cos(2.0 * a.q[0]);
      s += std::sin(2.0 * a.q[0]);
    }
    const double plane = 0.5 * std::atan2(s, c);
    std::ofstream view("data/og_view.gp");
    view << "# the azimuth, in degrees, square to the mean plane of the arms\n";
    view << "az = " << (plane + M_PI / 2.0) * 180.0 / M_PI << "\n";
  }

  std::cout << "og: " << found << " of " << solver->max_configurations()
            << " configurations at the pose, worst residual " << worst << "\n";
  for (const answer& a : answers) {
    std::cout << "  side " << a.side << " wrist " << a.wrist << " elbow " << a.elbow << ":";
    for (double v : a.q) {
      std::cout << " " << v;
    }
    std::cout << "\n";
  }
  return 0;
}
