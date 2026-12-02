// IKFast's kinds of target, every one, on configurations chosen rather than
// drawn: every joint at a quarter turn, -1/4, 0, 1/4 or 1/2 of a turn, and every
// slide at -1/5, 0 or 1/5. A grid like this lands on the arms' singular
// configurations, a wrist or an elbow straight, a planar arm folded back on
// itself, that random configurations miss with probability one.
//
// At each configuration of the grid the claim is that the target it strikes is
// solved, some configuration is returned, and that every configuration
// returned strikes that target, by the library's own forward kinematics. The
// configuration itself need not come back: at a singular one the
// configurations reaching its target form a curve, and the solver returns
// points of it. How often it does come back is printed, not checked.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/ik_types.hpp"
#include "varietas/kinematics/evaluate.hpp"

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace {

using namespace ik_type_targets;

// The last n joints of an arm, the first of them at its own placement.
chain<rational> last(const chain<rational>& c, std::size_t n) {
  chain<rational> out(c.name() + "_last_" + std::to_string(n));
  for (std::size_t i = c.joints().size() - n; i < c.joints().size(); ++i) {
    out.add_joint(c.joints()[i]);
  }
  out.set_tool(c.tool());
  return out;
}

constexpr double quarter_turns[] = {-pi / 2, 0.0, pi / 2, pi};
constexpr double slides[] = {-0.2, 0.0, 0.2};

// How a configuration of the grid reads in a failure message: quarter turns
// for a revolute joint, the slide itself for a prismatic one.
std::string describe(const chain<double>& arm, const std::vector<double>& q) {
  std::string out = "(";
  for (std::size_t i = 0; i < q.size(); ++i) {
    char piece[32];
    if (arm.joints()[i].type == varietas::joint_type::prismatic) {
      std::snprintf(piece, sizeof piece, "%s%.1f", i ? ", " : "", q[i]);
    } else {
      std::snprintf(piece, sizeof piece, "%s%+d/4", i ? ", " : "", static_cast<int>(std::lround(q[i] / (pi / 2))));
    }
    out += piece;
  }
  return out + ")";
}

// `known_unsolved` is how many targets of the grid the solver is known to
// leave unsolved on this arm: a gap to close, not a claim, so the count may
// fall but must not rise.
void solves_on_grid(ik_type type, const chain<rational>& robot, const varietas::vector3<rational>& direction,
                    int known_unsolved = 0) {
  varietas::ik::ik_type_options options;
  options.direction = direction;
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(robot, type, &why, options);
  ASSERT_TRUE(solver) << varietas::ik::to_string(type) << " on " << robot.name() << ": " << why;
  const auto arm = varietas::chain_cast<double>(robot.fold_fixed_joints());
  const std::size_t n = solver->num_joints();
  const vec local{direction[0].get_d(), direction[1].get_d(), direction[2].get_d()};
  std::mt19937 random(5);
  std::vector<double> out(solver->max_configurations() * n);

  // Each joint's values, and an odometer over them.
  std::vector<std::vector<double>> values(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (arm.joints()[i].type == varietas::joint_type::prismatic) {
      values[i].assign(std::begin(slides), std::end(slides));
    } else {
      values[i].assign(std::begin(quarter_turns), std::end(quarter_turns));
    }
  }
  std::vector<std::size_t> digit(n, 0);

  int configurations = 0, unsolved = 0, astray = 0, recovered = 0;
  double worst = 0.0;
  std::string unsolved_at, first_astray;
  for (bool more = true; more;) {
    std::vector<double> q(n);
    for (std::size_t i = 0; i < n; ++i) {
      q[i] = values[i][digit[i]];
    }
    ++configurations;
    const pose at = pose_of(arm, q.data());
    const ik_target t = target_of(type, at, local, random);
    const int found = solver->solve(t, nullptr, out.data(), static_cast<int>(solver->max_configurations()));
    double nearest = 1e300, furthest_miss = 0.0;
    for (int k = 0; k < found; ++k) {
      double far = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        const double g = out[k * n + i] - q[i];
        far = std::max(far, std::abs(arm.joints()[i].type == varietas::joint_type::prismatic
                                         ? g
                                         : std::remainder(g, 2 * pi)));
      }
      nearest = std::min(nearest, far);
      furthest_miss = std::max(furthest_miss, miss(type, pose_of(arm, &out[k * n]), local, t));
    }
    worst = std::max(worst, furthest_miss);
    recovered += nearest < 1e-6 ? 1 : 0;
    if (found == 0 && unsolved++ < 20) {
      unsolved_at += " " + describe(arm, q);
    }
    if (furthest_miss > 1e-6) {
      if (astray++ == 0) {
        first_astray = describe(arm, q);
      }
    }
    // The next configuration of the grid.
    more = false;
    for (std::size_t i = 0; i < n && !more; ++i) {
      if (++digit[i] < values[i].size()) {
        more = true;
      } else {
        digit[i] = 0;
      }
    }
  }

  const std::string what = std::string(varietas::ik::to_string(type)) + " on " + robot.name();
  EXPECT_LE(unsolved, known_unsolved) << what << ": " << unsolved << " of " << configurations
                         << " targets unsolved, at (the first 20)" << unsolved_at;
  EXPECT_EQ(astray, 0) << what << ": " << astray << " of " << configurations
                       << " targets with a configuration returned that misses, the first at " << first_astray
                       << ", by up to " << worst;
  std::printf("%-30s %-24s %5d configurations, %5d recovered, worst miss %.1e\n",
              varietas::ik::to_string(type), robot.name().c_str(), configurations, recovered, worst);
}

const varietas::vector3<rational> z_dir = varietas::vector3<rational>::unit(2);
const varietas::vector3<rational> x_dir = varietas::vector3<rational>::unit(0);

using varietas_test::general_six;
using varietas_test::industrial_six;
using varietas_test::ur_style_six;

TEST(IkTypesGrid, Transform6D) {
  solves_on_grid(ik_type::transform6d, industrial_six(), z_dir);
  solves_on_grid(ik_type::transform6d, ur_style_six(), z_dir);
  solves_on_grid(ik_type::transform6d, general_six(), z_dir);
  solves_on_grid(ik_type::transform6d, varietas_test::stanford_arm(), z_dir);
}

TEST(IkTypesGrid, TranslationDirection5D) {
  solves_on_grid(ik_type::translation_direction5d, first(industrial_six(), 5), x_dir);
  // The elbow straight, q3 = 0, at 13 targets: solved only at a pose turned
  // about the tool's direction.
  solves_on_grid(ik_type::translation_direction5d, first(ur_style_six(), 5), z_dir);
  solves_on_grid(ik_type::translation_direction5d, first(general_six(), 5), z_dir);
}

TEST(IkTypesGrid, Ray4D) {
  solves_on_grid(ik_type::ray4d, first(industrial_six(), 4), z_dir);
  solves_on_grid(ik_type::ray4d, first(general_six(), 4), z_dir);
}

TEST(IkTypesGrid, Translation3D) {
  solves_on_grid(ik_type::translation3d, first(industrial_six(), 3), z_dir);
  solves_on_grid(ik_type::translation3d, first(general_six(), 3), z_dir);
  solves_on_grid(ik_type::translation3d, varietas_test::anthropomorphic_three_link(), z_dir);
}

TEST(IkTypesGrid, TranslationLocalGlobal6D) {
  solves_on_grid(ik_type::translation_local_global6d, first(industrial_six(), 3), z_dir);
  solves_on_grid(ik_type::translation_local_global6d, first(general_six(), 3), z_dir);
}

TEST(IkTypesGrid, Rotation3D) {
  // A spherical wrist, which a quarter turn of its middle joint locks.
  solves_on_grid(ik_type::rotation3d, last(industrial_six(), 3), z_dir);
  solves_on_grid(ik_type::rotation3d, last(ur_style_six(), 3), z_dir);
  solves_on_grid(ik_type::rotation3d, first(general_six(), 3), z_dir);
}

TEST(IkTypesGrid, Direction3D) {
  solves_on_grid(ik_type::direction3d, last(industrial_six(), 2), z_dir);
  solves_on_grid(ik_type::direction3d, last(industrial_six(), 2), x_dir);
  solves_on_grid(ik_type::direction3d, first(general_six(), 2), z_dir);
}

TEST(IkTypesGrid, Lookat3D) {
  solves_on_grid(ik_type::lookat3d, first(industrial_six(), 2), x_dir);
  solves_on_grid(ik_type::lookat3d, first(general_six(), 2), z_dir);
}

TEST(IkTypesGrid, TranslationXY2D) {
  // Straight and folded back on itself, where the folded arm's target is the
  // base, reached with the first joint anywhere.
  solves_on_grid(ik_type::translation_xy2d, varietas_test::planar_two_link(), z_dir);
}

TEST(IkTypesGrid, TranslationXYOrientation3D) {
  // The wrist centre at full reach with the last link folded back, q2 = 0 and
  // q3 a half turn, where the virtual turns' spurious configurations form a
  // curve: 4 targets solved only by the last resort's nudges.
  solves_on_grid(ik_type::translation_xy_orientation3d, varietas_test::planar_three_link(), z_dir);
}

TEST(IkTypesGrid, TranslationAxisAngle4D) {
  const auto industrial = first(industrial_six(), 4);
  solves_on_grid(ik_type::translation_x_axis_angle4d, industrial, z_dir);
  solves_on_grid(ik_type::translation_y_axis_angle4d, industrial, z_dir);
  // The tool's direction along z, a cone of angle 0 or a half turn, where the
  // padded arm is degenerate: 3 targets solved only from a nudged angle.
  solves_on_grid(ik_type::translation_z_axis_angle4d, industrial, z_dir);
  const auto general = first(general_six(), 4);
  solves_on_grid(ik_type::translation_x_axis_angle4d, general, z_dir);
  solves_on_grid(ik_type::translation_y_axis_angle4d, general, z_dir);
  solves_on_grid(ik_type::translation_z_axis_angle4d, general, z_dir);
}

TEST(IkTypesGrid, TranslationAxisAngleNorm4DOnScaras) {
  solves_on_grid(ik_type::translation_x_axis_angle_z_norm4d, scara({0, 1, 2}), x_dir);
  solves_on_grid(ik_type::translation_y_axis_angle_x_norm4d, scara({1, 2, 0}), x_dir);
  solves_on_grid(ik_type::translation_z_axis_angle_y_norm4d, scara({2, 0, 1}), x_dir);
}

}  // namespace
