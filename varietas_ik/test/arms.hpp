#ifndef VARIETAS_IK_TEST_ARMS_HPP
#define VARIETAS_IK_TEST_ARMS_HPP

#include <string>

#include "varietas/codegen/rational.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rigid_transform.hpp"

namespace varietas_test {

using varietas::chain;
using varietas::rational;
using varietas::prismatic_joint;
using varietas::revolute_joint;
using varietas::rigid_transform;
using varietas::vector3;

inline rational unit() { return rational(1); }
inline rational nil() { return rational(0); }

inline rigid_transform<rational> along_x(int length) {
  return rigid_transform<rational>::translation_only(
      vector3<rational>(rational(length), nil(), nil()));
}

// The planar two-link arm of unit links: the running example throughout the
// library, and the arm whose inverse kinematics is known without computing
// anything. Two elbow configurations for a reachable point, so dim_k A = 2 is
// the number the parametric solve has to return.
inline chain<rational> planar_two_link() {
  chain<rational> robot("planar_2r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(2), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

// The same arm with a third coplanar joint. Three joints against two position
// equations leaves a curve of configurations for each reachable point, which is
// what the bridge has to refuse rather than emit.
inline chain<rational> planar_three_link() {
  chain<rational> robot("planar_3r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(2), along_x(1)));
  robot.add_joint(revolute_joint<rational>("q3", vector3<rational>::unit(2), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

// A two-joint arm that genuinely leaves the z = 0 plane: the second axis is x
// and the tool offset is along y, so rotating the second joint swings the tool
// out of the plane. Asking for (x, y) alone would drop an equation that
// constrains the joints.
//
// The offset has to be off the second axis for this to be true. A tool offset
// along x would lie on that axis, rotation about it would move nothing, and the
// arm would stay planar after all, which is why the z = 0 check below is worth
// having rather than obvious.
inline chain<rational> out_of_plane_two_link() {
  chain<rational> robot("out_of_plane_2r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(0), along_x(1)));
  robot.set_tool(rigid_transform<rational>::translation_only(
      vector3<rational>(nil(), unit(), nil())));
  return robot;
}

// Two revolute joints about the same axis through the same point. Only their
// sum moves the tool, so the arm has two joints and one degree of freedom in
// the plane: the tool traces a circle, and every point on it is reached by a
// whole curve of configurations. Two unknowns and two equations, and still
// positive-dimensional, which is the case the dimension count has to catch and
// that no amount of counting generators would.
inline chain<rational> coincident_two_link() {
  chain<rational> robot("coincident_2r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.set_tool(along_x(1));
  return robot;
}

// The anthropomorphic arm: a base that yaws about z, then a shoulder and an
// elbow that both pitch about y. The textbook three-joint positioning arm, and
// the one whose solve over Q(x, y, z) first finished once the gcd was
// replaced. Its point here is that it decouples.
inline chain<rational> anthropomorphic_three_link() {
  chain<rational> robot("anthropomorphic_3r");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(1),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q3", vector3<rational>::unit(1), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

// The same arm with its base axis pointing the other way.
//
// Turning about -z is turning about z backwards, so the decomposition holds
// exactly as before and the reduced problem is identical. What changes is the
// sign of the base angle recovered from the arctangent, one character in the
// emitted wrapper, and the only thing in the decoupling that nothing else
// exercises.
inline chain<rational> anthropomorphic_reversed_base() {
  chain<rational> robot("anthropomorphic_3r_reversed");
  robot.add_joint(revolute_joint<rational>(
      "q1", vector3<rational>(nil(), nil(), rational(-1)),
      rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(1),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q3", vector3<rational>::unit(1), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

// The same arm on a pedestal. The base placement is a translation along the
// axis it turns about, so it commutes with that rotation and the decomposition
// still holds; it only moves the height the reduced problem is posed at.
inline chain<rational> anthropomorphic_on_a_pedestal() {
  chain<rational> robot("anthropomorphic_3r_pedestal");
  robot.add_joint(revolute_joint<rational>(
      "q1", vector3<rational>::unit(2),
      rigid_transform<rational>::translation_only(
          vector3<rational>(nil(), nil(), rational(2)))));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(1),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q3", vector3<rational>::unit(1), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

// The same arm with its base shifted sideways, off its own axis. The placement
// no longer commutes with the rotation, the axis itself is carried around, and
// there is no fixed plane to sweep.
inline chain<rational> anthropomorphic_off_axis() {
  chain<rational> robot("anthropomorphic_3r_offset");
  robot.add_joint(revolute_joint<rational>("q1", vector3<rational>::unit(2), along_x(1)));
  robot.add_joint(revolute_joint<rational>("q2", vector3<rational>::unit(1),
                                           rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("q3", vector3<rational>::unit(1), along_x(1)));
  robot.set_tool(along_x(1));
  return robot;
}

inline rigid_transform<rational> at(rational x, rational y, rational z) {
  return rigid_transform<rational>::translation_only(vector3<rational>(x, y, z));
}

// A six-joint arm of the usual industrial shape: a base turning about z, a
// shoulder displaced 25 mm from the base axis and 400 mm up, an upper arm of
// 455 mm and a forearm of 420 mm with a 35 mm offset, all pitching about y,
// and a wrist rolling about x, pitching about y and rolling about x again,
// its three axes meeting in one point 80 mm short of the flange. The
// dimensions are those of a common six-kilogram arm; nothing depends on them
// beyond their being rationals.
inline chain<rational> industrial_six() {
  const auto I = rigid_transform<rational>::identity();
  chain<rational> robot("industrial_6r");
  robot.add_joint(revolute_joint<rational>("a1", vector3<rational>::unit(2), I));
  robot.add_joint(revolute_joint<rational>("a2", vector3<rational>::unit(1),
                                           at(rational(1, 40), nil(), rational(2, 5))));
  robot.add_joint(revolute_joint<rational>("a3", vector3<rational>::unit(1),
                                           at(nil(), nil(), rational(91, 200))));
  robot.add_joint(revolute_joint<rational>("a4", vector3<rational>::unit(0),
                                           at(rational(21, 50), nil(), rational(7, 200))));
  robot.add_joint(revolute_joint<rational>("a5", vector3<rational>::unit(1), I));
  robot.add_joint(revolute_joint<rational>("a6", vector3<rational>::unit(0), I));
  robot.set_tool(at(rational(2, 25), nil(), nil()));
  return robot;
}

// The same arm with the joint ranges of its description, so that the solvers'
// limit handling has ranges to respect, two of them narrower than a turn on
// one side and one wider than a turn.
inline chain<rational> industrial_six_limited() {
  const chain<rational> free = industrial_six();
  const double lower[6] = {-2.97, -3.32, -2.09, -3.23, -2.09, -6.11};
  const double upper[6] = {2.97, 0.79, 2.72, 3.23, 2.09, 6.11};
  chain<rational> robot("industrial_6r_limited");
  for (std::size_t i = 0; i < free.joints().size(); ++i) {
    auto j = free.joints()[i];
    j.has_limits = true;
    j.lower = lower[i];
    j.upper = upper[i];
    robot.add_joint(j);
  }
  robot.set_tool(free.tool());
  return robot;
}

// A wrist whose axes meet but are not orthogonal, on an arm whose base is
// displaced off its own axis, so that nothing about it is the textbook case:
// the decoupling refuses the arm, and the wrist's rotation has to be split
// along three skew directions through one point.
inline chain<rational> skewed_wrist_six() {
  const auto I = rigid_transform<rational>::identity();
  chain<rational> robot("skewed_wrist_6r");
  robot.add_joint(revolute_joint<rational>("j1", vector3<rational>::unit(2),
                                           at(rational(1, 10), nil(), nil())));
  robot.add_joint(revolute_joint<rational>("j2", vector3<rational>::unit(1),
                                           at(nil(), nil(), rational(1, 2))));
  robot.add_joint(revolute_joint<rational>("j3", vector3<rational>::unit(1),
                                           at(nil(), nil(), rational(3, 5))));
  robot.add_joint(revolute_joint<rational>("j4", vector3<rational>::unit(0),
                                           at(rational(1, 2), nil(), rational(1, 10))));
  robot.add_joint(revolute_joint<rational>(
      "j5", vector3<rational>(nil(), rational(3, 5), rational(4, 5)), I));
  robot.add_joint(revolute_joint<rational>(
      "j6", vector3<rational>(rational(2, 3), rational(1, 3), rational(2, 3)), I));
  robot.set_tool(at(rational(1, 10), rational(1, 20), nil()));
  return robot;
}

// The same arm with its last axis moved a centimetre off the wrist centre, so
// that the three wrist axes no longer meet: the decomposition must refuse it.
inline chain<rational> broken_wrist_six() {
  chain<rational> robot = industrial_six();
  chain<rational> moved("broken_wrist_6r");
  for (std::size_t i = 0; i < robot.joints().size(); ++i) {
    auto j = robot.joints()[i];
    if (i == 5) {
      j.origin = at(nil(), rational(1, 100), nil());
    }
    moved.add_joint(j);
  }
  moved.set_tool(robot.tool());
  return moved;
}

// A six-joint arm of no special shape: no two axes parallel, no three meeting,
// axes along rational directions that are not coordinate ones, and one
// placement that turns its frame. Nothing splits it, and at a general pose it
// has sixteen configurations, the most a six-joint arm can have.
inline chain<rational> general_six() {
  const auto I = rigid_transform<rational>::identity();
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> robot("general_6r");
  robot.add_joint(revolute_joint<rational>("g1", vector3<rational>::unit(2), I));
  robot.add_joint(revolute_joint<rational>("g2", vector3<rational>(r(2, 7), r(3, 7), r(6, 7)),
                                           at(r(1, 10), nil(), r(2, 5))));
  robot.add_joint(revolute_joint<rational>(
      "g3", vector3<rational>(nil(), r(3, 5), r(4, 5)),
      rigid_transform<rational>(varietas::rotation_from_quaternion(unit(), r(1, 2), nil(), r(1, 3)),
                                vector3<rational>(r(1, 20), r(1, 10), r(9, 20)))));
  robot.add_joint(revolute_joint<rational>("g4", vector3<rational>(r(4, 9), r(1, 9), r(8, 9)),
                                           at(r(2, 5), r(-1, 20), r(1, 25))));
  robot.add_joint(revolute_joint<rational>("g5", vector3<rational>(r(3, 13), r(4, 13), r(12, 13)),
                                           at(r(1, 50), r(3, 50), r(1, 10))));
  robot.add_joint(revolute_joint<rational>("g6", vector3<rational>(r(2, 3), r(-1, 3), r(2, 3)),
                                           at(r(1, 25), r(1, 20), r(1, 40))));
  robot.set_tool(at(r(1, 20), nil(), r(1, 10)));
  return robot;
}

// The general arm's first three joints with a spherical wrist after them,
// whose axes are skew to every other: no shoulder pair and no parallel axes,
// so its arm is placed by Pieper's quartic.
inline chain<rational> wrist_on(const chain<rational>& three, const std::string& name) {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  const auto I = rigid_transform<rational>::identity();
  chain<rational> robot(name);
  for (std::size_t i = 0; i < 3; ++i) {
    robot.add_joint(three.joints()[i]);
  }
  robot.add_joint(revolute_joint<rational>("w1", vector3<rational>(r(1, 3), r(2, 3), r(2, 3)),
                                           at(r(3, 10), r(1, 20), r(1, 10))));
  robot.add_joint(revolute_joint<rational>("w2", vector3<rational>(r(2, 7), r(-6, 7), r(3, 7)), I));
  robot.add_joint(revolute_joint<rational>("w3", vector3<rational>(nil(), r(3, 5), r(4, 5)), I));
  robot.set_tool(at(r(1, 20), nil(), r(1, 10)));
  return robot;
}

inline chain<rational> general_three_and_wrist() { return wrist_on(general_six(), "general_3r_wrist"); }

// Its first two axes parallel and the third skew to them: the quartic's
// equation of degree one in the third angle.
inline chain<rational> parallel_first_pair_and_wrist() {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> three("p");
  three.add_joint(revolute_joint<rational>("a", vector3<rational>::unit(2), rigid_transform<rational>::identity()));
  three.add_joint(revolute_joint<rational>("b", vector3<rational>::unit(2), at(r(2, 5), r(1, 10), r(1, 5))));
  three.add_joint(revolute_joint<rational>("c", vector3<rational>(r(2, 3), r(1, 3), r(2, 3)),
                                           at(r(3, 10), r(-1, 10), r(1, 10))));
  return wrist_on(three, "parallel_first_pair_wrist");
}

// The PR2's arm on its torso with its shoulder lift and upper arm roll held,
// in round numbers: a slide up the axis the shoulder pans about, an elbow
// offset from it, and a spherical wrist. Its closed form takes the slide.
inline chain<rational> slide_pan_and_wrist() {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  const auto I = rigid_transform<rational>::identity();
  chain<rational> robot("slide_pan_wrist");
  robot.add_joint(prismatic_joint<rational>("torso", vector3<rational>::unit(2), at(r(-1, 20), nil(), r(3, 4))));
  robot.add_joint(revolute_joint<rational>("pan", vector3<rational>::unit(2), at(r(1, 20), r(-1, 5), nil())));
  robot.add_joint(revolute_joint<rational>("elbow", vector3<rational>::unit(1), at(r(2, 5), nil(), r(1, 10))));
  robot.add_joint(revolute_joint<rational>("roll", vector3<rational>::unit(0), at(r(1, 3), nil(), nil())));
  robot.add_joint(revolute_joint<rational>("flex", vector3<rational>::unit(1), I));
  robot.add_joint(revolute_joint<rational>("twist", vector3<rational>::unit(0), I));
  robot.set_tool(at(r(1, 10), nil(), nil()));
  return robot;
}

// A five-joint arm of the youBot's shape: a base about z, three parallel
// axes across it, a roll about the last link, and a tool a millimetre off the
// roll's axis pointing across it. Asked for a position and a direction, its
// padded six have three parallel axes and a fifth and sixth that do not meet.
inline chain<rational> yaw_three_pitches_and_roll() {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> robot("yaw_pitches_roll_5r");
  robot.add_joint(revolute_joint<rational>("yaw", vector3<rational>::unit(2), rigid_transform<rational>::identity()));
  robot.add_joint(revolute_joint<rational>("p1", vector3<rational>::unit(0), at(nil(), r(3, 100), r(1, 5))));
  robot.add_joint(revolute_joint<rational>("p2", vector3<rational>::unit(0), at(nil(), nil(), r(31, 200))));
  robot.add_joint(revolute_joint<rational>("p3", vector3<rational>::unit(0), at(nil(), nil(), r(27, 200))));
  robot.add_joint(revolute_joint<rational>("roll", vector3<rational>::unit(2), at(nil(), nil(), r(13, 100))));
  varietas::matrix3<rational> across;
  across(0, 0) = unit();
  across(1, 2) = rational(-1);
  across(2, 1) = unit();
  robot.set_tool(rigid_transform<rational>(across, vector3<rational>(r(1, 1000), nil(), r(1, 25))));
  return robot;
}

// An arm of the shape Universal Robots build: a base about z, then shoulder,
// elbow and first wrist joint about three parallel axes, then a wrist about z
// and a last joint about y, each axis offset from the last so that no three
// meet. Nothing splits it at a wrist centre, and it has eight configurations.
// The lengths are those of a common five-kilogram arm.
inline chain<rational> ur_style_six() {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> robot("ur_style_6r");
  robot.add_joint(revolute_joint<rational>("u1", vector3<rational>::unit(2), at(nil(), nil(), r(89, 1000))));
  robot.add_joint(revolute_joint<rational>("u2", vector3<rational>::unit(1), at(nil(), r(17, 125), nil())));
  robot.add_joint(revolute_joint<rational>("u3", vector3<rational>::unit(1), at(nil(), r(-3, 25), r(17, 40))));
  robot.add_joint(revolute_joint<rational>("u4", vector3<rational>::unit(1), at(nil(), nil(), r(49, 125))));
  robot.add_joint(revolute_joint<rational>("u5", vector3<rational>::unit(2), at(nil(), r(93, 1000), nil())));
  robot.add_joint(revolute_joint<rational>("u6", vector3<rational>::unit(1), at(nil(), nil(), r(19, 200))));
  robot.set_tool(at(nil(), r(41, 500), nil()));
  return robot;
}

// The same arm with ranges: the shoulder within a turn either way, the elbow
// within half of one, and the wrist joints within a turn, so that the
// limits a header carries are exercised on an arm without a wrist centre.
inline chain<rational> ur_style_six_limited() {
  const chain<rational> free = ur_style_six();
  const double lower[6] = {-6.28, -6.28, -3.14, -6.28, -6.28, -6.28};
  const double upper[6] = {6.28, 0.5, 3.14, 6.28, 6.28, 6.28};
  chain<rational> robot("ur_style_6r_limited");
  for (std::size_t i = 0; i < free.joints().size(); ++i) {
    auto j = free.joints()[i];
    j.has_limits = true;
    j.lower = lower[i];
    j.upper = upper[i];
    robot.add_joint(j);
  }
  robot.set_tool(free.tool());
  return robot;
}

// A seven-joint arm of the KUKA iiwa's shape: a shoulder of two axes meeting,
// an upper arm turning about itself, an elbow, a forearm turning about itself,
// and a wrist of two more, the last three meeting, with the lengths of the
// fourteen-kilogram arm. Redundant: it reaches a pose along a curve, and with
// its third joint held, the turn of the upper arm, it is an arm of six.
inline chain<rational> iiwa_shaped_seven() {
  const auto I = rigid_transform<rational>::identity();
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  const vector3<rational> minus_y(nil(), rational(-1), nil());
  chain<rational> robot("iiwa_shaped_7r");
  robot.add_joint(revolute_joint<rational>("i1", vector3<rational>::unit(2), I));
  robot.add_joint(revolute_joint<rational>("i2", vector3<rational>::unit(1), at(nil(), nil(), r(9, 25))));
  robot.add_joint(revolute_joint<rational>("i3", vector3<rational>::unit(2), I));
  robot.add_joint(revolute_joint<rational>("i4", minus_y, at(nil(), nil(), r(21, 50))));
  robot.add_joint(revolute_joint<rational>("i5", vector3<rational>::unit(2), I));
  robot.add_joint(revolute_joint<rational>("i6", vector3<rational>::unit(1), at(nil(), nil(), r(2, 5))));
  robot.add_joint(revolute_joint<rational>("i7", vector3<rational>::unit(2), I));
  robot.set_tool(at(nil(), nil(), r(63, 500)));
  return robot;
}

// The general arm with a seventh joint in the middle, about a direction of its
// own, so that holding any one joint leaves an arm of no special shape.
inline chain<rational> general_seven() {
  const chain<rational> six = general_six();
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> robot("general_7r");
  for (std::size_t i = 0; i < six.joints().size(); ++i) {
    robot.add_joint(six.joints()[i]);
    if (i == 2) {
      robot.add_joint(revolute_joint<rational>("g3b", vector3<rational>(r(6, 7), r(-2, 7), r(3, 7)),
                                               at(r(1, 20), r(1, 10), r(3, 20))));
    }
  }
  robot.set_tool(six.tool());
  return robot;
}

// The Stanford arm: a base about z, a shoulder about y offset from it, a boom
// that slides, and a spherical wrist at the boom's end. Two revolute joints
// and a prismatic one place the wrist centre.
inline chain<rational> stanford_arm() {
  const auto I = rigid_transform<rational>::identity();
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  chain<rational> robot("stanford_rrprrr");
  robot.add_joint(revolute_joint<rational>("s1", vector3<rational>::unit(2), at(nil(), nil(), r(2, 5))));
  robot.add_joint(revolute_joint<rational>("s2", vector3<rational>::unit(1), at(nil(), r(3, 20), nil())));
  robot.add_joint(prismatic_joint<rational>("s3", vector3<rational>::unit(0), at(r(1, 5), nil(), nil())));
  robot.add_joint(revolute_joint<rational>("s4", vector3<rational>::unit(0), I));
  robot.add_joint(revolute_joint<rational>("s5", vector3<rational>::unit(1), I));
  robot.add_joint(revolute_joint<rational>("s6", vector3<rational>::unit(0), I));
  robot.set_tool(at(r(1, 10), nil(), nil()));
  return robot;
}

// The general arm with its third joint sliding along its skew axis instead of
// turning about it.
inline chain<rational> general_prismatic_six() {
  const chain<rational> six = general_six();
  chain<rational> robot("general_rrprrr");
  for (std::size_t i = 0; i < six.joints().size(); ++i) {
    auto j = six.joints()[i];
    if (i == 2) {
      j.type = varietas::joint_type::prismatic;
    }
    robot.add_joint(j);
  }
  robot.set_tool(six.tool());
  return robot;
}

// The Franka Panda, from its published modified Denavit-Hartenberg
// parameters: seven joints about z, each placed by a quarter turn about x and
// offsets of 82.5 and 88 mm that keep its shoulder, elbow and wrist from any
// shape with a closed form here. With its last joint held, as IKFast holds it,
// it is an arm of six for the elimination, and its shoulder's two axes meet,
// so its configurations come in pairs that share angles.
inline chain<rational> panda() {
  const auto r = [](long n, long d) { return varietas::make_rational(n, d); };
  const rational a[7] = {nil(), nil(), nil(), r(33, 400), r(-33, 400), nil(), r(11, 125)};
  const rational d[7] = {r(333, 1000), nil(), r(79, 250), nil(), r(48, 125), nil(), nil()};
  const int alpha[7] = {0, -1, 1, 1, -1, 1, 1};
  chain<rational> robot("panda");
  for (int i = 0; i < 7; ++i) {
    varietas::matrix3<rational> rx = varietas::matrix3<rational>::identity();
    if (alpha[i] != 0) {
      rx(1, 1) = nil();
      rx(2, 2) = nil();
      rx(1, 2) = rational(-alpha[i]);
      rx(2, 1) = rational(alpha[i]);
    }
    const vector3<rational> t = vector3<rational>(a[i], nil(), nil()) + rx * vector3<rational>(nil(), nil(), d[i]);
    robot.add_joint(revolute_joint<rational>("p" + std::to_string(i + 1), vector3<rational>::unit(2),
                                             rigid_transform<rational>(rx, t)));
  }
  robot.set_tool(at(nil(), nil(), r(107, 1000)));
  return robot;
}

}  // namespace varietas_test

#endif
