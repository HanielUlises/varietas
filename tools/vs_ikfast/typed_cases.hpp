// The arms varietas's tests of IKFast's kinds of target use, one a kind, and
// the six-joint arm of no special shape: what export_openrave.cpp writes for
// OpenRAVE to generate IKFast's solvers from, and what typed_bench.cpp asks
// both of.
#ifndef VARIETAS_VS_IKFAST_TYPED_CASES_HPP
#define VARIETAS_VS_IKFAST_TYPED_CASES_HPP

#include <string>
#include <vector>

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace vs_ikfast {

using varietas::chain;
using varietas::rational;
using varietas::vector3;
using varietas::ik::ik_type;

struct typed_case {
  std::string name;  // also the IKFast iktype's name, lower case, after the colon
  ik_type type;
  chain<rational> arm;
  vector3<rational> direction;  // the tool's, in its frame
};

inline std::vector<typed_case> typed_cases() {
  using ik_type_targets::first;
  using ik_type_targets::scara;
  const auto z = vector3<rational>::unit(2);
  const auto x = vector3<rational>::unit(0);
  const auto g = varietas_test::general_six();
  return {
      {"general_6r", ik_type::transform6d, g, z},
      {"general_5r", ik_type::translation_direction5d, first(g, 5), z},
      {"general_4r_ray", ik_type::ray4d, first(g, 4), z},
      {"general_3r_translation", ik_type::translation3d, first(g, 3), z},
      {"general_3r_local_global", ik_type::translation_local_global6d, first(g, 3), z},
      {"general_3r_rotation", ik_type::rotation3d, first(g, 3), z},
      {"general_2r_direction", ik_type::direction3d, first(g, 2), z},
      {"general_2r_lookat", ik_type::lookat3d, first(g, 2), z},
      {"planar_2r", ik_type::translation_xy2d, varietas_test::planar_two_link(), z},
      // IKFast measures this kind's angle from the manipulator's direction,
      // varietas from the tool's x: the same when the direction is x.
      {"planar_3r", ik_type::translation_xy_orientation3d, varietas_test::planar_three_link(), x},
      {"general_4r_x_angle", ik_type::translation_x_axis_angle4d, first(g, 4), z},
      {"general_4r_y_angle", ik_type::translation_y_axis_angle4d, first(g, 4), z},
      {"general_4r_z_angle", ik_type::translation_z_axis_angle4d, first(g, 4), z},
      {"scara_z_up", ik_type::translation_x_axis_angle_z_norm4d, scara({0, 1, 2}), x},
      {"scara_x_up", ik_type::translation_y_axis_angle_x_norm4d, scara({1, 2, 0}), x},
      {"scara_y_up", ik_type::translation_z_axis_angle_y_norm4d, scara({2, 0, 1}), x},
  };
}

// IKFast's name for a kind, as OpenRAVE's IkParameterizationType spells it.
inline std::string ikfast_name(ik_type t) { return varietas::ik::to_string(t); }

}  // namespace vs_ikfast

#endif
