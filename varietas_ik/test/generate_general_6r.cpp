// Solvers by elimination, written at build time: a general arm, an arm of
// the Universal Robots shape with joint ranges, and an arm of the iiwa's shape
// with its third joint held. All are compiled into test_generated_general_6r,
// which holds them to the solvers in process.

#include <cstdio>
#include <fstream>
#include <string>

#include "varietas/ik/emit_general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"

#include "arms.hpp"
#include "ik_type_targets.hpp"

namespace {

bool write(const varietas::chain<varietas::rational>& robot, const std::string& name,
           const char* path) {
  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(robot, &why);
  if (!solver) {
    std::fprintf(stderr, "%s: %s\n", name.c_str(), why.c_str());
    return false;
  }
  varietas::codegen::emit_options options;
  options.name = name;
  options.source_note = "From the test arm " + robot.name() + ".";
  std::ofstream out(path);
  out << varietas::ik::emit_general_6r(*solver, options);
  return static_cast<bool>(out);
}

bool write_held(const varietas::chain<varietas::rational>& robot, std::size_t free_joint,
                const std::string& name, const char* path) {
  std::string why;
  const auto solver = varietas::ik::redundant_solver::build(robot, {free_joint}, &why);
  if (!solver) {
    std::fprintf(stderr, "%s: %s\n", name.c_str(), why.c_str());
    return false;
  }
  varietas::codegen::emit_options options;
  options.name = name;
  options.source_note = "From the test arm " + robot.name() + ", its third joint held.";
  std::ofstream out(path);
  out << varietas::ik::emit_general_6r(*solver, robot, options);
  return static_cast<bool>(out);
}

// The general arm cut to five joints, for a position and the direction of
// the tool's z axis: TranslationDirection5D.
varietas::chain<varietas::rational> five_joints() {
  const auto six = varietas_test::general_six();
  varietas::chain<varietas::rational> out("general_5r");
  for (std::size_t i = 0; i < 5; ++i) {
    out.add_joint(six.joints()[i]);
  }
  out.set_tool(six.tool());
  return out;
}

bool write_typed(const char* path) {
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(
      five_joints(), varietas::ik::ik_type::translation_direction5d, &why);
  if (!solver) {
    std::fprintf(stderr, "five_ik: %s\n", why.c_str());
    return false;
  }
  varietas::codegen::emit_options options;
  options.name = "five_ik";
  options.source_note = "From the general test arm cut to five joints, for TranslationDirection5D.";
  std::ofstream out(path);
  out << varietas::ik::emit_ik(*solver, five_joints(), options);
  return static_cast<bool>(out);
}

// A kind of target on an arm whose solver takes a closed form: Translation3D
// on three joints, by the quartic with a virtual wrist, and a Norm4D kind on
// a SCARA, as a planar arm.
bool write_closed_typed(const varietas::chain<varietas::rational>& robot, varietas::ik::ik_type type,
                        const varietas::vector3<varietas::rational>& direction, const std::string& name,
                        const char* path) {
  varietas::ik::ik_type_options o;
  o.direction = direction;
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(robot, type, &why, o);
  if (!solver) {
    std::fprintf(stderr, "%s: %s\n", name.c_str(), why.c_str());
    return false;
  }
  varietas::codegen::emit_options options;
  options.name = name;
  options.source_note = std::string("From the test arm ") + robot.name() + ", for " +
                        varietas::ik::to_string(type) + ".";
  std::ofstream out(path);
  out << varietas::ik::emit_ik(*solver, robot, options);
  return static_cast<bool>(out);
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 9) {
    std::fprintf(stderr,
                 "usage: %s <general header> <ur header> <iiwa header> <five header> <panda header>"
                 " <translation header> <scara header> <youbot header>\n",
                 argv[0]);
    return 2;
  }
  return write(varietas_test::general_six(), "general_ik", argv[1]) &&
                 write(varietas_test::ur_style_six_limited(), "ur_ik", argv[2]) &&
                 write_held(varietas_test::iiwa_shaped_seven(), 2, "iiwa_ik", argv[3]) &&
                 write_typed(argv[4]) &&
                 write_held(varietas_test::panda(), 6, "panda_ik", argv[5]) &&
                 write_closed_typed(ik_type_targets::first(varietas_test::general_six(), 3),
                                    varietas::ik::ik_type::translation3d,
                                    varietas::vector3<varietas::rational>::unit(2), "translation_ik", argv[6]) &&
                 write_closed_typed(ik_type_targets::scara({0, 1, 2}),
                                    varietas::ik::ik_type::translation_x_axis_angle_z_norm4d,
                                    varietas::vector3<varietas::rational>::unit(0), "scara_ik", argv[7]) &&
                 write_closed_typed(varietas_test::yaw_three_pitches_and_roll(),
                                    varietas::ik::ik_type::translation_direction5d,
                                    varietas::vector3<varietas::rational>::unit(2), "youbot_shape_ik", argv[8])
             ? 0
             : 1;
}
