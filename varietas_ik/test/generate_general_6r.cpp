// Solvers by elimination, written at build time: a general arm, an arm of
// the Universal Robots shape with joint ranges, and an arm of the iiwa's shape
// with its third joint held. All are compiled into test_generated_general_6r,
// which holds them to the solvers in process.

#include <cstdio>
#include <fstream>
#include <string>

#include "varietas/ik/emit_general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/redundant.hpp"

#include "arms.hpp"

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

}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) {
    std::fprintf(stderr, "usage: %s <general header> <ur header> <iiwa header>\n", argv[0]);
    return 2;
  }
  return write(varietas_test::general_six(), "general_ik", argv[1]) &&
                 write(varietas_test::ur_style_six_limited(), "ur_ik", argv[2]) &&
                 write_held(varietas_test::iiwa_shaped_seven(), 2, "iiwa_ik", argv[3])
             ? 0
             : 1;
}
