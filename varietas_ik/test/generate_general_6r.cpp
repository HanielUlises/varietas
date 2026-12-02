// Six-joint solvers by elimination, written at build time: a general arm,
// and an arm of the Universal Robots shape with joint ranges. Both are
// compiled into test_generated_general_6r, which holds them to the solver in
// process.

#include <cstdio>
#include <fstream>
#include <string>

#include "varietas/ik/emit_general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"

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

}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <general header> <ur header>\n", argv[0]);
    return 2;
  }
  return write(varietas_test::general_six(), "general_ik", argv[1]) &&
                 write(varietas_test::ur_style_six_limited(), "ur_ik", argv[2])
             ? 0
             : 1;
}
