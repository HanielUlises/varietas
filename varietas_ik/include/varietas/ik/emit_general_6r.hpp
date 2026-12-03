#ifndef VARIETAS_IK_EMIT_GENERAL_6R_HPP
#define VARIETAS_IK_EMIT_GENERAL_6R_HPP

#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

#include "varietas/codegen/emit.hpp"
#include "varietas/core/config.hpp"
#include "varietas/ik/emit_decoupled.hpp"
#include "varietas/ik/general_6r_kernel.hpp"
#include "varietas/ik/general_6r_kernel_source.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"

// A header for a six-joint arm solved by elimination.
//
// The header carries the run-time kernel itself, its text as it is in
// varietas/ik/general_6r_kernel.hpp, include guard and all, followed by a
// struct holding the arm and its cuts in doubles. So it compiles with Eigen
// alone; two such headers, or one beside the library's own kernel, share one
// copy of it; and the struct does exactly what the solver in process does,
// from exactly the same numbers, which are written so that they read back as
// the same doubles. The tests hold the two to identical answers.
namespace varietas {
namespace ik {

namespace detail {

template <std::size_t N>
std::string double_array(const std::array<double, N>& values) {
  std::ostringstream out;
  out << "{{";
  for (std::size_t i = 0; i < N; ++i) {
    out << double_literal(values[i]) << (i + 1 < N ? ", " : "");
    if (i + 1 < N && i % 6 == 5) {
      out << "\n      ";
    }
  }
  out << "}}";
  return out.str();
}

// Statements assigning the six-joint data `d` to the variable `name`.
inline std::string data_statements(const six_r_kernel::data& d, const std::string& name) {
  std::ostringstream out;
  for (std::size_t i = 0; i < 6; ++i) {
    out << "    " << name << ".rotation[" << i << "] = " << double_array(d.rotation[i]) << ";\n"
        << "    " << name << ".translation[" << i << "] = " << double_array(d.translation[i]) << ";\n"
        << "    " << name << ".axis[" << i << "] = " << double_array(d.axis[i]) << ";\n";
  }
  out << "    " << name << ".tool_rotation = " << double_array(d.tool_rotation) << ";\n"
      << "    " << name << ".tool_translation = " << double_array(d.tool_translation) << ";\n";
  for (std::size_t i = 0; i < 6; ++i) {
    if (d.prismatic[i]) {
      out << "    " << name << ".prismatic[" << i << "] = true;\n";
    }
  }
  for (int c = 0; c < d.cut_count; ++c) {
    const six_r_kernel::cut& cut = d.cuts[c];
    const std::string at = "    " + name + ".cuts[" + std::to_string(c) + "].";
    out << at << "exact = " << (cut.exact ? "true" : "false") << ";\n"
        << at << "reversed = " << (cut.reversed ? "true" : "false") << ";\n"
        << at << "stripped = " << cut.stripped << ";\n"
        << at << "kept = {{" << cut.kept[0] << ", " << cut.kept[1] << ", " << cut.kept[2]
        << "}};\n"
        << at << "rhs = {{" << cut.rhs[0] << ", " << cut.rhs[1] << "}};\n"
        << at << "lhs = " << double_array(cut.lhs) << ";\n";
  }
  out << "    " << name << ".cut_count = " << d.cut_count << ";\n";
  return out.str();
}

// Statements assigning the held arm `h` to the variable `name`.
inline std::string held_statements(const six_r_kernel::held_arm& h, const std::string& name) {
  std::ostringstream out;
  out << "    " << name << ".joints = " << h.joints << ";\n"
      << "    " << name << ".free_count = " << h.free_count << ";\n";
  for (int f = 0; f < h.free_count; ++f) {
    out << "    " << name << ".free[" << f << "] = " << h.free[f] << ";\n";
  }
  for (int i = 0; i < h.joints; ++i) {
    out << "    " << name << ".rotation[" << i << "] = " << double_array(h.rotation[i]) << ";\n"
        << "    " << name << ".translation[" << i << "] = " << double_array(h.translation[i]) << ";\n"
        << "    " << name << ".axis[" << i << "] = " << double_array(h.axis[i]) << ";\n";
    if (h.prismatic[i]) {
      out << "    " << name << ".prismatic[" << i << "] = true;\n";
    }
  }
  out << "    " << name << ".tool_rotation = " << double_array(h.tool_rotation) << ";\n"
      << "    " << name << ".tool_translation = " << double_array(h.tool_translation) << ";\n";
  for (int c = 0; c < h.base.cut_count; ++c) {
    out << "    " << name << ".varies[" << c << "] = " << (h.varies[c] ? "true" : "false") << ";\n";
  }
  if (h.closed != 0) {
    out << "    " << name << ".closed = " << h.closed << ";\n";
  }
  if (h.closed_reversed) {
    out << "    " << name << ".closed_reversed = true;\n";
  }
  if (h.closed_first >= 0) {
    out << "    " << name << ".closed_first = " << h.closed_first << ";\n";
  }
  out << data_statements(h.base, name + ".base");
  if (h.closed != 0 && h.closed_first >= 0) {
    out << "    ::varietas::ik::six_r_kernel::prepare_closed(" << name << ");\n";
  }
  return out.str();
}

}  // namespace detail

// The header's text, for the kernel data `d` of an arm with the given number
// of configurations, joint ranges and joint names.
inline std::string emit_general_6r(const six_r_kernel::data& d, std::size_t configurations,
                                   const detail::emitted_limits& limits,
                                   const std::vector<std::string>& joint_names,
                                   codegen::emit_options options) {
  VARIETAS_ASSERT(d.cut_count >= 1 && d.cut_count <= six_r_kernel::max_cuts);
  VARIETAS_ASSERT(limits.limited.size() == 6);
  if (options.guard.empty()) {
    options.guard = codegen::detail::default_guard(options);
  }
  const std::string k = "::varietas::ik::six_r_kernel";
  std::ostringstream out;
  out << "// Generated by varietas. Do not edit.\n"
      << "//\n"
      << "// Every configuration of a six-joint arm at a tool pose, by the elimination\n"
      << "// of Raghavan and Roth: the arm's side of each cut of its loop was computed\n"
      << "// exactly over Q when this header was written, and a query adds the pose's\n"
      << "// side, solves a 24 x 24 eigenproblem for one joint, reads the others off,\n"
      << "// and takes each configuration to the pose by Newton's steps on the arm's\n"
      << "// forward kinematics. Needs Eigen.\n";
  if (!options.source_note.empty()) {
    out << "//\n// " << options.source_note << "\n";
  }
  out << "\n#ifndef " << options.guard << "\n#define " << options.guard << "\n\n"
      << "#include <cmath>\n#include <cstddef>\n\n"
      << "// The kernel, as in varietas/ik/general_6r_kernel.hpp.\n"
      << general_6r_kernel_source() << "\n"
      << "namespace " << options.name_space << " {\n\n"
      << "struct " << options.name << " {\n"
      << "  static constexpr std::size_t num_joints = 6;\n"
      << "  // At most this many at a pose, real and complex: an arm reaches some\n"
      << "  // poses in fewer, and none in more.\n"
      << "  static constexpr std::size_t max_configurations = " << configurations << ";\n"
      << "  using status = " << k << "::report;\n\n"
      << "  // Joints, in the order the angles are returned:";
  for (std::size_t i = 0; i < 6; ++i) {
    out << " " << codegen::detail::name_or(joint_names, i, "q");
  }
  out << ".\n\n"
      << "  static const " << k << "::data& data() {\n"
      << "    static const " << k << "::data d = make();\n"
      << "    return d;\n"
      << "  }\n\n"
      << "  // Writes up to `capacity` configurations, six joint angles each in\n"
      << "  // (-pi, pi], for the tool at `position` with orientation\n"
      << "  // `rotation_matrix`, a row-major rotation matrix in the base frame.\n"
      << "  // Returns how many were written; `state`, if given, says how.\n"
      << "  static int solve(const double* position, const double* rotation_matrix, double* out,\n"
      << "                   int capacity, status* state = nullptr) {\n"
      << "    return " << k
      << "::solve(data(), position, rotation_matrix, out, capacity, {}, nullptr, state);\n"
      << "  }\n";
  out << detail::limits_members(limits, "const double* position, const double* rotation_matrix",
                                "solve(position, rotation_matrix");
  out << "\n private:\n"
      << "  static " << k << "::data make() {\n"
      << "    " << k << "::data d;\n"
      << detail::data_statements(d, "d")
      << "    return d;\n"
      << "  }\n"
      << "};\n\n"
      << "}  // namespace " << options.name_space << "\n\n"
      << "#endif  // " << options.guard << "\n";
  return out.str();
}

// The header for an arm a solver was built for.
inline std::string emit_general_6r(const general_6r_solver& solver, codegen::emit_options options) {
  const general_6r_formulation& f = solver.formulation();
  std::vector<std::string> names;
  for (const auto& j : f.arm.joints()) {
    names.push_back(j.name);
  }
  return emit_general_6r(solver.data(), solver.max_configurations(), detail::limits_of(f.arm),
                         names, options);
}

// A header for an arm of more than six joints with some held, the free
// joints of IKFast: solve() takes the held joints' values first, in increasing
// order of joint, and returns every configuration of the whole arm.
inline std::string emit_general_6r(const redundant_solver& solver, const chain<rational>& robot,
                                   codegen::emit_options options) {
  const six_r_kernel::held_arm& h = solver.kernel();
  const chain<rational> folded = robot.fold_fixed_joints();
  VARIETAS_ASSERT(static_cast<int>(folded.joints().size()) == h.joints);
  if (options.guard.empty()) {
    options.guard = codegen::detail::default_guard(options);
  }
  const auto limits = detail::limits_of(folded);
  const std::string k = "::varietas::ik::six_r_kernel";
  std::ostringstream out;
  out << "// Generated by varietas. Do not edit.\n"
      << "//\n"
      << "// Every configuration of an arm of " << h.joints << " joints at a tool pose with "
      << h.free_count << " of them held, as IKFast holds its free joints: the held\n"
      << "// joints are folded into the placements after them, and the six left are\n"
      << "// solved by the elimination of Raghavan and Roth. Needs Eigen.\n";
  if (!options.source_note.empty()) {
    out << "//\n// " << options.source_note << "\n";
  }
  out << "\n#ifndef " << options.guard << "\n#define " << options.guard << "\n\n"
      << "#include <cmath>\n#include <cstddef>\n\n"
      << "// The kernel, as in varietas/ik/general_6r_kernel.hpp.\n"
      << general_6r_kernel_source() << "\n"
      << "namespace " << options.name_space << " {\n\n"
      << "struct " << options.name << " {\n"
      << "  static constexpr std::size_t num_joints = " << h.joints << ";\n"
      << "  static constexpr std::size_t num_free = " << h.free_count << ";\n"
      << "  // The held joints, by index, increasing.\n"
      << "  static constexpr int free_joints[" << h.free_count << "] = {";
  for (int f = 0; f < h.free_count; ++f) {
    out << h.free[f] << (f + 1 < h.free_count ? ", " : "");
  }
  out << "};\n"
      << "  static constexpr std::size_t max_configurations = " << solver.max_configurations()
      << ";\n"
      << "  using status = " << k << "::report;\n\n"
      << "  // Joints, in the order the angles are returned:";
  for (std::size_t i = 0; i < folded.joints().size(); ++i) {
    out << " " << codegen::detail::name_or({folded.joints()[i].name}, 0, "q");
  }
  out << ".\n\n"
      << "  static const " << k << "::held_arm& data() {\n"
      << "    static const " << k << "::held_arm h = make();\n"
      << "    return h;\n"
      << "  }\n\n"
      << "  // Writes up to `capacity` configurations, num_joints angles each, the\n"
      << "  // held joints at `free_values`, for the tool at `position` with\n"
      << "  // orientation `rotation_matrix`, row-major. Returns how many.\n"
      << "  static int solve(const double* free_values, const double* position,\n"
      << "                   const double* rotation_matrix, double* out, int capacity,\n"
      << "                   status* state = nullptr) {\n"
      << "    return " << k
      << "::solve_held(data(), free_values, position, rotation_matrix, out, capacity, {}, state);\n"
      << "  }\n";
  out << detail::limits_members(limits,
                                "const double* free_values, const double* position, const double* rotation_matrix",
                                "solve(free_values, position, rotation_matrix");
  out << "\n private:\n"
      << "  static " << k << "::held_arm make() {\n"
      << "    " << k << "::held_arm h;\n"
      << detail::held_statements(h, "h")
      << "    return h;\n"
      << "  }\n"
      << "};\n\n"
      << "}  // namespace " << options.name_space << "\n\n"
      << "#endif  // " << options.guard << "\n";
  return out.str();
}

// A header for one of IKFast's other kinds of target (varietas/ik/ik_types.hpp):
// solve() takes a six_r_kernel::ik_target and the free joints' values, and
// returns every configuration of the arm that strikes the target.
inline std::string emit_ik(const ik_solver& solver, const chain<rational>& robot,
                           codegen::emit_options options) {
  const six_r_kernel::typed_solver& ts = solver.kernel();
  const chain<rational> folded = robot.fold_fixed_joints();
  if (options.guard.empty()) {
    options.guard = codegen::detail::default_guard(options);
  }
  const std::string k = "::varietas::ik::six_r_kernel";
  std::ostringstream out;
  out << "// Generated by varietas. Do not edit.\n"
      << "//\n"
      << "// Every configuration of an arm of " << ts.real.joints << " joints striking a "
      << to_string(solver.type()) << " target, as IKFast\n"
      << "// names its kinds: the arm padded with virtual joints at its tool that absorb\n"
      << "// the freedom the target leaves, solved in closed form where its shape admits\n"
      << "// one and by elimination otherwise, and every answer\n"
      << "// checked against the target by the arm's own forward kinematics. Needs Eigen.\n";
  if (!options.source_note.empty()) {
    out << "//\n// " << options.source_note << "\n";
  }
  out << "\n#ifndef " << options.guard << "\n#define " << options.guard << "\n\n"
      << "#include <cmath>\n#include <cstddef>\n\n"
      << "// The kernel, as in varietas/ik/general_6r_kernel.hpp.\n"
      << general_6r_kernel_source() << "\n"
      << "namespace " << options.name_space << " {\n\n"
      << "struct " << options.name << " {\n"
      << "  static constexpr std::size_t num_joints = " << ts.real.joints << ";\n"
      << "  static constexpr std::size_t num_free = " << ts.user_free << ";\n"
      << "  static constexpr std::size_t max_configurations = " << solver.max_configurations()
      << ";\n"
      << "  using target = " << k << "::ik_target;\n\n"
      << "  // Joints, in the order the values are returned:";
  for (const auto& j : folded.joints()) {
    out << " " << j.name;
  }
  out << ".\n\n"
      << "  static const " << k << "::typed_solver& data() {\n"
      << "    static const " << k << "::typed_solver s = make();\n"
      << "    return s;\n"
      << "  }\n\n"
      << "  // Writes up to `capacity` configurations, num_joints values each, striking\n"
      << "  // the target, the free joints, if any, at `free_values`. Returns how many.\n"
      << "  static int solve(const target& t, const double* free_values, double* out, int capacity) {\n"
      << "    return " << k << "::solve_typed(data(), t, free_values, out, capacity);\n"
      << "  }\n\n"
      << " private:\n"
      << "  static " << k << "::typed_solver make() {\n"
      << "    " << k << "::typed_solver s;\n"
      << "    s.kind = " << k << "::ik_kind(" << static_cast<int>(ts.kind) << ");  // "
      << to_string(solver.type()) << "\n"
      << "    s.direction = " << detail::double_array(ts.direction) << ";\n"
      << "    s.route = " << ts.route << ";\n"
      << "    s.user_free = " << ts.user_free << ";\n"
      << "    s.padded_joints = " << ts.padded_joints << ";\n"
      << "    s.configurations = " << ts.configurations << ";\n"
      << "    s.real.joints = " << ts.real.joints << ";\n";
  for (int i = 0; i < ts.real.joints; ++i) {
    out << "    s.real.rotation[" << i << "] = " << detail::double_array(ts.real.rotation[i]) << ";\n"
        << "    s.real.translation[" << i << "] = " << detail::double_array(ts.real.translation[i]) << ";\n"
        << "    s.real.axis[" << i << "] = " << detail::double_array(ts.real.axis[i]) << ";\n";
    if (ts.real.prismatic[i]) {
      out << "    s.real.prismatic[" << i << "] = true;\n";
    }
  }
  out << "    s.real.tool_rotation = " << detail::double_array(ts.real.tool_rotation) << ";\n"
      << "    s.real.tool_translation = " << detail::double_array(ts.real.tool_translation) << ";\n";
  if (ts.look) {
    out << "    s.look = true;\n";
  }
  if (ts.flat.turns != 0) {
    // The planar arm or SCARA tried first.
    const auto& f = ts.flat;
    out << "    s.flat.turns = " << f.turns << ";\n"
        << "    s.flat.turn = {{" << f.turn[0] << ", " << f.turn[1] << ", " << f.turn[2] << "}};\n"
        << "    s.flat.sign = " << detail::double_array(f.sign) << ";\n"
        << "    s.flat.slide = " << f.slide << ";\n"
        << "    s.flat.slide_sign = " << detail::double_literal(f.slide_sign) << ";\n"
        << "    s.flat.joints = " << f.joints << ";\n";
    for (int k = 0; k < 3; ++k) {
      out << "    s.flat.centre[" << k << "] = " << detail::double_array(f.centre[k]) << ";\n";
    }
    out << "    s.flat.tool = " << detail::double_array(f.tool) << ";\n"
        << "    s.flat.height = " << detail::double_literal(f.height) << ";\n"
        << "    s.flat.heading = " << detail::double_literal(f.heading) << ";\n"
        << "    s.flat.n = " << detail::double_array(f.n) << ";\n"
        << "    s.flat.e1 = " << detail::double_array(f.e1) << ";\n"
        << "    s.flat.e2 = " << detail::double_array(f.e2) << ";\n";
  }
  if (ts.route == 0) {
    out << detail::data_statements(ts.six, "s.six");
    if (ts.closed != 0) {
      // The closed form tried first, on the padded arm as its shape takes it.
      out << detail::data_statements(ts.ends.arm, "s.ends.arm")
          << "    s.closed = " << ts.closed << ";\n"
          << "    s.ends.shape = " << k << "::closed_shape(" << ts.closed << ");\n"
          << "    s.ends.reversed = " << (ts.ends.reversed ? "true" : "false") << ";\n"
          << "    s.ends.frame = " << k << "::zero_frame(s.ends.arm);\n";
    }
    if (ts.level) {
      // The closed form for three parallel axes tried first.
      const auto& pa = ts.parallel;
      out << detail::data_statements(pa.arm, "s.parallel.arm") << "    s.level = true;\n"
          << "    s.parallel.reversed = " << (pa.reversed ? "true" : "false") << ";\n"
          << "    s.parallel.n = " << detail::double_array(pa.n) << ";\n"
          << "    s.parallel.c5 = " << detail::double_array(pa.c5) << ";\n"
          << "    s.parallel.c6 = " << detail::double_array(pa.c6) << ";\n"
          << "    s.parallel.kappa = " << detail::double_literal(pa.kappa) << ";\n"
          << "    s.parallel.sign4 = " << detail::double_literal(pa.sign4) << ";\n"
          << "    s.parallel.meets = " << (pa.meets ? "true" : "false") << ";\n";
    }
  } else if (ts.route == 1) {
    out << detail::held_statements(ts.held, "s.held");
  } else {
    out << "    s.rotation.joints = " << ts.rotation.joints << ";\n";
    for (int i = 0; i < ts.rotation.joints; ++i) {
      out << "    s.rotation.placement[" << i << "] = " << detail::double_array(ts.rotation.placement[i]) << ";\n"
          << "    s.rotation.axis[" << i << "] = " << detail::double_array(ts.rotation.axis[i]) << ";\n";
    }
    out << "    s.rotation.tool = " << detail::double_array(ts.rotation.tool) << ";\n";
  }
  out << "    return s;\n"
      << "  }\n"
      << "};\n\n"
      << "}  // namespace " << options.name_space << "\n\n"
      << "#endif  // " << options.guard << "\n";
  return out.str();
}

}  // namespace ik
}  // namespace varietas

#endif
