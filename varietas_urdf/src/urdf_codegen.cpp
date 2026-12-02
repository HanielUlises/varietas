// Reads a URDF and writes a header that solves its inverse kinematics.
//
// Usage: urdf_codegen <file.urdf> <output.hpp> [--tip L] [--root L]
//                     [--coords xy|xz|yz|xyz] [--name N] [--namespace NS]
//                     [--matrices-only] [--reconstruct] [--wrist] [--elimination]
//                     [--free J[,J...]] [--ik-type T [--direction x,y,z]]
//
// This is the whole pipeline as a command. The URDF is read and made exact,
// the chain is posed with the target adjoined to the coefficient field, one
// Grobner basis is computed over Q(p), and the action matrices that basis
// produces are written out as C++. Nothing here knows a pose: the header it
// leaves behind answers every pose the basis describes, and the poses it does
// not describe it refuses.
//
// The expensive step is the Grobner basis over Q(p), and it happens once, here,
// rather than once per request in a control loop. That trade is the reason the
// offline half of this library exists.
//
// --reconstruct computes the same matrices another way, by solving the arm at
// many poses over prime fields and recovering each entry as a rational function
// of the pose from its values. It is far cheaper on arms with offsets, where
// the symbolic solve drowns in intermediate expressions it never needed to
// keep, but it is right with high probability rather than by construction, so
// its result is checked exactly against Q at rational poses before it is
// written, and refused if any check fails.
//
// --wrist is for six-joint arms whose last three axes meet, which is most
// industrial arms. The header solves the full pose, position and orientation:
// the arm's three joints place the wrist centre, solved by the decoupling
// where it applies and by reconstruction where it does not, and the wrist's
// three supply the rotation in closed form.
//
// --elimination is for any six revolute joints, the arms --wrist refuses among
// them: an arm of the Universal Robots shape, or one of no special shape. The
// header solves the full pose by the elimination of Raghavan and Roth, with
// the arm's side of the cuts of its loop computed here exactly over Q, and
// carries its own kernel, so it needs Eigen and nothing else. An arm of more
// than six joints is solved with the joints --free names held, as IKFast's
// free joints are, their values the first arguments of the header's solve().
//
// --ik-type is for IKFast's other kinds of target, named as IKFast names them:
// TranslationDirection5D, Ray4D, Translation3D, Rotation3D, Direction3D,
// Lookat3D, TranslationXY2D, TranslationXYOrientation3D,
// TranslationLocalGlobal6D, TranslationX/Y/ZAxisAngle4D,
// TranslationXAxisAngleZNorm4D, TranslationYAxisAngleXNorm4D,
// TranslationZAxisAngleYNorm4D, and Transform6D. --direction gives the tool's
// direction in its own frame, exact, z by default.

#include <array>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <optional>
#include <string>
#include <vector>

#include <urdf/model.h>

#include "varietas/codegen/emit.hpp"
#include "varietas/ik/decoupled_ik.hpp"
#include "varietas/ik/emit_decoupled.hpp"
#include "varietas/ik/emit_general_6r.hpp"
#include "varietas/ik/general_6r_solver.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/parametric_ik.hpp"
#include "varietas/ik/reconstructed_ik.hpp"
#include "varietas/ik/spherical_wrist.hpp"
#include "varietas/urdf/urdf_chain.hpp"

namespace {

struct options {
  std::string urdf;
  std::string output;
  std::string tip;
  std::string root;
  std::string coords;
  std::string name = "urdf_ik";
  std::string name_space = "varietas_generated";
  varietas::codegen::runtime_kind runtime = varietas::codegen::runtime_kind::eigen;
  bool decouple = false;
  bool reconstruct = false;
  bool wrist = false;
  bool elimination = false;
  std::string free;  // comma-separated joint names, with --elimination or --ik-type
  std::string ik_type;
  std::string direction = "0,0,1";
};

bool parse(int argc, char** argv, options& out) {
  std::vector<std::string> positional;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    const auto value = [&](const char* what) -> std::string {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "%s needs a value\n", what);
        return std::string();
      }
      return argv[++i];
    };
    if (arg == "--tip") {
      out.tip = value("--tip");
    } else if (arg == "--root") {
      out.root = value("--root");
    } else if (arg == "--coords") {
      out.coords = value("--coords");
    } else if (arg == "--name") {
      out.name = value("--name");
    } else if (arg == "--namespace") {
      out.name_space = value("--namespace");
    } else if (arg == "--decouple") {
      out.decouple = true;
    } else if (arg == "--reconstruct") {
      out.reconstruct = true;
    } else if (arg == "--wrist") {
      out.wrist = true;
    } else if (arg == "--elimination") {
      out.elimination = true;
    } else if (arg == "--free") {
      out.free = value("--free");
    } else if (arg == "--ik-type") {
      out.ik_type = value("--ik-type");
    } else if (arg == "--direction") {
      out.direction = value("--direction");
    } else if (arg == "--matrices-only") {
      out.runtime = varietas::codegen::runtime_kind::matrices_only;
    } else if (!arg.empty() && arg[0] == '-') {
      std::fprintf(stderr, "unknown option %s\n", arg.c_str());
      return false;
    } else {
      positional.push_back(arg);
    }
  }
  if (positional.size() != 2) {
    return false;
  }
  out.urdf = positional[0];
  out.output = positional[1];
  return true;
}

// "xy" -> {0, 1}. The order is kept, because it is the order the generated
// header will read its pose argument in.
bool parse_coordinates(const std::string& text, std::vector<std::size_t>& out) {
  for (const char c : text) {
    const std::size_t index = c == 'x' ? 0 : c == 'y' ? 1 : c == 'z' ? 2 : 3;
    if (index == 3) {
      std::fprintf(stderr, "--coords takes only the letters x, y and z\n");
      return false;
    }
    out.push_back(index);
  }
  return !out.empty() && out.size() <= 3;
}

bool write(const std::string& path, const std::string& text) {
  std::ofstream out(path);
  if (!out) {
    std::fprintf(stderr, "cannot write %s\n", path.c_str());
    return false;
  }
  out << text;
  if (!out) {
    std::fprintf(stderr, "write to %s failed\n", path.c_str());
    return false;
  }
  return true;
}

// The solve and the emission, for one (unknowns, parameters) pair. The two
// counts are template parameters because the polynomial ring's variable count
// is, so the dispatch below enumerates the handful of pairs that can occur for
// a tool position.
template <std::size_t N, std::size_t P>
int run(const varietas::chain<varietas::rational>& robot,
        const std::vector<std::size_t>& coordinates, const options& opts) {
  std::array<std::size_t, P> selected{};
  for (std::size_t k = 0; k < P; ++k) {
    selected[k] = coordinates[k];
  }

  varietas::ik::reconstruction_report report;
  const auto result = opts.reconstruct
                          ? varietas::ik::reconstructed_position_ik<N, P>(robot, selected, &report)
                          : varietas::ik::parametric_position_ik<N, P>(robot, selected);
  if (opts.reconstruct) {
    std::printf("reconstructed    %zu samples over %zu primes; exact checks %zu, %s\n",
                report.sampling.samples, report.sampling.primes, report.exact_checks,
                report.checks_passed ? "passed" : "FAILED");
  }
  if (!result.ok()) {
    std::fprintf(stderr, "refused: %s\n", varietas::ik::to_string(result.status));
    if (result.status ==
        varietas::ik::parametric_ik_status::dropped_coordinate_is_not_identically_zero) {
      std::fprintf(stderr,
                   "  coordinate %zu is moved by this arm, so it cannot be left out of "
                   "--coords\n",
                   result.offending_coordinate);
    }
    return 1;
  }

  std::printf("branches         %zu\n", result.branches);
  std::printf("quotient dim     %zu\n", result.solution.dimension());

  varietas::codegen::emit_options emit_options;
  emit_options.name = opts.name;
  emit_options.name_space = opts.name_space;
  emit_options.runtime = opts.runtime;
  emit_options.source_note =
      "Position inverse kinematics of " + robot.name() +
      (opts.reconstruct
           ? ", reconstructed over Q(pose) by varietas_ik from fixed-pose solves over prime "
             "fields, and checked exactly at rational poses, from "
           : ", solved once over Q(pose) by varietas_ik from ") +
      opts.urdf + ". The unknowns are t = tan(q/2) for revolute joints.";

  if (!write(opts.output, varietas::codegen::emit(result.solution, emit_options))) {
    return 1;
  }
  std::printf("wrote            %s\n", opts.output.c_str());
  return 0;
}

inline std::string letter(std::size_t coordinate) {
  static const char* const names[3] = {"x", "y", "z"};
  return coordinate < 3 ? names[coordinate] : "?";
}

// The same, for an arm solved by sweeping its first joint out.
//
// What is emitted is the reduced problem together with the arctangent that puts
// the swept joint back, so the header solves the whole arm. The wrapper needs
// the reduced solver to call, so --matrices-only cannot be combined with this.
template <std::size_t N>
int run_decoupled(const varietas::chain<varietas::rational>& robot, const options& opts) {
  if (opts.runtime != varietas::codegen::runtime_kind::eigen) {
    std::fprintf(stderr,
                 "refused: --decouple emits a wrapper that calls the reduced solver, so it "
                 "cannot be combined with --matrices-only\n");
    return 1;
  }

  const auto result = varietas::ik::decoupled_position_ik<N>(robot);
  if (!result.ok()) {
    std::fprintf(stderr, "refused: %s\n", varietas::ik::to_string(result.status));
    if (result.status == varietas::ik::decoupling_status::reduced_problem_refused) {
      std::fprintf(stderr, "  the reduced problem: %s\n",
                   varietas::ik::to_string(result.reduced_status));
    }
    return 1;
  }

  const auto& frame = result.frame;
  std::printf("decoupled        base joint %s about %s\n", result.first_joint_name.c_str(),
              letter(frame.axis).c_str());
  std::printf("reduced problem  %zu joints against (%s, %s)\n", N - 1,
              letter(frame.radial).c_str(), letter(frame.axis).c_str());
  std::printf("branches         %zu\n", result.branches);

  varietas::codegen::emit_options emit_options;
  emit_options.name = opts.name;
  emit_options.name_space = opts.name_space;
  emit_options.runtime = opts.runtime;
  emit_options.source_note =
      "Inverse kinematics of " + robot.name() + ", from " + opts.urdf + ". The base joint " +
      result.first_joint_name + ", which turns about " + letter(frame.axis) +
      ", was swept out rather than adjoined: the struct below solves the remaining " +
      std::to_string(N - 1) +
      " joints against a radius and a height over Q(radius, height), and the wrapper after "
      "it puts the base joint back with an arctangent. Call the wrapper; it returns joint "
      "angles in radians.";

  const auto limits = varietas::ik::detail::limits_of(robot.fold_fixed_joints());
  if (!write(opts.output, varietas::ik::emit_decoupled(result, emit_options, &limits))) {
    return 1;
  }
  std::printf("wrote            %s (%s solves the whole arm)\n", opts.output.c_str(),
              opts.name.c_str());
  return 0;
}

// Six joints and a full pose, split at the wrist centre.
int run_wrist(const varietas::chain<varietas::rational>& robot, const options& opts) {
  if (opts.runtime != varietas::codegen::runtime_kind::eigen) {
    std::fprintf(stderr, "refused: --wrist emits a solver that calls the arm's solver, so it "
                         "cannot be combined with --matrices-only\n");
    return 1;
  }
  const auto wrist = varietas::ik::decompose_spherical_wrist(robot);
  if (!wrist.ok()) {
    std::fprintf(stderr, "refused: %s\n", varietas::ik::to_string(wrist.status));
    if (wrist.status != varietas::ik::wrist_status::wrong_joints) {
      std::fprintf(stderr, "  --elimination solves six revolute joints without a wrist centre\n");
    }
    return 1;
  }
  std::printf("wrist centre     (%.6g, %.6g, %.6g) with every joint at zero\n",
              wrist.centre[0].get_d(), wrist.centre[1].get_d(), wrist.centre[2].get_d());

  varietas::codegen::emit_options emit_options;
  emit_options.name = opts.name;
  emit_options.name_space = opts.name_space;
  emit_options.runtime = opts.runtime;
  std::string text;
  std::string route;
  const auto decoupled = opts.reconstruct ? varietas::ik::decoupled_solution<3>{}
                                          : varietas::ik::decoupled_position_ik<3>(wrist.arm);
  if (!opts.reconstruct && decoupled.ok()) {
    route = "decoupled";
    std::printf("arm              decoupled, %zu branches\n", decoupled.branches);
    emit_options.source_note = "Inverse kinematics of " + robot.name() + " for a full pose, from " +
                               opts.urdf + ". The arm's three joints place the wrist centre, "
                               "solved by sweeping the base joint out; the wrist's three supply "
                               "the rotation in closed form. Returns joint angles in radians.";
    text = varietas::ik::emit_spherical_wrist(wrist, decoupled, emit_options);
  } else {
    varietas::ik::reconstruction_report report;
    const auto arm = varietas::ik::reconstructed_position_ik<3, 3>(wrist.arm, {0, 1, 2}, &report);
    if (!arm.ok()) {
      std::fprintf(stderr, "refused: the arm that places the wrist centre was not solved: %s\n",
                   varietas::ik::to_string(arm.status));
      return 1;
    }
    route = "reconstructed";
    std::printf("arm              reconstructed, %zu branches; exact checks %zu, passed\n",
                arm.branches, report.exact_checks);
    emit_options.source_note = "Inverse kinematics of " + robot.name() + " for a full pose, from " +
                               opts.urdf + ". The arm's three joints place the wrist centre, "
                               "reconstructed over Q(x, y, z) from fixed-pose solves and checked "
                               "exactly at rational poses; the wrist's three supply the rotation "
                               "in closed form. Returns joint angles in radians.";
    text = varietas::ik::emit_spherical_wrist(wrist, arm.solution, emit_options);
  }
  if (!write(opts.output, text)) {
    return 1;
  }
  std::printf("wrote            %s (%s solves position and orientation, arm %s)\n",
              opts.output.c_str(), opts.name.c_str(), route.c_str());
  return 0;
}

// Six joints and a full pose, by elimination; with --free, more than six,
// the named joints held.
int run_elimination(const varietas::chain<varietas::rational>& robot, const options& opts) {
  if (opts.runtime != varietas::codegen::runtime_kind::eigen) {
    std::fprintf(stderr, "refused: --elimination emits a solver that needs Eigen's eigensolver, "
                         "so it cannot be combined with --matrices-only\n");
    return 1;
  }
  varietas::codegen::emit_options emit_options;
  emit_options.name = opts.name;
  emit_options.name_space = opts.name_space;
  const varietas::chain<varietas::rational> folded = robot.fold_fixed_joints();
  const std::size_t joints = folded.joints().size();

  if (joints > 6 || !opts.free.empty()) {
    std::vector<std::size_t> held;
    std::string rest = opts.free;
    while (!rest.empty()) {
      const std::size_t comma = rest.find(',');
      const std::string name = rest.substr(0, comma);
      rest = comma == std::string::npos ? "" : rest.substr(comma + 1);
      bool known = false;
      for (std::size_t i = 0; i < joints; ++i) {
        if (folded.joints()[i].name == name) {
          held.push_back(i);
          known = true;
        }
      }
      if (!known) {
        std::fprintf(stderr, "refused: --free names %s, which is not a moving joint of the chain\n",
                     name.c_str());
        return 1;
      }
    }
    if (joints > 6 && held.size() != joints - 6) {
      std::fprintf(stderr, "refused: an arm of %zu joints needs --free to name %zu of them\n",
                   joints, joints - 6);
      return 1;
    }
    std::string why;
    const auto solver = varietas::ik::redundant_solver::build(robot, held, &why);
    if (!solver) {
      std::fprintf(stderr, "refused: %s\n", why.c_str());
      return 1;
    }
    std::printf("held             %s\n", opts.free.c_str());
    std::printf("configurations   %zu at a general pose with those held\n",
                solver->max_configurations());
    emit_options.source_note = "Inverse kinematics of " + robot.name() + " for a full pose, from " +
                               opts.urdf + ", by elimination with " + opts.free +
                               " held. solve() takes their values first; returns joint angles "
                               "in radians.";
    if (!write(opts.output, varietas::ik::emit_general_6r(*solver, robot, emit_options))) {
      return 1;
    }
    std::printf("wrote            %s (%s solves position and orientation)\n", opts.output.c_str(),
                opts.name.c_str());
    return 0;
  }

  std::string why;
  const auto solver = varietas::ik::general_6r_solver::build(robot, &why);
  if (!solver) {
    std::fprintf(stderr, "refused: %s\n", why.c_str());
    return 1;
  }
  const auto& f = solver->formulation();
  std::size_t exact = 0;
  for (std::size_t k = 0; k < f.admissible.size(); ++k) {
    exact += f.exact(k) ? 1 : 0;
  }
  std::printf("configurations   %zu at a general pose\n", f.configurations);
  std::printf("cuts             %zu complete of 36, %zu exact; %zu carried\n",
              f.admissible.size(), exact, solver->cuts().size());
  emit_options.source_note = "Inverse kinematics of " + robot.name() + " for a full pose, from " +
                             opts.urdf + ", by elimination. Returns joint angles in radians.";
  if (!write(opts.output, varietas::ik::emit_general_6r(*solver, emit_options))) {
    return 1;
  }
  std::printf("wrote            %s (%s solves position and orientation)\n", opts.output.c_str(),
              opts.name.c_str());
  return 0;
}

// One of IKFast's kinds of target.
int run_ik_type(const varietas::chain<varietas::rational>& robot, const options& opts) {
  using varietas::ik::ik_type;
  std::optional<ik_type> type;
  for (int k = 0; k <= static_cast<int>(ik_type::translation_z_axis_angle_y_norm4d); ++k) {
    if (opts.ik_type == varietas::ik::to_string(static_cast<ik_type>(k))) {
      type = static_cast<ik_type>(k);
    }
  }
  if (!type) {
    std::fprintf(stderr, "refused: %s is not one of IKFast's kinds of target\n", opts.ik_type.c_str());
    return 1;
  }
  varietas::ik::ik_type_options settings;
  std::vector<varietas::rational> entries;
  std::string rest = opts.direction;
  while (!rest.empty()) {
    const std::size_t comma = rest.find(',');
    entries.push_back(varietas::rational_from_string(rest.substr(0, comma)));
    rest = comma == std::string::npos ? "" : rest.substr(comma + 1);
  }
  if (entries.size() != 3) {
    std::fprintf(stderr, "refused: --direction takes three numbers, x,y,z\n");
    return 1;
  }
  settings.direction = varietas::vector3<varietas::rational>(entries[0], entries[1], entries[2]);
  const varietas::chain<varietas::rational> folded = robot.fold_fixed_joints();
  rest = opts.free;
  while (!rest.empty()) {
    const std::size_t comma = rest.find(',');
    const std::string name = rest.substr(0, comma);
    rest = comma == std::string::npos ? "" : rest.substr(comma + 1);
    for (std::size_t i = 0; i < folded.joints().size(); ++i) {
      if (folded.joints()[i].name == name) {
        settings.free_joints.push_back(i);
      }
    }
  }
  std::string why;
  const auto solver = varietas::ik::ik_solver::build(robot, *type, &why, settings);
  if (!solver) {
    std::fprintf(stderr, "refused: %s\n", why.c_str());
    return 1;
  }
  std::printf("ik type          %s\n", varietas::ik::to_string(*type));
  std::printf("configurations   at most %zu\n", solver->max_configurations());
  varietas::codegen::emit_options emit_options;
  emit_options.name = opts.name;
  emit_options.name_space = opts.name_space;
  emit_options.source_note = "Inverse kinematics of " + robot.name() + " for " + opts.ik_type +
                             " targets, from " + opts.urdf + ".";
  if (!write(opts.output, varietas::ik::emit_ik(*solver, robot, emit_options))) {
    return 1;
  }
  std::printf("wrote            %s (%s solves %s targets)\n", opts.output.c_str(),
              opts.name.c_str(), opts.ik_type.c_str());
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  options opts;
  if (!parse(argc, argv, opts)) {
    std::fprintf(stderr,
                 "usage: %s <file.urdf> <output.hpp> [--tip L] [--root L]\n"
                 "          [--coords xy|xz|yz|xyz] [--name N] [--namespace NS]\n"
                 "          [--decouple] [--matrices-only] [--reconstruct] [--wrist]\n"
                 "          [--elimination [--free J[,J...]]]\n"
                 "          [--ik-type T [--direction x,y,z] [--free J[,J...]]]\n",
                 argv[0]);
    return 2;
  }

  urdf::Model model;
  if (!model.initFile(opts.urdf)) {
    std::fprintf(stderr, "could not parse %s\n", opts.urdf.c_str());
    return 1;
  }

  const std::string tip =
      opts.tip.empty() ? varietas::urdf_import::sole_tip_link(model) : opts.tip;
  const std::string root = opts.root.empty() ? model.getRoot()->name : opts.root;
  if (tip.empty()) {
    std::fprintf(stderr, "%s is branched; name the tip link with --tip\n", opts.urdf.c_str());
    return 1;
  }

  varietas::chain<varietas::rational> robot;
  const auto report = varietas::urdf_import::chain_from_model(model, root, tip, robot);
  if (!report.ok()) {
    std::fprintf(stderr, "refused: %s (%s)\n", varietas::urdf_import::to_string(report.status),
                 report.detail.c_str());
    return 1;
  }

  const std::size_t dof = robot.degrees_of_freedom();
  std::printf("model            %s\n", model.getName().c_str());
  std::printf("chain            %s -> %s\n", root.c_str(), tip.c_str());
  std::printf("degrees of freedom %zu\n", dof);

  if (!opts.ik_type.empty()) {
    if (opts.wrist || opts.decouple || opts.reconstruct || opts.elimination || !opts.coords.empty()) {
      std::fprintf(stderr, "refused: --ik-type pads the arm and solves it its own way, so it "
                           "takes none of --wrist, --decouple, --reconstruct, --elimination and "
                           "--coords\n");
      return 1;
    }
    return run_ik_type(robot, opts);
  }

  if (opts.elimination) {
    if (opts.wrist || opts.decouple || opts.reconstruct || !opts.coords.empty()) {
      std::fprintf(stderr, "refused: --elimination solves the full pose of six joints its own "
                           "way, so it takes none of --wrist, --decouple, --reconstruct and "
                           "--coords\n");
      return 1;
    }
    return run_elimination(robot, opts);
  }

  if (opts.wrist) {
    if (opts.decouple || !opts.coords.empty()) {
      std::fprintf(stderr, "refused: --wrist solves the full pose and chooses the arm's route "
                           "itself, so it takes neither --decouple nor --coords\n");
      return 1;
    }
    return run_wrist(robot, opts);
  }

  // Decoupling first, because it does not take a choice of coordinates at all.
  //
  // Sweeping the base joint out fixes the plane the reduced problem is posed
  // in, a radius along one axis and a height along the swept axis, so the
  // coordinates are read off the arm rather than chosen. Asking for both is a
  // contradiction, and refusing is better than quietly ignoring one of them.
  if (opts.decouple) {
    if (opts.reconstruct) {
      std::fprintf(stderr,
                   "refused: --decouple solves a two-parameter problem symbolically, which is "
                   "cheap, so it is not combined with --reconstruct\n");
      return 1;
    }
    if (!opts.coords.empty()) {
      std::fprintf(stderr,
                   "refused: --decouple takes the plane from the axis it sweeps, so it cannot "
                   "be combined with --coords\n");
      return 1;
    }
    // The reduced problem is posed against a radius and a height, which is two
    // coordinates, and needs two joints to meet them. So the arm needs three:
    // one to sweep and two to solve for.
    if (dof != 3) {
      std::fprintf(stderr,
                   "refused: --decouple sweeps one joint out and solves the rest against a "
                   "radius and a height, which takes exactly two joints, so the chain needs "
                   "three, and this one has %zu\n",
                   dof);
      return 1;
    }
    return run_decoupled<3>(robot, opts);
  }

  // Defaulted from the joint count rather than guessed from the geometry: an
  // arm with two joints can only be asked for a point in a plane, and one with
  // three for a point in space. Anything else has to be said out loud.
  std::vector<std::size_t> coordinates;
  if (opts.coords.empty()) {
    if (dof == 2) {
      coordinates = {0, 1};
    } else if (dof == 3) {
      coordinates = {0, 1, 2};
    } else {
      std::fprintf(stderr,
                   "a %zu-joint arm needs --coords: a tool position constrains at most three "
                   "unknowns, so only one, two or three joints can be solved for this way\n",
                   dof);
      return 1;
    }
  } else if (!parse_coordinates(opts.coords, coordinates)) {
    return 1;
  }

  std::printf("coordinates      %zu\n", coordinates.size());

  // One coordinate per unknown, and no other arrangement. Fewer leaves a curve
  // of configurations over each point; more asks the arm for a point it cannot
  // reach at all. The bridge refuses both by counting, so the only cases worth
  // instantiating are the three where the counts agree.
  const std::size_t p = coordinates.size();
  if (dof != p) {
    std::fprintf(stderr,
                 "refused: %zu joints against %zu coordinates. A parametric solver needs one "
                 "coordinate per joint: fewer leaves a curve of configurations over each "
                 "point, more puts a general pose out of the arm's reach.\n",
                 dof, p);
    return 1;
  }
  if (dof == 1) return run<1, 1>(robot, coordinates, opts);
  if (dof == 2) return run<2, 2>(robot, coordinates, opts);
  if (dof == 3) return run<3, 3>(robot, coordinates, opts);

  std::fprintf(stderr,
               "refused: a tool position constrains at most three unknowns, and this chain "
               "has %zu\n",
               dof);
  return 1;
}
