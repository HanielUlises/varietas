// Python bindings: a solver built from a URDF by the route the MoveIt plugin
// takes (varietas_moveit/src/varietas_kinematics_plugin.cpp), returning every
// configuration that reaches a target as a NumPy array.

#include <algorithm>
#include <array>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <urdf/model.h>

#include "varietas/codegen/rational.hpp"
#include "varietas/ik/families.hpp"
#include "varietas/ik/ik_types.hpp"
#include "varietas/ik/redundant.hpp"
#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"
#include "varietas/urdf/urdf_chain.hpp"

namespace py = pybind11;
using varietas::rational;

namespace {

// A number as its shortest decimal, exactly: 0.6 is 3/5, as the URDF importer
// and the plugin's direction parameter read it.
rational exact(const py::handle& value) {
  return varietas::rational_from_string(py::str(py::repr(value)).cast<std::string>());
}

varietas::ik::ik_type kind_of(const std::string& name) {
  for (int k = 0; k < 16; ++k) {
    const auto kind = static_cast<varietas::ik::ik_type>(k);
    std::string a = varietas::ik::to_string(kind), b = name;
    std::transform(a.begin(), a.end(), a.begin(), ::tolower);
    std::transform(b.begin(), b.end(), b.begin(), ::tolower);
    if (a == b) {
      return kind;
    }
  }
  throw py::value_error("no kind of target named '" + name + "'; see varietas.ik_types()");
}

std::array<double, 3> triple(const py::handle& value, const char* what) {
  const auto a = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(value);
  if (!a || a.size() != 3) {
    throw py::value_error(std::string(what) + " must have three entries");
  }
  return {a.at(0), a.at(1), a.at(2)};
}

class solver {
 public:
  static solver from_urdf(const std::string& xml, const std::string& base, const std::string& tip,
                          const std::vector<std::string>& free_names, const std::string& kind_name,
                          const py::object& direction) {
    urdf::Model model;
    if (!model.initString(xml)) {
      throw py::value_error("the URDF could not be parsed");
    }
    varietas::chain<rational> exact_chain;
    const auto imported = varietas::urdf_import::chain_from_model(model, base, tip, exact_chain);
    if (!imported.ok()) {
      throw py::value_error(std::string("the chain from '") + base + "' to '" + tip +
                            "' could not be recovered exactly: " +
                            varietas::urdf_import::to_string(imported.status) + " (" + imported.detail + ")");
    }
    solver s;
    s.kind_ = kind_of(kind_name);
    const auto folded = exact_chain.fold_fixed_joints();
    const std::size_t n = folded.joints().size();
    for (const auto& j : folded.joints()) {
      s.names_.push_back(j.name);
      s.prismatic_.push_back(j.type == varietas::joint_type::prismatic);
    }
    std::vector<std::size_t> named;
    for (const auto& f : free_names) {
      const auto it = std::find(s.names_.begin(), s.names_.end(), f);
      if (it == s.names_.end()) {
        throw py::value_error("no joint named '" + f + "' between '" + base + "' and '" + tip + "'");
      }
      named.push_back(static_cast<std::size_t>(it - s.names_.begin()));
    }
    std::string why;
    if (s.kind_ != varietas::ik::ik_type::transform6d) {
      varietas::ik::ik_type_options options;
      if (!direction.is_none()) {
        const py::sequence d = direction;
        if (py::len(d) != 3) {
          throw py::value_error("direction must have three entries");
        }
        options.direction = varietas::vector3<rational>(exact(d[0]), exact(d[1]), exact(d[2]));
      }
      options.free_joints = named;
      const std::size_t held = n > varietas::ik::joints_for(s.kind_) ? n - varietas::ik::joints_for(s.kind_) : 0;
      for (std::size_t i = 0; options.free_joints.empty() && i < held; ++i) {
        options.free_joints.push_back(n - 1 - i);
      }
      s.typed_ = varietas::ik::ik_solver::build(exact_chain, s.kind_, &why, options);
      if (s.typed_) {
        s.free_ = s.typed_->free_joints();
        s.route_ = std::string("padded for ") + varietas::ik::to_string(s.kind_);
      }
    } else if (n == 6) {
      s.six_ = varietas::ik::six_joint_solver::build(exact_chain, &why);
      if (s.six_) {
        s.route_ = s.six_->description();
      }
    } else {
      // The held joints named, or the first that work, in the plugin's order.
      std::vector<std::vector<std::size_t>> tries;
      if (!named.empty()) {
        tries.push_back(named);
      } else if (n > 6) {
        std::vector<std::size_t> order;
        for (const std::size_t i : {2u, 3u, 1u, 4u, 5u, 0u, 6u}) {
          if (i < n) {
            order.push_back(i);
          }
        }
        for (std::size_t i = 7; i < n; ++i) {
          order.push_back(i);
        }
        // As the plugin chooses: sliding joints first, and the first choice
        // whose six take a closed form ahead of the windows of the order.
        std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
          return folded.joints()[a].type == varietas::joint_type::prismatic &&
                 folded.joints()[b].type != varietas::joint_type::prismatic;
        });
        for (const auto& t : varietas::ik::redundant_detail::choices(order, n - 6)) {
          if (varietas::ik::redundant_detail::closed_when_held(folded, t)) {
            tries.push_back(t);
            break;
          }
        }
        for (std::size_t first = 0; first + (n - 6) <= order.size(); ++first) {
          tries.emplace_back(order.begin() + static_cast<std::ptrdiff_t>(first),
                             order.begin() + static_cast<std::ptrdiff_t>(first + n - 6));
        }
      }
      for (const auto& t : tries) {
        s.held_ = varietas::ik::redundant_solver::build(exact_chain, t, &why);
        if (s.held_) {
          s.free_ = s.held_->free_joints();
          s.route_ = s.held_->description();
          break;
        }
      }
      if (tries.empty()) {
        why = "a full pose needs six joints or more";
      }
    }
    if (!s.six_ && !s.held_ && !s.typed_) {
      throw py::value_error("varietas refused the arm: " + why);
    }
    s.robot_ = varietas::chain_cast<double>(folded);
    return s;
  }

  // Every configuration reaching the target, as a (k, n) array.
  py::array_t<double> solve(const py::object& position, const py::object& rotation,
                            const py::object& free_values, const py::object& direction, double angle,
                            const py::object& local_point) const {
    std::vector<double> held;
    if (!free_values.is_none()) {
      held = free_values.cast<std::vector<double>>();
    }
    if (held.size() != free_.size()) {
      throw py::value_error("this solver holds " + std::to_string(free_.size()) + " joint(s): pass their values as free_values");
    }
    const int n = static_cast<int>(names_.size());
    constexpr int capacity = 64;
    std::vector<double> out(static_cast<std::size_t>(capacity * n));
    int found = 0;
    std::array<double, 9> r{1, 0, 0, 0, 1, 0, 0, 0, 1};
    if (!rotation.is_none()) {
      const auto m = py::array_t<double, py::array::c_style | py::array::forcecast>::ensure(rotation);
      if (!m || m.size() != 9) {
        throw py::value_error("rotation must be a 3 x 3 matrix");
      }
      std::copy(m.data(), m.data() + 9, r.begin());
    }
    const std::array<double, 3> p = position.is_none() ? std::array<double, 3>{0, 0, 0} : triple(position, "position");
    if (six_ || held_) {
      if (rotation.is_none()) {
        throw py::value_error("a full pose needs a rotation");
      }
      found = six_ ? six_->solve(p.data(), r.data(), out.data(), capacity)
                   : held_->solve(held.data(), p.data(), r.data(), out.data(), capacity);
    } else {
      varietas::ik::ik_target t;
      t.position = p;
      t.rotation = r;
      if (!direction.is_none()) {
        t.direction = triple(direction, "direction");
      }
      t.angle = angle;
      if (!local_point.is_none()) {
        t.local_point = triple(local_point, "local_point");
      }
      found = typed_->solve(t, held.empty() ? nullptr : held.data(), out.data(), capacity);
    }
    py::array_t<double> result({found, n});
    std::copy(out.begin(), out.begin() + found * n, result.mutable_data());
    return result;
  }

  // The tool's pose at q: (position, rotation).
  py::tuple forward(const std::vector<double>& q) const {
    if (q.size() != names_.size()) {
      throw py::value_error("the arm has " + std::to_string(names_.size()) + " joints");
    }
    const auto t = varietas::forward_kinematics(robot_, q);
    py::array_t<double> position(3), rotation({3, 3});
    for (int i = 0; i < 3; ++i) {
      position.mutable_at(i) = t.translation()[i];
      for (int j = 0; j < 3; ++j) {
        rotation.mutable_at(i, j) = t.rotation()(i, j);
      }
    }
    return py::make_tuple(position, rotation);
  }

  // The families of configurations q lies on at a singular pose: pairs of
  // joints whose axes lie on one line, (first, second, sign), moving q_first
  // by t and q_second by -sign * t leaving the pose where it is.
  std::vector<py::tuple> families(const std::vector<double>& q, double tolerance) const {
    if (q.size() != names_.size()) {
      throw py::value_error("the arm has " + std::to_string(names_.size()) + " joints");
    }
    std::vector<py::tuple> out;
    for (const auto& f : varietas::ik::coincident_axes(robot_, q, tolerance)) {
      out.push_back(py::make_tuple(names_[f.first], names_[f.second], f.sign));
    }
    return out;
  }

  // The unit tangent of the family of configurations through q reaching
  // q's pose, of any shape, or None: six joints only.
  std::optional<std::vector<double>> family_tangent(const std::vector<double>& q) const {
    if (q.size() != names_.size()) {
      throw py::value_error("the arm has " + std::to_string(names_.size()) + " joints");
    }
    return varietas::ik::family_tangent(robot_, q);
  }

  // The configuration at arc length t along that family, or None.
  std::optional<std::vector<double>> walk_family(const std::vector<double>& q, double t) const {
    if (q.size() != names_.size()) {
      throw py::value_error("the arm has " + std::to_string(names_.size()) + " joints");
    }
    return varietas::ik::walk_family(robot_, q, t);
  }

  std::vector<std::string> joint_names() const { return names_; }
  std::vector<std::string> free_joints() const {
    std::vector<std::string> out;
    for (const std::size_t f : free_) {
      out.push_back(names_[f]);
    }
    return out;
  }
  std::string description() const { return route_; }
  std::string kind() const { return varietas::ik::to_string(kind_); }

 private:
  varietas::ik::ik_type kind_ = varietas::ik::ik_type::transform6d;
  std::vector<std::string> names_;
  std::vector<bool> prismatic_;
  std::vector<std::size_t> free_;
  std::string route_;
  std::optional<varietas::ik::six_joint_solver> six_;
  std::optional<varietas::ik::redundant_solver> held_;
  std::optional<varietas::ik::ik_solver> typed_;
  varietas::chain<double> robot_;
};

}  // namespace

PYBIND11_MODULE(_varietas, m) {
  m.doc() = "varietas: every configuration of an arm that reaches a target.";
  m.def("ik_types", [] {
    std::vector<std::string> names;
    for (int k = 0; k < 16; ++k) {
      names.push_back(varietas::ik::to_string(static_cast<varietas::ik::ik_type>(k)));
    }
    return names;
  }, "The sixteen kinds of target, as IKFast names them.");
  py::class_<solver>(m, "Solver")
      .def_static("from_urdf", &solver::from_urdf, py::arg("urdf"), py::arg("base_link"), py::arg("tip_link"),
                  py::arg("free_joints") = std::vector<std::string>{}, py::arg("ik_type") = "Transform6D",
                  py::arg("direction") = py::none(),
                  "A solver for the chain from base_link to tip_link of a URDF given as a string. "
                  "free_joints names the joints to hold, beyond those the kind of target needs; "
                  "direction is the tool's, in its own frame, for the kinds that have one.")
      .def("solve", &solver::solve, py::arg("position") = py::none(), py::arg("rotation") = py::none(),
           py::arg("free_values") = py::none(), py::arg("direction") = py::none(), py::arg("angle") = 0.0,
           py::arg("local_point") = py::none(),
           "Every configuration reaching the target, a (k, n) array in the order of joint_names. "
           "A full pose takes position and rotation; the other kinds take what they need.")
      .def("forward", &solver::forward, py::arg("q"), "The tool's pose at q: (position, rotation).")
      .def("families", &solver::families, py::arg("q"), py::arg("tolerance") = 1e-7,
           "At a singular pose, the families of configurations q lies on: (joint_a, joint_b, sign) for "
           "each pair of joints whose axes lie on one line; moving joint_a by t and joint_b by "
           "-sign * t leaves the pose where it is, as IKFast's free parameter does.")
      .def("family_tangent", &solver::family_tangent, py::arg("q"),
           "The unit tangent of the family of configurations through q that reach q's pose, of any "
           "shape (a shoulder singularity as well as coincident axes), or None where q is on none. "
           "Six joints only.")
      .def("walk_family", &solver::walk_family, py::arg("q"), py::arg("t"),
           "The configuration at arc length t along the family through q, reaching q's pose within "
           "1e-12, or None: the solution IKFast gives in a free parameter, walked to.")
      .def_property_readonly("joint_names", &solver::joint_names)
      .def_property_readonly("free_joints", &solver::free_joints)
      .def_property_readonly("description", &solver::description)
      .def_property_readonly("ik_type", &solver::kind);
}
