// Every configuration of a real six-joint arm at a moving target.
//
// The arm is read from a URDF, the PUMA 560 as OpenRAVE models it by default,
// and solved in process by six_joint_solver, the route the MoveIt plugin takes:
// a closed form where the arm has one, elimination where it has not. The
// target is a full pose, carried along a closed path by the forward
// kinematics of a configuration that moves smoothly, so that it is always
// reachable; every configuration that reaches it is drawn, overlaid on one
// base, in a colour of its own, which it keeps from tick to tick by
// continuity. A spherical wrist's links have no length, so an arm and its
// wrist flipped draw the same; a short lever on the fifth link, which points
// the other way when the wrist is flipped, tells them apart.
//
// With `body`, one configuration is followed by continuity, as a controller
// would drive the arm, and published as joint states for a URDF with a body
// to be drawn in; the others are drawn as faint ghosts.
//
// Every tick is written to a trace file, when one is named, which the
// recording script turns into captions.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <rclcpp/rclcpp.hpp>
#include <sensor_msgs/msg/joint_state.hpp>
#include <visualization_msgs/msg/marker.hpp>
#include <visualization_msgs/msg/marker_array.hpp>

#include <urdf/model.h>

#include "varietas/ik/six_joint_solver.hpp"
#include "varietas/kinematics/evaluate.hpp"
#include "varietas/urdf/urdf_chain.hpp"

using namespace std::chrono_literals;

namespace {

using vec3 = varietas::vector3<double>;
using config = std::array<double, 6>;
constexpr int kMost = 16;

struct rgb {
  double r, g, b;
};

// Eight equally saturated colours, the first eight of the categorical palette
// plotting libraries default to, without its red, which reads as an error.
const rgb kColours[8] = {
    {0.122, 0.467, 0.706}, {1.000, 0.498, 0.055}, {0.173, 0.627, 0.173}, {0.580, 0.404, 0.741},
    {0.549, 0.337, 0.294}, {0.890, 0.467, 0.761}, {0.498, 0.498, 0.498}, {0.737, 0.741, 0.133},
};

double wrapped(double a) { return std::remainder(a, 2.0 * M_PI); }

double joint_distance(const config& a, const config& b) {
  double d = 0.0;
  for (std::size_t i = 0; i < 6; ++i) {
    d = std::max(d, std::abs(wrapped(a[i] - b[i])));
  }
  return d;
}

geometry_msgs::msg::Point point_of(const vec3& v) {
  geometry_msgs::msg::Point p;
  p.x = v[0];
  p.y = v[1];
  p.z = v[2];
  return p;
}

// Rotates a cylinder marker, which runs along its own z, onto the segment a-b.
void span(visualization_msgs::msg::Marker& m, const vec3& a, const vec3& b) {
  const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
  const double len = std::sqrt(dx * dx + dy * dy + dz * dz);
  m.scale.z = len;
  m.pose.position.x = 0.5 * (a[0] + b[0]);
  m.pose.position.y = 0.5 * (a[1] + b[1]);
  m.pose.position.z = 0.5 * (a[2] + b[2]);
  m.pose.orientation.x = m.pose.orientation.y = m.pose.orientation.z = 0.0;
  m.pose.orientation.w = 1.0;
  if (len < 1e-12) {
    return;
  }
  const double ux = dx / len, uy = dy / len, uz = dz / len;
  if (uz < -1.0 + 1e-9) {
    m.pose.orientation.x = 1.0;
    m.pose.orientation.w = 0.0;
    return;
  }
  const double n = std::sqrt(2.0 * (1.0 + uz));
  m.pose.orientation.x = -uy / n;
  m.pose.orientation.y = ux / n;
  m.pose.orientation.w = n / 2.0;
}

double median(std::vector<double> v) {
  if (v.empty()) {
    return 0.0;
  }
  std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(v.size() / 2), v.end());
  return v[v.size() / 2];
}

}  // namespace

class every_configuration_node : public rclcpp::Node {
  static constexpr std::chrono::milliseconds kTick{33};
  static constexpr int kStride = 12;  // marker ids per drawn arm

 public:
  every_configuration_node() : rclcpp::Node("varietas_every_configuration") {
    const std::string urdf_path = declare_parameter<std::string>("urdf", "");
    period_ = declare_parameter<double>("period", 20.0);
    const std::string trace_path = declare_parameter<std::string>("trace", "");
    body_ = declare_parameter<bool>("body", false);

    urdf::Model model;
    if (urdf_path.empty() || !model.initFile(urdf_path)) {
      RCLCPP_FATAL(get_logger(), "could not parse urdf '%s'", urdf_path.c_str());
      throw std::runtime_error("urdf");
    }
    varietas::chain<varietas::rational> exact;
    const auto imported = varietas::urdf_import::chain_from_model(
        model, model.getRoot()->name, varietas::urdf_import::sole_tip_link(model), exact);
    if (!imported.ok() || exact.degrees_of_freedom() != 6) {
      RCLCPP_FATAL(get_logger(), "the demonstration wants an arm of six joints");
      throw std::runtime_error("import");
    }
    std::string why;
    const auto start = std::chrono::steady_clock::now();
    solver_ = varietas::ik::six_joint_solver::build(exact, &why);
    build_seconds_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (!solver_) {
      RCLCPP_FATAL(get_logger(), "varietas refused the arm: %s", why.c_str());
      throw std::runtime_error("solver");
    }
    robot_ = varietas::chain_cast<double>(exact.fold_fixed_joints());
    for (const auto& j : robot_.joints()) {
      joint_names_.push_back(j.name);
    }
    name_ = model.getName();
    RCLCPP_INFO(get_logger(), "%s: %s, built in %.3f s", name_.c_str(), solver_->description().c_str(),
                build_seconds_);

    if (!trace_path.empty()) {
      trace_ = std::fopen(trace_path.c_str(), "w");
      if (trace_ != nullptr) {
        // The route and the arm on the first line, for the captions.
        std::fprintf(trace_, "# %s; %s; built in %.3f s%s\n", name_.c_str(), solver_->description().c_str(),
                     build_seconds_, body_ ? "; body" : "");
        std::fprintf(trace_, "wall,count,solve_us,worst_error\n");
      }
    }
    markers_ = create_publisher<visualization_msgs::msg::MarkerArray>("varietas_markers", 10);
    if (body_) {
      joints_ = create_publisher<sensor_msgs::msg::JointState>("joint_states", 10);
    }
    timer_ = create_wall_timer(kTick, [this] { tick(); });
    report_timer_ = create_wall_timer(3s, [this] { report(); });
    start_ = now();
  }

  ~every_configuration_node() override {
    if (trace_ != nullptr) {
      std::fclose(trace_);
    }
  }

 private:
  // The configuration that carries the target, each joint swinging about a
  // middle value at a whole number of cycles a period, so that the path
  // closes and a recording of one period loops without a seam. The middle
  // values keep the arm out in front, where all eight configurations exist
  // at every pose along the path.
  config driver(double t) const {
    const double u = 2.0 * M_PI * t / period_;
    return {0.6 * std::sin(u),
            -0.5 + 0.35 * std::sin(2.0 * u + 0.4),
            0.9 + 0.55 * std::sin(u + 1.1),
            0.8 * std::sin(3.0 * u),
            0.9 + 0.5 * std::sin(2.0 * u + 2.0),
            1.2 * std::sin(u + 0.3)};
  }

  // Each configuration takes the colour of the nearest one from the last
  // tick, nearest pairs first; one with no predecessor takes a colour no
  // surviving one uses.
  std::vector<int> colour_by_continuity(const std::vector<config>& found) {
    const std::size_t n = found.size();
    std::vector<int> colour(n, -1);
    std::vector<std::pair<double, std::pair<std::size_t, int>>> pairs;
    for (std::size_t i = 0; i < n; ++i) {
      for (int s = 0; s < 8; ++s) {
        if (alive_[static_cast<std::size_t>(s)]) {
          pairs.push_back({joint_distance(found[i], last_[static_cast<std::size_t>(s)]), {i, s}});
        }
      }
    }
    std::sort(pairs.begin(), pairs.end());
    std::array<bool, 8> taken{};
    for (const auto& [d, which] : pairs) {
      const auto [i, s] = which;
      if (colour[i] < 0 && !taken[static_cast<std::size_t>(s)] && d < 0.6) {
        colour[i] = s;
        taken[static_cast<std::size_t>(s)] = true;
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      for (int s = 0; s < 8 && colour[i] < 0; ++s) {
        if (!taken[static_cast<std::size_t>(s)]) {
          colour[i] = s;
          taken[static_cast<std::size_t>(s)] = true;
        }
      }
    }
    std::array<bool, 8> alive{};
    for (std::size_t i = 0; i < n; ++i) {
      if (colour[i] >= 0) {
        last_[static_cast<std::size_t>(colour[i])] = found[i];
        alive[static_cast<std::size_t>(colour[i])] = true;
      }
    }
    alive_ = alive;
    return colour;
  }

  void tick() {
    const double t = (now() - start_).seconds();
    const config q = driver(t);
    const auto pose = varietas::forward_kinematics(robot_, std::vector<double>(q.begin(), q.end()));
    double position[3], rotation[9];
    for (int i = 0; i < 3; ++i) {
      position[i] = pose.translation()[i];
      for (int j = 0; j < 3; ++j) {
        rotation[3 * i + j] = pose.rotation()(i, j);
      }
    }
    // Timed over a run of solves of this target, as the benchmarks time it: a
    // single solve every 33 ms starts with cold caches, and one beside the
    // renderer is charged for its cache misses as well as its own work.
    std::array<double, 6 * kMost> out{};
    constexpr int kRun = 16;
    int found = 0;
    const auto s0 = std::chrono::steady_clock::now();
    for (int r = 0; r < kRun; ++r) {
      found = solver_->solve(position, rotation, out.data(), kMost);
    }
    const double solve_us =
        std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - s0).count() / kRun;

    std::vector<config> configurations;
    double worst = 0.0;
    for (int k = 0; k < found; ++k) {
      config c;
      std::copy(out.begin() + 6 * k, out.begin() + 6 * k + 6, c.begin());
      configurations.push_back(c);
      const auto reached = varietas::forward_kinematics(robot_, std::vector<double>(c.begin(), c.end()));
      for (int i = 0; i < 3; ++i) {
        worst = std::max(worst, std::abs(reached.translation()[i] - pose.translation()[i]));
      }
    }
    const std::vector<int> colours = colour_by_continuity(configurations);
    if (body_) {
      follow(configurations, colours);
    }

    solve_times_.push_back(solve_us);
    if (solve_times_.size() > 300) {
      solve_times_.erase(solve_times_.begin());
    }
    if (trace_ != nullptr) {
      const double wall =
          std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
      std::fprintf(trace_, "%.4f,%d,%.2f,%.2e\n", wall, found, median(solve_times_), worst);
      std::fflush(trace_);
    }
    publish(pose, configurations, colours);
  }

  // The configuration the body follows: the same branch while it exists,
  // else the one nearest where the body was.
  void follow(const std::vector<config>& found, const std::vector<int>& colours) {
    int pick = -1;
    for (std::size_t k = 0; k < found.size(); ++k) {
      if (colours[k] == followed_) {
        pick = static_cast<int>(k);
      }
    }
    if (pick < 0) {
      double nearest = 1e300;
      for (std::size_t k = 0; k < found.size(); ++k) {
        const double d = joint_distance(found[k], body_q_);
        if (d < nearest) {
          nearest = d;
          pick = static_cast<int>(k);
        }
      }
    }
    if (pick < 0) {
      return;
    }
    followed_ = colours[static_cast<std::size_t>(pick)];
    body_q_ = found[static_cast<std::size_t>(pick)];
    sensor_msgs::msg::JointState state;
    state.header.stamp = now();
    state.name = joint_names_;
    state.position.assign(body_q_.begin(), body_q_.end());
    joints_->publish(state);
  }

  visualization_msgs::msg::Marker marker(const std::string& ns, int id, const rclcpp::Time& stamp) const {
    visualization_msgs::msg::Marker m;
    m.header.frame_id = "world";
    m.header.stamp = stamp;
    m.ns = ns;
    m.id = id;
    m.action = visualization_msgs::msg::Marker::ADD;
    m.pose.orientation.w = 1.0;
    return m;
  }

  visualization_msgs::msg::Marker erased(const std::string& ns, int id, const rclcpp::Time& stamp) const {
    auto m = marker(ns, id, stamp);
    m.action = visualization_msgs::msg::Marker::DELETE;
    return m;
  }

  void draw_arm(visualization_msgs::msg::MarkerArray& array, const config& q, const rgb& colour, int base,
                const rclcpp::Time& stamp) const {
    // With a body, the others are ghosts: thinner, and faint.
    const double thick = body_ ? 0.018 : 0.035, alpha = body_ ? 0.45 : 0.9;
    const auto frames = varietas::link_frames(robot_, std::vector<double>(q.begin(), q.end()));
    std::vector<vec3> points;
    for (const auto& f : frames) {
      const vec3 p = f.translation();
      if (points.empty() || std::abs(p[0] - points.back()[0]) + std::abs(p[1] - points.back()[1]) +
                                    std::abs(p[2] - points.back()[2]) > 1e-9) {
        points.push_back(p);
      }
    }
    int used = 0;
    for (std::size_t seg = 0; seg + 1 < points.size() && used < kStride - 3; ++seg, ++used) {
      auto limb = marker("limb", base + used, stamp);
      limb.type = visualization_msgs::msg::Marker::CYLINDER;
      limb.scale.x = limb.scale.y = thick;
      limb.color.r = colour.r;
      limb.color.g = colour.g;
      limb.color.b = colour.b;
      limb.color.a = alpha;
      span(limb, points[seg], points[seg + 1]);
      array.markers.push_back(limb);
    }
    for (; used < kStride - 3; ++used) {
      array.markers.push_back(erased("limb", base + used, stamp));
    }
    // The lever on the fifth link: along its frame's x, from the wrist centre,
    // which the wrist flipped turns the other way.
    const auto& wrist = frames[5];
    const vec3 x(wrist.rotation()(0, 0), wrist.rotation()(1, 0), wrist.rotation()(2, 0));
    auto lever = marker("lever", base, stamp);
    lever.type = visualization_msgs::msg::Marker::CYLINDER;
    lever.scale.x = lever.scale.y = 0.6 * thick;
    lever.color.r = colour.r;
    lever.color.g = colour.g;
    lever.color.b = colour.b;
    lever.color.a = alpha;
    span(lever, wrist.translation(), wrist.translation() + 0.07 * x);
    array.markers.push_back(lever);
    auto knuckles = marker("knuckle", base, stamp);
    knuckles.type = visualization_msgs::msg::Marker::SPHERE_LIST;
    knuckles.scale.x = knuckles.scale.y = knuckles.scale.z = 1.6 * thick;
    knuckles.color.r = colour.r;
    knuckles.color.g = colour.g;
    knuckles.color.b = colour.b;
    knuckles.color.a = body_ ? alpha : 1.0;
    for (std::size_t k = 0; k + 1 < points.size(); ++k) {
      knuckles.points.push_back(point_of(points[k]));
    }
    array.markers.push_back(knuckles);
  }

  void publish(const varietas::rigid_transform<double>& pose, const std::vector<config>& configurations,
               const std::vector<int>& colours) {
    visualization_msgs::msg::MarkerArray array;
    const auto stamp = now();
    for (int s = 0; s < 8; ++s) {
      const auto it = std::find(colours.begin(), colours.end(), s);
      // The followed one is the body, not a ghost.
      if (it != colours.end() && !(body_ && s == followed_)) {
        draw_arm(array, configurations[static_cast<std::size_t>(it - colours.begin())], kColours[s], s * kStride,
                 stamp);
      } else {
        for (int i = 0; i < kStride - 3; ++i) {
          array.markers.push_back(erased("limb", s * kStride + i, stamp));
        }
        array.markers.push_back(erased("lever", s * kStride, stamp));
        array.markers.push_back(erased("knuckle", s * kStride, stamp));
      }
    }
    // The base and the target frame, in ink; with a body, its own pedestal.
    if (body_) {
      array.markers.push_back(erased("plinth", 0, stamp));
    }
    auto plinth = marker("plinth", 0, stamp);
    plinth.type = visualization_msgs::msg::Marker::CYLINDER;
    plinth.scale.x = plinth.scale.y = 0.16;
    plinth.color.r = plinth.color.g = plinth.color.b = 0.18;
    plinth.color.a = 1.0;
    const auto base = varietas::link_frames(robot_, std::vector<double>(6, 0.0))[1].translation();
    span(plinth, vec3(base[0], base[1], 0.0), base);
    if (!body_) {
      array.markers.push_back(plinth);
    }
    const char* names[3] = {"target_x", "target_y", "target_z"};
    for (int a = 0; a < 3; ++a) {
      auto arrow = marker(names[a], 0, stamp);
      arrow.type = visualization_msgs::msg::Marker::ARROW;
      arrow.scale.x = 0.012;
      arrow.scale.y = 0.026;
      arrow.scale.z = 0.03;
      const double ink = 0.12;
      arrow.color.r = a == 0 ? 0.84 : ink;
      arrow.color.g = a == 1 ? 0.6 : ink;
      arrow.color.b = a == 2 ? 0.84 : ink;
      arrow.color.a = 1.0;
      const vec3 from = pose.translation();
      const vec3 axis(pose.rotation()(0, a), pose.rotation()(1, a), pose.rotation()(2, a));
      arrow.points.push_back(point_of(from));
      arrow.points.push_back(point_of(from + 0.16 * axis));
      array.markers.push_back(arrow);
    }
    markers_->publish(array);
  }

  void report() {
    RCLCPP_INFO(get_logger(), "%s: median %.1f us a pose", name_.c_str(), median(solve_times_));
  }

  bool body_ = false;
  int followed_ = -1;
  config body_q_{};
  std::vector<std::string> joint_names_;
  rclcpp::Publisher<sensor_msgs::msg::JointState>::SharedPtr joints_;
  std::optional<varietas::ik::six_joint_solver> solver_;
  varietas::chain<double> robot_;
  std::string name_;
  double period_ = 20.0;
  double build_seconds_ = 0.0;
  std::array<config, 8> last_{};
  std::array<bool, 8> alive_{};
  std::vector<double> solve_times_;
  std::FILE* trace_ = nullptr;
  rclcpp::Publisher<visualization_msgs::msg::MarkerArray>::SharedPtr markers_;
  rclcpp::TimerBase::SharedPtr timer_, report_timer_;
  rclcpp::Time start_;
};

int main(int argc, char** argv) {
  rclcpp::init(argc, argv);
  rclcpp::spin(std::make_shared<every_configuration_node>());
  rclcpp::shutdown();
  return 0;
}
