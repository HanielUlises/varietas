// Writes each arm of typed_cases.hpp as an OpenRAVE robot, for OpenRAVE to
// generate IKFast's solver from: every link at the frame it has with the arm
// at zero, the last at the tool's, each joint's axis and anchor in the world,
// and the manipulator's direction the tool's. Prints one line a case: its
// name, the file, and IKFast's name for its kind.
#include <cstdio>
#include <fstream>
#include <string>

#include "typed_cases.hpp"

using namespace varietas;

int main(int argc, char** argv) {
  const std::string dir = argc > 1 ? argv[1] : ".";
  for (const auto& c : vs_ikfast::typed_cases()) {
    const chain<rational> arm = c.arm.fold_fixed_joints();
    const std::string file = dir + "/" + c.name + ".robot.xml";
    std::ofstream out(file);
    char buf[512];
    const auto frame = [&](const rigid_transform<rational>& f) {
      std::snprintf(buf, sizeof buf, "<Translation>%.17g %.17g %.17g</Translation><RotationMat>", f.translation()[0].get_d(),
                    f.translation()[1].get_d(), f.translation()[2].get_d());
      std::string s = buf;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
          std::snprintf(buf, sizeof buf, "%.17g ", f.rotation()(i, j).get_d());
          s += buf;
        }
      return s + "</RotationMat>";
    };
    out << "<Robot name=\"" << c.name << "\">\n  <KinBody>\n    <Body name=\"l0\" type=\"dynamic\"/>\n";
    rigid_transform<rational> at = rigid_transform<rational>::identity();
    const std::size_t n = arm.joints().size();
    std::string joints;
    for (std::size_t i = 0; i < n; ++i) {
      const auto& j = arm.joints()[i];
      at = at * j.origin;
      const vector3<rational> axis = at.rotation() * j.axis;
      const std::string link = "l" + std::to_string(i + 1);
      out << "    <Body name=\"" << link << "\" type=\"dynamic\">"
          << (i + 1 == n ? frame(at * arm.tool()) : std::string()) << "</Body>\n";
      std::snprintf(buf, sizeof buf,
                    "    <Joint name=\"j%zu\" type=\"%s\"><Body>l%zu</Body><Body>l%zu</Body><offsetfrom>l0</offsetfrom>"
                    "<anchor>%.17g %.17g %.17g</anchor><axis>%.17g %.17g %.17g</axis>%s</Joint>\n",
                    i + 1, j.type == joint_type::prismatic ? "slider" : "hinge", i, i + 1, at.translation()[0].get_d(),
                    at.translation()[1].get_d(), at.translation()[2].get_d(), axis[0].get_d(), axis[1].get_d(),
                    axis[2].get_d(), j.type == joint_type::prismatic ? "<limits>-1 1</limits>" : "<limitsdeg>-180 180</limitsdeg>");
      joints += buf;
    }
    out << joints << "  </KinBody>\n";
    std::snprintf(buf, sizeof buf, "<direction>%.17g %.17g %.17g</direction>", c.direction[0].get_d(),
                  c.direction[1].get_d(), c.direction[2].get_d());
    out << "  <Manipulator name=\"arm\"><base>l0</base><effector>l" << n << "</effector>" << buf
        << "</Manipulator>\n</Robot>\n";
    std::printf("%s %s %s\n", c.name.c_str(), file.c_str(), vs_ikfast::ikfast_name(c.type).c_str());
  }
}
