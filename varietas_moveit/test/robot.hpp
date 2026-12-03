#ifndef VARIETAS_MOVEIT_TEST_ROBOT_HPP
#define VARIETAS_MOVEIT_TEST_ROBOT_HPP

#include <memory>
#include <string>

#include <ament_index_cpp/get_package_share_directory.hpp>
#include <moveit/robot_model/robot_model.h>
#include <srdfdom/model.h>
#include <urdf/model.h>

// An arm from varietas_urdf's test data, with the one planning group a MoveIt
// configuration for it would declare: the chain from the base to the tip.
// A name ending in .urdf is a path to the file itself.
inline moveit::core::RobotModelPtr robot_model(const std::string& name, const std::string& tip,
                                               const std::string& base = "base_link") {
  const bool file = name.size() > 5 && name.compare(name.size() - 5, 5, ".urdf") == 0;
  const std::string path = file ? name
                                : ament_index_cpp::get_package_share_directory("varietas_urdf") +
                                      "/data/" + name + ".urdf";
  auto urdf = std::make_shared<urdf::Model>();
  if (!urdf->initFile(path)) {
    return nullptr;
  }
  const std::string srdf_text =
      "<?xml version=\"1.0\"?><robot name=\"" + urdf->getName() + "\">"
      "<group name=\"manipulator\"><chain base_link=\"" + base + "\" tip_link=\"" + tip +
      "\"/></group></robot>";
  auto srdf = std::make_shared<srdf::Model>();
  if (!srdf->initString(*urdf, srdf_text)) {
    return nullptr;
  }
  return std::make_shared<moveit::core::RobotModel>(urdf, srdf);
}

// The industrial arm, whose last three axes meet: split at its wrist.
inline moveit::core::RobotModelPtr industrial_robot_model() {
  return robot_model("industrial_6r", "flange");
}

// The KUKA iiwa, seven joints: by elimination with one held.
inline moveit::core::RobotModelPtr iiwa_robot_model() {
  return robot_model("lbr_iiwa14", "lbr_iiwa_link_7", "lbr_iiwa_link_0");
}

// An arm of the Universal Robots shape, with no wrist centre: by elimination.
inline moveit::core::RobotModelPtr ur_style_robot_model() {
  return robot_model("ur_style_6r", "tool0");
}

#endif
