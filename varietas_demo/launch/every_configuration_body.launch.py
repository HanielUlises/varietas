"""The PUMA 560 with a body, following one configuration of a moving target.

As every_configuration.launch.py, with the arm drawn as a body of plain
shapes (puma_560_body.urdf) through robot_state_publisher, in the one
configuration it follows by continuity, as a controller would drive it; the
other configurations varietas returns are drawn as faint ghosts reaching the
same pose. Run with

    ros2 launch varietas_demo every_configuration_body.launch.py
"""

import os

from ament_index_python.packages import get_package_share_directory
from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node


def generate_launch_description():
    share = get_package_share_directory("varietas_demo")
    urdf = os.path.join(share, "urdf", "puma_560_body.urdf")
    with open(urdf) as handle:
        description = handle.read()
    return LaunchDescription(
        [
            DeclareLaunchArgument("period", default_value="20.0"),
            DeclareLaunchArgument("trace", default_value=""),
            DeclareLaunchArgument("rviz", default_value=os.path.join(share, "rviz", "every_configuration_body.rviz")),
            Node(
                package="robot_state_publisher",
                executable="robot_state_publisher",
                parameters=[{"robot_description": description}],
                output="log",
            ),
            Node(
                package="tf2_ros",
                executable="static_transform_publisher",
                arguments=["--frame-id", "world", "--child-frame-id", "base_link"],
                output="log",
            ),
            Node(
                package="varietas_demo",
                executable="every_configuration_node",
                output="screen",
                parameters=[
                    {
                        "urdf": urdf,
                        "period": LaunchConfiguration("period"),
                        "trace": LaunchConfiguration("trace"),
                        "body": True,
                    }
                ],
            ),
            Node(
                package="rviz2",
                executable="rviz2",
                arguments=["-d", LaunchConfiguration("rviz")],
                output="log",
            ),
        ]
    )
