"""Every configuration of a real six-joint arm at a moving target.

The arm is the PUMA 560 as OpenRAVE models it, solved in process by the route
the MoveIt plugin takes, its closed form for a shoulder pair and a wrist; every
configuration that reaches a moving full-pose target is drawn on one base.
Run with

    ros2 launch varietas_demo every_configuration.launch.py

`urdf:=/path/arm.urdf` draws another arm of six joints, and
`trace:=/path/file.csv` writes every tick to a file, which the recording
script turns into captions.
"""

import os

from ament_index_python.packages import get_package_share_directory
from launch import LaunchDescription
from launch.actions import DeclareLaunchArgument
from launch.substitutions import LaunchConfiguration
from launch_ros.actions import Node


def generate_launch_description():
    share = get_package_share_directory("varietas_demo")
    return LaunchDescription(
        [
            DeclareLaunchArgument("urdf", default_value=os.path.join(share, "urdf", "puma_560.urdf")),
            DeclareLaunchArgument("period", default_value="20.0"),
            DeclareLaunchArgument("trace", default_value=""),
            DeclareLaunchArgument("rviz", default_value=os.path.join(share, "rviz", "every_configuration.rviz")),
            Node(
                package="varietas_demo",
                executable="every_configuration_node",
                output="screen",
                parameters=[
                    {
                        "urdf": LaunchConfiguration("urdf"),
                        "period": LaunchConfiguration("period"),
                        "trace": LaunchConfiguration("trace"),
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
