========================
MoveIt kinematics plugin
========================

``varietas_moveit`` is a kinematics plugin for MoveIt. For a planning group
that is an arm of six revolute joints, whether its last three axes meet, as on
most industrial arms, or not, as on an arm of the Universal Robots shape, it
replaces the default solver with one that returns every configuration reaching
the pose. An arm of seven or more, the KUKA iiwa say, is solved with the
joints beyond six held, as IKFast's free joints are. Nothing is generated or compiled for the robot. The plugin reads the
URDF MoveIt already holds when it is loaded.

Using it
========

In the MoveIt configuration's ``kinematics.yaml``, name the plugin for the
group.

.. code-block:: yaml

   manipulator:
     kinematics_solver: varietas_moveit/VarietasKinematicsPlugin

The group must be a chain from the arm's base to its flange or tool, as the
Setup Assistant writes it. Timeouts and search resolution are accepted and
ignored, since the plugin does not search.

What happens when it loads
==========================

The chain between the group's base and tip is recovered exactly from the URDF
and solved by the best route it admits. An arm whose last three axes meet is
split at its wrist centre (:doc:`spherical_wrist`), and the arm that places the
centre is solved, by the decoupling where its base sweeps a plane and by
reconstruction where it does not; one whose first three axes meet is split at
its shoulder the same way, taken from the tool. An arm whose second to fourth axes are
parallel and whose last two meet, the Universal Robots shape, is solved in
closed form (:doc:`general_6r`). Any other arm is solved by elimination, which
judges the cuts of its loop. On the arms in
``varietas_urdf/test/data`` this takes about a second and a half for the
industrial one and two thirds of a second for the one of the Universal Robots
shape, and happens once. The log says which route was taken and why. The joint
ranges come from MoveIt rather than the URDF, so ranges set in
``joint_limits.yaml`` are respected.

A group of more than six revolute joints is solved with some held
(:doc:`general_6r`). The parameter ``free_joints``, a list of joint names in the
group's namespace in ``kinematics.yaml``, says which; without it the plugin
takes the first that works, trying the turn of the upper arm first on an arm
of seven. They are reported to MoveIt as the group's redundant joints.

.. code-block:: yaml

   manipulator:
     kinematics_solver: varietas_moveit/VarietasKinematicsPlugin
     kinematics_solver_search_resolution: 0.05
     free_joints: [lbr_iiwa_joint_3]

Other kinds of target than a full pose are IKFast's (:doc:`ik_types`). The
parameter ``ik_type`` names one, as IKFast names it, and ``direction`` gives
the tool's direction in its own frame as ``x,y,z``; a group of five joints is
solved for TranslationDirection5D along its tool's :math:`z` unless told
otherwise. The target is read from the pose MoveIt gives: its position, and its
rotation applied to the tool's direction.

.. code-block:: yaml

   arm_5dof:
     kinematics_solver: varietas_moveit/VarietasKinematicsPlugin
     ik_type: TranslationDirection5D
     direction: "0,0,1"

``getPositionIK`` holds them at the seed's values. ``searchPositionIK`` holds
them at the seed's values first and then sweeps them outward a search
resolution at a time, within their ranges, until a configuration passes the
callback or the timeout ends. A group of fewer than six joints, or one that is
not revolute, is refused at load time, with the reason in the log.

What a query does
=================

A query evaluates the solver at the pose. It returns every configuration that
reaches it, each angle moved by whole turns into its joint's range, and a
configuration that no turn brings inside is dropped. Where a joint can reach an
angle two ways, a joint wider than a turn or one without limits, the plugin
picks the representative nearest the seed, so the arm is not sent round a full
turn. The configurations are ordered by distance from the seed.

The seed therefore decides which configuration comes first, and never whether
one is found. ``getPositionIK`` returns the first, the overload that returns
several returns them all, and ``searchPositionIK`` offers them in order to the
solution callback, so that a configuration rejected for a collision gives way
to the next rather than ending the search. Consistency limits are applied the
same way. A pose with no configuration inside the ranges is reported at once.

At a singular pose, where the configurations form a curve, what is returned
are points of the curve. Where a solver finds nothing at a pose, the plugin
also tries damped Newton steps from the seed, which reach a configuration when
the seed is near one; on the arms tested no reachable pose has needed them,
but they cost nothing where they are not needed.

Against the default solver
==========================

``compare_with_kdl``, built with the package's tests, loads this plugin and
MoveIt's KDL plugin for the same group and asks both for the same 2000
reachable poses from the same random seeds, KDL with a timeout of 50 ms, on
the industrial arm, which the plugin solves in closed form for two parallel
axes and a wrist, on the arm of the
Universal Robots shape, which it solves in closed form, and on the KUKA iiwa,
whose third joint it holds and sweeps, solving the other six in closed form
for a shoulder pair and a wrist at each held value.

.. list-table::
   :header-rows: 1
   :widths: 30 14 16 20 20

   * -
     - solved
     - median
     - 99th centile
     - worst position
   * - industrial, varietas
     - 100.0%
     - 7.6 µs
     - 14.3 µs
     - :math:`1.5\times10^{-14}` m
   * - industrial, KDL
     - 97.8%
     - 1584 µs
     - 51 482 µs
     - :math:`9.8\times10^{-6}` m
   * - Universal Robots shape, varietas
     - 100.0%
     - 16.8 µs
     - 28.9 µs
     - :math:`2.1\times10^{-14}` m
   * - Universal Robots shape, KDL
     - 99.6%
     - 970 µs
     - 30 301 µs
     - :math:`1.0\times10^{-5}` m
   * - KUKA iiwa, varietas
     - 100.0%
     - 10.1 µs
     - 1927 µs
     - :math:`9.0\times10^{-12}` m
   * - KUKA iiwa, KDL
     - 99.8%
     - 346 µs
     - 14 249 µs
     - :math:`1.0\times10^{-5}` m

On the arms of real robots OpenRAVE ships, written as URDFs by
``tools/vs_ikfast/arm_to_urdf.py`` and compared by ``compare_with_kdl arm.urdf
base_link tool``, the same way, with TRAC-IK beside KDL where pluginlib finds
it. TRAC-IK is not released for Humble; it was built from its ``jazzy``
branch (``ac8ad6e``), with the two MoveIt headers its plugin includes renamed
from ``.hpp`` to ``.h``, and run with ``solve_type`` ``Speed``, passed as
``--ros-args -p robot_description_kinematics.manipulator.solve_type:=Speed``.
Its ROS 2 default, ``Distance``, searches for the whole timeout for the
solution nearest the seed, and takes 50 ms on every pose.

.. list-table::
   :header-rows: 1
   :widths: 30 14 16 20 20

   * -
     - solved
     - median
     - 99th centile
     - worst position
   * - PUMA 560, varietas
     - 100.0%
     - 8.0 µs
     - 12.6 µs
     - :math:`9.2\times10^{-16}` m
   * - PUMA 560, KDL
     - 98.4%
     - 2193 µs
     - 51 627 µs
     - :math:`9.9\times10^{-6}` m
   * - PUMA 560, TRAC-IK
     - 100.0%
     - 254 µs
     - 960 µs
     - :math:`1.3\times10^{-5}` m
   * - Mitsubishi PA10, varietas
     - 100.0%
     - 9.7 µs
     - 699 µs
     - :math:`3.9\times10^{-14}` m
   * - Mitsubishi PA10, KDL
     - 99.7%
     - 744 µs
     - 20 489 µs
     - :math:`9.9\times10^{-6}` m
   * - Mitsubishi PA10, TRAC-IK
     - 100.0%
     - 280 µs
     - 681 µs
     - :math:`1.6\times10^{-5}` m
   * - Barrett WAM, varietas
     - 100.0%
     - 9.6 µs
     - 564 µs
     - :math:`7.2\times10^{-15}` m
   * - Barrett WAM, KDL
     - 99.9%
     - 769 µs
     - 16 775 µs
     - :math:`9.9\times10^{-6}` m
   * - Barrett WAM, TRAC-IK
     - 100.0%
     - 276 µs
     - 699 µs
     - :math:`1.5\times10^{-5}` m
   * - Schunk LWA3, varietas
     - 100.0%
     - 9.7 µs
     - 602 µs
     - :math:`2.1\times10^{-13}` m
   * - Schunk LWA3, KDL
     - 99.5%
     - 824 µs
     - 33 047 µs
     - :math:`1.0\times10^{-5}` m
   * - Schunk LWA3, TRAC-IK
     - 100.0%
     - 314 µs
     - 863 µs
     - :math:`1.4\times10^{-5}` m
   * - PR2 arm, varietas
     - 100.0%
     - 15.3 µs
     - 671 µs
     - :math:`2.7\times10^{-14}` m
   * - PR2 arm, KDL
     - 100.0%
     - 938 µs
     - 17 560 µs
     - :math:`9.9\times10^{-6}` m
   * - PR2 arm, TRAC-IK
     - 100.0%
     - 293 µs
     - 875 µs
     - :math:`1.4\times10^{-5}` m
   * - PR2 arm on its torso, varietas
     - 100.0%
     - 321 µs
     - 4370 µs
     - :math:`1.5\times10^{-8}` m
   * - PR2 arm on its torso, KDL
     - 100.0%
     - 535 µs
     - 13 093 µs
     - :math:`9.8\times10^{-6}` m
   * - PR2 arm on its torso, TRAC-IK
     - 100.0%
     - 498 µs
     - 2734 µs
     - :math:`1.6\times10^{-5}` m
   * - Kawada HIRO-NX arm, varietas
     - 100.0%
     - 149 µs
     - 819 µs
     - :math:`9.5\times10^{-12}` m
   * - Kawada HIRO-NX arm, KDL
     - 99.5%
     - 2247 µs
     - 35 512 µs
     - :math:`9.8\times10^{-6}` m
   * - Kawada HIRO-NX arm, TRAC-IK
     - 100.0%
     - 351 µs
     - 1799 µs
     - :math:`1.6\times10^{-5}` m

Where the seed's held values do not reach the pose, the plugin finds values
that do by a damped least-squares iteration on the whole arm, with the
geometric Jacobian, from the seed and then from random configurations as KDL
restarts; the exact solve is tried once the iteration is within a millimetre,
and the sweep that follows tries the ends of a held joint's range as well as
its steps, since a pose at the edge of what the arm reaches is reached only
near them. The median is 25 to 30 times TRAC-IK's below on the arms of six
and seven joints, and the 99th centile within 3% of it or under; on the PR2
on its torso, two joints held, the median is below TRAC-IK's and the 99th
centile, 4.4 ms, above its 2.7 ms. Of the joints an arm of seven or more
could hold, the plugin takes sliding joints first and the first choice whose
six admit a closed form, decided from the geometry without building a solver.

KDL iterates from the seed and stops at the first configuration it converges
to, or at the timeout, which is where its 99th centile sits. The plugin
evaluates a solution worked out when it was loaded, so it costs about the same
whatever the seed, and it returns all eight configurations where KDL returns
one. On the iiwa its 99th centile is the sweep: where no configuration at the
seed's held value is inside the joints' ranges, it tries held values further
out until one is.
