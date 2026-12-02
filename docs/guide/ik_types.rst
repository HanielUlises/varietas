=============================
IKFast's kinds of target
=============================

IKFast solves sixteen kinds of target, which it calls IK types: a full pose,
and fifteen that constrain fewer of the tool's coordinates. varietas solves all
sixteen, in process (:cpp:class:`varietas::ik::ik_solver`), as a generated
header (``urdf_codegen --ik-type``), and in MoveIt (:doc:`moveit`).

How
===

Each kind but two is turned into a full pose of the arm with **virtual
joints** appended at its tool, which absorb exactly the freedom the target
leaves. A position and a direction leave the turn about the direction, so one
virtual revolute joint about it. A ray leaves that and the slide along it. A
position alone leaves every turn, so a virtual spherical wrist. The padded arm
is solved by elimination (:doc:`general_6r`), which takes prismatic joints, and
the virtual joints' values are dropped. A number of the target's own that
changes the virtual chain, the angle of a cone or the point on the tool of
TranslationLocalGlobal6D, is the value of a virtual joint held as a free joint
is.

Virtual joints can absorb more than the freedom they stand for: two turns
about :math:`x` and :math:`y` make a half turn about :math:`z`, so a planar arm
padded with them would also reach the orientation half a turn from the one
asked. So every configuration is checked against the target as its kind states
it, by the arm's own forward kinematics, and kept only if it strikes it.

Rotation3D and Direction3D are the two exceptions. The three virtual slides
that would absorb a free position leave every cut of the loop degenerate, and
both are solved in closed form instead, by the subproblems of Paden and Kahan
that also split a spherical wrist.

The direction of a target is a direction of the tool, fixed in its own frame:
the tool's :math:`z` unless told otherwise, as an exact rational unit vector.

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - Kind
     - joints
     - virtual joints, or how
   * - Transform6D
     - 6
     - none
   * - TranslationDirection5D
     - 5
     - a turn about the direction
   * - Ray4D
     - 4
     - a turn about the direction, a slide along it
   * - TranslationXAxisAngle4D, Y, Z
     - 4
     - a spin about the direction, a held turn by the cone's angle, a turn
       about the world's axis
   * - TranslationXAxisAngleZNorm4D, YAxisAngleXNorm4D, ZAxisAngleYNorm4D
     - 4
     - a spin about the direction, a tilt out of the plane, which a SCARA's
       direction never leaves
   * - Translation3D
     - 3
     - a spherical wrist
   * - TranslationLocalGlobal6D
     - 3
     - three held slides to the tool's point, a spherical wrist
   * - TranslationXYOrientation3D
     - 3
     - a slide along :math:`z`, turns about :math:`x` and :math:`y`
   * - Rotation3D
     - 3
     - closed form
   * - Lookat3D
     - 2
     - a turn about the direction, a slide along it, two turns
   * - Direction3D
     - 2
     - closed form
   * - TranslationXY2D
     - 2
     - a slide along :math:`z`, three turns

Joints beyond the kind's are held as free joints, as in IKFast. On random
configurations of an arm of each kind, the general arm cut to the joints the
kind needs, the planar arms, and a SCARA in three orientations for the norm
kinds, the configuration comes back every time and every answer strikes the
target.

Using it
========

.. code-block:: cpp

   #include "varietas/ik/ik_types.hpp"

   auto solver = varietas::ik::ik_solver::build(
       five_joint_arm, varietas::ik::ik_type::translation_direction5d, &why);
   varietas::ik::ik_target t;
   t.position = {0.4, 0.1, 0.5};
   t.direction = {0.0, 0.0, -1.0};  // the tool's z pointing down
   const int found = solver->solve(t, nullptr, out, 16);

As a header, from a URDF:

.. code-block:: sh

   ros2 run varietas_urdf urdf_codegen arm.urdf arm_ik.hpp --name arm_ik \
       --ik-type TranslationDirection5D --direction 0,0,1

In MoveIt, the parameter ``ik_type`` names the kind for a group, and a group of
five joints is solved for TranslationDirection5D along its tool's :math:`z` by
default (:doc:`moveit`).

Against IKFast
==============

IKFast's own generated solvers, from the ``ikfast-pybind`` package (0.1.2),
were compiled beside varietas and asked for the same 2000 random poses: the
KUKA KR6 R900 and the ABB IRB 4600 at full pose, and the Franka Panda with
its last joint free, as IKFast generated it. The arm varietas solves is
rebuilt from IKFast's own forward kinematics, each joint's axis and a point on
it, snapped to exact rationals; both are built with ``-O2`` and timed on one
machine. ``tools/vs_ikfast/run.sh``, given the unpacked package's ``src``
directory, builds and runs it.

.. list-table::
   :header-rows: 1
   :widths: 22 22 18 18 20

   * - arm
     - solver
     - median
     - 99th centile
     - the pose's own configuration
   * - KUKA KR6 R900
     - IKFast
     - 3.1 µs
     - 3.6 µs
     - 2000 of 2000
   * -
     - varietas
     - 3.9 µs
     - 4.3 µs
     - 2000 of 2000
   * - ABB IRB 4600
     - IKFast
     - 3.5 µs
     - 3.8 µs
     - 1884 of 2000
   * -
     - varietas
     - 3.8 µs
     - 4.2 µs
     - 1880 of 2000
   * - Franka Panda, last joint held
     - IKFast
     - 3.4 µs
     - 3.8 µs
     - 2000 of 2000
   * -
     - varietas
     - 4.1 µs
     - 4.4 µs
     - 2000 of 2000

On every arm the two return the same configurations at every one of the 2000
poses, 7.62, 7.38 and 6.81 a pose on average. IKFast's model of the ABB has
its last axis tilted by :math:`4\times10^{-5}` rad, a URDF's quarter turn
written as 1.5708, so that its wrist does not quite meet in a point; both
solvers answer the arm as designed, a pose's own configuration lies
:math:`4\times10^{-5}` from their answer at 120 of the poses, and the worst
pose error, measured by IKFast's forward kinematics, is
:math:`5\times10^{-6}` for IKFast and :math:`4\times10^{-5}` for varietas.
Elsewhere the worst is :math:`10^{-12}` for either.

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * -
     - IKFast
     - varietas
   * - Kinds of target
     - sixteen
     - the same sixteen, each tested on random configurations and on a grid
       of quarter turns, singular configurations among them
   * - Six joints, any shape
     - searches for a closed form, which it does not always find
     - closed forms for a spherical wrist or shoulder after a shoulder pair
       or two parallel axes, and for three parallel axes; elimination for
       any other arm, the configurations counted over :math:`\Q` modulo a
       prime
   * - Free joints
     - yes, discretised in its MoveIt plugin
     - yes, swept in the MoveIt plugin; the six that are not held by a closed
       form where they admit one, as the iiwa's and the Panda's do
   * - Prismatic joints
     - yes
     - yes, anywhere but the joint a cut removes
   * - Every configuration
     - yes
     - yes: the tests check that the configuration that made a pose is among
       those returned
   * - Code generation
     - Python with sympy, offline
     - C++ over :math:`\Q`, seconds; or none, solved when MoveIt loads the
       plugin
   * - Output
     - a C++ file
     - a header that needs only Eigen, identical to the solver in process,
       but for held ends whose six take the decoupled wrist or the Universal
       Robots shape, which it solves by elimination

An arm of no special shape takes about 0.1 ms by elimination, where IKFast,
finding no closed form, solves a polynomial of degree sixteen.
