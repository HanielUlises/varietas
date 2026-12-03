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

Two shapes of arm are solved in closed form before anything is padded. A
padded arm of six turns with a wrist at either end, which Translation3D's
virtual wrist makes of any three turns, takes the closed forms of
:doc:`general_6r`, Pieper's quartic among them; TranslationLocalGlobal6D's,
whose held slides lie between, takes them at each target. And an arm whose
turns all share one direction and whose slide, if any, is along it, a planar
arm or a SCARA, is solved for TranslationXY2D, TranslationXYOrientation3D
and the Norm4D kinds as a planar arm: the heading is the sum of its angles,
the slide sets the height, and the law of cosines the rest. Either is
decided over :math:`\Q` when the solver is built. A target at which the
wrist's closed form returns nothing that strikes is passed on to the padded
arm; the planar arm's finds every configuration, and none means out of
reach. The padded arm's cuts are ranked on targets of the kind: a kind's
targets can all lie where one cut is ill conditioned, as
TranslationZAxisAngle4D's do on an arm whose first joint turns about
:math:`z`.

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

.. figure:: ../figures/every_configuration.gif
   :alt: Every configuration of a PUMA 560 reaching a moving target, eight arms on one base

   The PUMA 560 as OpenRAVE models it, solved as the MoveIt plugin solves it:
   all eight configurations at every pose of a moving target, about 5 µs a
   pose. ``ros2 launch varietas_demo every_configuration.launch.py``.

.. figure:: ../figures/every_configuration_body.gif
   :alt: The PUMA 560 with a body following one configuration, the others as ghosts

   The same arm with a body of plain shapes, following one configuration as a
   controller would drive it; the other seven are the ghosts, reaching the
   same pose. ``ros2 launch varietas_demo every_configuration_body.launch.py``.

IKFast's own generated solvers, every one the ``ikfast-pybind`` package (0.1.2)
ships (its arms of Universal Robots use another analytic solver), were compiled beside varietas and asked for the same 2000 random poses:
the KUKA KR6 R900, the ABB IRB 4600 and the Kawasaki RS010N at full pose; the
Franka Panda with its last joint free; and the arm of ETH's robotic
fabrication laboratory, six revolute joints on a gantry of three slides, with
one slide free and with all three, as IKFast generated them. The arm varietas
solves is rebuilt from IKFast's own forward kinematics, each joint's axis and a
point on it, snapped to exact rationals, a joint that leaves the rotation as
it was taken as a slide; both are built with ``-O2`` and timed on one machine.
``tools/vs_ikfast/run.sh``, given the unpacked package's ``src`` directory,
builds and runs it.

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
     - 3.4 µs
     - 3.7 µs
     - 1884 of 2000
   * -
     - varietas
     - 3.6 µs
     - 4.1 µs
     - 1880 of 2000
   * - Kawasaki RS010N
     - IKFast
     - 2.4 µs
     - 4.0 µs
     - 2000 of 2000
   * -
     - varietas
     - 3.2 µs
     - 4.8 µs
     - 2000 of 2000
   * - Franka Panda, last joint held
     - IKFast
     - 3.1 µs
     - 3.5 µs
     - 2000 of 2000
   * -
     - varietas
     - 3.9 µs
     - 4.3 µs
     - 2000 of 2000
   * - ETH gantry, one slide held
     - IKFast
     - 3.0 µs
     - 3.4 µs
     - 2000 of 2000
   * -
     - varietas
     - 3.9 µs
     - 4.3 µs
     - 2000 of 2000
   * - ETH gantry, three slides held
     - IKFast
     - 3.1 µs
     - 3.7 µs
     - 2000 of 2000
   * -
     - varietas
     - 3.9 µs
     - 4.4 µs
     - 2000 of 2000

On every arm the two return the same configurations at every one of the 2000
poses, between 6.8 and 7.6 a pose on average, the held slides of the gantry
among them. IKFast's model of the ABB has its last axis tilted by
:math:`4\times10^{-5}` rad, a URDF's quarter turn written as 1.5708, so that
its wrist does not quite meet in a point; both solvers answer the arm as
designed, a pose's own configuration lies :math:`4\times10^{-5}` from their
answer at 120 of the poses, and the worst pose error, measured by IKFast's
forward kinematics, is :math:`5\times10^{-6}` for IKFast and
:math:`4\times10^{-5}` for varietas. Elsewhere the worst is :math:`10^{-12}`
for either.

Every kind of target
--------------------

Every solver the package ships is a full pose on an arm IKFast finds a closed
form for. For the other fifteen kinds, and for an arm of no special shape,
IKFast's solvers were generated by OpenRAVE 0.9, in the Docker image the
MoveIt IKFast tutorial uses (``personalrobotics/ros-openrave``), for the very
arms varietas's own tests of each kind use: the general six-joint arm of no
special shape and that arm cut to the joints a kind needs, the planar arms,
and a SCARA in three orientations. They were generated twice: with the
image's sympy, 0.7.4, with one line of IKFast corrected for the kinds with a
normal direction, which with that sympy multiply a row by a rotation and fail
at once; and with sympy 0.7.1, which MoveIt's IKFast script pins
(``tools/vs_ikfast/Dockerfile``). The table gives the better of the two, and
says where they differ. Each arm was given three hours.
``tools/vs_ikfast/generate_typed.sh`` generates them and
``tools/vs_ikfast/typed_run.sh`` asks both 2000 random targets of the kind,
each answer measured by the forward kinematics of the arm as built, over
:math:`\Q`.

.. list-table::
   :header-rows: 1
   :widths: 24 16 30 30

   * - kind
     - arm
     - IKFast
     - varietas
   * - Transform6D
     - general, 6
     - no solver: the Raghavan and Roth equations "too complex", gave up
       after 43 minutes, and after 46 with sympy 0.7.1
     - 91 µs, 2000 of 2000
   * - TranslationDirection5D
     - general, 5
     - no solver, after 20 minutes
     - 92 µs, 2000 of 2000
   * - Ray4D
     - general, 4
     - no solver: "failed to find a variable to solve"
     - 92 µs, 2000 of 2000
   * - TranslationXAxisAngle4D, Y
     - general, 4
     - no solver: "failed to solveDialytically"
     - 104 µs, 2000 of 2000
   * - TranslationZAxisAngle4D
     - general, 4
     - a solver, after 53 minutes, that returns nothing, even at targets of
       its own forward kinematics
     - 107 µs, 2000 of 2000
   * - Translation3D
     - general, 3
     - a solver that returns nothing, likewise
     - 5.1 µs, 2000 of 2000, by the quartic
   * - TranslationLocalGlobal6D
     - general, 3
     - a solver that returns nothing, likewise
     - 8.8 µs, 2000 of 2000, by the quartic
   * - Rotation3D
     - general, 3
     - no solver: "failed to find a variable to solve"
     - 0.6 µs, 2000 of 2000
   * - Lookat3D
     - general, 2
     - 266 µs, 1955 of 2000; with sympy 0.7.1, no solver
     - 100 µs, 2000 of 2000; the same set at 1951
   * - Direction3D
     - general, 2
     - 0.3 µs, 1946 of 2000
     - 0.2 µs, 2000 of 2000; the same set at 1945
   * - TranslationXY2D
     - planar, 2
     - 0.3 µs, 2000 of 2000
     - 0.2 µs, 2000 of 2000; the same set at all
   * - TranslationXYOrientation3D
     - planar, 3
     - with sympy 0.7.1, 2.6 µs, 1864 of 2000; with 0.7.4, no solver
     - 0.3 µs, 2000 of 2000; the same set at 1864
   * - TranslationXAxisAngleZNorm4D
     - SCARA, 4
     - 0.5 µs, 2000 of 2000
     - 0.3 µs, 2000 of 2000; the same set at all
   * - TranslationYAxisAngleXNorm4D
     - SCARA, 4
     - 0.5 µs, 2000 of 2000
     - 0.3 µs, 2000 of 2000; the same set at all
   * - TranslationZAxisAngleYNorm4D
     - SCARA, 4
     - with sympy 0.7.1, 0.7 µs, 2000 of 2000; with 0.7.4, no solver
     - 0.3 µs, 2000 of 2000; the same set at all

The counts are the targets at which the configuration that made them comes
back. IKFast reads the arm's numbers to a few digits, and its answers miss by
up to :math:`6\times10^{-6}`, which on the two-joint arms leaves a few dozen
configurations further than :math:`10^{-4}` from the one that made the target;
varietas's worst miss is :math:`10^{-11}`. On the planar arm of three IKFast
returns fewer configurations than there are, 1.86 a target of 2. Where IKFast
has no solver, MoveIt's IKFast plugin cannot be built for that arm and kind at
all; the failures on the general arms are the same with either sympy.

Real arms
---------

The robots OpenRAVE ships include models of real arms, and IKFast's solvers
for them were generated in the same image, with sympy 0.7.1, each for the
kind of target its users would ask of it and, for an arm of seven joints or
more, holding the joints OpenRAVE's database chooses
(``tools/vs_ikfast/generate_real.sh``). ``real_arms.py`` writes each arm as
OpenRAVE holds it at its zero configuration; varietas builds the same arm
from it over :math:`\Q`, solves it by the route its MoveIt plugin takes, and
``real_run.sh`` asks both 2000 random targets.

.. list-table::
   :header-rows: 1
   :widths: 28 22 25 25

   * - arm
     - kind
     - IKFast
     - varietas
   * - PUMA 560
     - Transform6D
     - 3.2 µs, 2000 of 2000
     - 2.9 µs, 2000 of 2000, a shoulder pair and a wrist; the same set at all
   * - Mitsubishi PA10, one joint held
     - Transform6D
     - 3.1 µs, 2000 of 2000
     - 3.2 µs, 2000 of 2000; the same set at 1999
   * - Barrett WAM, one held
     - Transform6D
     - 3.2 µs, 2000 of 2000
     - 3.2 µs, 2000 of 2000; the same set at all
   * - Schunk LWA3, one held
     - Transform6D
     - 3.1 µs, 1999 of 2000
     - 3.2 µs, 2000 of 2000; the same set at 1998
   * - PR2 arm, one held
     - Transform6D
     - 44 µs, 2000 of 2000
     - 5.7 µs, 2000 of 2000, two parallel axes and a wrist; the same set at
       1999
   * - PR2 arm on its torso slide, two held
     - Transform6D
     - 3.8 µs, 2000 of 2000
     - 3.9 µs, 2000 of 2000, a slide along a turn's axis, a turn and a
       wrist; the same set at all
   * - Kawada HIRO-NX arm
     - Transform6D
     - 256 µs, 1837 of 2000
     - 117 µs, 2000 of 2000, by elimination; the same set at 1496
   * - KUKA youBot arm
     - TranslationDirection5D
     - 16 µs, 1999 of 2000
     - 9.5 µs, 2000 of 2000, three parallel axes; the same set at 1999
   * - Neuronics Katana
     - TranslationDirection5D
     - 7.1 µs, 2000 of 2000
     - 7.3 µs, 2000 of 2000, three parallel axes; the same set at all
   * - PR2 head, HIRO-NX head
     - Lookat3D
     - 0.6 µs, 2000 of 2000
     - 0.6 µs, 2000 of 2000; the same set at all

The youBot and the Katana, asked for a position and a direction, are padded
to six joints with three parallel axes, and solved by that closed form; the
youBot's fifth and sixth axes miss each other by under a millimetre, and the
first and fifth joints are then solved together, by a quartic. On the arms of
seven joints, holding one between the six, the six's frame is prepared
with the held joints at zero and turned rigidly by their values at each
query. Where IKFast misses configurations, on the HIRO-NX arm, its solver
rounds the arm's numbers; on that arm, which has no closed form, varietas
eliminates and IKFast solves a polynomial of high degree.

Side by side
------------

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
     - closed forms for a spherical wrist or shoulder after any three
       turns, by Pieper's quartic, and for three parallel axes; elimination
       for any other arm, the configurations counted over :math:`\Q` modulo
       a prime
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
