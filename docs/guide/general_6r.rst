=========================
Six joints by elimination
=========================

Most industrial arms have a spherical wrist, and :doc:`spherical_wrist` solves
them by splitting at the wrist centre. Many arms do not. An arm of the
Universal Robots shape has three parallel axes and a wrist whose axes are
offset from one another, and a general arm of six revolute joints has no
structure at all and up to sixteen configurations at a pose. The fixed-pose
path (:doc:`pose_ik`) solves any of them exactly, in seconds a pose. This page
is about solving them in a tenth of a millisecond a pose, with every
configuration, by doing once for the arm the elimination that path redoes at
every pose.

The elimination
===============

The method is Raghavan and Roth's, as Manocha and Canny arranged it. Cut the
arm's loop :math:`O_1R_1\cdots O_6R_6\,\mathrm{Tool} = T` at one joint
:math:`k` and move everything but the three joints before it to the other side:

.. math::

   O_{k-3}R_{k-3}\,O_{k-2}R_{k-2}\,O_{k-1}R_{k-1}\,O_k
   = \mathrm{rest}^{-1}\,R_k^{-1},

where *rest* holds the other two joints and the pose. The turn :math:`R_k`
fixes the origin of its frame and its axis, so applying both sides to that point
:math:`p` and that direction :math:`l` removes the :math:`k`-th joint. Of
:math:`p` and :math:`l` Raghavan and Roth form fourteen quantities:

.. math::

   p,\quad l,\quad p\cdot p,\quad p\cdot l,\quad p\times l,\quad
   (p\cdot p)\,l - 2(p\cdot l)\,p .

On the left each is of degree at most one in :math:`(\cos, \sin)` of each of
the three joints, and on the right in those of each of the other two. Eight
products of the right side's two joints appear, and the six combinations of
the fourteen equations that annihilate them leave six equations in the left
side's three joints. One is kept as the unknown, :math:`x = \tan(q/2)`, and the
other two are expanded into nine monomials of their half-angle tangents.
Multiplying the six equations by one of those two tangents gives twelve in
twelve monomials,

.. math::

   \Sigma(x)\,m = 0, \qquad \Sigma(x) = S_0 + S_1 x + S_2 x^2 ,

and :math:`\det\Sigma(x)` vanishes at the kept tangent of every configuration.

**No Denavit–Hartenberg frames.** The argument is written in them, and they
are not rational in general: the sine of the angle between two skew rational
axes is a square root. Nothing in it needs them. Rotations preserve dot and
cross products, and the identity
:math:`(t\cdot Qw)\,Qu - (t\cdot Qu)\,Qw = t\times Q(u\times w)` brings what a
translation :math:`t` adds to the last quantity back to degree one, so the bound
holds in whatever frames the robot description uses. Each quantity is therefore
determined by its values at three angles of each joint, :math:`0`,
:math:`\pi/2` and :math:`\pi`, whose cosines and sines are exact in any field,
and is interpolated from them. The arm's side is computed so, exactly over
:math:`\Q`, when the solver is built; the pose's side is computed so in doubles
at every query, from nine evaluations of a two-joint chain.

Choosing where to cut
=====================

Where the loop is cut decides whether the elimination works. There are 36
cuts: the joint removed (three choices, with the chain taken either way, which
is six), the joint kept (three) and the joint the six equations are multiplied
by (two). On a general arm every one is sound; on the arms people build many
leave :math:`\det\Sigma` identically zero, among them the textbook cut, at the
sixth joint keeping the third, on both an arm of the Universal Robots shape
and one with a spherical wrist. And a cut whose determinant is not identically
zero can still have roots that are no configuration.

So the cuts are judged for the arm, modulo a prime, at two random poses. The
number of configurations at a general pose is read off the arm's own
saturated pose ideal, one F4 image. :math:`\det\Sigma(x)` is stripped of the
factors :math:`1+x^2` that the substitution introduces and its degree
compared with that number: a cut is **complete** when the degree is at least
the number, so that it misses no configuration, and **exact** when it is
equal, so that every root is one.

.. list-table::
   :header-rows: 1
   :widths: 30 16 14 12 28

   * - Arm
     - configurations
     - complete
     - exact
     - built in
   * - general, no special shape
     - 16
     - 36
     - 12
     - 1.7 s
   * - Universal Robots shape
     - 8
     - 10
     - 6
     - 0.6 s
   * - industrial, spherical wrist
     - 8
     - 22
     - 6
     - 3.3 s
   * - spherical wrist, skewed axes
     - 8
     - 12
     - 0
     - 1.9 s

The last arm has no exact cut. Its best has sixteen roots for eight
configurations, and the solver discards the eight by the pose they reach. The
build is nearly all the F4 image.

A query
=======

``varietas/ik/general_6r_kernel.hpp`` does the run-time half, and includes
Eigen and nothing of varietas.

**The roots.** Eigen's QZ algorithm takes 425 µs on the 24 × 24 pencil
:math:`\Sigma(x)` linearises to, and its ordinary eigensolver 85 µs without
eigenvectors, so the roots come from a companion matrix, which needs the
leading coefficient inverted. That is singular when a configuration has the
kept joint at :math:`\pi`, so the problem is written in the tangent of the
angle measured from one of five origins, whichever leaves the leading matrix
best conditioned, and an origin whose eigenproblem does not converge gives way
to the next. Each real root's monomials are found from its own 12 × 12 matrix
by inverse iteration, and from them the other two joints of the left side. The
right side's two follow from the linear system they were eliminated from, the
removed joint from the loop, and a few Newton steps on the arm's own forward
kinematics take each configuration to the pose. A root that does not reach the
pose within :math:`10^{-8}` is discarded.

**Backup cuts.** Every cut degenerates somewhere: where its right side's eight
columns are nearly dependent, on a set of poses of codimension one, the six
combinations are ill determined and :math:`\Sigma` is nearly singular for
every :math:`x`. On random poses that is a few in ten thousand. So the solver
carries up to three cuts with different right sides, chosen by running every
complete cut on 64 random poses and ranking them by misses, by how often they
needed the fallback below, by roots and by error, and a query that finds the
first badly conditioned solves by the next as well.

**Symmetric and singular poses.** At the poses robots are commanded to, a tool
pointing straight down say, several configurations often share the kept angle,
and then :math:`\Sigma` has a kernel holding all their monomials and no single
vector of it is any of them. At a singular pose the configurations form a
curve. In either case, or when an exact cut rejects a root, the pose is solved
at a pose a ten-thousandth of a radian away, which is generic where it is not,
and each configuration carried back by Levenberg and Marquardt's steps; at a
singular pose they land on the curve, giving points of it. With the elbow of
an arm of the Universal Robots shape straight and its wrist singular at once,
which includes its zero configuration, the pose sits at a corner of the
reachable poses that most nudges leave, and the roots rejected at the pose
itself are carried there instead.

What it costs
=============

Each arm at 20 000 poses of random configurations, and 2000 with every joint
at a multiple of a right angle, many of them singular. The configuration that
made the pose is returned at every random pose and at every symmetric one that
is not singular; at every singular one some configuration is returned, and
every configuration returned reaches its pose within :math:`2\times10^{-8}`.

.. list-table::
   :header-rows: 1
   :widths: 34 22 22 22

   * - Arm
     - median, random
     - 99th centile
     - median, symmetric
   * - general, no special shape
     - 92 µs
     - 122 µs
     - 91 µs
   * - Universal Robots shape
     - 121 µs
     - 143 µs
     - 414 µs
   * - industrial, spherical wrist
     - 135 µs
     - 313 µs
     - 869 µs
   * - spherical wrist, skewed axes
     - 103 µs
     - 126 µs
     - 101 µs

Every cut of the skewed wrist has roots that are no configuration, and on some
of them they sit at tangents that do not change with the pose, four at each of
two, where they coincide at every query and send it to the fallback. The trial
runs that choose the cuts count how often each needs the fallback, so the
solver leads with one whose extra roots never coincide. The symmetric poses of
the other two special arms are mostly singular, and carrying configurations
onto a curve is where their time goes; a pose whose roots coincide goes
straight to a nudged pose rather than through the backup cuts, which would
only see the same.

Using it
========

In process, :cpp:class:`varietas::ik::six_joint_solver` chooses the route: the
wrist split where the arm has a wrist centre, elimination otherwise.
:cpp:class:`varietas::ik::general_6r_solver` is elimination alone.

.. code-block:: cpp

   #include "varietas/ik/six_joint_solver.hpp"

   std::string why;
   auto solver = varietas::ik::six_joint_solver::build(exact_chain, &why);
   double out[16 * 6];
   const int found = solver->solve(position, rotation_row_major, out, 16);

As a header, ``urdf_codegen --elimination`` (:doc:`tools`) writes one from a
URDF, or :cpp:func:`varietas::ik::emit_general_6r` from a solver. The header
carries the kernel's own text, include guard and all, so it needs Eigen alone,
two of them share one copy, and it returns exactly what the solver in process
returns, to the last bit, which the tests check.

.. code-block:: sh

   ros2 run varietas_urdf urdf_codegen ur_style_6r.urdf ur_ik.hpp --name ur_ik --elimination

In MoveIt, the plugin (:doc:`moveit`) takes this route by itself for an arm
without a wrist centre.

Three parallel axes in closed form
==================================

The commonest arm without a wrist centre has a closed form, and the
elimination is not needed for it. When the second, third and fourth axes are
parallel and the fifth and sixth meet at a point :math:`C`, as on the arms
Universal Robots build, the parallel joints move nothing along their common
direction :math:`n`: the component of :math:`C` along :math:`n` is a constant,
one equation in the cosine and sine of the first joint, two solutions. The
direction of the sixth axis along :math:`n` fixes the fifth joint, two more;
the sixth carries one known vector to another about its axis; and the three
parallel joints are a planar arm placing a known point, the third from a
distance, two solutions, the second and fourth after it. Eight configurations,
each taken to the pose by Newton's steps and checked. Whether an arm has the
shape is decided over :math:`\Q` on the exact chain, in its own frames, not
Denavit–Hartenberg ones, and so are the constants; the mirror of the shape,
the third to fifth axes parallel and the first two meeting, is the arm taken
from its tool. :cpp:class:`varietas::ik::six_joint_solver` takes this route
after the wrist split and before the elimination. On the arm of the Universal
Robots shape it returns the same configurations as the elimination at every
one of 2000 random poses, in a median of 13.5 µs against 120.

Prismatic joints
================

A joint that slides by a displacement :math:`d` along its axis enters the
fourteen quantities with degree at most two, by the same identity that bounds a
turning joint's: :math:`p` and :math:`p\cdot l` are linear in :math:`d`,
:math:`p\cdot p` quadratic, and :math:`(p\cdot p)\,l - 2(p\cdot l)\,p`
quadratic once the cubic terms cancel. So it is expanded on
:math:`(d, d^2, 1)` where a turning joint has :math:`(\cos, \sin, 1)`,
interpolated from its values at :math:`d = 1, 0, -1`, which the same grid gives
since the cosines at :math:`0, \pi/2, \pi` are :math:`1, 0, -1`; it enters
:math:`\Sigma` as :math:`d` itself rather than a half-angle tangent, without
the factors :math:`1 + x^2`; and it is read back as a ratio rather than an
angle. The joint a cut removes must turn, since it is a fixed point on its axis
that removes it. The Stanford arm, two turning joints and a sliding boom before
a spherical wrist, and a general arm with a joint sliding along a skew axis
each return the configuration that made the pose at every one of 1000 random
poses. Joint ranges treat a displacement as a displacement, with no whole turns
to add.

More than six joints
====================

A pose is six equations, so an arm of seven joints reaches it along a curve
of configurations. IKFast handles that by **free joints**: hold all but six at
values the caller chooses, and solve the six. varietas does the same.
:cpp:class:`varietas::ik::redundant_solver` folds each held joint, at its
value, into the placement of the joint after it, and solves the six left by
elimination. The configurations are counted and the cuts chosen once, with
the held joints at random values; a cut's left side is computed exactly where
no held joint's placement falls inside it, and otherwise interpolated in
doubles at each query, as the pose's side always is.

Arms with a shoulder whose two axes meet and a spherical wrist, the KUKA
iiwa among them, have two exact symmetries, the flip of the wrist and the
flip of the shoulder, and between them every joint's angle is shared by
pairs of configurations at every pose. The roots of :math:`\det\Sigma` then
coincide in pairs, and the configurations are separated inside the kernel of
:math:`\Sigma` at each root, by a small eigenproblem on the monomials' own
shift structure.

.. code-block:: cpp

   auto solver = varietas::ik::redundant_solver::build(iiwa, {2}, &why);  // hold joint 3
   const double held = 0.3;
   const int found = solver->solve(&held, position, rotation_row_major, out, 8);

On an arm of the iiwa's shape with its third joint held, on the Franka Panda
with its last joint held, as IKFast's Panda solver holds it, and on a general
arm of seven joints with its first, fourth or last held, the configuration
that made the pose comes back at every one of 1000 random poses.

Held joints that are all at the ends of the chain, before the six or after
them, only move the base or the tool of the six between, whose shape is then
fixed, and those six take the best route they admit: a spherical wrist, a
spherical shoulder, or three parallel axes, in closed form. The Panda with its
last joint held has its first three axes meeting at the shoulder, and a query
takes about 20 µs rather than the elimination's 130; so does the iiwa held at
its first or last joint. Held between, the six's shape changes with the held
values, but where at two random values their first two axes meet at a
shoulder and their last three at a wrist, as the iiwa's do with its upper arm
held, they are solved in closed form all the same: the shoulder-to-wrist
distance fixes the third of them, Paden and Kahan's third subproblem, the
direction the first two, their second, and the wrist is a rotation, in about
12 µs a query. Any other six are solved by elimination. ``urdf_codegen
--elimination --free J`` writes the held solver as a header, whose ``solve``
takes the held values first; it carries the shoulder-pair closed form but not
the routes for held ends, which it solves by elimination. The MoveIt plugin
sweeps the held values (:doc:`moveit`).

What it does not do
===================

The count of configurations and the soundness of the cuts are decided modulo
a prime at random poses, and are right with high probability rather than
certainly, as the lifted bases are (:doc:`../status`).

A singular pose has a curve of configurations, and what is returned are
points of it, not the curve.

Seven joints are parametrised by a held joint, as in IKFast, not by the
angle of the elbow's plane, which some planners would rather choose; see
:doc:`../roadmap`.
