======
Status
======

Version 0.4.0. What follows is what the library does, what it costs, and what it
refuses, the last being the largest part, and deliberately.

.. list-table::
   :header-rows: 1
   :widths: 62 38

   * - Construction
     - State
   * - Monomials, polynomials, orders
     - complete
   * - Division, Buchberger, reduced bases, membership
     - complete
   * - F4 over :math:`\F_p`
     - complete, agrees with Buchberger
   * - Bases over :math:`\Q` lifted from :math:`\F_p`
     - complete, checked to contain the true ideal
   * - Dimension, saturation, elimination
     - complete
   * - Quotient algebra, action matrices, spectral solving
     - complete
   * - Exact rationals over GMP
     - complete
   * - Chains, validation, exact geometry
     - complete
   * - URDF front end with audit
     - complete
   * - Half-angle and trigonometric rationalisation
     - complete
   * - Workspace implicitization
     - complete
   * - Singular locus, dimension, workspace image
     - complete
   * - Code emission
     - complete
   * - URDF → header pipeline
     - complete
   * - First-joint decoupling
     - complete
   * - Six joints with a spherical wrist, full pose
     - complete
   * - Joint ranges in generated and runtime solvers
     - complete
   * - A spherical wrist after two parallel axes, full pose
     - complete, closed form in the kernel, about 3 µs a pose, as fast as
       IKFast on the same arms
   * - A spherical wrist after a shoulder pair, either way round, full pose
     - complete, closed form in the kernel, about 3 µs a pose
   * - A spherical wrist after any three turns, either way round, full pose
     - complete, closed form by Pieper's quartic, 5 to 9 µs a pose
   * - A spherical wrist after a slide along a turn's axis and a turn
     - complete, closed form, about 4 µs a pose on the PR2's arm on its torso
   * - Three parallel axes, full pose
     - complete, closed form, about 8 µs a pose, the corner where the elbow
       is straight and the wrist singular among them; with the last two axes
       not meeting, for kinds of target with a route behind it
   * - Six joints of any shape by elimination, full pose
     - complete, every configuration, a tenth of a millisecond a pose, for
       an arm that admits none of the closed forms
   * - Prismatic joints in the elimination
     - complete, anywhere but the joint a cut removes
   * - More than six joints, some held (free joints)
     - complete, in process, as a header and in MoveIt; by a closed form
       where the six admit one, about 3 µs a pose on the PA10, the WAM and
       the LWA3, as IKFast's solvers for them take
   * - IKFast's sixteen kinds of target
     - complete, in process, as a header and in MoveIt; in closed form for
       planar arms, SCARAs, pan-and-tilt heads and a position on three
       turns
   * - Measured against IKFast
     - on every kind of target and on the arms of real robots OpenRAVE
       ships: the same configurations, at its pace or faster
       (:doc:`guide/ik_types`)
   * - MoveIt kinematics plugin
     - complete, every kind of target, free joints
   * - Pose inverse kinematics at a given target
     - complete, to six joints
   * - Modular gcd over :math:`\Q(\p)`
     - complete, certified
   * - Parametric solve reconstructed from fixed poses
     - complete, checked at rational poses
   * - Newton refinement in generated solvers
     - complete
   * - Factorisation over :math:`\Q`
     - complete, any number of variables
   * - Decomposition along the factors
     - complete, exact union
   * - Irreducible components
     - complete over :math:`\Q`; not yet over its extensions

The unfinished half of the last row is in the :doc:`roadmap`.

What refusal looks like
=======================

The library refuses more than it accepts, which is the point, and the counts
settle most of it before any Gröbner basis is attempted.

Fewer pose coordinates than unknowns cannot give a finite solution set:
:math:`P` polynomials in :math:`N` variables cut out components of dimension at
least :math:`N-P`, and saturation only removes components. More coordinates than
unknowns cannot give a nonempty one: the positions an :math:`N`-joint arm
reaches form a variety of dimension at most :math:`N`, the parameters are
transcendentals rather than a point of that variety, and a general pose is
simply out of reach, and the ideal is the unit ideal.

So :math:`P=N` is the only arrangement that can produce a solver at all, and
both other cases are rejected by counting. A coordinate left out of the
parameter list is separately checked to be identically zero before its equation
is dropped, since dropping an equation that constrains the joints would silently
answer about a larger variety. What counting cannot catch, two joints turning
about one axis for instance, the quotient dimension does.

Two things that were once wrong
===============================

Worth recording, because the tests that pin them down read oddly without the
history.

**The denominator guard compared against zero.** That is the wrong question in
floating point: a denominator that vanishes mathematically almost never
evaluates to ``0.0``, it evaluates to whatever the cancellation between its
terms leaves behind. On the planar 2R arm the pole is the circle
:math:`x^2+y^2+2x=0`, an artefact of the elimination rather than anything the
arm cannot reach, and at :math:`(-1.6, 0.8)`, which is on it exactly over
:math:`\Q`, the same expression in doubles comes to about
:math:`4\times10^{-16}`. The guard did not fire, the matrices were formed by
dividing by that, and one of the two returned branches did not reach the target,
with neither the count nor the status saying so. The guard now compares each
denominator against the sum of the magnitudes of the terms that produced it.

**Monomial exponents were held in a** ``uint8_t``. Parameter polynomials over a
function field reach that ceiling (degree 254 in one variable was observed in
an underdetermined system), after which a product wrapped to a different
monomial and a polynomial that divided another silently stopped dividing it.
Exponents are sixteen bits now, and the product asserts rather than wraps, which
is the half that matters.

.. _the-cost:

The third thing is scale
========================

It is the one that decided what this pipeline is for. **The cost is not in the
arm but in the number of parameters adjoined**, and in what the solve carries on
the way.

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - System
     - Field
     - Symbolic
     - Reconstructed
   * - Planar 2R
     - :math:`\Q(x,y)`
     - ~10 ms
     - ~5 ms
   * - Anthropomorphic 3R, fixed pose
     - :math:`\Q`
     - 4 ms
     - —
   * - Anthropomorphic 3R, decoupled
     - :math:`\Q(r,z)`
     - ~20 ms
     - —
   * - Anthropomorphic 3R
     - :math:`\Q(x,y,z)`
     - ~20 s
     - 0.06 s
   * - Base off its own axis (no sweep)
     - :math:`\Q(x,y,z)`
     - ~35 s
     - 0.06 s
   * - Elbow displaced sideways (no sweep)
     - :math:`\Q(x,y,z)`
     - not in 54 min, 29 GB
     - 0.05 s
   * - Shoulder displaced (the demonstration arm)
     - :math:`\Q(x,y,z)`
     - not after 60 min
     - 0.28 s
   * - Three pairwise skew axes (no sweep)
     - :math:`\Q(x,y,z)`
     - not after 60 min
     - 6.6 s

The 3R arm at a fixed pose returns a basis of six elements and
:math:`\dim_k A = 4`, exactly the four branches such an arm is known to have.
The arm is not the difficulty.

The first difficulty was cancellation
=====================================

``rational_function`` normalises after every coefficient operation, and with the
subresultant gcd the cancellation was what the run was made of, about **86%**
of the time, at a cost per call growing as about the **fourth power** of the
number of terms in the operands. ``paper/parametric_cost/parametric_cost.pdf`` reports the
experiment that settled what to do about it. Repeating the three-parameter
solve over :math:`\F_p(x,y,z)`, where coefficient arithmetic is a machine
multiplication, did not complete either, and the choice of field was worth a
bounded factor of thirteen. Computing the same remainder sequence over several
primes could not have been enough.

The gcd is now Brown's dense modular algorithm, certified by exact division
over :math:`\mathbb{Z}` (:doc:`api/codegen`). On the same operands its cost
grows as about the 1.5th power of the size, and at 455 terms it takes
**under 5 ms against 91 s**. The anthropomorphic arm over :math:`\Q(x,y,z)`, which
produced nothing in fifteen minutes, finishes in about twenty seconds, with the
gcd half of it.

The second was swell
====================

On arms with offsets the symbolic solve still does not finish, and the gcd is
no longer why. With the elbow displaced a quarter of a link sideways the
parameter polynomials Buchberger carries reach **sixteen thousand terms**, the
gcd is a quarter of the time, and the rest is arithmetic on those polynomials.
The action matrices the solve would produce have entries of fourteen terms at most.

The reconstruction (:cpp:func:`varietas::ik::reconstructed_position_ik`) never
forms the intermediate functions. It solves the arm at many poses over prime
fields and recovers each matrix entry from its values; the table above is the
result. It has no final exact test, so it is **checked** at rational poses
instead, against a fixed-pose basis over :math:`\Q` lifted from
:math:`\F_p`, or computed by Buchberger when ``buchberger_checks`` asks for an
exact comparison, and where both finish the two agree entry for entry. The
symbolic solve stays the default of ``urdf_codegen`` because it is certified;
``--reconstruct`` is the route for the arms it cannot reach.

The way to solve a three-joint arm that admits it is still to sweep the base
joint out (:doc:`guide/decoupling`), which is exact, takes tens of
milliseconds, and its header is several times cheaper to call.

Against a real robot
====================

Run against the KUKA iiwa in ``varietas_urdf/test/data``, the parametric path
declines, and the way it declines is the useful part; the arm itself is solved
another way.

The chain recovers exactly, with the audit moving no joint by more than
:math:`5\times10^{-12}` radians, and then has **seven joints**, which is four
more than a tool position can constrain, so ``urdf_codegen`` says so and stops.
With ``--elimination --free lbr_iiwa_joint_3`` it holds the third joint, as
IKFast holds a free joint, and writes a header for the full pose, eight
configurations for each value of the held joint (:doc:`guide/general_6r`).
With the third joint held, its first two axes and its last three still meet,
so the six left take the closed form for a shoulder pair and a wrist, in
process and in the header, about 4.5 µs a pose; the MoveIt plugin does the
same and sweeps the held joint.

Truncating the chain does not rescue it either. Taking the tip to be
``lbr_iiwa_link_3`` gives three joints, but that link's frame is the third
joint's own frame, so the tool sits on the axis that joint turns about and
cannot be moved by it. The position problem is a two-joint problem wearing three
joints, the reduced system comes out positive-dimensional, and the dimension
check catches it in about half a second. **There is no link boundary on this arm
where a well-posed three-joint positioning problem appears.**

That is a fair summary of the reach of the parametric path, which is a tool for
positioning subsystems of up to three joints, not for a seven-axis
manipulator, and the thing it does well is refuse promptly and say which of the
three reasons applies. Full poses of whole arms are taken by the closed forms
where the arm admits one, and by the elimination otherwise.

The fixed-pose path
===================

Six joints at a full pose take about eight seconds, four on an arm of the
Universal Robots shape, by a basis over :math:`\Q` lifted from :math:`\F_p`
from equations split at the middle of the chain;
by Buchberger over :math:`\Q` they had not finished in eight minutes. See
:doc:`guide/pose_ik` for the timings.
