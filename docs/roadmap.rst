=======
Roadmap
=======

What is missing is named rather than hedged. None of it is a matter of tuning;
each is a piece of computer algebra that has to be built.

The modular gcd over :math:`\Q(\p)` that used to head this page is done
(:doc:`api/codegen`), and so is the reconstruction that took over where it
stopped being enough (:doc:`status`).

Seven joints
============

**Why.** Redundant arms, the iiwa, the Franka, the Kinova, have a curve of
configurations at every pose, and the counts refuse them. A planner wants one
point of the curve at a time, chosen by something it can name: an elbow angle,
or one joint held.

**What is needed.** One joint, or the angle of the plane through shoulder,
elbow and wrist, taken as a parameter; for each value of it the other six
joints are an arm of six revolute joints, and :doc:`guide/general_6r` solves
that in a tenth of a millisecond. A joint held is a fixed placement, so the
six-joint arm is an ordinary one and its cuts are judged as any other's; an
elbow angle is a constraint, and needs either its own elimination or a joint
it can be traded for. Then the plugin exposes the parameter as MoveIt's
redundant joint.

Roots that a cut always has
===========================

**Why.** Some cuts have roots that are no configuration at the same tangents
at every pose: on a spherical wrist with skewed axes, some complete cuts have
four at each of two. They coincide, so every query by such a cut takes the
fallback for coinciding roots, and the solver can use the cut only as a
backup (:doc:`guide/general_6r`). An arm all of whose complete cuts were like
that would pay the fallback on every query.

**What is needed.** The factor of :math:`\det\Sigma(x)` that does not depend
on the pose, as the greatest common divisor of the determinants at two poses,
modulo a prime and then over :math:`\Q`; and its roots set apart at run time
without losing a configuration whose kept angle falls near one. A four-fold
root moves by about :math:`10^{-4}` under rounding, which is the difficulty.

A certificate for the reconstruction
====================================

**Why.** :cpp:func:`varietas::ik::reconstructed_position_ik` is checked exactly
at rational poses, and a wrong answer that survives those checks would need the
error to vanish at every one of them; but a check at points is evidence, not a
proof, and the symbolic solve it replaces was a proof.

**What is needed.** An exact test of the reconstructed matrices as rational
functions. The candidates are a degree bound on the entries, from which a
finite number of exact point checks becomes a proof by the usual count of the
zeros of a polynomial, or a direct verification that the reconstructed action
matrices commute and annihilate the generators over :math:`\Q(\p)`, which is
arithmetic on functions of tens of terms rather than of thousands.

A second chart for the half-angle substitution
==============================================

**Why.** :math:`t = \tan(q/2)` sends :math:`q = \pi` to infinity, and a full
three-joint solver therefore refuses every target that can only be reached, in
one of its families, with a joint at exactly :math:`\pi`; for a base that yaws
about :math:`z` that is the whole plane :math:`y = 0`
(:doc:`guide/generated_headers`).

**What is needed.** A second solve under the substitution
:math:`t = \tan((q - q_0)/2)` for a fixed rational :math:`q_0`, emitted
alongside the first, with the runtime choosing whichever chart is further from
its poles.

The other half of the lifted basis
==================================

**Why.** Fixed-pose bases over :math:`\Q` are lifted from :math:`\F_p` now
(:doc:`api/codegen`), and that is what brought six joints within reach of
the fixed-pose path. The check over :math:`\Q` proves that the lifted ideal
contains the true one, and not that it is no larger. The reconstruction has
the same gap and closes it with exact checks at rational poses, which are now
lifted bases themselves unless asked otherwise.

**What is needed.** Each element of the lifted basis written over the
generators, with cofactors that can be multiplied out over :math:`\Q`. The
cofactors could be lifted as the basis is, from F4 runs that record them, and
checking them is multiplication rather than reduction. Or a degree bound for
those cofactors, after which membership is one linear system.

Faster row operations
=====================

**Why.** On six joints the images after the first are replayed from it now
(:doc:`api/codegen`), and a replay does only the reductions that produced a
basis element, about a second on the industrial arm against two and a half
for a full run. What is left of a replay is almost all row operations, and
four images at a time contend for memory: a replay alone takes a second, and
four together about one and a half.

**What is needed.** The row operations written for the machine: delayed
reduction modulo :math:`p` across several rows, rows stored by blocks so that
a pivot's columns are read from cache rather than memory, and the reducer rows
that only ever served reductions to zero left out of the replay. The same
replay could serve the reconstruction, whose samples share their shape too,
once its samples rather than its linear systems are what it spends its time
on.

The linear systems of the reconstruction
========================================

**Why.** With the sampling and the checks cheap, the arm with three pairwise
skew axes spends three quarters of its 6.6 s in the linear systems that turn
values into coefficients, a dense elimination per matrix entry.

**What is needed.** The systems for different entries share their matrix
except for one diagonal scaling, and could share most of the elimination. A
sparse interpolation, Zippel's or Ben-Or and Tiwari's, would need fewer
samples as well.

Components over extensions of the rationals
==============================================

**Why.** :cpp:func:`varietas::irreducible_components` finds the components of
a variety over :math:`\Q`, including those no single basis element shows: three
skew lines on one cubic surface, two pairs of points each defined over
:math:`\Q`. What it cannot find is a component that is defined only over an
extension: :math:`y^2 - 2x^2` is two planes over :math:`\Q(\sqrt 2)`, and one
component over :math:`\Q`. For a singular locus that matters when the pieces
are real, as those two planes are.

**What is needed.** Factorisation over an algebraic extension of :math:`\Q`,
by Trager's norm method on the multivariate factorisation already in place, or
an absolute factorisation of the image polynomial :math:`f` the projection
already computes: its factors over :math:`\overline{\Q}`, grouped into orbits,
are the components over each field of definition, and the real ones are those
whose field embeds in :math:`\mathbb{R}`.

**What the factorisation still lacks.** The leading coefficient in the main
variable is imposed whole on both halves of each division rather than shared
out by Wang's method, so the lifting runs to the degree of :math:`l f` rather
than of :math:`f`. The univariate recombination is exponential in the worst
case, which the polynomials of Swinnerton-Dyer reach; van Hoeij's lattice
reduction is the cure.

Not on the roadmap
==================

**A parametric solver for a full pose.** A general pose is six parameters:
twelve matrix entries are not independent, and a general point of :math:`\A^{12}`
is not a rigid motion at all. The parametric path reaches a position, three
parameters, and a full pose is a different problem rather than a larger one.
The fixed-pose path (:doc:`guide/pose_ik`) buys orientation back exactly, at
one pose, and the elimination of :doc:`guide/general_6r` does once for the arm
what that path does at every pose, and answers any pose in doubles.

**Radicals.** varietas cannot take one, and would not want to where it can: the
pinched torus keeps a :math:`z^2` that records the order of contact the set alone
forgets (:doc:`theory/singularities`).

**Semialgebraic reach.** The reachable set of an arm has a boundary, boundaries
are inequalities, and no ideal expresses one. What the library returns is the
Zariski closure, and it says so (:doc:`theory/workspace`).
