=========
Changelog
=========

Unreleased
==========

* A single root of :math:`\det\Sigma` that reaches no configuration, with
  another real root within ``near_tolerance`` (1e-3, relative), is taken for
  one of two that nearly coincide, just outside ``cluster_tolerance``, and
  the two are solved again as a cluster. At a pose of the Stanford arm with
  two roots 1e-5 to 1e-4 apart, two of the eight configurations had been
  lost, the pose's own among them; all eight now come back. About one pose
  in two thousand of that arm was affected.
* ``varietas_python``: Python bindings. ``varietas.Solver.from_urdf`` builds
  the solver the MoveIt plugin builds, for a full pose, with joints held, or
  for any of IKFast's kinds of target, and ``solve`` returns every
  configuration as a NumPy array, in 4.6 µs a call from Python on the
  industrial test arm (:doc:`guide/python`).
* Families at a singular pose: ``varietas::ik::coincident_axes`` (and
  ``Solver.families`` in Python) names the pairs of joints whose axes lie on
  one line at a configuration, along which the configurations reaching the
  pose form a family of one parameter, as IKFast reports with a free
  parameter (:doc:`guide/python`). ``family_tangent`` and ``walk_family``
  find and walk a family of any shape on an arm of six joints, a shoulder
  singularity among them, from the Jacobian's null direction and a corrected
  step along it.
* MoveIt plugin: of the joints an arm of seven or more could hold, sliding
  joints first and the first choice whose six take a closed form, decided
  from the geometry (``redundant_detail::closed_when_held``); and where the
  seed's held values do not reach the pose, held values are found by a damped
  least-squares iteration on the whole arm, from the seed and from random
  restarts, and solved exactly there; the sweep tries the ends of a held
  joint's range as well as its steps. Against KDL on the real arms OpenRAVE
  ships, varietas solves every pose, the PR2's arm on its torso among them
  (from 81%), where KDL solves 98.2% to 100% (:doc:`guide/moveit`).
* ``compare_with_kdl`` takes a URDF, its base and its tip, and compares
  TRAC-IK too where pluginlib finds it. The held-value iteration uses the
  geometric Jacobian and tries the exact solve every ten steps; the search no
  longer runs the damped steps from the seed at held values the pose is not
  reachable at, which made an empty solve cost 80 µs in place of one. Against
  TRAC-IK in its Speed mode, the 99th centile on the arms of seven joints is
  0.15 to 0.19 ms to its 0.69 to 0.86, and on the PR2 on its torso 0.88 ms to
  its 2.8 (:doc:`guide/moveit`).
* The papers moved to ``paper/``: ``paper/general_6r`` and
  ``paper/parametric_cost``, each ready for arXiv with ``make arxiv``.

0.4.0
=====

As complete as IKFast. Arms of seven joints or more are solved with joints
held, as IKFast holds its free joints; prismatic joints are taken anywhere
but the joint a cut removes; all sixteen of IKFast's kinds of target are
solved, in process, as headers and in MoveIt. A spherical wrist or shoulder
has a closed form after any three turns, by Pieper's quartic, or after a
slide along a turn's axis; three parallel axes have one whether or not the
last two axes meet; planar arms, SCARAs and pan-and-tilt heads have their
own. Against IKFast's own solvers, on the arms its package ships, on every
kind of target and on the arms of real robots OpenRAVE ships, varietas
returns the same configurations at IKFast's pace or faster, and returns
every configuration where IKFast makes no solver, misses some, or makes one
that returns nothing. Irreducible components of a variety over :math:`\Q`.

.. rubric:: Every kind of target, against IKFast

* Closed forms from the arms OpenRAVE ships: ``closed_shape::slide_pair``, a
  slide along the first turn's axis before a turn and a wrist, as the PR2's
  arm on its torso is, 4.6 µs from 111; the closed form for three parallel
  axes in the typed route, and with a fifth and sixth axis that do not meet,
  its first and fifth joints solved together by a quartic, so the youBot
  and the Katana take 9.5 and 7.3 µs for TranslationDirection5D, from 106
  and 83; Lookat3D on two turns, the target in front as IKFast has it, 0.6 µs
  on the PR2's and HIRO-NX's heads, from 118.
* Closed forms with a wrist reuse the cosines and sines their subproblems
  find instead of computing them again from the angles; and an arm of seven
  joints holding one between its six prepares the six's frame once, with the
  held joints at zero, and turns it at each query, its geometry written only
  if an answer needs Newton's steps. The PUMA 560 takes 2.9 µs a pose and the
  PA10, WAM and LWA3 3.2, as IKFast's solvers for them do.
* ``varietas_demo``'s ``every_configuration`` draws every configuration of the
  PUMA 560 at a moving target (``docs/figures/every_configuration.gif``), and
  ``every_configuration_body.launch.py`` the arm with a body following one,
  the others as ghosts (``every_configuration_body.gif``).

* ``closed_shape::general_arm``: any three turns before a spherical wrist, or
  after a spherical shoulder, are placed by Pieper's quartic, written without
  Denavit and Hartenberg's parameters, in 5 to 9 µs a pose, the elimination's
  answers at every one of 2000 poses, where the elimination takes 130.
  Six-joint solvers, held arms and typed targets take it.
* IK types: an arm padded to six turns with a wrist at either end is tried in
  closed form first, so Translation3D and TranslationLocalGlobal6D on three
  general joints take 5 and 9 µs, from 130 and 230. A planar arm or a SCARA
  is solved as a planar arm for TranslationXY2D, TranslationXYOrientation3D
  and the three Norm4D kinds, in 0.3 µs, from 150 to 540, at least as fast as
  IKFast's own solvers for them. Both are emitted in headers.
* IK types: the padded arm's cuts are ranked again on targets of the kind.
  TranslationZAxisAngle4D puts its last virtual axis along the world's z,
  parallel to most arms' first joint, where the first-ranked cut was ill
  conditioned at every target; it takes 107 µs, from 250, as the X and Y
  kinds do.
* IKFast's solvers for all sixteen kinds, generated by OpenRAVE 0.9 in Docker
  for varietas's test arms (``tools/vs_ikfast/generate_typed.sh`` and
  ``typed_run.sh``), with sympy 0.7.4 and with 0.7.1 (``Dockerfile``): IKFast
  made a working solver for seven of the sixteen; for six it made none, the
  general six-joint arm among them, and for three a solver that returns
  nothing. varietas returns every target's configuration on all sixteen
  (:doc:`guide/ik_types`).

.. rubric:: Measured against IKFast

* IKFast's generated solvers for the KUKA KR6 R900, the ABB IRB 4600 and the
  Franka Panda with its last joint held, compiled beside varietas on the same
  2000 random poses, return the same configurations as varietas at every
  pose; IKFast takes 3.1 to 3.5 µs a pose and varietas 3.8 to 4.1. The guide's
  comparison (:doc:`guide/ik_types`) is now measured.
* ``held_arm::closed_first`` and ``prepare_closed``: where the held joints are
  all at the ends, the six's closed form is prepared once, the held values
  moving only its base and tool, in process and in emitted headers alike. The
  Panda with its last joint held takes 4.1 µs a pose, from 6.0.
* Tests: every IK type is solved on a grid of quarter-turn configurations,
  singular ones among them (``test_ik_types_grid``), and ``test_closed_grid``
  runs the closed forms and the elimination on such grids, checking that every
  answer reaches its pose and that regular configurations come back.
* The closed form for three parallel axes returned nothing where the elbow is
  straight and the wrist singular, at 52 of a grid's 4096 poses: the sixth
  joint, free along a curve of configurations there, was taken at 0, where the
  planar arm is out of reach; it is now chosen on the curve. The elimination
  merged clustered roots where two configurations share a joint at a half
  turn, whose tangent is infinite; clusters are now separated in turned
  charts. ``test_closed_grid`` carries no known gaps.
* ``pose_error`` takes the angle itself past a quarter turn. Half the sum of
  the cross products of the frames' columns is the sine of the angle, which
  vanishes at a half turn, so a configuration half a turn off in orientation
  was accepted: at 4 of the grid's poses on an arm whose first and last axes
  line up, the elimination returned one.
* ``solve_typed`` has a last resort for targets on the workspace's boundary:
  poses turned about the tool's direction for TranslationDirection5D and
  Ray4D, then nudges of growing size with damped steps back, keeping only
  configurations that strike. It solves the 20 grid targets left unsolved.

.. rubric:: Closed forms in the kernel

* ``six_r_kernel::solve_closed`` and ``closed_arm``: the closed forms with a
  spherical wrist, by shape, ``closed_shape``, either way round. A shoulder
  pair, the first two axes meeting, as before; and two parallel axes, the
  second and third, across the first, the shape of most industrial arms: the
  first joint from the wrist centre's component along the parallel axes, the
  third from its distance to the second axis, the second from the angle, the
  wrist as a rotation. ``closed_shape_of`` decides the shape exactly.
  ``six_joint_solver`` takes them first, with the frame at the zero
  configuration computed once, and held arms take them where the six's shape
  is the same at two held values, emitted headers with them.
* A configuration from a closed form is checked by where it puts the wrist
  centre and whether its last turn is a turn, and taken through Newton's steps
  only if it fails, near a boundary of a subproblem; the duplicate check no
  longer calls ``std::remainder``. Against IKFast's generated solver for the
  KUKA KR6 R900, varietas went from 11.4 µs a pose to about 3, IKFast taking
  3.1, with the same solution set at every one of 2000 poses.

.. rubric:: Spherical shoulders and held ends

* ``six_joint_solver`` splits an arm whose first three axes meet at its
  shoulder, taken from the tool: the reversed arm reaches the inverse pose at
  the same angles in the reverse order, and is split at its wrist. On the
  industrial arm reversed it returns the elimination's configurations at every
  one of 2000 poses. ``six_joint_solver::build_closed_form`` tries the closed
  forms alone, without formulating the elimination.
* ``redundant_solver``, where the held joints are all before the six or after
  them, solves the six between by their closed form where they admit one, the
  held joints moving only their base and tool: the Franka Panda with its last
  joint held takes 15 µs a pose rather than 130, and the iiwa held at its first
  or last joint likewise. ``closed_form()``, ``description()`` and
  ``closed_form_holding()`` say which. Emitted headers still carry the
  elimination. The MoveIt plugin logs the route, and keeps holding the iiwa's
  third joint by default, since sweeping an end can step over a narrow band of
  held values inside the ranges.
* ``six_r_kernel::solve_pieper``, a closed form for six joints whose first two
  axes meet and whose last three meet, the third through neither point: the
  shoulder-to-wrist distance gives the third, by Paden and Kahan's third
  subproblem, the direction the first two, and the wrist is a rotation. A
  ``held_arm`` whose six have that shape at two random held values, checked
  exactly, is solved by it, ``held_arm::pieper``, and emitted headers carry
  it. Taken from the tool, ``held_arm::pieper_reversed``, it serves the Panda
  with its last joint held and the iiwa with its last. The iiwa with its upper
  arm held, the default free joint, takes 12 µs a pose rather than about 100,
  and through MoveIt 17 µs at the median rather than 290; the Panda with its
  last joint held takes 12 µs, and a generated header for it is tested
  against the solver in process.
* The wrist route's configurations are taken through Newton's steps, as the
  other routes' are: one in 5000 on the Panda was a micrometre off. About
  4 µs a pose.

.. rubric:: Coinciding roots

* The configurations of a cluster of coinciding roots are found from its
  near-kernel by block inverse iteration rather than a singular value
  decomposition, about ten times cheaper. Arms whose symmetries make roots
  coincide at every pose gain most: the Franka Panda with its last joint held
  takes 130 µs a pose rather than 230, every configuration still found.

.. rubric:: Three parallel axes

* ``parallel_form`` and ``six_r_kernel::solve_parallel``, the closed form for an
  arm whose second to fourth axes are parallel and whose last two meet, the
  Universal Robots shape, or its mirror taken from the tool: the first joint
  from the component of the meeting point along the parallel axes, the fifth
  from the sixth axis's, the sixth by a turn between vectors, and the parallel
  joints as a planar arm. The shape and its constants are decided over
  :math:`\Q`. ``six_joint_solver`` takes it after the wrist split; it agrees
  with the elimination at 2000 random poses, in 13.5 µs a pose against 120,
  and in MoveIt the arm of the Universal Robots shape solves in 17 µs.

.. rubric:: IKFast's kinds of target

* ``ik_solver`` (``varietas/ik/ik_types.hpp``) solves all sixteen of IKFast's
  kinds: Transform6D, Rotation3D, Translation3D, Direction3D, Ray4D, Lookat3D,
  TranslationDirection5D, TranslationXY2D, TranslationXYOrientation3D,
  TranslationLocalGlobal6D, TranslationX/Y/ZAxisAngle4D and the three
  AxisAngleNorm4D kinds. Each pads the arm with virtual joints at its tool that
  absorb the freedom the target leaves, a held one where the target has a
  number of its own, and solves the padded arm by elimination; every answer is
  checked against the target by the arm's own forward kinematics, since two
  virtual turns can make a half turn the target did not ask for. Rotation3D and
  Direction3D, which three virtual slides would leave degenerate, are solved in
  closed form. On random configurations of arms of each kind, a SCARA for the
  norm kinds, the configuration comes back every time.
* ``emit_ik`` writes any of them as a header, the conversions and the checks
  being in the kernel, and ``urdf_codegen --ik-type T --direction x,y,z`` from
  a URDF; a TranslationDirection5D header is held to the solver in process to
  the last bit.
* The MoveIt plugin takes the parameters ``ik_type`` and ``direction``, and
  solves a group of five joints for TranslationDirection5D by default, the
  target read from the pose MoveIt gives.
* The plugin reads ``free_joints`` from the node directly: Jazzy's MoveIt has
  no ``lookupParam``, and the plugin had not built there since free joints
  were added.

.. rubric:: Prismatic joints

* The elimination takes prismatic joints, anywhere but the joint a cut
  removes: a displacement is expanded on :math:`(d, d^2, 1)`, interpolated from
  :math:`d = 1, 0, -1`, entered in :math:`\Sigma` as itself and read back as a
  ratio. The Stanford arm and a general arm with a joint sliding along a skew
  axis return the configuration that made the pose at every one of 1000 random
  poses. Generated headers' ``fit`` and the MoveIt plugin leave a displacement
  out of the turns they add, by a ``periodic`` flag on each joint's range.

.. rubric:: Free joints

* ``redundant_solver``, arms of more than six revolute joints with the joints
  beyond six held at values the caller gives, as IKFast's free joints are: the
  held joints folded into the placements after them, the six left solved by
  elimination, the cuts chosen once and their left sides recomputed in doubles
  at each query where a held placement falls inside them. On an arm of the
  iiwa's shape and a general arm of seven joints the configuration that made
  the pose comes back at every one of 1000 random poses.
* Roots of :math:`\det\Sigma` that coincide are separated inside the kernel of
  :math:`\Sigma`, by a small eigenproblem on the monomials' shift structure.
  The iiwa's wrist and shoulder flips make every joint's angle shared by pairs
  of configurations at every pose, which a nudged pose cannot separate.
* ``emit_general_6r`` for a ``redundant_solver``, and ``urdf_codegen
  --elimination --free J``: a header whose ``solve`` takes the held values
  first, identical to the solver in process to the last bit.
* The MoveIt plugin solves groups of seven joints or more, the held joints
  named by ``free_joints`` or chosen, reported as MoveIt's redundant joints,
  held at the seed's values by ``getPositionIK`` and swept by
  ``searchPositionIK``. On the KUKA iiwa it solves every one of 2000 reachable
  poses from random seeds, in a median of 330 µs, against KDL's 99.7%.
* A cluster of roots could carry more configurations than the caller's buffer
  held, past its end; the room left is checked before each is written.

.. rubric:: Decomposition

* ``irreducible_components``, the components of a variety over :math:`\Q`.
  Each piece of the split along factors is projected to the space of a maximal
  independent set and one random linear combination of the other variables;
  the irreducible factors of the image's polynomial are the images of the
  components over that space, each cut out by saturating with leading
  coefficients, and the rest is decomposed in turn. Every component is
  projected again to confirm it. Three skew lines whose ideal has no basis
  element that factors come back as three, two pairs of points each defined
  over :math:`\Q` as two, and the three pieces of the anthropomorphic arm's
  singular locus are confirmed irreducible, in two seconds.

0.3.0
=====

Six joints of any shape. An arm with no wrist centre, an arm of the Universal
Robots shape or one of no special shape, is solved at a full pose in a tenth
of a millisecond with every configuration, by an elimination worked out once
for the arm, in process, as a header that needs only Eigen, and in MoveIt.
The fixed-pose path solves six joints exactly, in seconds, by bases over
:math:`\Q` lifted from F4 over :math:`\F_p`. Built and tested on Jazzy as well
as Humble.

.. rubric:: Continuous integration

* Every push is built and tested on Jazzy as well as Humble, which reaches the
  end of its support in May 2027. Jazzy builds without a warning and passes
  every test.
* The workflows use the actions that run on Node 24, since GitHub no longer
  runs them on Node 20.

.. rubric:: Gröbner bases

* ``f4::basis``, Faugère's F4 over :math:`\F_p`: every pending pair of the
  lowest sugar degree reduced at once as the rows of one sparse matrix, after a
  symbolic preprocessing that collects every reducer they call on, with the
  pairs pruned by the criteria of Gebauer and Möller. It returns the same
  reduced basis as Buchberger, which the tests check on random systems under
  grevlex, lex and the saturation order, and on the saturated ideal of an arm.
* ``groebner_engine``, the hook by which a coefficient type chooses how its
  bases are completed. ``residue`` chooses F4, so ``groebner_basis`` over
  :math:`\F_p`, and with it every sample the reconstruction takes, runs F4
  without a caller changing anything.
* The fixed-pose basis the reconstruction samples costs about a millisecond on
  the arm with three pairwise skew axes, against 15 ms by Buchberger, and that
  arm reconstructs in 18 s rather than 41 s; the demonstration's arm in 0.6 s
  rather than 2.4 s. The emitted solvers are identical, byte for byte.
* ``modular::groebner_basis`` and ``modular::saturate_by_product``, bases over
  :math:`\Q` lifted from their F4 images modulo primes, computed four at a
  time: grouped by leading monomials, joined by the Chinese remainder theorem,
  read back by rational reconstruction, confirmed by a further prime, and
  checked over :math:`\Q` to be a Gröbner basis of an ideal containing the
  true one, a saturation by also showing the multiplier a unit on the finite
  quotient. That the ideal is no larger is not checked and holds with high
  probability. What cannot be checked is computed by Buchberger.
* ``f4::trace`` and ``f4::trace_scope``, a run of F4 recorded modulo one prime
  and replayed modulo others. A replay does only the reductions that produced
  a basis element, with no pair selection, no symbolic preprocessing and none
  of the rows that vanish, and checks that each produces an element on the
  same monomials as before; a run the record does not fit is computed in full.
  On the saturated ideal of the industrial arm at a full pose a replay takes
  1.0 s and a full run 2.4 s, for the same basis.
* The lifted bases replay every image after the first batch. A replay
  inherits the recorded prime's leading monomials, so a candidate is accepted
  only once an image computed in full, modulo a prime it was not built from,
  agrees with it, and the first batch holds one back for the purpose. A full
  pose of the industrial arm takes 7.8 s rather than 14 with every image in
  full, and 18 before this release's other changes; a skewed wrist 4.3 s
  rather than 6.4; an arm of the Universal Robots shape 4.0 s rather than 8.0.
  ``options.replay = false`` computes every image in full.
* F4's rows share the coefficients of the element they are a multiple of,
  held in 32 bits, rather than each copying them, which matters most when
  several images compete for memory.

.. rubric:: Six joints by elimination

* ``formulate_general_6r``, the elimination of Raghavan and Roth for an arm of
  six revolute joints in the frames of its description, with no
  Denavit–Hartenberg frames: the arm's side of each of the 36 cuts of its loop
  interpolated exactly over :math:`\Q` from three angles a joint, the number of
  configurations read off one F4 image of its pose ideal, and the cuts judged
  complete or exact by the degree of :math:`\det\Sigma(x)`. Sixteen
  configurations on a general arm, eight on an arm of the Universal Robots
  shape and on a spherical wrist; the textbook cut is degenerate on both.
* ``general_6r_solver``, the arm solved in process, in doubles: a 24 × 24
  companion matrix in whichever of five charts is best conditioned, inverse
  iteration for each root's monomials, up to three cuts with different right
  sides, solving at nudged poses where roots coincide or a cut degenerates,
  and Levenberg and Marquardt's steps onto the curve at a singular pose. On
  20 000 random poses of each test arm it returns the configuration that made
  the pose every time, in a median of 92 to 135 µs; at a rational pose, the
  real points of the arm's ideal over :math:`\Q`.
* ``emit_general_6r`` and ``urdf_codegen --elimination``, a header that carries
  the kernel's own text and needs only Eigen, returning what the solver in
  process returns to the last bit.
* ``six_joint_solver``, any six revolute joints by the best route: the wrist
  split where the arm has a wrist centre, elimination otherwise.

.. rubric:: MoveIt

* The plugin solves any arm of six revolute joints, not only those with a
  wrist centre. An arm of the Universal Robots shape is solved every time in a
  median of 153 µs, with all eight configurations, against KDL's 99.5% in
  891 µs with one. Where a query finds nothing, damped steps from the seed are
  tried. Its tests run on both arms.

.. rubric:: Inverse kinematics

* ``split_pose_residuals``, the pose equations with the chain split at its
  middle, the second half inverted into a chain of its own. The saturated
  ideal is the same. One basis of the industrial six-joint arm over
  :math:`\F_p` takes 2.6 s with them rather than 58, so the lifted path uses
  them; Buchberger over :math:`\Q` is slower with them, so
  ``pose_ideal_generators`` keeps the whole-chain equations.
* ``lifted_pose_ideal_generators`` and its kin in
  ``varietas/ik/lifted_ideal.hpp``, the fixed-pose ideals lifted rather than
  computed over :math:`\Q`. ``urdf_solve`` uses them, and ``--buchberger``
  restores the exact route. **Six joints at a full pose finish**: the industrial
  arm in 20 to 30 s, a skewed wrist in about 9, an arm of the Universal Robots
  shape, with no spherical wrist, in about 16, each with its eight solutions.
  Five joints take 29 ms rather than 68 s.
* ``reconstructed_position_ik`` checks against lifted bases unless
  ``buchberger_checks`` is set, and the arm with three pairwise skew axes
  reconstructs in 6.6 s rather than 18.

0.2.0
=====

Three parameters. The parametric path now solves a tool position for three
joints, which is every arm the counting admits. See ``paper/parametric_cost/parametric_cost.pdf``.

.. rubric:: Exactness

* ``modular_gcd``, Brown's dense modular gcd over :math:`\Q`, certified by
  exact division over :math:`\mathbb{Z}`, returning the cofactors that division
  computes. ``rational_function`` normalises with it, and the prime-field
  coprimality heuristic in front of the old gcd is removed, since a constant image
  modulo one prime is a proof. The anthropomorphic arm over
  :math:`\Q(x,y,z)`, which produced nothing in fifteen minutes, solves in about
  twenty seconds.
* ``residue``, a word-sized prime field the whole library can compute over.
* ``reconstruction::reconstruct``, which recovers rational functions from their
  values modulo primes.

.. rubric:: Factorisation

* ``squarefree_decomposition``, Yun's algorithm over :math:`\Q` in any number
  of variables, on the modular gcd and its cofactors.
* ``factor_univariate``, Zassenhaus's algorithm: Cantor–Zassenhaus modulo the
  best of five primes, quadratic Hensel lifting down a factor tree, and a
  recombination whose acceptance test is exact rather than a trial. It agrees
  with SymPy on three hundred random products, and finds the polynomials of
  Swinnerton-Dyer irreducible.
* ``factor``, in any number of variables. The univariate image at a point is
  lifted by Hensel's lemma with the leading coefficient imposed on both halves
  of each division into two groups, and every factor is accepted only when it
  divides, exactly over :math:`\mathbb{Z}`. A point that splits a true factor
  falls back to power series and recombination. It agrees with SymPy on six
  hundred random products in two and three variables, and factors products of
  about 1800 terms in six variables in a second or two.
* ``decompose``, the factorising Gröbner basis algorithm: a variety split along
  the factors of its basis elements until none factors, each branch kept off
  the ones before it, and the union exact. The singular locus of the
  anthropomorphic arm comes back as the straight elbow, the folded elbow and the
  tool on the base axis, found rather than named.

.. rubric:: Inverse kinematics

* ``reconstructed_position_ik``, the parametric solve recovered from fixed-pose
  solves over prime fields, checked exactly at rational poses. Arms with
  offsets, on which the symbolic solve does not finish, take seconds.
* ``urdf_codegen --reconstruct``.

.. rubric:: Code generation

* A solution can carry the equations as posed; the generated ``solve()`` then
  takes up to two Newton steps from each point, keeping a step only when it
  lowers the residual. The worst residual of the decoupled demonstration
  solver goes from :math:`6.5\times10^{-8}` m to :math:`1.6\times10^{-15}` m.

.. rubric:: Six joints

* ``decompose_spherical_wrist`` and ``emit_spherical_wrist``. A six-joint arm
  whose last three axes meet is split at its wrist centre, decided exactly
  over :math:`\Q`. The arm that places the centre is decoupled or
  reconstructed, and the wrist is split by the subproblems of Paden and
  Kahan, so the generated header solves the full pose and returns up to eight
  configurations. ``urdf_codegen --wrist``.

.. rubric:: Joint ranges and MoveIt

* The decoupled and six-joint headers carry the joints' ranges and a
  ``solve_within_limits`` that keeps the configurations every joint can reach,
  each angle moved by whole turns into its range.
* ``runtime.hpp`` evaluates a solution in process, with the same arithmetic
  the generated headers carry, for an arm known only at run time.
* ``varietas_moveit``, a MoveIt kinematics plugin. For a six-joint arm whose
  last three axes meet it returns every configuration reaching the pose, inside
  the ranges MoveIt knows and nearest the seed first. On the industrial test
  arm it solves every reachable pose in a median of 11.5 µs, where the default
  KDL solver solves 97.8% in a median of 1.5 ms.

.. rubric:: Continuous integration

* Every push builds all six packages and runs every test in a ROS 2 Humble
  container, with the assertions left on in an optimised build.
* Two dependencies that rosdep could not resolve, ``libgmp-dev`` and
  ``orocos_kdl``, are declared by their rosdep keys.

.. rubric:: Demonstrations

* ``solve_all.launch.py``, a third demonstration. An arm with three pairwise
  skew axes, solved in full by reconstruction during the build, drawn with
  every configuration beside a warm-started damped least squares iteration.
  The node can write a trace of every tick, from which the published
  recording is captioned.

0.1.0
=====

First tagged version. Everything in :doc:`status` marked *complete* is in it.

.. rubric:: Algebra

* Monomials with sixteen-bit exponents and a cached degree; sparse polynomials
  carrying their monomial order in the type.
* Lexicographic, graded lexicographic, graded reverse lexicographic, block and
  weighted orders, each with an ``order_id`` recorded in generated code.
* Multivariate division; Buchberger with the normal selection strategy and both
  criteria, reporting what each discarded; minimalisation and reduction to the
  unique reduced basis; membership; the unit ideal.
* Dimension from the leading terms, with the empty variety reported separately
  from dimension zero.
* Elimination under block orders; saturation by Rabinowitsch's trick, as a
  single elimination returning a basis under the caller's own order; exhaustive
  splitting along a chosen divisor.
* Standard monomials and the finiteness verdict; action matrices; the spectral
  solver of Stetter and Möller, with every failure mode named.
* Maximal minors by memoised Laplace expansion, the arrangement that never
  divides.

.. rubric:: Exactness

* ``varietas::rational`` over GMP, with the ``coefficient_traits``
  specialisation the core consults.
* ``rational_function<P>``: the pose adjoined to the coefficient field, with a
  prime-field coprimality test in front of the gcd.
* ``polynomial::prune`` rejected at compile time over an exact field.

.. rubric:: Kinematics

* Chains of revolute, prismatic and fixed joints over any coefficient field,
  with validation that names the joint and the defect.
* Rotations rational by construction, from quaternions or from a cosine–sine
  pair.
* Both rationalisations, half-angle and trigonometric, carried alongside each
  other, and required by test to agree.
* Workspace implicitization on the trigonometric ring, with the half-angle route
  kept for comparison.
* The singular locus: geometric Jacobian, maximal minors, dimension, and the
  image in the workspace, per task.

.. rubric:: Pipeline

* URDF front end recovering the chain exactly over :math:`\Q` by a projective
  quaternion search, with a per-joint audit.
* ``parametric_position_ik`` over :math:`\Q(\p)`; ``decoupled_position_ik``
  sweeping the base joint out.
* ``emit``: self-contained headers in two runtimes, with a denominator guard
  that recognises cancellation rather than comparing against zero.
* ``urdf_report``, ``urdf_codegen``, ``urdf_solve``, and two RViz
  demonstrations: one driving a model from the chain recovered from it, one
  drawing every configuration the generated solver returns for a moving
  target, against a solver emitted from the URDF during the build.

.. rubric:: Known limits

Two adjoined parameters; five joints for a fixed pose. See :doc:`status`.
