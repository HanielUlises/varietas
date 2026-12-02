============
varietas_ik
============

.. cpp:namespace:: varietas::ik

The connection between the two halves: it poses the inverse kinematics of a
chain over :math:`\Q(\p)` and returns exactly the
:cpp:struct:`varietas::codegen::parametric_solution` that ``emit`` consumes.
Namespace ``varietas::ik``.

Parametric inverse kinematics
=============================

``varietas/ik/parametric_ik.hpp``

.. cpp:function:: template<std::size_t N, std::size_t P> \
                  parametric_ik_result<N, P> \
                  parametric_position_ik(const chain<rational>& robot, \
                                         const std::array<std::size_t, P>& coordinates, \
                                         buchberger_statistics* statistics = nullptr)

   Poses the inverse kinematics with the target adjoined to the coefficient
   field rather than substituted into the ring, saturates away the half-angle
   loci, and returns the solved system.

.. cpp:struct:: template<std::size_t N, std::size_t P> parametric_ik_result

   ``status``, ``solution``, ``branches`` (:math:`\dim_k A`: the number of
   branches at a general pose, filled in whenever the quotient could be computed
   at all), and ``offending_coordinate``.

.. cpp:enum:: parametric_ik_status

   Most of these are settled by **counting**, before any Gröbner basis is
   attempted.

   .. list-table::
      :header-rows: 1
      :widths: 40 60

      * - Status
        - Why
      * - ``wrong_degrees_of_freedom``
        - The chain does not have the :math:`N` actuated joints the call was
          instantiated for.
      * - ``bad_coordinates``
        - The requested coordinates were not :math:`P` distinct indices below
          three.
      * - ``underdetermined``
        - :math:`P < N`. The residuals are :math:`P` polynomials in :math:`N`
          variables, so by Krull's height theorem every component has dimension
          at least :math:`N-P`, and saturation only *removes* components. The
          result is either the unit ideal or still positive-dimensional; there
          is nothing to emit either way.
      * - ``overdetermined``
        - :math:`P > N`. The positions an :math:`N`-joint arm reaches form a
          variety of dimension at most :math:`N`, and the parameters are
          transcendentals rather than a point of that image, so a general pose
          is out of reach and the ideal is the unit ideal.
      * - ``dropped_coordinate_is_not_identically_zero``
        - Leaving a coordinate out drops its equation, which is legitimate only
          when that equation says nothing, that is, when the tool's coordinate
          there is identically zero as a polynomial, as the :math:`z` of a
          planar arm is.
          Checked rather than assumed.
      * - ``not_zero_dimensional``
        - The saturated ideal over :math:`\Q(\p)` has no finite solution set at
          a general pose. The usual cause is more joints than the coordinates
          constrain; two joints turning about one axis is another.

   The first two counting cases leave :math:`P = N` as the **only** arrangement
   that can produce a parametric solver, which is worth knowing before choosing
   ``--coords`` rather than after waiting for a Gröbner basis to say so.

Decoupled inverse kinematics
============================

``varietas/ik/decoupled_ik.hpp``

.. cpp:function:: template<std::size_t N> \
                  decoupled_solution<N> \
                  decoupled_position_ik(const chain<rational>& robot, \
                                        buchberger_statistics* statistics = nullptr)

   Sweeps the first joint out instead of solving for it, leaving a two-joint
   problem in two parameters. See :doc:`../guide/decoupling`.

Six joints with a spherical wrist
=================================

``varietas/ik/spherical_wrist.hpp``

.. cpp:function:: wrist_decomposition decompose_spherical_wrist(const chain<rational>& robot)

   Splits a six-joint arm at its wrist centre, exactly. Decides over
   :math:`\Q` whether the last three axes meet, and returns the three-joint arm
   that places the centre, the centre itself in the base and tool frames, and
   the placements and axes the wrist's rotation needs. Refuses an arm that is
   not six revolute joints, one with parallel consecutive wrist axes, and one
   whose wrist axes do not meet. See :doc:`../guide/spherical_wrist`.

.. cpp:function:: std::string emit_spherical_wrist(const wrist_decomposition& w, \
                                                   const decoupled_solution<3>& arm, \
                                                   codegen::emit_options options)

   A header for the full pose: the arm's solver, decoupled here or
   reconstructed in the overload taking a ``parametric_solution<3, 3>``, and a
   struct whose ``solve(position, rotation, out, capacity)`` returns up to
   eight configurations as joint angles, the wrist split by the subproblems of
   Paden and Kahan.

Six joints by elimination
=========================

``varietas/ik/general_6r.hpp``, ``varietas/ik/general_6r_kernel.hpp``,
``varietas/ik/general_6r_solver.hpp``, ``varietas/ik/emit_general_6r.hpp`` and
``varietas/ik/six_joint_solver.hpp``. See :doc:`../guide/general_6r`.

.. cpp:function:: general_6r_formulation formulate_general_6r(const chain<rational>& robot, \
                                                              const general_6r_options& options = {})

   Decides, for an arm of six revolute joints, how many configurations it has
   at a general pose, by one F4 image of its saturated pose ideal modulo a
   prime, and which of the 36 cuts of its loop find them all, by the degree of
   :math:`\det\Sigma(x)` at two random poses; and computes the arm's side of
   each such cut over :math:`\Q`. Refuses with ``wrong_joints``,
   ``not_finitely_many`` or ``every_arrangement_degenerate``.

.. cpp:struct:: general_6r_formulation

   ``status``, ``configurations``, the folded ``arm``, and for each complete
   cut, fewest roots first, its ``admissible`` arrangement, its ``roots``
   beyond the factors :math:`1+x^2`, and its left tensor ``lhs``. ``exact(k)``
   is whether cut ``k`` has as many roots as there are configurations.

.. cpp:class:: general_6r_solver

   The arm solved by elimination in process. ``build(robot, &why, options)``
   formulates it and chooses up to three cuts by trying every complete cut on
   random poses; ``solve(position, rotation, out, capacity)`` writes every
   configuration at a pose, six angles each, a tenth of a millisecond a pose.
   ``data()`` is what a query runs on, and ``trials()`` how each cut did.

.. cpp:function:: int six_r_kernel::solve(const six_r_kernel::data& d, const double* position, \
                                          const double* rotation, double* out, int capacity, \
                                          const six_r_kernel::options& opt = {}, \
                                          double* unrefined = nullptr, \
                                          six_r_kernel::report* report = nullptr)

   The query itself, with Eigen alone. ``report`` says which cuts and charts
   were tried, how many real roots there were and how many were rejected, and
   whether the pose was solved by way of a nearby one.

.. cpp:function:: bool six_r_kernel::refine_from(const six_r_kernel::data& d, const double* position, \
                                                 const double* rotation, const double* seed, \
                                                 double* out, const six_r_kernel::options& opt = {})

   Levenberg and Marquardt's steps from a caller's configuration to the pose,
   for a pose the elimination finds nothing at.

.. cpp:function:: std::string emit_general_6r(const general_6r_solver& solver, \
                                              codegen::emit_options options)

   A header that solves the arm with Eigen alone: the kernel's own text,
   include guard and all, and a struct with ``solve``, ``solve_within_limits``,
   ``fit``, the joints' ranges and ``max_configurations``. It returns exactly
   what the solver in process returns.

.. cpp:class:: redundant_solver

   An arm of more than six revolute joints with some held, IKFast's free
   joints: ``build(robot, free_joints, &why)``, then
   ``solve(free_values, position, rotation, out, capacity)``, every
   configuration of the whole arm with the held joints at the given values.
   ``kernel()`` is the :cpp:struct:`six_r_kernel::held_arm` a query runs on and
   an emitted header carries, and the overload of
   :cpp:func:`emit_general_6r` taking one writes that header.

.. cpp:struct:: six_r_kernel::held_arm

   The whole arm in doubles, which joints are held, the six-joint data with the
   cuts the formulation chose, and which cuts' left side a held placement falls
   inside. ``six_r_kernel::hold`` folds the held joints in at given values and
   recomputes those left sides; ``six_r_kernel::solve_held`` solves and puts the
   held values back into each configuration.

.. cpp:class:: ik_solver

   ``varietas/ik/ik_types.hpp``. Any of IKFast's sixteen kinds of target
   (``ik_type``): ``build(robot, type, &why, options)``, the options giving the
   tool's direction and any free joints, then ``solve(target, free_values,
   out, capacity)``, every configuration striking the target. The arm is
   padded with virtual joints and solved by elimination, every answer checked
   against the target; Rotation3D and Direction3D are closed forms.
   :cpp:func:`emit_ik` writes it as a header.

.. cpp:class:: six_joint_solver

   Any arm of six revolute joints by the best route it admits:
   ``build(robot, &why)`` splits it at its wrist centre where it has one and
   elimination otherwise, ``kind()`` and ``description()`` say which,
   ``solve`` returns every configuration at a pose and ``refine_from`` offers
   damped steps from a seed. The MoveIt plugin is built on it.

Reconstructed inverse kinematics
================================

``varietas/ik/reconstructed_ik.hpp``

.. cpp:function:: template<std::size_t N, std::size_t P> \
                  parametric_ik_result<N, P> \
                  reconstructed_position_ik(const chain<rational>& robot, \
                                            const std::array<std::size_t, P>& coordinates, \
                                            reconstruction_report* report = nullptr, \
                                            std::size_t exact_checks = 2, \
                                            bool buchberger_checks = false)

   The same result as :cpp:func:`parametric_position_ik`, computed without a
   Gröbner basis over :math:`\Q(\p)`. The arm is solved at many poses over prime
   fields, each an ordinary fixed-pose basis, and every entry of the action
   matrices is recovered from its values as a rational function of the pose.
   It refuses by the same counts, in the same order.

   The result is checked exactly at ``exact_checks`` rational poses, against
   the fixed-pose basis over :math:`\Q` there, and a disagreement is reported as
   a refusal rather than returned. On the arms where the symbolic solve
   finishes, the two agree entry for entry.

   The basis at a check pose is lifted from :math:`\F_p`
   (:cpp:func:`lifted_kinematic_ideal_generators`), which is checked over
   :math:`\Q` to contain the true ideal and equals it with high probability;
   the reconstruction and the lifting draw on independent samples and primes.
   ``buchberger_checks = true`` computes the check bases by Buchberger instead,
   which makes the comparison exact and, on the arm with three pairwise skew
   axes, costs four seconds a pose. ``reconstruction_report::checks_lifted``
   says which was done.

   Use it for three-joint arms with offsets, where the symbolic solve drowns in
   intermediate expressions. The demonstration's arm reconstructs in under a
   third of a second, where the symbolic solve had not finished after
   twenty-seven minutes.

Lifted fixed-pose ideals
========================

``varietas/ik/lifted_ideal.hpp``

.. cpp:function:: template<std::size_t N, class Order> \
                  std::vector<polynomial<rational, N, Order>> \
                  lifted_kinematic_ideal_generators(const chain<rational>& robot, \
                                                    const std::vector<polynomial<rational, N, Order>>& residuals, \
                                                    modular::statistics* stats = nullptr, \
                                                    const modular::options& options = {})
.. cpp:function:: template<std::size_t N, class Order> \
                  std::vector<polynomial<rational, N, Order>> \
                  lifted_pose_ideal_generators(const chain<rational>& robot, \
                                               const rigid_transform<rational>& target, ...)
.. cpp:function:: template<std::size_t N, class Order> \
                  std::vector<polynomial<rational, N, Order>> \
                  lifted_position_ideal_generators(const chain<rational>& robot, \
                                                   const vector3<rational>& target, ...)

   The kinematic ideals of :doc:`kinematics` at a fixed target, the same
   reduced bases, lifted from :math:`\F_p` by
   :cpp:func:`modular::saturate_by_product` rather than computed by Buchberger
   over :math:`\Q`. This is what solves a six-joint arm at a full pose, which
   Buchberger over :math:`\Q` did not finish in eight minutes, in seconds.
   ``urdf_solve`` uses them unless given ``--buchberger``.

.. cpp:struct:: sweep_frame

   Which coordinate plays which part once the first axis is known: ``axis``
   (:math:`k`, the direction the joint turns about), ``radial`` (:math:`a`, the
   radius of the reduced problem), ``swept`` (:math:`b`, identically zero on the
   reduced arm), ``reversed``, and ``plane()``.

.. cpp:struct:: template<std::size_t N> decoupled_solution

   ``status``, ``reduced_status``, ``frame``, ``reduced`` (a
   ``parametric_solution<N-1, 2>``, emitted exactly as any other),
   ``first_joint_name``, and ``branches``, twice the reduced dimension, since
   each reduced solution occurs at the swept angle and again half a turn away
   with the radius negated.

.. cpp:enum:: decoupling_status

   ``ok``, ``wrong_degrees_of_freedom``, ``first_joint_not_revolute``,
   ``first_axis_not_a_coordinate_direction``, ``first_joint_is_displaced``,
   ``does_not_reduce``, ``reduced_problem_refused``. The table in
   :doc:`../guide/decoupling` explains each.

Emitting the decoupled solver
=============================

``varietas/ik/emit_decoupled.hpp``

.. cpp:function:: template<std::size_t N> \
                  std::string emit_decoupled(const decoupled_solution<N>& solution, \
                                             codegen::emit_options options = {})

   Emits the reduced solver as ``<name>_reduced`` and the whole-arm wrapper as
   ``<name>``, the latter through ``emit_options::epilogue``. Requires the
   ``eigen`` runtime, since the wrapper calls the reduced solver.

.. cpp:function:: template<std::size_t N> \
                  std::string decoupled_epilogue(const decoupled_solution<N>& solution, \
                                                 const std::string& reduced_name, \
                                                 const std::string& wrapper_name)

   The wrapper alone, as text.

Casting
=======

``varietas/ik/cast_chain.hpp``: ``cast_vector3``,
``cast_matrix3``, ``cast_rigid_transform``,
``cast_joint``, ``cast_chain``, between coefficient fields.
