======
Python
======

``varietas_python`` builds a solver from a URDF given as a string and returns
every configuration that reaches a target as a NumPy array. The solver is the
one the MoveIt plugin builds (:doc:`moveit`): a closed form where the arm admits
one, the elimination otherwise (:doc:`general_6r`), the joints beyond six held
as IKFast's free joints are, or any of IKFast's other kinds of target
(:doc:`ik_types`).

A full pose
===========

.. code-block:: python

   import numpy as np
   import varietas

   with open("arm.urdf") as f:
       solver = varietas.Solver.from_urdf(f.read(), "base_link", "tool0")

   print(solver.joint_names, solver.description)
   position, rotation = solver.forward([0.1, -0.4, 0.8, 0.0, 0.5, 0.2])
   configurations = solver.solve(position, rotation)   # shape (k, 6)

``rotation`` is a :math:`3\times3` matrix, ``position`` three numbers, and the
rows of the result are in the order of ``joint_names``, revolute joints in
radians in :math:`(-\pi, \pi]`, prismatic ones in the URDF's units. An
unreachable target gives an empty array.

Held joints
===========

An arm of seven joints or more is solved with the joints beyond six held. They
are named by ``free_joints``, or else chosen as the MoveIt plugin chooses them,
and their values are given at each query:

.. code-block:: python

   solver = varietas.Solver.from_urdf(xml, "lbr_iiwa_link_0", "lbr_iiwa_link_7",
                                      free_joints=["lbr_iiwa_joint_3"])
   configurations = solver.solve(position, rotation, free_values=[0.4])

Other kinds of target
=====================

``ik_type`` names the kind as IKFast does (``varietas.ik_types()`` lists them),
and ``direction`` the tool's direction in its own frame, for the kinds that
have one. Each query passes what its kind reads: ``position``, ``rotation``,
``direction``, ``angle`` or ``local_point``.

.. code-block:: python

   solver = varietas.Solver.from_urdf(xml, "base_link", "tool", ik_type="TranslationDirection5D",
                                      direction=(0, 0, 1))
   configurations = solver.solve(position=[0.4, 0.1, 0.5], direction=[0, 0, -1])

The direction's entries are read as their shortest decimals and made exact, so
``(0.6, 0.8, 0)`` is the unit vector :math:`(3/5, 4/5, 0)`.

Families at a singular pose
===========================

Where two revolute joints' axes lie on one line, as a wrist's first and last
do with its middle joint at zero, the configurations reaching the pose form a
family of one parameter: turning one joint by :math:`t` and the other by
:math:`-t` leaves the tool where it is. IKFast reports such a solution with a
free parameter; the solvers here return points of the family, and
``families`` names the family a configuration lies on, as
``(joint_a, joint_b, sign)``, moving ``joint_a`` by :math:`t` and ``joint_b``
by :math:`-\mathrm{sign}\,t`. Two sliding joints along parallel axes form one
the same way.

.. code-block:: python

   for row in solver.solve(position, rotation):
       for a, b, sign in solver.families(list(row)):
           print(f"{a} + {sign} * {b} is fixed; the rest is free")

Coincident axes are the commonest family but not the only one. An arm with
no shoulder offset and its wrist centre on its first axis can turn that joint
and keep the pose, the wrist making up the turn, with no two axes on one line.
``family_tangent`` finds a family of any shape on an arm of six joints: at a
singular configuration it steps along the Jacobian's null direction and
corrects back to the pose by minimum-norm Newton steps, which converge where
the configurations form a curve and stall where the solution is isolated, as
with the elbow straight. ``walk_family`` goes along it, to a configuration
reaching the pose within :math:`10^{-12}`, the solution IKFast gives in a free
parameter.

.. code-block:: python

   if solver.family_tangent(q) is not None:
       for t in (-1.0, -0.5, 0.5, 1.0):
           other = solver.walk_family(q, t)   # the same pose, another configuration

Over 5000 random configurations of each kind, it finds every shoulder family
and every wrist family, and reports none at a straight elbow or a
configuration of no special kind.

In C++ the same are ``varietas::ik::coincident_axes(arm, q)``,
``family_tangent(arm, q)`` and ``walk_family(arm, q, t)``, in
``varietas/ik/families.hpp``.

Building
========

The package builds with the others (:doc:`packages`) and installs a module
``varietas`` on the Python path of the workspace:

.. code-block:: sh

   colcon build --packages-up-to varietas_python
   source install/setup.bash
   python3 -c "import varietas; print(varietas.ik_types())"
