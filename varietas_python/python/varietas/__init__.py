"""Every configuration of an arm that reaches a target, from its URDF.

    import varietas
    solver = varietas.Solver.from_urdf(xml, "base_link", "tool0")
    configurations = solver.solve(position, rotation)   # (k, n) array

A solver is built by the route the MoveIt plugin takes: a closed form where
the arm admits one, the elimination otherwise; with the joints beyond six held,
as IKFast's free joints are; or for any of IKFast's other kinds of target.
"""

from ._varietas import Solver, ik_types

__all__ = ["Solver", "ik_types"]
