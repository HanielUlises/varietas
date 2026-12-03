"""The bindings against the solvers they wrap: every configuration reaches
its target, and the configuration that made it is among them."""

import math
import os
import random

import numpy as np
import pytest

import varietas

DATA = os.environ.get('VARIETAS_TEST_DATA', os.path.join(os.path.dirname(__file__), '..', '..',
                                                          'varietas_urdf', 'test', 'data'))


def urdf(name):
    with open(os.path.join(DATA, name)) as handle:
        return handle.read()


def wrapped(a):
    return (a + math.pi) % (2.0 * math.pi) - math.pi


def returns_its_own(solver, trials=200, seed=3):
    rng = random.Random(seed)
    n = len(solver.joint_names)
    held = [solver.joint_names.index(f) for f in solver.free_joints]
    for _ in range(trials):
        q = [rng.uniform(-math.pi, math.pi) for _ in range(n)]
        position, rotation = solver.forward(q)
        found = solver.solve(position, rotation, free_values=[q[i] for i in held] or None)
        assert found.shape[1] == n
        assert any(max(abs(wrapped(a - b)) for a, b in zip(row, q)) < 1e-6 for row in found)
        for row in found:
            p, r = solver.forward(list(row))
            assert np.max(np.abs(p - position)) < 1e-8
            assert np.max(np.abs(r - rotation)) < 1e-8


def test_an_industrial_arm_in_closed_form():
    solver = varietas.Solver.from_urdf(urdf('industrial_6r.urdf'), 'base_link', 'flange')
    assert len(solver.joint_names) == 6
    assert 'closed form' in solver.description
    returns_its_own(solver)


def test_an_arm_of_the_universal_robots_shape():
    solver = varietas.Solver.from_urdf(urdf('ur_style_6r.urdf'), 'base_link', 'tool0')
    returns_its_own(solver)


def test_seven_joints_with_one_held():
    solver = varietas.Solver.from_urdf(urdf('lbr_iiwa14.urdf'), 'lbr_iiwa_link_0', 'lbr_iiwa_link_7')
    assert len(solver.free_joints) == 1
    returns_its_own(solver, trials=100)


def test_a_position_on_three_joints():
    solver = varietas.Solver.from_urdf(urdf('anthropomorphic_3r.urdf'), 'base_link', 'tool',
                                       ik_type='Translation3D')
    rng = random.Random(5)
    for _ in range(100):
        q = [rng.uniform(-math.pi, math.pi) for _ in range(3)]
        position, _ = solver.forward(q)
        found = solver.solve(position)
        assert any(max(abs(wrapped(a - b)) for a, b in zip(row, q)) < 1e-6 for row in found)


def test_the_sixteen_kinds_are_named():
    assert len(varietas.ik_types()) == 16
    assert 'TranslationDirection5D' in varietas.ik_types()


def test_a_refusal_says_why():
    with pytest.raises(ValueError, match='no joint named'):
        varietas.Solver.from_urdf(urdf('industrial_6r.urdf'), 'base_link', 'flange', free_joints=['nope'])


def test_a_singular_wrist_is_a_family():
    solver = varietas.Solver.from_urdf(urdf('industrial_6r.urdf'), 'base_link', 'flange')
    q = [0.4, -0.3, 0.7, 1.1, 0.0, -0.6]   # the wrist's middle joint at zero
    position, rotation = solver.forward(q)
    own = [row for row in solver.solve(position, rotation)
           if solver.families(list(row))]
    assert own, "the pose's own branch lies on a family"
    a, b, sign = solver.families(list(own[0]))[0]
    i, j = solver.joint_names.index(a), solver.joint_names.index(b)
    moved = list(own[0])
    moved[i] += 0.8
    moved[j] -= sign * 0.8
    p, r = solver.forward(moved)
    assert np.max(np.abs(p - position)) < 1e-9 and np.max(np.abs(r - rotation)) < 1e-9
    assert solver.families([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]) == []


def test_a_family_of_any_shape_can_be_walked():
    solver = varietas.Solver.from_urdf(urdf('industrial_6r.urdf'), 'base_link', 'flange')
    q = [0.4, -0.3, 0.7, 1.1, 0.0, -0.6]   # the wrist's middle joint at zero
    assert solver.family_tangent(q) is not None
    position, rotation = solver.forward(q)
    there = solver.walk_family(q, 1.2)
    p, r = solver.forward(there)
    assert np.max(np.abs(p - position)) < 1e-10 and np.max(np.abs(r - rotation)) < 1e-10
    assert max(abs(a - b) for a, b in zip(there, q)) > 0.5
    assert solver.family_tangent([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]) is None
