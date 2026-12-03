# Generates IKFast's solver for one robot and kind of target, through
# OpenRAVE's inverse kinematics database, which passes the manipulator's
# direction and tool to IKFast as each kind needs; run inside OpenRAVE 0.9
# (Python 2), e.g. the personalrobotics/ros-openrave image:
#
#   python generate_ikfast.py arm.robot.xml TranslationDirection5D out.cpp
import inspect
import logging
import shutil
import sys
import textwrap
from distutils.errors import CompileError

from openravepy import Environment, IkParameterizationType, RaveDestroy, databases, ikfast

# With the image's sympy (0.7.4), the cross product of two columns is a column,
# and IKFast's transpose of it makes a row that cannot be multiplied by a
# rotation: every kind with a normal direction, the three Norm4D kinds and
# TranslationXYOrientation3D, fails with "Matrices size mismatch". Taking the
# product as the column it is lets IKFast try them.
_solve = ikfast.IKFastSolver.solveFullIK_TranslationAxisAngle4D
_source = textwrap.dedent(inspect.getsource(_solve))
_broken = 'binormaldir = normaldir.cross(globaldir).transpose()'
from sympy import Matrix
_column = Matrix(3, 1, [1, 0, 0]).cross(Matrix(3, 1, [0, 1, 0])).shape == (3, 1)
if _column and _broken in _source:
    _scope = {}
    exec(_source.replace(_broken, 'binormaldir = normaldir.cross(globaldir)'), ikfast.__dict__, _scope)
    ikfast.IKFastSolver.solveFullIK_TranslationAxisAngle4D = _scope['solveFullIK_TranslationAxisAngle4D']

logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
robot_file, kind, out = sys.argv[1:4]
env = Environment()
try:
    robot = env.ReadRobotXMLFile(robot_file)
    env.Add(robot)
    robot.SetActiveManipulator(robot.GetManipulators()[0])
    iktype = IkParameterizationType.names[kind]
    model = databases.inversekinematics.InverseKinematicsModel(robot, iktype=iktype)
    try:
        model.generate(iktype=iktype, forceikbuild=True)
    except CompileError:
        pass  # the source is written before OpenRAVE compiles it; it is compiled outside
    shutil.copyfile(model.getsourcefilename(False, 'cpp'), out)
finally:
    RaveDestroy()
