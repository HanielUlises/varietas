# For one manipulator of a robot OpenRAVE ships: IKFast's solver for a kind
# of target, generated through OpenRAVE's inverse kinematics database as its
# users generate it, and the arm itself as OpenRAVE holds it, for varietas to
# build the same arm from. Run inside OpenRAVE 0.9 (Python 2):
#
#   python real_arms.py kuka-youbot.zae arm TranslationDirection5D out/youbot [arm-only]
#
# writes out/youbot.cpp and out/youbot.arm, or with arm-only the .arm alone. The .arm file, in the
# manipulator's base frame at the zero configuration:
#
#   kind <IkType>
#   free <positions among the arm's joints IKFast holds>
#   joint <R|P> <axis x y z> <point on it x y z>      one line a joint, in order
#   tool <rotation, 9 row-major> <translation 3>       the frame IKFast solves for
#   direction <x y z>                                  the tool's, in its own frame
#
# A Transform6D solver solves for the end effector link, the manipulator's
# tool transform applied outside it; the other kinds include the tool.
import os
import shutil
import sys
import zipfile
from distutils.errors import CompileError

import numpy
from openravepy import Environment, IkParameterizationType, RaveDestroy, databases


def load(env, name):
    """The robot, a .zae unzipped with Python: collada-dom's unpacker fails in this image."""
    path = os.path.join('/usr/share/openrave-0.9/robots', name)
    if name.endswith('.zae'):
        out = os.path.join('/tmp/zae', name[:-4])
        if not os.path.isdir(out):
            zipfile.ZipFile(path).extractall(out)
        daes = [os.path.join(dp, f) for dp, _, fs in os.walk(out) for f in fs if f.endswith('.dae')]
        path = sorted(daes, key=len)[0]
    robot = env.ReadRobotURI(path)
    env.Add(robot)
    return robot


robot_file, manip_name, kind, out = sys.argv[1:5]
arm_only = len(sys.argv) > 5 and sys.argv[5] == 'arm-only'
env = Environment()
try:
    robot = load(env, robot_file)
    manip = robot.GetManipulator(manip_name)
    robot.SetActiveManipulator(manip)
    # The zero configuration itself: by default OpenRAVE clamps the values to
    # the joint limits, and the PR2's elbow and wrist cannot reach 0.
    robot.SetDOFValues(numpy.zeros(robot.GetDOF()), range(robot.GetDOF()), 0)
    iktype = IkParameterizationType.names[kind]
    model = databases.inversekinematics.InverseKinematicsModel(robot, iktype=iktype)
    # The joints IKFast holds, as its database chooses them.
    _, free = model.GetDefaultIndices()

    arm = list(manip.GetArmIndices())
    base_inv = numpy.linalg.inv(manip.GetBase().GetTransform())
    lines = ['kind %s' % kind,
             'free %s' % ' '.join(str(arm.index(i)) for i in free)]
    for i in arm:
        j = robot.GetJoints()[i]
        axis = numpy.dot(base_inv[:3, :3], j.GetAxis(0))
        point = numpy.dot(base_inv, numpy.append(j.GetAnchor(), 1.0))[:3]
        lines.append('joint %s %s %s' % ('P' if j.IsPrismatic(0) else 'R',
                                         ' '.join('%.17g' % v for v in axis),
                                         ' '.join('%.17g' % v for v in point)))
    link = manip.GetEndEffector().GetTransform()
    tool = numpy.dot(base_inv, link if kind == 'Transform6D' else numpy.dot(link, manip.GetLocalToolTransform()))
    lines.append('tool %s %s' % (' '.join('%.17g' % v for v in tool[:3, :3].flatten()),
                                 ' '.join('%.17g' % v for v in tool[:3, 3])))
    lines.append('direction %s' % ' '.join('%.17g' % v for v in manip.GetDirection()))
    # Written before IKFast runs, so that varietas has the arm when IKFast fails.
    open(out + '.arm', 'w').write('\n'.join(lines) + '\n')

    if arm_only:
        sys.exit(0)
    try:
        model.generate(iktype=iktype, freeindices=free, forceikbuild=True)
    except CompileError:
        pass  # the source is written before OpenRAVE compiles it; it is compiled outside
    shutil.copyfile(model.getsourcefilename(False, 'cpp'), out + '.cpp')
finally:
    RaveDestroy()
