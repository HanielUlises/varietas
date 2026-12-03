#!/usr/bin/env python3
"""Writes an arm exported by real_arms.py (a .arm file) as a URDF, for the
MoveIt comparison with KDL. Each link's frame sits at its joint's anchor at the
zero configuration, turned so that the joint's axis is its z, as a URDF holds
a tilted joint: the tilt in the origin's rotation, which the importer recovers
to a rational rotation within its tolerance, rather than in an axis no
rational unit vector is. The tool is a fixed joint at the end. Revolute joints range over a full turn; a prismatic one over 0 to
0.3, the PR2 torso's travel.

Usage: arm_to_urdf.py <arm file> <name>   (the URDF on standard output;
the base link is base_link and the tip tool)
"""

import math
import sys


def rpy(r):
    # Roll, pitch and yaw of a rotation matrix, URDF's fixed-axis convention.
    pitch = math.atan2(-r[2][0], math.hypot(r[0][0], r[1][0]))
    if abs(math.cos(pitch)) < 1e-12:
        return 0.0, pitch, math.atan2(-r[0][1], r[1][1])
    return math.atan2(r[2][1], r[2][2]), pitch, math.atan2(r[1][0], r[0][0])


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(a):
    return [[a[j][i] for j in range(3)] for i in range(3)]


def apply(a, v):
    return [sum(a[i][k] * v[k] for k in range(3)) for i in range(3)]


def taking_z_to(a):
    # The rotation taking z to the unit vector a: exact quarter and half
    # turns for a coordinate axis, the shortest turn otherwise.
    n = math.sqrt(sum(c * c for c in a))
    a = [c / n for c in a]
    if a[2] > 1 - 1e-12:
        return [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    if a[2] < -1 + 1e-12:
        return [[1, 0, 0], [0, -1, 0], [0, 0, -1]]
    k = [-a[1], a[0], 0.0]
    s = math.hypot(k[0], k[1])
    k = [k[0] / s, k[1] / s, 0.0]
    c = a[2]
    ss = math.sqrt(max(0.0, 1 - c * c))
    K = [[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]]
    K2 = mul(K, K)
    return [[(1 if i == j else 0) + ss * K[i][j] + (1 - c) * K2[i][j] for j in range(3)] for i in range(3)]


def main(path, name):
    joints, tool = [], None
    for line in open(path):
        word, *rest = line.split()
        if word == 'joint':
            kind, *values = rest
            values = [float(v) for v in values]
            joints.append((kind, values[0:3], values[3:6]))
        elif word == 'tool':
            values = [float(v) for v in rest]
            tool = ([values[0:3], values[3:6], values[6:9]], values[9:12])
    out = ['<?xml version="1.0"?>', '<robot name="%s">' % name, '  <link name="base_link"/>']
    previous_point = [0.0, 0.0, 0.0]
    previous_frame = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    parent = 'base_link'
    for i, (kind, axis, point) in enumerate(joints):
        link = 'link%d' % (i + 1)
        frame = taking_z_to(axis)
        relative = mul(transpose(previous_frame), frame)
        step = apply(transpose(previous_frame), [point[k] - previous_point[k] for k in range(3)])
        limits = ('<limit lower="-3.14159265" upper="3.14159265" effort="1" velocity="1"/>' if kind == 'R'
                  else '<limit lower="0" upper="0.3" effort="1" velocity="1"/>')
        out += ['  <link name="%s"/>' % link,
                '  <joint name="j%d" type="%s">' % (i + 1, 'revolute' if kind == 'R' else 'prismatic'),
                '    <parent link="%s"/><child link="%s"/>' % (parent, link),
                '    <origin xyz="%.17g %.17g %.17g" rpy="%.17g %.17g %.17g"/>' % (tuple(step) + rpy(relative)),
                '    <axis xyz="0 0 1"/>',
                '    %s' % limits,
                '  </joint>']
        previous_point, previous_frame, parent = point, frame, link
    rotation, translation = tool
    relative = mul(transpose(previous_frame), rotation)
    step = apply(transpose(previous_frame), [translation[k] - previous_point[k] for k in range(3)])
    out += ['  <link name="tool"/>',
            '  <joint name="tool_joint" type="fixed">',
            '    <parent link="%s"/><child link="tool"/>' % parent,
            '    <origin xyz="%.17g %.17g %.17g" rpy="%.17g %.17g %.17g"/>' % (tuple(step) + rpy(relative)),
            '  </joint>', '</robot>']
    print('\n'.join(out))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
