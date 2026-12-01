#!/usr/bin/env python3
"""Captions for the branch recording, as an ASS subtitle file.

RViz cannot set text: its text markers draw a space as a gap of some eight
characters, which is why branch_node writes its labels with underscores. The
recording turns those labels off and burns these in instead, with a real
typeface and real spaces, at the places the labels stood.

Everything comes from the trace the node writes. The fixed facts, which arm is
solved, which is refused and the reason the library gave, are its header
lines; the count of configurations drawn is its rows, against the wall clock
the recording is timed by. The places are the world points the node anchors
its labels at, projected through the orbit camera in branches.rviz. Nothing
here is typed by hand, so a caption cannot say something the node did not.

Usage: branches_captions.py <trace.csv> <start wall time> <duration s>
                            <width> <height> <branches.rviz>
"""

import csv
import math
import re
import sys
import textwrap

trace_path, start, duration, width, height, rviz_path = sys.argv[1:7]
start = float(start)
duration = float(duration)
width = int(width)
height = int(height)

facts = {}
rows = []
with open(trace_path) as handle:
    lines = handle.read().splitlines()
body = []
for line in lines:
    if line.startswith("# "):
        key, _, value = line[2:].partition("=")
        facts[key] = value
    else:
        body.append(line)
for row in csv.DictReader(body):
    t = float(row["wall"]) - start
    if -0.5 <= t <= duration + 0.5:
        rows.append((t, int(row["found"])))


# The orbit camera RViz draws with: it looks at the focal point from `distance`
# away, at `yaw` about z and `pitch` above the horizontal, with z up and the
# vertical field of view Ogre's default of 45 degrees, which RViz does not
# change.
def number(key):
    return float(re.search(r"^\s*%s:\s*([-0-9.e]+)" % key, view, re.M).group(1))


rviz = open(rviz_path).read()
view = rviz[rviz.index("Current:"):]
focal_block = view[view.index("Focal Point:"):]
focal = [float(re.search(r"%s:\s*([-0-9.e]+)" % axis, focal_block).group(1)) for axis in "XYZ"]
distance = number("Distance")
pitch = number("Pitch")
yaw = number("Yaw")
eye = [focal[0] + distance * math.cos(pitch) * math.cos(yaw),
       focal[1] + distance * math.cos(pitch) * math.sin(yaw),
       focal[2] + distance * math.sin(pitch)]


def sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def unit(a):
    n = math.sqrt(dot(a, a))
    return [x / n for x in a]


forward = unit(sub(focal, eye))
right = unit(cross(forward, [0.0, 0.0, 1.0]))
up = cross(right, forward)
focal_px = (height / 2.0) / math.tan(math.radians(45.0) / 2.0)


def project(p):
    d = sub(p, eye)
    z = dot(d, forward)
    return (width / 2.0 + focal_px * dot(d, right) / z,
            height / 2.0 - focal_px * dot(d, up) / z,
            z)


def anchor(key):
    return [float(v) for v in facts[key].split(",")]


# A label's text height in the world, as the node sets it, in pixels at its
# anchor. RViz sizes the glyphs from the marker's scale.z, so the captions are
# the size the labels were.
def text_px(point, metres):
    return focal_px * metres / project(point)[2]


def ass_colour(r, g, b):
    return "&H{:02X}{:02X}{:02X}&".format(int(b * 255), int(g * 255), int(r * 255))


# Black type on the white render; the refusal in the red the target turns
# when nothing reaches it.
INK = ass_colour(0.10, 0.10, 0.10)
RED = ass_colour(0.839, 0.153, 0.157)
FONT = "Latin Modern Roman"

events = []


def timestamp(t):
    t = max(0.0, t)
    return "{}:{:02d}:{:05.2f}".format(int(t // 3600), int(t % 3600 // 60), t % 60)


def add(t0, t1, x, y, size, colour, text):
    events.append((timestamp(t0), timestamp(t1),
                   "{\\an5\\pos(%d,%d)\\fs%d\\c%s}%s" % (round(x), round(y), round(size),
                                                       colour, text)))


# The solved arm: its name, what was done, and the count, live. The words are
# the label's, with the spaces it could not have.
solved = anchor("solved_anchor")
sx, sy, _ = project(solved)
s_size = text_px(solved, 0.17) * 1.2
solved_head = "\\N".join([facts["solved_name"],
                          "%s joints solved exactly" % facts["solved_joints"]])
most = facts["max_configurations"]


def drawn(found):
    return "declined" if found < 0 else "%d/%s" % (found, most)


previous = None
for i, (t, found) in enumerate(rows):
    t_next = rows[i + 1][0] if i + 1 < len(rows) else duration
    if previous is not None and previous[0] == found:
        previous[2] = t_next
        continue
    if previous is not None:
        add(previous[1], previous[2], sx, sy, s_size, INK,
            solved_head + "\\Nconfigurations drawn: " + drawn(previous[0]))
    previous = [found, t, t_next]
if previous is not None:
    add(previous[1], previous[2], sx, sy, s_size, INK,
        solved_head + "\\Nconfigurations drawn: " + drawn(previous[0]))

# The refused arm: its name and the library's own sentence. RViz's label wraps
# it at 26 columns, because its spaces are wide; set with real spaces the same
# sentence fits three even lines at 30.
#
# Beside the arm rather than over it. Centred on the anchor, as RViz centres
# its label, the block hangs below the anchor into the space the iiwa reaches
# up through, and moved above it, it runs into the solved arm's caption. To
# the left, at the anchor's height, right-aligned so that it ends a fixed gap
# short of the arm, there is nothing in the way.
if "refused_reason" in facts:
    refused = anchor("refused_anchor")
    rx, ry, _ = project(refused)
    r_size = text_px(refused, 0.145) * 1.4
    text = "\\N".join([facts["refused_name"], "%s joints refused:" % facts["refused_joints"]] +
                        textwrap.wrap(facts["refused_reason"], 30))
    gap = 0.09 * width
    events.append((timestamp(0.0), timestamp(duration),
                   "{\\an6\\pos(%d,%d)\\fs%d\\c%s}%s" % (round(rx - gap), round(ry), round(r_size),
                                                       RED, text)))

print("[Script Info]")
print("ScriptType: v4.00+")
print("PlayResX: %d" % width)
print("PlayResY: %d" % height)
print("WrapStyle: 2")
print("ScaledBorderAndShadow: yes")
print()
print("[V4+ Styles]")
print("Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, OutlineColour, BackColour,"
      " Bold, Italic, Underline, StrikeOut, ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline,"
      " Shadow, Alignment, MarginL, MarginR, MarginV, Encoding")
print("Style: Label,%s,24,%s,&H000000&,&H000000&,&H00000000&,0,0,0,0,100,100,0,0,1,0,0,5,"
      "0,0,0,1" % (FONT, INK))
print()
print("[Events]")
print("Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text")
for t0, t1, text in events:
    if t0 == t1:
        continue
    print("Dialogue: 0,%s,%s,Label,,0,0,0,,%s" % (t0, t1, text))
