#!/usr/bin/env python3
"""Captions for the solve-all recording, as an ASS subtitle file.

RViz cannot set text: its text markers draw a space as a gap of some eight
characters, which is why the other demonstrations write their labels with
underscores. This recording is captioned afterwards instead, with a real
typeface, from two sources that were written by the programs themselves.

The fixed facts, how long the reconstruction took and the reason the
decoupling gave for refusing the arm, are read from the provenance struct the
build wrote into the generated header. The changing ones, how many
configurations there are, which branch the iteration is on and whether it has
stalled, are read from the trace the node writes every tick. Nothing in a caption is
typed in by hand, so a caption cannot say something the programs did not.

Usage: solve_all_captions.py <trace.csv> <start wall time> <duration s>
                             <width> <height> <generated header>
"""

import csv
import re
import sys

trace_path, start, duration, width, height, header_path = sys.argv[1:7]
start = float(start)
duration = float(duration)
width = int(width)
height = int(height)

header = open(header_path).read()
seconds = float(re.search(r"seconds = ([0-9.]+);", header).group(1))
decoupling = re.search(r'decoupling = "([^"]*)";', header).group(1)

# The node's branch colours, as ASS colours, which are written &HBBGGRR.
def ass_colour(r, g, b):
    return "&H{:02X}{:02X}{:02X}&".format(int(b * 255), int(g * 255), int(r * 255))

BRANCH = [
    ("blue", ass_colour(0.122, 0.467, 0.706)),
    ("orange", ass_colour(1.000, 0.498, 0.055)),
    ("green", ass_colour(0.173, 0.627, 0.173)),
    ("purple", ass_colour(0.580, 0.404, 0.741)),
]
# Black type on the white render, with the path's three colours: ink where
# every configuration reaches it, grey where some do, red where none does.
INK = ass_colour(0.10, 0.10, 0.10)
GREY = ass_colour(0.30, 0.30, 0.30)
PATH_ALL = ass_colour(0.15, 0.15, 0.15)
PATH_SOME = ass_colour(0.62, 0.62, 0.62)
RED = ass_colour(0.839, 0.153, 0.157)
FONT = "Latin Modern Roman"

scale = height / 1080.0
big = round(44 * scale)
small = round(31 * scale)
margin = round(48 * scale)


def timestamp(t):
    t = max(0.0, t)
    h = int(t // 3600)
    m = int(t % 3600 // 60)
    s = t % 60
    return "{}:{:02d}:{:05.2f}".format(h, m, s)


def coloured(text, colour):
    return "{\\c" + colour + "}" + text + "{\\c" + INK + "}"


rows = []
with open(trace_path) as handle:
    for row in csv.DictReader(handle):
        t = float(row["wall"]) - start
        if -0.5 <= t <= duration + 0.5:
            rows.append((t, row))

# The counters in the trace run from when the node started, which was before
# the recording; the captions count only what happens on screen.
jumps0 = int(rows[0][1]["jumps"]) if rows else 0
stalls0 = int(rows[0][1]["stalls"]) if rows else 0

events = []


def add(layer, style, t0, t1, text):
    events.append((layer, style, timestamp(t0), timestamp(t1), text))


# The fixed captions, for the whole recording.
left = "\\N".join(
    [
        "{\\b1}varietas: every configuration{\\b0}",
        "{\\fs%d\\c%s}general_3r, three pairwise skew axes: no two parallel, none meeting" % (small, GREY),
        "{\\fs%d\\c%s}decoupling refused: %s" % (small, GREY, decoupling),
        "{\\fs%d\\c%s}symbolic solve over ℚ(x,y,z): no result in an hour" % (small, GREY),
        "{\\fs%d\\c%s}solver reconstructed from fixed poses in %.0f s, checked exactly over ℚ"
        % (small, GREY, seconds),
    ]
)
right = "\\N".join(
    [
        "{\\b1}damped least squares: one configuration{\\b0}",
        "{\\fs%d\\c%s}warm-started from its last answer, like a tracking controller" % (small, GREY),
        "{\\fs%d\\c%s}and coloured by the branch it happens to be on" % (small, GREY),
    ]
)
legend = "path:  {\\c%s}━━{\\c%s} four configurations reach it    {\\c%s}━━{\\c%s} two    {\\c%s}━━{\\c%s} none" % (
    PATH_ALL, GREY, PATH_SOME, GREY, RED, GREY)
add(0, "Left", 0.0, duration, left)
add(0, "Right", 0.0, duration, right)
add(0, "Legend", 0.0, duration, legend)

# The changing captions, one event per run of ticks that read the same.
def distance(metres):
    return "%.0f mm" % (metres * 1000) if metres < 0.1 else "%.2f m" % metres


def live(row):
    count = max(int(row["count"]), 0)
    ok = row["iteration_ok"] == "1"
    branch = int(row["iteration_branch"])
    count_colour = INK if count > 0 else RED
    left_text = coloured("%d of 4 configurations" % count, count_colour)
    if count == 0:
        left_text += "{\\c%s}: the target is out of reach, and it says so" % GREY
    if ok and 0 <= branch < 4:
        name, colour = BRANCH[branch]
        state = "on the " + coloured(name + " branch", colour)
    elif ok:
        state = "converged"
    else:
        error = float(row["iteration_error"])
        state = coloured("stalled %s short" % distance(error), RED) + (
            "{\\c%s}, while %d configurations exist" % (GREY, count) if count else
            "{\\c%s}, and none exists" % GREY)
    right_text = state + "\\N{\\fs%d\\c%s}branch jumps %d  \u00b7  stalls %d" % (
        small, GREY, int(row["jumps"]) - jumps0, int(row["stalls"]) - stalls0)
    return left_text, right_text


previous = None
for i, (t, row) in enumerate(rows):
    text = live(row)
    t_next = rows[i + 1][0] if i + 1 < len(rows) else duration
    if previous is not None and previous[0] == text:
        previous[2] = t_next
        continue
    if previous is not None:
        add(1, "LeftLive", previous[1], previous[2], previous[0][0])
        add(1, "RightLive", previous[1], previous[2], previous[0][1])
    previous = [text, t, t_next]
if previous is not None:
    add(1, "LeftLive", previous[1], previous[2], previous[0][0])
    add(1, "RightLive", previous[1], previous[2], previous[0][1])

live_offset = margin + round(5.6 * big)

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
common = "&H000000&,&H000000&,&H00000000&,0,0,0,0,100,100,0,0,1,0,0"
print("Style: Left,%s,%d,%s,%s,7,%d,%d,%d,1" % (FONT, big, INK, common, margin, margin, margin))
print("Style: Right,%s,%d,%s,%s,9,%d,%d,%d,1" % (FONT, big, INK, common, margin, margin, margin))
print("Style: LeftLive,%s,%d,%s,%s,7,%d,%d,%d,1" % (FONT, big, INK, common, margin, margin,
                                                          live_offset))
print("Style: RightLive,%s,%d,%s,%s,9,%d,%d,%d,1" % (FONT, big, INK, common, margin, margin,
                                                           live_offset))
print("Style: Legend,%s,%d,%s,%s,2,%d,%d,%d,1" % (FONT, small, GREY, common, margin, margin,
                                                        margin))
print()
print("[Events]")
print("Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text")
for layer, style, t0, t1, text in events:
    if t0 == t1:
        continue
    print("Dialogue: %d,%s,%s,%s,,0,0,0,,%s" % (layer, t0, t1, style, text))
