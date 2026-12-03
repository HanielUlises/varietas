#!/usr/bin/env python3
"""Captions for the every-configuration recording, as an ASS subtitle file.

As in solve_all_captions.py, nothing is typed in by hand: the arm's name and
the route varietas took for it are read from the first line of the trace the
node writes, and how many configurations there are, how long a solve takes and
how far the answers miss, from its rows.

Usage: every_configuration_captions.py <trace.csv> <start wall time> <duration s>
                                       <width> <height> [slow]

With `slow`, the recording ran that many times slower than it plays, and the
captions' times are divided by it.
"""

import csv
import sys

trace_path, start, duration, width, height = sys.argv[1:6]
slow = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
start = float(start)
duration = float(duration)
width = int(width)
height = int(height)

with open(trace_path) as handle:
    first = handle.readline().lstrip("# ").strip()
    rows = [row for row in csv.DictReader(handle)]
parts = [part.strip() for part in first.split(";")]
arm, route = parts[0], parts[1]
body = "body" in parts[3:]
names = {"puma_560": "PUMA 560"}
arm = names.get(arm, arm)


def ass_colour(r, g, b):
    return "&H{:02X}{:02X}{:02X}&".format(int(b * 255), int(g * 255), int(r * 255))


INK = ass_colour(0.10, 0.10, 0.10)
GREY = ass_colour(0.32, 0.32, 0.32)
FONT = "Latin Modern Roman"
scale = height / 1080.0
big = round(46 * scale)
small = round(31 * scale)
margin = round(48 * scale)


def timestamp(t):
    t = max(0.0, t)
    return "{}:{:02d}:{:05.2f}".format(int(t // 3600), int(t % 3600 // 60), t % 60)


events = []


def add(layer, style, t0, t1, text):
    events.append((layer, style, timestamp(t0), timestamp(t1), text))


title = "\\N".join(
    [
        "{\\b1}varietas: every configuration of a %s{\\b0}" % arm,
        "{\\fs%d\\c%s}the arm as OpenRAVE models it, solved as the MoveIt plugin solves it" % (small, GREY),
        "{\\fs%d\\c%s}%s" % (small, GREY, route),
    ]
    + (["{\\fs%d\\c%s}the arm follows one; the ghosts are the others, at the same pose" % (small, GREY)]
       if body else [])
)
add(0, "Title", 0.0, duration, title)


def live(row):
    count = int(row["count"])
    return "%d configurations reach the target  {\\c%s}·  median %.1f µs a pose  ·  worst miss %.0e m" % (
        count, GREY, float(row["solve_us"]), max(float(row["worst_error"]), 1e-16))


timed = [(float(r["wall"]) - start, r) for r in rows]
timed = [(t / slow, r) for t, r in timed if -0.5 <= t <= duration + 0.5]
duration /= slow
previous = None
for i, (t, row) in enumerate(timed):
    text = live(row)
    t_next = timed[i + 1][0] if i + 1 < len(timed) else duration
    if previous is not None and previous[0] == text:
        previous[2] = t_next
        continue
    if previous is not None:
        add(1, "Live", previous[1], previous[2], previous[0])
    previous = [text, t, t_next]
if previous is not None:
    add(1, "Live", previous[1], previous[2], previous[0])

print("[Script Info]")
print("ScriptType: v4.00+")
print("PlayResX: %d" % width)
print("PlayResY: %d" % height)
print("WrapStyle: 2")
print()
print("[V4+ Styles]")
print("Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, OutlineColour, BackColour, "
      "Bold, Italic, Underline, StrikeOut, ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline, Shadow, "
      "Alignment, MarginL, MarginR, MarginV, Encoding")
# Each caption on a white box, a little translucent, so that it reads where
# the arm or its pedestal passes behind it.
box = "&H30FFFFFF&"
pad = round(10 * scale)
for name, size, align in [("Title", big, 7), ("Live", big, 1)]:
    print("Style: %s,%s,%d,%s,%s,%s,%s,0,0,0,0,100,100,0,0,3,%d,0,%d,%d,%d,%d,1"
          % (name, FONT, size, INK, INK, box, box, pad, align, margin, margin, margin))
print()
print("[Events]")
print("Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text")
for layer, style, t0, t1, text in events:
    print("Dialogue: %d,%s,%s,%s,,0,0,0,,%s" % (layer, t0, t1, style, text))
