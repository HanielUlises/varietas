# The social preview image: every configuration of the six-joint arm of the
# Universal Robots shape at one full pose, drawn over one another.
#
# export_og writes the frames of each configuration the solver returned, and
# this script projects them orthographically and draws them as the other
# figures draw an arm: links as lines, joints as small circles. The colour is
# the shoulder and the wrist, the dash the elbow, so that each pair drawn in
# one colour agrees everywhere but at the elbow, which is the two branches of
# ik_branches.svg inside a six-joint arm. The view is an elevation, square to
# the planes the arms lie nearly in; the name stands on the floor the base does.
#
# 1280 x 640, the size GitHub asks for; everything is kept inside the middle
# 1.91 : 1 that sites cropping to it leave. From tools/figures, after
# export_og:  gnuplot og.gp

load "style.gp"
load "data/og_view.gp"

# Orthographic projection: azimuth about z, elevation above the floor.
el = 0.0
ca = cos(az*pi/180); sa = sin(az*pi/180)
ce = cos(el*pi/180); se = sin(el*pi/180)
px(x, y, z) = -x*sa + y*ca
py(x, y, z) = -(x*ca + y*sa)*se + z*ce

# Each configuration's colour, from its shoulder and wrist. The blocks of the
# data are sorted by shoulder, then wrist, then elbow.
colour(k) = word(poseblue." ".jointred." ".algpurple." ".ink, k/2 + 1)

# The drawing's extent, so that it can be placed by its own size.
stats "data/og_links.dat" u (px($1,$2,$3)):(py($1,$2,$3)) nooutput
x0 = STATS_min_x; x1 = STATS_max_x
y1 = STATS_max_y

# The panel the arms are drawn in, in pixels of the canvas, and a scale that
# fits the drawing into it with the axes equal. The floor, z = 0, is the
# panel's foot, and the drawing is centred across the panel.
W = 1280.0; H = 640.0
pl = 600.0; pr = 1180.0; pb = 70.0; pt = 590.0
floor_px = pb
scale = ((pr - pl)/(x1 - x0) < (pt - pb)/(y1 - 0)) ? (pr - pl)/(x1 - x0) : (pt - pb)/(y1 - 0)
xc = (x0 + x1)/2
set lmargin at screen pl/W
set rmargin at screen pr/W
set bmargin at screen pb/H
set tmargin at screen pt/H
set xrange [xc - (pr - pl)/2/scale : xc + (pr - pl)/2/scale]
set yrange [0 : (pt - pb)/scale]
set clip two

unset border
unset tics
unset key

# The tool frame at the pose, its axes drawn this long, in metres.
AXIS = 0.07

# The name, standing on the same floor as the arm. A label is placed by its
# middle, so it is raised by the depth of the font below that; the two
# terminals size text differently, so each has its own size and rise.
name = 'set label 1 "varietas" at screen 96/W, (floor_px + NAME_RISE)/H left \
    font serif.",".NAME_SIZE tc rgb ink'

# The floor, and the plate the base is fixed to, as kinematics.tex draws it.
base = px(0, 0, 0)
set arrow 1 from base - 0.30, 0 to base + 0.30, 0 nohead lc rgb rulegray lw 0.9 front
set object 1 rect from base - 0.035, 0 to base + 0.035, 0.012 \
    fc rgb ink fs solid 1.0 noborder front

plotting = 'plot \
  for [k=0:7:2] "data/og_links.dat" i k u (px($1,$2,$3)):(py($1,$2,$3)) \
    w l lc rgb colour(k) lw LW, \
  for [k=1:7:2] "data/og_links.dat" i k u (px($1,$2,$3)):(py($1,$2,$3)) \
    w l lc rgb colour(k) lw LW dt (DASH, GAP), \
  for [k=0:7] "data/og_joints.dat" i k u (px($1,$2,$3)):(py($1,$2,$3)) \
    w p pt 7 ps PS lc rgb "white", \
  for [k=0:7] "data/og_joints.dat" i k u (px($1,$2,$3)):(py($1,$2,$3)) \
    w p pt 6 ps PS lw LW lc rgb colour(k), \
  "data/og_tool.dat" u (px($1,$2,$3)):(py($1,$2,$3)):(AXIS*px($4,$5,$6)):(AXIS*py($4,$5,$6)) \
    w vectors head size screen 0.006,25 filled lc rgb ink lw LW, \
  "data/og_tool.dat" u (px($1,$2,$3)):(py($1,$2,$3)) every ::0::0 \
    w p pt 7 ps 1.1*PS lc rgb ink'

set terminal svg size 1280,640 font bodyfont background rgb "white" dashlength 1.6
set output "../../docs/figures/og.svg"
LW = 2.0; PS = 1.1; DASH = 9; GAP = 6; NAME_SIZE = 116; NAME_RISE = 39
@name
@plotting

set terminal pngcairo size 1280,640 font bodyfont background rgb "white" dashlength 1.6
set output "../../docs/_static/og.png"
LW = 2.2; PS = 1.9; DASH = 7; GAP = 4.5; NAME_SIZE = 88; NAME_RISE = 45
@name
@plotting

set output
