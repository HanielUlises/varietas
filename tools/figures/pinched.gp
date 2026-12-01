# Figure: the same construction on the arm whose offset equals its tool length.
#
# The inner circle of the torus has closed to a point, and the arm is singular
# on the whole circle of configurations that reach it. The surface is again the
# zero set of the quartic workspace_relations<4> returned, traced the same way;
# the pinch at the origin is in the equation, not in the drawing.

load "style.gp"

set terminal svg size 800,520 font bodyfont background rgb "white"
set output "../../docs/figures/pinched_torus.svg"

set xrange [-2.2:2.2]
set yrange [-2.2:2.2]
set zrange [-1.2:1.2]
set view 62, 32
set view equal xyz
set xyplane at -1.2

set xlabel it("x") offset 1,-0.4
set ylabel it("y") offset -1,-0.4
set zlabel it("z") rotate by 0 offset 2,0
set xtics 1 offset 0,-0.3
set ytics 1 offset 0,-0.3
set ztics 1

# Explicit screen margins suppress the base-plane tic labels in 3D, so the
# whitespace is taken out by scaling the plot inside the canvas instead.
set size 1.22,1.30
set origin -0.11,-0.17

unset key

# A ruled mesh with hidden lines removed, which is how a surface is drawn on a
# page: the shape is carried by the ruling rather than by shading.
set hidden3d offset 0 trianglepattern 3
splot "data/pinched_surface.dat" every 3:3 u 1:2:3 w l lc rgb poseblue lw 0.7

set output
