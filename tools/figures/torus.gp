# Figure: the Zariski closure of the reachable workspace of the two-joint arm
# with perpendicular axes.
#
# workspace_relations<4> eliminates the joint variables from the graph of the
# forward kinematics and returns a single quartic. The surface is the zero set
# of that polynomial and of nothing else: the exporter finds its real roots in
# z on a polar grid and closes each cross-section into a loop, so no torus is
# parameterised anywhere. The shape is what the elimination returned.

load "style.gp"

set terminal svg size 800,520 font bodyfont background rgb "white"
set output "../../docs/figures/torus_workspace.svg"

set xrange [-3.3:3.3]
set yrange [-3.3:3.3]
set zrange [-1.5:1.5]
set view 62, 32
set view equal xyz
set xyplane at -1.5

set xlabel it("x") offset 1,-0.4
set ylabel it("y") offset -1,-0.4
set zlabel it("z") rotate by 0 offset 2,0
set xtics 2 offset 0,-0.3
set ytics 2 offset 0,-0.3
set ztics 1

# Explicit screen margins suppress the base-plane tic labels in 3D, so the
# whitespace is taken out by scaling the plot inside the canvas instead.
set size 1.22,1.30
set origin -0.11,-0.17

unset key

# A ruled mesh with hidden lines removed, which is how a surface is drawn on a
# page: the shape is carried by the ruling rather than by shading.
set hidden3d offset 0 trianglepattern 3
splot "data/torus_surface.dat" every 3:4 u 1:2:3 w l lc rgb poseblue lw 0.7

set output
