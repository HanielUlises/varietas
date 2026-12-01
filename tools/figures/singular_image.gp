# Figure: the image of the singular locus of the planar 2R arm in its workspace.
#
# singular_workspace_relations<4> returns S0 = x(x²+y²−4), S1 = y(x²+y²−4) and
# S2 = z, whose common zero set is the circle of radius l1+l2 together with the
# point at |l1−l2| — the boundary of the reachable disc and the hole at its
# centre, collapsed here because the links are equal.
#
# The curve is not a contour plot: it is the tool positions the arm actually
# reaches singularly, computed by the library's forward kinematics along the
# straight-elbow and folded-elbow branches, every one of which the exporter
# checked against the relations exactly over Q.

load "style.gp"

set terminal svg size 620,620 font bodyfont background rgb "white"
set output "../../docs/figures/singular_image.svg"

set size ratio -1
set xrange [-2.6:2.6]
set yrange [-2.6:2.6]
set xlabel it("x") offset 0,-0.4
set ylabel it("y") rotate by 0
set xtics 1
set ytics 1

# The reachable set is drawn as a plain tint and named semialgebraic in the
# key, so that it is not read as part of the variety: no ideal cuts it out.
set object 1 circle at 0,0 size 2 fc rgb "#EEF1F6" fs solid 1.0 noborder behind

set key at graph 0.5, -0.37 center horizontal noenhanced box lw 0.7 \
    lc rgb faint opaque samplen 2.6 spacing 1.25 font smallfont
set bmargin 12

# The folded branch is a single point, every configuration on it putting the
# tool at the origin; it is marked directly so it cannot be lost under the tint.
stats "data/singular_points.dat" u ($3==-1?$1:NaN):2 nooutput
set label 1 at STATS_min_x, STATS_min_y point pt 7 ps 2.6 lc rgb "white" front
set label 2 at STATS_min_x, STATS_min_y point pt 7 ps 1.4 lc rgb algpurple front

plot "data/singular_points.dat" u ($3==1?$1:NaN):2 w l ls 2 \
        title "elbow straight: the outer boundary", \
     NaN w p pt 7 ps 1.4 lc rgb algpurple title "elbow folded: the collapsed hole", \
     NaN w l lc rgb "#DCE2EC" lw 7 title "reachable set (semialgebraic)"

set output
