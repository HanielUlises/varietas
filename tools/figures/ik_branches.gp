# Figure: the two configurations of the inverse kinematics at one pose.
#
# The pose is built by evaluating the rational forward kinematics at a rational
# point, so the problem never leaves Q. The ideal is zero-dimensional and the
# quotient has dimension two over the field, which is the certificate that the
# arm has exactly two configurations there and that neither has been missed;
# the spectral solver then returns both, and the figure draws the arm in each.

load "style.gp"

set terminal svg size 620,600 font bodyfont background rgb "white"
set output "../../docs/figures/ik_branches.svg"

set size ratio -1
set xrange [-2.4:2.4]
set yrange [-2.4:2.4]
set xlabel it("x") offset 0,-0.4
set ylabel it("y") rotate by 0
set xtics 1
set ytics 1

set key at graph 0.5, -0.37 center horizontal noenhanced box lw 0.7 \
    lc rgb faint opaque samplen 2.6 spacing 1.25 font smallfont
set bmargin 12

# The boundary of the reach, for orientation only.
set parametric
set trange [0:2*pi]
set samples 400

plot 2*cos(t), 2*sin(t) w l lc rgb faint lw 1.2 title "limit of reach", \
     "data/ik_branches.dat" i 0 u 1:2 w lp lc rgb poseblue lw 2.0 \
        pt 6 ps 1.1 title "first branch", \
     "data/ik_branches.dat" i 1 u 1:2 w lp lc rgb jointred lw 2.0 \
        dt (7,5) pt 6 ps 1.1 title "second branch", \
     "data/ik_target.dat" u 1:2 w p pt 7 ps 1.5 lc rgb algpurple \
        title "prescribed tool position"

set output
