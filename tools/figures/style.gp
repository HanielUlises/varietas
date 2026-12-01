# Shared style for the generated figures.
#
# The register is that of a textbook plate rather than a chart: Latin Modern
# Roman, which is the Computer Modern of the hand-drawn figure in kinematics.tex
# so the two sit together; thin rules in grey; variable names in italic; and the
# colour of kinematics.tex used sparingly, to distinguish objects rather than to
# decorate them.

ink       = "#1A1A1A"
jointred  = "#C02026"
poseblue  = "#1F569E"
algpurple = "#5C348A"
rulegray  = "#8A8A90"
faint     = "#D8D8DC"

serif     = "Latin Modern Roman"
bodyfont  = "Latin Modern Roman,15"
smallfont = "Latin Modern Roman,13"

set encoding utf8
set border lw 0.9 lc rgb rulegray
set tics nomirror out scale 0.5 textcolor rgb ink
set key textcolor rgb ink

# Variable names are set in italic, as they are in the surrounding prose.
it(s) = sprintf("{/:Italic %s}", s)

set style line 1 lc rgb poseblue  lw 2.2
set style line 2 lc rgb jointred  lw 2.2
set style line 3 lc rgb algpurple lw 1.8
set style line 4 lc rgb ink       lw 1.4
set style line 5 lc rgb rulegray  lw 0.8 dt (4,4)
