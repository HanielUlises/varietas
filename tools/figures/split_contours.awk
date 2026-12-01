# Contour tables list branch points in tracing order, and a jump between
# consecutive points means the tracer moved to a different branch. Emitting a
# block break there stops the plot connecting branches that do not meet.
BEGIN { have = 0 }
/^#/ { next }
NF == 0 { if (have) { print ""; have = 0 } ; next }
{
  if (have && ((($1-px)^2 + ($2-py)^2) > gap*gap)) print ""
  print $1, $2
  px = $1; py = $2; have = 1
}
