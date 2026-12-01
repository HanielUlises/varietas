#!/usr/bin/env bash
# Records the branch demonstration: every configuration that reaches a moving
# target, drawn together. Same machinery as record_sweep.sh, pointed at the
# other launch file.
set -eo pipefail
cd "$(dirname "$0")/../.."

PERIOD="${PERIOD:-16.0}"
FPS="${FPS:-12}"
WIDTH="${WIDTH:-720}"
# One full period, so the recording closes on itself, plus a little for the
# trail to be drawn and for RViz to settle.
SETTLE="${SETTLE:-$(awk "BEGIN{print $PERIOD+4}")}"
# See record_sweep.sh: the orbit camera holds the vertical field of view, so the
# window is sized for the subject rather than for the screen. Two arms side by
# side want a little more width than the sweep does.
WINW="${WINW:-1500}"
WINH="${WINH:-920}"
OUT="${OUT:-docs/figures/branches.gif}"
WORK="${WORK:-$(mktemp -d -t record_branches.XXXXXX)}"
mkdir -p "$WORK"

# Note: the process name the kernel reports for robot_state_publisher is
# truncated to fifteen characters, so `pkill -x robot_state_publisher` matches
# nothing at all and every run left its publisher behind. Those survivors keep
# latching /robot_description, and rviz then loads whichever description it is
# handed: recordings of the sweep came out with the branch demonstration's arm
# in them, three times the size and drawn white, over the iiwa's own tool path.
# Matching the command line instead is what actually stops them.
if pgrep -x rviz2 >/dev/null || pgrep -x branch_node >/dev/null; then
  echo "a previous demo is still running; stopping it first"
  pkill -INT -x rviz2 || true; pkill -INT -x branch_node || true
  pkill -INT -f lib/robot_state_publisher/robot_state_publisher || true
  sleep 4
  pkill -x rviz2 2>/dev/null || true; pkill -x branch_node 2>/dev/null || true
  sleep 2
fi

source /opt/ros/humble/setup.bash
source install/setup.bash

# The labels are captioned afterwards rather than drawn by RViz, whose text
# markers set a space some eight characters wide; branches_captions.py sets
# them from the trace the node writes, with spaces, where the labels stood.
ros2 launch varietas_demo branches.launch.py period:="$PERIOD" labels:=false \
  trace:="$WORK/trace.csv" >"$WORK/launch.log" 2>&1 &
LAUNCH=$!
cleanup() {
  kill -INT $LAUNCH 2>/dev/null || true
  for _ in $(seq 1 16); do kill -0 $LAUNCH 2>/dev/null || return 0; sleep 0.5; done
  kill -KILL $LAUNCH 2>/dev/null || true
  pkill -KILL -x rviz2 2>/dev/null || true
  pkill -KILL -x branch_node 2>/dev/null || true
  pkill -KILL -f lib/robot_state_publisher/robot_state_publisher 2>/dev/null || true
}
trap cleanup EXIT

pick_window() {
  local best="" best_area=0 id w h area
  for id in $(xdotool search --onlyvisible --class rviz 2>/dev/null); do
    local info
    info=$(xwininfo -id "$id" 2>/dev/null) || continue
    w=$(awk '/Width:/{print $2}' <<<"$info")
    h=$(awk '/Height:/{print $2}' <<<"$info")
    [ -n "$w" ] && [ -n "$h" ] || continue
    area=$((w * h))
    if [ "$area" -gt "$best_area" ]; then best_area=$area; best=$id; fi
  done
  # RViz shows a splash screen of about 400 by 300 before its main window, and
  # a smaller threshold took the splash for the window: it closed a moment
  # later, the lookups below failed against a window that no longer existed,
  # and pipefail ended the recording before it began. The main window opens at
  # 1180 by 720 or larger, so anything under half of that is not it.
  [ "$best_area" -gt 400000 ] && echo "$best"
}

WIN=""
for i in $(seq 1 60); do
  WIN=$(pick_window || true)
  [ -n "$WIN" ] && break
  sleep 1
done
[ -n "$WIN" ] || { echo "rviz window never appeared"; tail -20 "$WORK/launch.log"; exit 1; }

xdotool windowactivate "$WIN" 2>/dev/null || true
xdotool windowsize "$WIN" "$WINW" "$WINH" 2>/dev/null || true
sleep 2

RENDER=""
for _ in $(seq 1 40); do
  RENDER=$(xwininfo -id "$WIN" -tree 2>/dev/null | awk '/"rviz2": \("rviz2"/ {print $1; exit}' || true)
  [ -n "$RENDER" ] && xwininfo -id "$RENDER" >/dev/null 2>&1 && break
  RENDER=""
  sleep 1
done
[ -n "$RENDER" ] || { echo "render panel never appeared"; tail -20 "$WORK/launch.log"; exit 1; }
TARGET=$(xwininfo -id "$RENDER" -tree 2>/dev/null | awk '/has no name/ && /\+0\+0/ {print $1; exit}')
if [ -z "$TARGET" ] || ! xwininfo -id "$TARGET" >/dev/null 2>&1; then TARGET="$RENDER"; fi

eval "$(xwininfo -id "$TARGET" | awk '
  /Width:/  {printf "W=%d\n",$2}
  /Height:/ {printf "H=%d\n",$2}')"
echo "render panel $TARGET  ${W}x${H}"

if [ -n "$STILL" ]; then
  sleep "$SETTLE"
  import -window "$TARGET" "$STILL"
  echo "wrote still $STILL"
  exit 0
fi

echo "recording ${PERIOD}s at ${FPS}fps after ${SETTLE}s"
sleep "$SETTLE"

START=$(date +%s.%N)
# Kept, so the captions can be set again from raw.mkv without recording again.
echo "$START" >"$WORK/start"
ffmpeg -hide_banner -loglevel error -y \
  -f x11grab -framerate "$FPS" -window_id "$TARGET" -draw_mouse 0 -i "$DISPLAY" \
  -t "$PERIOD" "$WORK/raw.mkv"

python3 tools/figures/branches_captions.py "$WORK/trace.csv" "$START" "$PERIOD" "$W" "$H" \
  install/varietas_demo/share/varietas_demo/rviz/branches.rviz >"$WORK/captions.ass"

# Captioned at the size the panel was captured, then scaled, so the glyphs are
# drawn once at full resolution rather than enlarged.
CAPTIONED="ass=$WORK/captions.ass,fps=$FPS,scale=$WIDTH:-2:flags=lanczos"
ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" \
  -vf "$CAPTIONED,palettegen=stats_mode=diff" "$WORK/pal.png"
ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" -i "$WORK/pal.png" \
  -lavfi "$CAPTIONED[v];[v][1:v]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle" \
  -loop 0 "$OUT"

if command -v gifsicle >/dev/null; then
  gifsicle -O3 --lossy="${LOSSY:-30}" "$OUT" -o "$OUT.opt" && mv "$OUT.opt" "$OUT"
fi

echo "wrote $OUT"
identify -format "%n frames, %wx%h, %T cs delay\n" "$OUT" | head -1
du -h "$OUT"
