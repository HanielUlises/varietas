#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/../.."

PERIOD="${PERIOD:-20.0}"
FPS="${FPS:-10}"
WIDTH="${WIDTH:-720}"
# The trail holds one full period, so the recording cannot start until at
# least that much has been traced, or the curve is caught half drawn.
SETTLE="${SETTLE:-$(awk "BEGIN{print $PERIOD+8}")}"
# The window, sized for the shape of the subject rather than for the screen.
# rviz's orbit camera holds the vertical field of view fixed, so a wider panel
# adds width and nothing else: recorded at 16:9 the arm and its tool path, which
# together are nearly square, sat in the middle of two columns of empty
# background. These give a panel of about five to four, which is the shape the
# camera in rviz/sweep.rviz was framed against.
WINW="${WINW:-1410}"
WINH="${WINH:-900}"
OUT="${OUT:-docs/figures/iiwa_sweep.gif}"
WORK="${WORK:-$(mktemp -d -t record_sweep.XXXXXX)}"
mkdir -p "$WORK"

# Note: the process name the kernel reports for robot_state_publisher is
# truncated to fifteen characters, so `pkill -x robot_state_publisher` matches
# nothing at all and every run left its publisher behind. Those survivors keep
# latching /robot_description, and rviz then loads whichever description it is
# handed: recordings of the sweep came out with the branch demonstration's arm
# in them, three times the size and drawn white, over the iiwa's own tool path.
# Matching the command line instead is what actually stops them.
if pgrep -x rviz2 >/dev/null || pgrep -x sweep_node >/dev/null; then
  echo "a previous demo is still running; stopping it first"
  pkill -INT -x rviz2; pkill -INT -x sweep_node; pkill -INT -f lib/robot_state_publisher/robot_state_publisher
  sleep 4
  pkill -x rviz2 2>/dev/null || true; pkill -x sweep_node 2>/dev/null || true
  sleep 2
fi

source /opt/ros/humble/setup.bash
source install/setup.bash

ros2 launch varietas_demo sweep.launch.py period:="$PERIOD" >"$WORK/launch.log" 2>&1 &
LAUNCH=$!
cleanup() {
  kill -INT $LAUNCH 2>/dev/null || true
  for _ in $(seq 1 16); do kill -0 $LAUNCH 2>/dev/null || return 0; sleep 0.5; done
  kill -KILL $LAUNCH 2>/dev/null || true
  pkill -KILL -x rviz2 2>/dev/null || true
  pkill -KILL -x sweep_node 2>/dev/null || true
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
  # 1180 by 720, so anything under half of that is not it.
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

# The render widget is created some way into RViz's start-up, well after the
# top-level window exists, so this has to be waited for rather than assumed: a
# single look a couple of seconds in finds nothing about half the time.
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
echo "render panel $TARGET  ${W}x${H}  recording ${PERIOD}s at ${FPS}fps"

sleep "$SETTLE"

ffmpeg -hide_banner -loglevel error -y \
  -f x11grab -framerate "$FPS" -window_id "$TARGET" -draw_mouse 0 -i "$DISPLAY" \
  -t "$PERIOD" "$WORK/raw.mkv"

ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" \
  -vf "fps=$FPS,scale=$WIDTH:-2:flags=lanczos,palettegen=stats_mode=diff" "$WORK/pal.png"
ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" -i "$WORK/pal.png" \
  -lavfi "fps=$FPS,scale=$WIDTH:-2:flags=lanczos[v];[v][1:v]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle" \
  -loop 0 "$OUT"

# palettegen/paletteuse alone leaves the file about twice the size it needs to
# be for a README. gifsicle recovers most of that; at lossy=30 the loss shows
# only as a little extra grain in the grid, which is already the faintest thing
# in the frame.
if command -v gifsicle >/dev/null; then
  gifsicle -O3 --lossy="${LOSSY:-30}" "$OUT" -o "$OUT.opt" && mv "$OUT.opt" "$OUT"
fi

echo "wrote $OUT"
identify -format "%n frames, %wx%h, %T cs delay\n" "$OUT" | head -1
du -h "$OUT"
