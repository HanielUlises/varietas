#!/usr/bin/env bash
# Records the every-configuration demonstration, the PUMA 560 as OpenRAVE
# models it, and captions it; the virtual display, the window sizing and the
# capture are those of record_solve_all.sh, whose notes follow.
#
# Unlike record_sweep.sh and record_branches.sh this runs inside a virtual X
# display, so nothing opens on the desktop and the window can be made larger
# than the screen: Xvfb has no window manager to refuse the size, and RViz has
# no option to hide its panels, so the render panel is made large by making
# the window large, and only that panel is captured. RViz renders there in
# software, at about thirty frames a second, which is what it asks for anyway.
#
# The captions are not RViz text. The node writes a trace of every tick, the
# build wrote the reconstruction's provenance into the generated header, and
# solve_all_captions.py typesets both as subtitles that are burnt into the
# frames before they are quantised to a GIF palette.
set -eo pipefail
cd "$(dirname "$0")/../.."

if [ -z "$VARIETAS_INSIDE_XVFB" ]; then
  exec env VARIETAS_INSIDE_XVFB=1 xvfb-run -a -s "-screen 0 2400x1350x24" "$0" "$@"
fi

PERIOD="${PERIOD:-20.0}"
# Recorded SLOW times slower than it plays: RViz renders in software here,
# and with a robot model as well it falls behind, holding a frame and then
# jumping. Run slowed down it keeps up, and the recording is sped up again.
SLOW="${SLOW:-1}"
SHOWN="$PERIOD"
PERIOD=$(awk "BEGIN{printf \"%.1f\", $PERIOD*$SLOW}")
FPS="${FPS:-15}"
WIDTH="${WIDTH:-1100}"
OUT="${OUT:-docs/figures/every_configuration.gif}"
VIDEO="${VIDEO:-}"
WORK="${WORK:-$(mktemp -d -t record_every_configuration.XXXXXX)}"
# One period and a little, so the trail has closed on itself before the
# recording starts and the loop of the GIF has no seam.
SETTLE="${SETTLE:-$(awk "BEGIN{print $PERIOD+3}")}"
mkdir -p "$WORK"

if pgrep -f "[v]arietas_demo/every_configuration_node" >/dev/null; then
  echo "an every_configuration_node is already running, and would publish into this recording"
  exit 1
fi
export LIBGL_ALWAYS_SOFTWARE=1
source /opt/ros/humble/setup.bash
source install/setup.bash

# LAUNCH=every_configuration_body.launch.py records the arm with a body.
LAUNCH="${LAUNCH:-every_configuration.launch.py}"
ros2 launch varietas_demo "$LAUNCH" period:="$PERIOD" \
  trace:="$WORK/trace.csv" >"$WORK/launch.log" 2>&1 &
LAUNCH=$!
cleanup() {
  kill -INT $LAUNCH 2>/dev/null || true
  for _ in $(seq 1 16); do kill -0 $LAUNCH 2>/dev/null || break; sleep 0.5; done
  pkill -KILL -x rviz2 2>/dev/null || true
  # By the command line: a process's name is cut to fifteen characters, so
  # -x never matched the node, and every one a recording left running went on
  # publishing into the next. The brackets keep the pattern from matching the
  # command that carries it.
  pkill -KILL -f "[v]arietas_demo/every_configuration_node" 2>/dev/null || true
  pkill -KILL -f "[l]ib/robot_state_publisher/robot_state_publisher" 2>/dev/null || true
  pkill -KILL -f "[s]tatic_transform_publisher --frame-id world" 2>/dev/null || true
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
for _ in $(seq 1 60); do
  WIN=$(pick_window || true)
  [ -n "$WIN" ] && break
  sleep 1
done
[ -n "$WIN" ] || { echo "rviz window never appeared"; tail -20 "$WORK/launch.log"; exit 1; }
xdotool windowmove "$WIN" 0 0 windowsize "$WIN" 2400 1350
# RViz renders in software here and would otherwise take every core, and the
# node times each solve: a solver sharing its core with the renderer reports
# the renderer's cost as its own. So the two are kept apart.
CORES=$(nproc)
taskset -acp "0-$((CORES - 3))" "$(pgrep -x rviz2)" >/dev/null
taskset -acp "$((CORES - 1))" "$(pgrep -f "[v]arietas_demo/every_configuration_node" | head -1)" >/dev/null
sleep 3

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
eval "$(xwininfo -id "$TARGET" | awk '/Width:/ {printf "W=%d\n",$2} /Height:/ {printf "H=%d\n",$2}')"
# Even dimensions, which the encoders want.
W=$((W / 2 * 2)); H=$((H / 2 * 2))
echo "render panel ${W}x${H}; settling ${SETTLE}s, then recording ${PERIOD}s"

sleep "$SETTLE"
START=$(date +%s.%N)
ffmpeg -hide_banner -loglevel error -y \
  -f x11grab -framerate 30 -video_size "${W}x${H}" -window_id "$TARGET" -draw_mouse 0 -i "$DISPLAY" \
  -t "$PERIOD" -c:v libx264 -preset veryfast -crf 12 "$WORK/raw.mkv"
cleanup
trap - EXIT

python3 tools/figures/every_configuration_captions.py "$WORK/trace.csv" "$START" "$PERIOD" "$W" "$H" "$SLOW" \
  >"$WORK/captions.ass"

CAPTIONED="setpts=PTS/$SLOW,ass=$WORK/captions.ass,fps=$FPS,scale=$WIDTH:-2:flags=lanczos"
ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" \
  -vf "$CAPTIONED,palettegen=max_colors=160:stats_mode=diff" "$WORK/pal.png"
ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" -i "$WORK/pal.png" \
  -lavfi "$CAPTIONED[v];[v][1:v]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle" \
  -loop 0 "$OUT"
if command -v gifsicle >/dev/null; then
  gifsicle -O3 --lossy="${LOSSY:-40}" "$OUT" -o "$OUT.opt" && mv "$OUT.opt" "$OUT"
fi

# The same frames as a video, for the documentation site, where it is sharper
# and a tenth the size.
if [ -n "$VIDEO" ]; then
  ffmpeg -hide_banner -loglevel error -y -i "$WORK/raw.mkv" \
    -vf "setpts=PTS/$SLOW,ass=$WORK/captions.ass,scale=1600:-2:flags=lanczos,format=yuv420p" \
    -c:v libvpx-vp9 -b:v 0 -crf 36 -row-mt 1 -an "$VIDEO"
  echo "wrote $VIDEO ($(du -h "$VIDEO" | cut -f1))"
fi

echo "wrote $OUT ($(du -h "$OUT" | cut -f1)); work files in $WORK"
grep -h "median" "$WORK/launch.log" | tail -1 || true
