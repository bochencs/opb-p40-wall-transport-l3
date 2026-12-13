#!/bin/sh
set -eu

python=${PYTHON:-python3}
output=${1:-rebuilt}
mkdir -p "$output"
work=$(mktemp -d "$output/stages.XXXXXX")

low() {
    "$python" optimize.py --sym --pe 1e6 --stretch 5.2 --cluster -1 "$@"
}

high() {
    "$python" optimize.py --sym --pe 1e7 "$@"
}

low --branch 3 --length .083 --width 64 --depth 128 --degree 144 --modes 20 \
    --steps 420 --out "$work/low1.json"
low --src "$work/low1.json" --width 130 --depth 230 --degree 256 --modes 44 \
    --steps 210 --out "$work/low2.json"
low --src "$work/low2.json" --width 300 --depth 320 --degree 256 --modes 108 \
    --steps 120 --out "$output/pe1e6.json"

high --branch 7 --length .036 --width 100 --depth 216 --cluster .5 --degree 240 \
    --modes 32 --stretch 7 --steps 550 --out "$work/high1.json"
high --src "$work/high1.json" --width 112 --depth 280 --cluster -1.2 --degree 256 \
    --modes 36 --stretch 6.4 --steps 410 --out "$work/high2.json"
high --src "$work/high2.json" --width 168 --depth 446 --cluster -1.4 --degree 480 \
    --modes 54 --stretch 6.4 --steps 310 --out "$work/high3.json"
high --src "$work/high3.json" --width 232 --depth 520 --cluster -1.35 --degree 512 \
    --modes 84 --stretch 6.3 --steps 265 --out "$work/high4.json"
high --src "$work/high4.json" --width 320 --depth 568 --cluster -1.25 --degree 512 \
    --modes 112 --stretch 6.3 --steps 125 --out "$work/high5.json"
high --src "$work/high5.json" --width 320 --depth 568 --cluster -1.25 --degree 508 \
    --modes 112 --stretch 6.3 --steps 55 --out "$output/pe1e7.json"
