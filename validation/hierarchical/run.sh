#!/bin/sh
# Scores the same trees with TreeSearch's code for hierarchical characters and with OpenClade.
# Usage: DATASETS=<TreeSearch>/inst/datasets sh run.sh <TreeSearch>/src/ts_hsj.cpp
set -e
here=$(cd "$(dirname "$0")" && pwd)
[ -f "$1" ] || { echo "Give the path to ts_hsj.cpp in a TreeSearch source folder"; exit 2; }
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
{ cat "$here/head.cpp"
  sed -n '/^struct CanonOrder/,/^double hsj_score/p' "$1" | sed '$d'
  cat "$here/main.cpp"; } > "$tmp/score.cpp"
g++ -O2 -std=c++17 -o "$tmp/score" "$tmp/score.cpp"
node "$here/compare.js" "$tmp/score"
