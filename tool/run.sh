#!/bin/bash
# usage: run.sh <msa.fasta> <out.nwk> <threads>
DIR="$(cd "$(dirname "$0")" && pwd)"
ulimit -s unlimited 2>/dev/null || ulimit -s 1048576 2>/dev/null
if [ ! -x "$DIR/bin/treebuild" ]; then
  if [ -w "$DIR" ]; then bash "$DIR/build.sh" >&2; fi
fi
BIN="$DIR/bin/treebuild"
if [ ! -x "$BIN" ]; then
  T=$(mktemp -d /tmp/treebuild.XXXXXX)
  g++ -O3 -march=native -fopenmp -std=c++17 -o "$T/treebuild" "$DIR/src/main.cpp" >&2
  BIN="$T/treebuild"
fi

exec "$BIN" "$1" "$2" "${3:-8}"
