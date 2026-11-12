#!/bin/bash
set -e
cd "$(dirname "$0")"
mkdir -p bin
g++ -O3 -march=native -fopenmp -std=c++17 -o bin/treebuild src/main.cpp
