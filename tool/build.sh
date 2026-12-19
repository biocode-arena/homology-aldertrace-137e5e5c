#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -O3 -std=c++17 -march=native -fopenmp -fno-math-errno -fassociative-math -fno-signed-zeros -fno-trapping-math -Wall -Wextra main.cpp -o alder
