#!/bin/sh
# Compile the aligner into this directory (the benchmark runs this in its copy).
# The C++ runtime is linked statically so the binary does not depend on the
# libstdc++ found at run time.
set -e
cd "$(dirname "$0")"
g++ -O3 -std=c++17 -Wall -pthread -static-libstdc++ -static-libgcc -o msa msa.cpp
