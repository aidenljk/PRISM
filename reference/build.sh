#!/bin/sh
# Builds the two reference programs (any C++17 compiler; OpenMP is optional for recon_ref).
set -e
cd "$(dirname "$0")"
${CXX:-g++} -O2 -std=c++17 -fopenmp -Wall -Wextra recon_ref.cpp -o recon_ref
${CXX:-g++} -O2 -std=c++17 -Wall -Wextra adaptive_ref.cpp -o adaptive_ref
echo "built: ./recon_ref [dispersion=1] [waves=1] [spp=256] [ref=2048] [ppm=prefix]   ./adaptive_ref"
