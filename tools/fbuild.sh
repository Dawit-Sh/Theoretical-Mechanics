#!/bin/sh
# Build and run one Fortran program without fpm, from the repo root:
#   sh tools/fbuild.sh problems/01-heavy-top/fortran/heavy_top.f90
# Handy while working on a single problem; fpm builds everything for real.
set -e
src="$1"
name=$(basename "$src" .f90)
dir="build/solo/$name"
mkdir -p "$dir"
gfortran -O3 -std=f2018 -Wall -Wno-unused-dummy-argument -J"$dir" -o "$dir/$name" \
  src/mech_kinds.f90 src/mech_special.f90 src/mech_integrators.f90 src/mech_io.f90 \
  src/mech_check.f90 "$src"
"./$dir/$name"
