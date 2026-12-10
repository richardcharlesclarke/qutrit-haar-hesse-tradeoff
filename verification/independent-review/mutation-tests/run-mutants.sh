#!/bin/bash
# Runs every mutant of check-mut.cpp over the shared seeds file; one output per mutant.
# Usage: c++ -O2 -std=c++17 -o mut check-mut.cpp && ./run-mutants.sh SEEDS_FILE
# (SEEDS_FILE is the seeds.txt written by ../../named-ray/prepare.py; see ../README.md.)
S=${1:?usage: run-mutants.sh SEEDS_FILE}
run() { name=$1; shift; echo "== $name: flags [$*]" > "m-$name.out"; ( time ./mut $S "$@" ) >> "m-$name.out" 2>&1; echo "done $name"; }
run 1a-ge ge
run 1b-ge-nocoll ge nocoll matchA
run 1c-gt-nocoll nocoll
run 2-nonorrell nonorrell
run 2b-nonorrell-ge ge nonorrell
run 3-nogram nogram
run 3b-gram1only gram1
run 3c-gram2only gram2
run 3d-nogram-ge ge nogram
run 4a-badconj badconj
run 4b-tinL tinL
run 4c-strangeY strangeY
run 5a-negshift negshift
run 5b-altroot altroot
run 5c-tidx1 tidx=1
run 5d-tidx2 tidx=2
run 5e-tidx3 tidx=3
run 5f-p65497 p=65497
run 5g-p15559 p=15559
run 5h-p1000003 p=1000003
run 5i-p9001-toosmall p=9001
run 5j-nocoll-nonorrell-ge ge nocoll nonorrell
