#!/bin/bash
# Reproduces data/random_model/sieved_sweep.txt (Hardy-Littlewood-type sieved random model; see docs/FINDINGS.md section 8).
# Each output line: n z rep best clipped.  Every repetition is seeded by (seed, rep), so results do not depend on the number of reps requested.
# Takes about an hour on one core.  Usage: bash run_sieved_sweep.sh > sieved_sweep.txt
set -e
cd "$(dirname "$0")"
[ -x ./random_model_sieved ] || gcc -O3 -march=native -o random_model_sieved random_model_sieved.c -lm
for z in 1 13 23; do ./random_model_sieved 18 $z 100 31; done
for z in 1 13 23; do ./random_model_sieved 20 $z 100 31; done
for z in 1 13 23; do ./random_model_sieved 21 $z 40 32; done
for z in 1 13 23; do ./random_model_sieved 22 $z 30 33; done
./random_model_sieved 24 13 22 41      # 22 repetitions (the run was stopped there)
./random_model_sieved 24 23 20 42
./random_model_sieved 24 1  20 43
