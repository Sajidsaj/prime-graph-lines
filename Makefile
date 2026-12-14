# make test      - quick checks (about 10 s): selftest of primelines.py, exhaustive search for n = 16, 18, structure checks
# make build     - compile the C programs into build/
# make all-checks- also the proof computations that run in seconds (T1 span bounds, near case, DP tests)
CC ?= gcc
CFLAGS ?= -O3 -march=native
B = build

build:
	mkdir -p $(B)
	$(CC) $(CFLAGS) -o $(B)/exhaustive src/search/exhaustive.c -lm
	$(CC) $(CFLAGS) -o $(B)/wide_scan src/search/wide_scan.c -lm
	$(CC) $(CFLAGS) -o $(B)/hull src/crosschecks/convex_hull.c -lm
	$(CC) $(CFLAGS) -o $(B)/random_model src/structure/random_model.c -lm
	$(CC) $(CFLAGS) -o $(B)/random_model_sieved src/structure/random_model_sieved.c -lm
	$(CC) $(CFLAGS) -o $(B)/short_interval_variance src/structure/short_interval_variance.c -lm
	$(CC) $(CFLAGS) -fopenmp -o $(B)/far_bound_periodic src/proofs/far_bound_periodic.c
	$(CC) $(CFLAGS) -fopenmp -o $(B)/far_bound_capped src/proofs/far_bound_capped.c

test: build
	python3 tests/run_tests.py
	$(B)/exhaustive 1 $$(python3 -c "import math;print(int(4*math.exp(16)))") 16 | grep -E "max|out-of-range"
	$(B)/exhaustive 1 $$(python3 -c "import math;print(int(4*math.exp(18)))") 18 | grep -E "max|out-of-range"
	python3 src/structure/structure_checks.py | diff - data/structure_checks_output.txt && echo "structure_checks: output identical to data/structure_checks_output.txt"

all-checks: test
	python3 src/proofs/large_sieve_span_bound.py
	python3 src/proofs/near.py 3 11
	python3 src/proofs/near.py 4 11
	python3 src/proofs/test_far_dp.py
	$(B)/far_bound_periodic 3 11
	$(B)/far_bound_periodic 4 11
	python3 src/crosschecks/crosscheck_A376187.py

clean:
	rm -rf $(B) vertices.txt

.PHONY: build test all-checks clean
