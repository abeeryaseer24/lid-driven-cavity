CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra

cavity: src/cavity.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

test: cavity
	python3 tests/check.py

# all twelve cases, about 8 minutes on two cores (the 256 grids take most of it)
results: cavity
	mkdir -p results
	for Re in 100 400 1000; do for N in 32 64 128 256; do ./cavity $$Re $$N results || exit 1; done; done
	python3 scripts/analyse.py

clean:
	rm -f cavity

.PHONY: test results clean
