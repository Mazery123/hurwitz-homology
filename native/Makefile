CXX = c++
CXXFLAGS ?= -O3 -std=c++17 -pthread
CPPFLAGS ?=
GMP_PREFIX ?= $(shell command -v brew >/dev/null 2>&1 && brew --prefix gmp 2>/dev/null)
ifneq ($(strip $(GMP_PREFIX)),)
CPPFLAGS += -I$(GMP_PREFIX)/include
LDFLAGS += -L$(GMP_PREFIX)/lib
endif
GMP_LIBS ?= -lgmp
HEADERS = $(wildcard src/*.hpp src/equivariant/*.hpp src/zero/*.hpp)
ifeq ($(shell uname -s),Linux)
DL_LIBS = -ldl
endif

.PHONY: all solvers check clean
all: solvers
solvers: build/hurwitz-zero build/hurwitz-zero-wide build/hurwitz-fp31 build/hurwitz-fp build/hurwitz-q build/hurwitz-merge build/hurwitz-staircase build/hurwitz-staircase-fp31
build:
	mkdir -p build
build/hurwitz-zero: src/zero/main.cpp src/main.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_PACKED31 -DHUR_VIRTUAL_SYMMETRY $< $(LDFLAGS) $(GMP_LIBS) $(DL_LIBS) -o $@
build/hurwitz-zero-wide: src/zero/main.cpp src/main.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_DEFAULT31 -DHUR_VIRTUAL_SYMMETRY $< $(LDFLAGS) $(GMP_LIBS) $(DL_LIBS) -o $@
build/hurwitz-fp31: src/finite_field.cpp src/main.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_PACKED31 -DHUR_VIRTUAL_SYMMETRY $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/hurwitz-fp: src/finite_field.cpp src/main.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_VIRTUAL_SYMMETRY $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/hurwitz-staircase: src/staircase/main.cpp src/main.cpp $(wildcard src/staircase/*.hpp) $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_DEFAULT31 $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/hurwitz-staircase-fp31: src/staircase/main.cpp src/main.cpp $(wildcard src/staircase/*.hpp) $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_PACKED31 $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/dump-rack: tools/dump_rack.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@

build/hurwitz-q: src/main.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/hurwitz-merge: src/merge.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/orbits: tests/orbits.cpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@
build/exact-checks: tests/exact_checks.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/linear-checks: tests/linear_checks.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP $< $(LDFLAGS) $(GMP_LIBS) -o $@
build/catalog-checks: tests/catalog_checks.cpp $(HEADERS) | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -DHUR_FP -DHUR_PACKED31 $< $(LDFLAGS) $(GMP_LIBS) -o $@

check: solvers build/orbits build/exact-checks build/linear-checks build/catalog-checks
	./build/exact-checks
	./build/linear-checks
	python3 tests/test_field_backend.py
	python3 tests/test_any_prime_zero.py
	python3 tests/test_staircase.py
	python3 tests/test_explicit_cones.py
	python3 tests/test_catalog.py
	python3 tests/test_generalized_dihedral.py
	python3 tests/test_solver.py
	python3 tests/test_dihedral.py
	python3 tests/test_matrix_update.py
	python3 tests/test_rational_optimization.py
	python3 tests/test_combined.py
	python3 tests/test_defaults.py
	python3 tests/test_progress.py
	python3 tests/test_workbook.py
	python3 tests/test_workbook_runs.py

clean:
	rm -rf build
