CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -Wno-format
LDFLAGS  ?= -pthread

ifeq ($(OS),Windows_NT)
  EXT := .exe
  LDFLAGS :=
else
  EXT :=
endif

.PHONY: all test bench clean

all: goldbach$(EXT) baseline$(EXT) research_suite$(EXT) carry_exact$(EXT) gosper_hunt$(EXT) lemoine_carry$(EXT) orbit_hunt$(EXT) base_b_carry$(EXT) carry_variants$(EXT) covering_improve$(EXT) carry_dual$(EXT) covering_2class$(EXT) nonstandard_carry$(EXT) carryless_k$(EXT) covering_3class$(EXT) carry_comet$(EXT) balanced_ternary_carry$(EXT) gaussian_carry$(EXT) carry_graph$(EXT) carry_romanov_hl$(EXT) flip2_graph$(EXT) eisenstein_carry$(EXT) carry_squares$(EXT) flipk_graph$(EXT) carry_eureka_cubes$(EXT) carry_chen$(EXT) carry_safe_primes$(EXT) flip_baseb_graph$(EXT) carry_estermann$(EXT) carry_prime_constellations$(EXT) carry_quaternary$(EXT) carry_gen_lemoine$(EXT)

goldbach$(EXT): goldbach.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

research_suite$(EXT): research_suite.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_exact$(EXT): carry_exact.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

gosper_hunt$(EXT): gosper_hunt.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

lemoine_carry$(EXT): lemoine_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

orbit_hunt$(EXT): orbit_hunt.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

base_b_carry$(EXT): base_b_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

baseline$(EXT): baseline.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

test: goldbach$(EXT) carry_exact$(EXT) lemoine_carry$(EXT) base_b_carry$(EXT) gosper_hunt$(EXT)
	./goldbach$(EXT) 4 2
	./goldbach$(EXT) 100 2
	./goldbach$(EXT) 1048576 2
	./goldbach$(EXT) 1e7
	./carry_exact$(EXT) --theorem2
	./lemoine_carry$(EXT) theorem
	./base_b_carry$(EXT) theorem
	./gosper_hunt$(EXT) 11 5e7 4
	python3 scripts/verify_all.py

bench: goldbach$(EXT)
	./goldbach$(EXT) 1e9 1
	./goldbach$(EXT) 1e10

clean:
	rm -f goldbach goldbach.exe baseline baseline.exe research_suite research_suite.exe carry_exact carry_exact.exe gosper_hunt gosper_hunt.exe lemoine_carry lemoine_carry.exe orbit_hunt orbit_hunt.exe base_b_carry base_b_carry.exe carry_variants carry_variants.exe *.ckpt

carry_variants$(EXT): carry_variants.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

covering_improve$(EXT): covering_improve.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

carry_dual$(EXT): carry_dual.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

covering_2class$(EXT): covering_2class.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

nonstandard_carry$(EXT): nonstandard_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carryless_k$(EXT): carryless_k.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

covering_3class$(EXT): covering_3class.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_comet$(EXT): carry_comet.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

balanced_ternary_carry$(EXT): balanced_ternary_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

gaussian_carry$(EXT): gaussian_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_graph$(EXT): carry_graph.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

carry_romanov_hl$(EXT): carry_romanov_hl.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

flip2_graph$(EXT): flip2_graph.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

eisenstein_carry$(EXT): eisenstein_carry.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_squares$(EXT): carry_squares.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

flipk_graph$(EXT): flipk_graph.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

carry_eureka_cubes$(EXT): carry_eureka_cubes.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

carry_chen$(EXT): carry_chen.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_safe_primes$(EXT): carry_safe_primes.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

flip_baseb_graph$(EXT): flip_baseb_graph.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

carry_estermann$(EXT): carry_estermann.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_prime_constellations$(EXT): carry_prime_constellations.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_quaternary$(EXT): carry_quaternary.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

carry_gen_lemoine$(EXT): carry_gen_lemoine.cpp
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

