CXX       ?= g++
CXXFLAGS  ?= -O3 -std=c++17 -Wall -Wextra -Wno-format -Iinclude
COREFLAGS ?= -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude
LDFLAGS   ?= -pthread
BUILD_DIR := build

ifeq ($(OS),Windows_NT)
  EXT := .exe
  LDFLAGS :=
  MKDIR_BUILD = if not exist $(BUILD_DIR) mkdir $(BUILD_DIR)
else
  EXT :=
  MKDIR_BUILD = mkdir -p $(BUILD_DIR)
endif

CORE_SRCS := $(wildcard src/*.cpp)
EXP_SRCS  := $(wildcard research/*/*.cpp)
ALL_SRCS  := $(CORE_SRCS) $(EXP_SRCS)

CORE_BINS := $(patsubst %.cpp,$(BUILD_DIR)/%$(EXT),$(notdir $(CORE_SRCS)))
ALL_BINS  := $(patsubst %.cpp,$(BUILD_DIR)/%$(EXT),$(notdir $(ALL_SRCS)))

VPATH := src $(sort $(dir $(EXP_SRCS)))

.PHONY: all core test bench clean

core: $(CORE_BINS)

all: $(ALL_BINS)

$(BUILD_DIR):
	$(MKDIR_BUILD)

$(BUILD_DIR)/goldbach$(EXT): src/goldbach.cpp | $(BUILD_DIR)
	$(CXX) $(COREFLAGS) $< -o $@ $(LDFLAGS)

$(BUILD_DIR)/baseline$(EXT): src/baseline.cpp | $(BUILD_DIR)
	$(CXX) $(COREFLAGS) $< -o $@

$(BUILD_DIR)/%$(EXT): %.cpp include/sieve.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

test: $(BUILD_DIR)/goldbach$(EXT) $(BUILD_DIR)/baseline$(EXT) $(BUILD_DIR)/carry_exact$(EXT) $(BUILD_DIR)/lemoine_carry$(EXT) $(BUILD_DIR)/base_b_carry$(EXT) $(BUILD_DIR)/gosper_hunt$(EXT)
	./$(BUILD_DIR)/goldbach$(EXT) --self-test-mr
	./$(BUILD_DIR)/goldbach$(EXT) 4 2
	./$(BUILD_DIR)/goldbach$(EXT) 100 2
	./$(BUILD_DIR)/goldbach$(EXT) 1048576 2
	./$(BUILD_DIR)/goldbach$(EXT) 1e7
	./$(BUILD_DIR)/carry_exact$(EXT) --theorem2
	./$(BUILD_DIR)/lemoine_carry$(EXT) theorem
	./$(BUILD_DIR)/base_b_carry$(EXT) theorem
	./$(BUILD_DIR)/gosper_hunt$(EXT) 11 5e7 4
	python3 tests/run_tests.py
	python3 scripts/verify_all.py

bench: $(BUILD_DIR)/goldbach$(EXT)
	./$(BUILD_DIR)/goldbach$(EXT) 1e9 1
	./$(BUILD_DIR)/goldbach$(EXT) 1e10

clean:
	rm -rf $(BUILD_DIR) *.ckpt
