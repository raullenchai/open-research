# Zero-Dependency C++17 Makefile for BN80 C_12-Folded STNFS & UP-SGE PoC
# Compiles cleanly with 0 warnings on Apple Silicon macOS (clang++) and Linux (g++/clang++).

CXX      ?= clang++
UNAME_S  := $(shell uname -s)
UNAME_M  := $(shell uname -m)

ARCH_FLAGS :=
ifeq ($(UNAME_S),Darwin)
  ifeq ($(UNAME_M),arm64)
    ARCH_FLAGS := -mcpu=native
  endif
else
  ARCH_FLAGS := -march=native
endif

CXXFLAGS := -std=c++17 -O3 $(ARCH_FLAGS) -pthread -Wall -Wextra -Wpedantic -Iinclude
LDFLAGS  := -pthread

BUILD_DIR := build
CORE_SRCS := src/sieve_mitm.cpp src/filter_upsge.cpp src/linalg_bw.cpp src/descent_dlp.cpp
CORE_OBJS := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(CORE_SRCS))

CLI_BIN   := $(BUILD_DIR)/bn80_stnfs
TEST_BIN  := $(BUILD_DIR)/test_all

.PHONY: all clean test algebra e2e check-bn80 bench-filter

all: $(CLI_BIN) $(TEST_BIN)

$(BUILD_DIR):
	@mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/%.o: src/%.cpp include/*.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(CLI_BIN): $(CORE_OBJS) src/bn80_e2e_cli.cpp include/*.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CORE_OBJS) src/bn80_e2e_cli.cpp -o $@ $(LDFLAGS)

$(TEST_BIN): $(CORE_OBJS) tests/test_all.cpp include/*.hpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(CORE_OBJS) tests/test_all.cpp -o $@ $(LDFLAGS)

algebra:
	python3 scripts/verify_algebra.py

test: $(TEST_BIN)
	./$(TEST_BIN)

# 100% real-sieved end-to-end DLP attack (conj-bn32, 385.5-bit F_{p^12}^*, <500 MB RAM):
e2e: $(CLI_BIN)
	./$(CLI_BIN) --preset conj-bn32 --challenge-mode unknown --out-dir data/real_e2e_conj_bn32

# Verify target-bn80 (deg-48 Special48) tower algebra, pairing & mod-r^2 Schirokauer rank:
check-bn80: $(CLI_BIN)
	./$(CLI_BIN) --preset target-bn80 --check-algebra-only

# Synthetic UP-SGE vs F_r-SGE pivot-overhead microbenchmark (NOT a real-sieve width predictor):
bench-filter: $(CLI_BIN)
	./$(CLI_BIN) --preset target-bn80 --benchmark-filtering

clean:
	rm -rf $(BUILD_DIR)
