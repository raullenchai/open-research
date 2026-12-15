# ============================================================================
# worker/Makefile  --  Open BN-STNFS 12D special-q lattice siever
#
#   make host-test           build & run the -DHOST_UNIT_TEST suite with g++/clang++ (no CUDA needed),
#                            then cross-check CRT norms / coprimality against ../verifier/verify_share.py
#   make cuda [ARCH=sm_89]   build ./bn_12d_sieve with nvcc  (needs sm_80+: ~83 KB shared memory per block)
#   make clean
#
# Variables:  CXX (default c++), NVCC (default nvcc), ARCH (default sm_89), PYTHON (default python3),
#             OMP=1|0 for the CUDA build's CPU cofactoring threads (default 1), K_BATCH=<n> (default 8)
# ============================================================================
CXX      ?= c++
NVCC     ?= nvcc
ARCH     ?= sm_89
PYTHON   ?= python3
OMP      ?= 1
K_BATCH  ?= 8

SRC      := bn_12d_sieve.cu
BUILD    := build
HOST_BIN := $(BUILD)/bn_12d_sieve_host_test
CUDA_BIN := bn_12d_sieve

CXXFLAGS_HOST ?= -std=c++17 -O2 -Wall -Wextra -Wno-unknown-pragmas
NVCCFLAGS     ?= -std=c++17 -O3 -arch=$(ARCH) -lineinfo -DK_BATCH=$(K_BATCH) --expt-relaxed-constexpr
ifeq ($(OMP),1)
NVCCFLAGS += -Xcompiler -fopenmp
endif

.PHONY: all host-test cuda clean

all: host-test

$(HOST_BIN): $(SRC)
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS_HOST) -x c++ -DHOST_UNIT_TEST $(SRC) -o $@

host-test: $(HOST_BIN)
	./$(HOST_BIN)
	@if command -v $(PYTHON) >/dev/null 2>&1; then \
	    ./$(HOST_BIN) --dump-vectors 24 > $(BUILD)/crosscheck_vectors.txt && \
	    $(PYTHON) sieve_client.py --crosscheck-norms $(BUILD)/crosscheck_vectors.txt; \
	else \
	    echo "[host-test] $(PYTHON) not found: skipping verify_share.py cross-check"; \
	fi

cuda: $(CUDA_BIN)

$(CUDA_BIN): $(SRC)
	$(NVCC) $(NVCCFLAGS) $(SRC) -o $@

clean:
	rm -rf $(BUILD) $(CUDA_BIN)
