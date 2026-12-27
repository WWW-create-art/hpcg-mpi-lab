MPICXX ?= mpicxx
ARCH ?=
CXXFLAGS ?= -O3
COMMON := -std=c++11 -DNDEBUG -DHPCG_NO_OPENMP -DHPCG_CONTIGUOUS_ARRAYS -Iupstream
ALL_SRC := $(sort $(wildcard upstream/*.cpp))
HEADERS := $(wildcard upstream/*.hpp)
PATCH := $(sort $(wildcard optimized/*.cpp))
REPLACED := $(patsubst optimized/%,upstream/%,$(PATCH)) upstream/ComputeMG.cpp upstream/ComputeSPMV.cpp
# ComputeMG and ComputeSPMV live in optimized/OptimizeProblem.cpp. Keep *_ref.
FAST := $(filter-out $(REPLACED),$(ALL_SRC)) $(PATCH)

.PHONY: all optimized reference check
all: optimized reference
optimized: build/optimized/xhpcg
reference: build/reference/xhpcg

build/optimized/xhpcg: $(FAST) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(MPICXX) $(COMMON) $(CXXFLAGS) $(ARCH) $(FAST) -o $@

build/reference/xhpcg: $(ALL_SRC) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(MPICXX) $(COMMON) $(CXXFLAGS) $(ARCH) $(ALL_SRC) -o $@

check: all
	bash tools/smoke.sh
