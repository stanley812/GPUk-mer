CC ?= cc
CXX ?= g++
NVCC ?= nvcc
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pthread
NVCCFLAGS ?= -O3 -std=c++17 -Xcompiler=-pthread
.PHONY: all cpu counting clean
all: cpu counting
cpu: kmer_cpu baseline_fixed/kc-c1-fast
counting: kmer_counting baseline_fixed/cuda-fast
kmer_cpu: src/cpu_parallel.cpp src/common.hpp
	$(CXX) $(CXXFLAGS) $< -o $@
baseline_fixed/kc-c1-fast: baseline_fixed/kc-c1-fast.c
	$(CC) -O3 $< -o $@
baseline_fixed/cuda-fast: baseline_fixed/cuda-fast.cu
	$(NVCC) $(NVCCFLAGS) $< -o $@
kmer_counting: src/counting/gpu_sort.cu src/counting/options_sort.hpp src/counting/sort_kernels.cuh src/counting/kernels_v2.cuh src/counting/algorithms_v2.hpp src/counting/common.hpp
	$(NVCC) $(NVCCFLAGS) $< -o $@
clean:
	rm -f kmer_cpu kmer_counting baseline_fixed/kc-c1-fast baseline_fixed/cuda-fast tests/algorithms_probe tests/sort_probe
