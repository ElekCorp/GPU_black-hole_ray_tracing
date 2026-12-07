# Prefer NVIDIA HPC compiler if available, otherwise fall back
CXX := $(shell \
	if command -v nvc++ >/dev/null 2>&1; then echo nvc++; \
	elif command -v clang++ >/dev/null 2>&1; then echo clang++; \
	else echo g++; fi)

comma := ,

# Common flags
COMMON_FLAGS := -std=c++17 -Wall

# Compiler-specific optimization flags
ifeq ($(findstring nvc++,$(CXX)),nvc++)
    CFLAGS := $(COMMON_FLAGS) -O4 -fast -acc=gpu,multicore -gpu=ccall
else ifeq ($(findstring clang++,$(CXX)),clang++)
    CFLAGS := $(COMMON_FLAGS) -O3
else
    CFLAGS := $(COMMON_FLAGS) -O3 -fopenacc
endif

HEADERS := $(wildcard *.h)
SOURCES := $(wildcard *.cpp)
OBJECTS := $(SOURCES:.cpp=.o)

TARGET := main

# With nvc++, main needs the NVHPC runtime libraries. They are copied to lib/ next to it and
# found through an $ORIGIN rpath, so main also runs outside the compiler's environment (on the
# host instead of the nvcc distrobox, and in the AppImage).
ifeq ($(findstring nvc++,$(CXX)),nvc++)
NVHPC_LIB := $(abspath $(dir $(shell command -v nvc++))/../lib)
RUNTIME_LIBS := libacchost.so libaccdevaux.so libaccdevice.so libnvhpcatm.so libnvomp.so libnvcpumath.so libnvc.so
LDFLAGS := -Wl,-rpath,'$$ORIGIN/lib'
RUNTIME := $(addprefix lib/,$(RUNTIME_LIBS))
endif

# Default target
all: $(TARGET) $(RUNTIME)

# Link
$(TARGET): $(OBJECTS)
	$(CXX) $(CFLAGS) $(LDFLAGS) -o $@ $^ -lm

lib/%.so: $(NVHPC_LIB)/%.so
	@mkdir -p lib
	cp -L $< $@

# Compile with header dependencies
%.o: %.cpp $(HEADERS)
	$(CXX) $(CFLAGS) -MMD -MP -c $< -o $@

# Auto-generated dependency files
-include $(OBJECTS:.o=.d)

# Renders main's default frame with every integrator and times each one
# (tests/bench_integrators.cpp). Run: make bench_integrators && ./bench_integrators
# It instantiates ~220 kernels (every integrator in float and double), which takes minutes in
# one file, so the kernels are split over BENCH_SHARDS objects (tests/bench_kernels.cpp, see
# tests/bench_common.h) built in parallel. It only builds for the local GPU (ccnative), not
# ccall, and without the multicore target, since only the GPU is timed.
BENCH_SHARDS ?= 16
BENCH_CFLAGS := $(subst -acc=gpu$(comma)multicore,-acc=gpu,$(subst -gpu=ccall,-gpu=ccnative,$(CFLAGS))) -I.
BENCH_KERNEL_OBJS := $(foreach k,$(shell seq 0 $$(($(BENCH_SHARDS)-1))),tests/bench_kernels_$(k).o)
BENCH_HEADERS := $(HEADERS) tests/bench_common.h

# Build the shards in parallel even when make is run without -j.
ifneq ($(filter bench_integrators bench_zoom bench_christoffel bench_hamiltonian,$(MAKECMDGOALS)),)
MAKEFLAGS += -j$(shell nproc)
endif

tests/bench_kernels_%.o: tests/bench_kernels.cpp $(BENCH_HEADERS)
	$(CXX) $(BENCH_CFLAGS) -DBENCH_SHARD=$* -DBENCH_NSHARD=$(BENCH_SHARDS) -c $< -o $@

tests/bench_integrators.o: tests/bench_integrators.cpp $(BENCH_HEADERS)
	$(CXX) $(BENCH_CFLAGS) -c $< -o $@

bench_integrators: tests/bench_integrators.o $(BENCH_KERNEL_OBJS) cli_parser.o
	$(CXX) $(BENCH_CFLAGS) -o $@ $^ -lm

# The fp64_showdown zoom as an integrator benchmark (tests/bench_zoom.cpp); shares the kernels.
tests/bench_zoom.o: tests/bench_zoom.cpp $(BENCH_HEADERS)
	$(CXX) $(BENCH_CFLAGS) -c $< -o $@

bench_zoom: tests/bench_zoom.o $(BENCH_KERNEL_OBJS) cli_parser.o
	$(CXX) $(BENCH_CFLAGS) -o $@ $^ -lm

# christoffel() variants (tools/gen_christoffel.py -> tests/christoffel_variants.h), accuracy + speed.
bench_christoffel: tests/bench_christoffel.cpp tests/christoffel_variants.h $(HEADERS)
	$(CXX) $(BENCH_CFLAGS) -o $@ tests/bench_christoffel.cpp -lm

# The same for hamiltonian() variants (gen_christoffel.py --hamiltonian -> tests/hamiltonian_variants.h).
bench_hamiltonian: tests/bench_christoffel.cpp tests/hamiltonian_variants.h $(HEADERS)
	$(CXX) $(BENCH_CFLAGS) -DVARIANTS_H='"hamiltonian_variants.h"' -o $@ tests/bench_christoffel.cpp -lm

# Cleanup
clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) $(TARGET) bench_integrators bench_zoom bench_christoffel bench_hamiltonian tests/*.o
	$(RM) -r lib

# Example NVIDIA flags:
# -gpu=cc61,fastmath -Mipa=fast -Minfo=all
# SDL2 include example:
# -I/usr/include/SDL2
