CXX      ?= clang++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic
LDLIBS   := -lz
STA_DIR  ?= third_party/sta-engine

STA_SRC  := $(STA_DIR)/src/util.cpp $(STA_DIR)/src/liberty.cpp $(STA_DIR)/src/verilog.cpp $(STA_DIR)/src/sdc.cpp $(STA_DIR)/src/sta.cpp
STA_OBJ  := $(STA_SRC:$(STA_DIR)/src/%.cpp=build/sta_%.o)
SRC      := src/lefdef.cpp src/db.cpp src/gp.cpp src/legal.cpp src/timing.cpp src/congestion.cpp src/scan.cpp src/power.cpp
OBJ      := $(SRC:src/%.cpp=build/%.o)

# make GPU=1: the Nesterov loop also runs on an NVIDIA GPU (placer -gpu). Needs nvcc.
NVCC     ?= nvcc
CUDA_ARCH ?= sm_75
ifeq ($(GPU),1)
OBJ      += build/gp_gpu.o
LDLIBS   += -lcublas -lcudart
CUDA_HOME ?= $(dir $(shell which $(NVCC)))..
LDFLAGS  += -L$(CUDA_HOME)/lib64
else
OBJ      += build/gp_gpu_stub.o
endif
INC      := -Isrc -I$(STA_DIR)/src

all: build/placer build/unit_tests

build/sta_%.o: $(STA_DIR)/src/%.cpp $(STA_DIR)/src/*.h | build
	$(CXX) $(CXXFLAGS) -c $< -o $@

build/%.o: src/%.cpp src/*.h | build
	$(CXX) $(CXXFLAGS) $(INC) -c $< -o $@

build/gp_gpu.o: src/gp_gpu.cu src/gp_gpu.h | build
	$(NVCC) -O3 -std=c++17 -arch=$(CUDA_ARCH) --expt-relaxed-constexpr -Isrc -c $< -o $@

build/placer: $(OBJ) $(STA_OBJ) build/main.o
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS) $(LDLIBS)

build/unit_tests: $(OBJ) $(STA_OBJ) tests/unit_tests.cpp src/*.h | build
	$(CXX) $(CXXFLAGS) $(INC) tests/unit_tests.cpp $(OBJ) $(STA_OBJ) -o $@ $(LDFLAGS) $(LDLIBS)

build:
	mkdir -p build

test: build/unit_tests
	./build/unit_tests

sanitize:
	$(MAKE) clean
	$(MAKE) CXXFLAGS="-std=c++17 -O1 -g -Wall -Wextra -fsanitize=address,undefined -fno-omit-frame-pointer" LDLIBS="-lz -fsanitize=address,undefined" test

clean:
	rm -rf build

.PHONY: all test sanitize clean
