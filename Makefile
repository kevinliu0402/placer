CXX      ?= clang++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic
LDLIBS   := -lz
STA_DIR  ?= third_party/sta-engine

STA_SRC  := $(STA_DIR)/src/util.cpp $(STA_DIR)/src/liberty.cpp $(STA_DIR)/src/verilog.cpp $(STA_DIR)/src/sdc.cpp $(STA_DIR)/src/sta.cpp
STA_OBJ  := $(STA_SRC:$(STA_DIR)/src/%.cpp=build/sta_%.o)
SRC      := src/lefdef.cpp src/db.cpp src/gp.cpp src/legal.cpp src/timing.cpp src/congestion.cpp
OBJ      := $(SRC:src/%.cpp=build/%.o)
INC      := -Isrc -I$(STA_DIR)/src

all: build/placer build/unit_tests

build/sta_%.o: $(STA_DIR)/src/%.cpp $(STA_DIR)/src/*.h | build
	$(CXX) $(CXXFLAGS) -c $< -o $@

build/%.o: src/%.cpp src/*.h | build
	$(CXX) $(CXXFLAGS) $(INC) -c $< -o $@

build/placer: $(OBJ) $(STA_OBJ) build/main.o
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDLIBS)

build/unit_tests: $(OBJ) $(STA_OBJ) tests/unit_tests.cpp src/*.h | build
	$(CXX) $(CXXFLAGS) $(INC) tests/unit_tests.cpp $(OBJ) $(STA_OBJ) -o $@ $(LDLIBS)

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
