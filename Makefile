CXX ?= g++
CXXFLAGS ?= -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Wshadow -pedantic -MMD -MP

SRC := $(shell find src -name '*.cpp' | sort)
OBJ := $(SRC:src/%.cpp=build/%.o)
DEP := $(OBJ:.o=.d)

.PHONY: all clean submit

all: build/rs_debug

build/rs_debug: $(OBJ)
	$(CXX) $(CXXFLAGS) $^ -o $@

build/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -Isrc -c $< -o $@

build/rs_submit: CXXFLAGS += -static -s
build/rs_submit: clean $(OBJ)
	$(CXX) $(CXXFLAGS) $(OBJ) -o $@

build/lowerbound_submit: CXXFLAGS += -static -s
build/lowerbound_submit: clean $(OBJ)
	$(CXX) $(CXXFLAGS) $(OBJ) -o $@

lowerbound_submit: build/lowerbound_submit
	cp build/lowerbound_submit lowerbound_submit

submit: lowerbound_submit

clean:
	rm -rf build

-include $(DEP)
