# Tier C experimenter build (study/tierC; never part of a snapshot).
#   make            golden_gen, tierC_check, tierC_counts
# MAGRATHEA's sources are compiled out of tree with MAGRATHEA's own flags (Makefile: g++ -std=c++0x -O3 -Wall);
# the unmodified clone is only read. The drivers include the aad headers and the Tier C forward headers.
MAG      ?= $(HOME)/Downloads/Magrathea
GOLD     ?= $(HOME)/Downloads/magrathea_golden
REPO     := $(abspath ../..)
BUILD    ?= build
CXX      ?= g++
MAGFLAGS := -std=c++0x -O3 -Wall
DRVFLAGS := -std=c++20 -O3 -Wall -Wextra
LIBS     := -lgsl -lgslcblas -lm

MAG_SRC  := $(filter-out $(MAG)/src/main.cpp,$(wildcard $(MAG)/src/*.cpp))
GOLD_SRC := $(filter-out $(GOLD)/src/main.cpp,$(wildcard $(GOLD)/src/*.cpp))
MAG_OBJ  := $(patsubst $(MAG)/src/%.cpp,$(BUILD)/orig/%.o,$(MAG_SRC))
GOLD_OBJ := $(patsubst $(GOLD)/src/%.cpp,$(BUILD)/gold/%.o,$(GOLD_SRC))
TIERC_HDR := $(wildcard $(REPO)/src/forward/tierC/*.hpp) $(wildcard $(REPO)/include/aad/*.hpp)

all: $(BUILD)/golden_gen $(BUILD)/tierC_check $(BUILD)/tierC_counts $(BUILD)/tierC_check_faithful

$(BUILD)/orig/%.o: $(MAG)/src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(MAGFLAGS) -c $< -o $@
$(BUILD)/gold/%.o: $(GOLD)/src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(MAGFLAGS) -c $< -o $@
$(BUILD)/orig/globals.o: magrathea_globals.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(MAGFLAGS) -I$(MAG)/src -c $< -o $@
$(BUILD)/gold/globals.o: magrathea_globals.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(MAGFLAGS) -I$(GOLD)/src -c $< -o $@

$(BUILD)/golden_gen: golden/golden_gen.cpp $(GOLD_OBJ) $(BUILD)/gold/globals.o
	$(CXX) $(MAGFLAGS) -I$(GOLD)/src $^ -o $@ $(LIBS)
$(BUILD)/tierC_check: tierC_check.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(TIERC_HDR)
	$(CXX) $(DRVFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
$(BUILD)/tierC_counts: tierC_check.cpp $(GOLD_OBJ) $(BUILD)/gold/globals.o $(TIERC_HDR)
	$(CXX) $(DRVFLAGS) -DTIERC_COUNTS -I$(GOLD)/src -I$(REPO)/include -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)

# the faithful port of commit 58b9137 (switch snapped to MAGRATHEA's step-halving grid), kept for the
# documented derivative error: its headers in faithful/ shadow the repository's
$(BUILD)/tierC_check_faithful: tierC_check.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(wildcard faithful/src/forward/tierC/*.hpp)
	$(CXX) $(DRVFLAGS) -DTIERC_FAITHFUL -I$(MAG)/src -I$(REPO)/include -Ifaithful -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)

clean:
	rm -rf $(BUILD)
.PHONY: all clean
