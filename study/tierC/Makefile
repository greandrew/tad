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
# Stage A tools (C1-C3) build against the Stage A headers kept in stageA/ (forward and installed adjoints as of
# cc7b911), which shadow the repository's Stage B headers, so their sources stay unchanged (Session C4)
STAGEA   := $(abspath stageA)
STAGEA_HDR := $(wildcard $(STAGEA)/src/forward/tierC/*.hpp) $(wildcard $(STAGEA)/src/adjoint/*.hpp) $(wildcard $(REPO)/include/aad/*.hpp)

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
$(BUILD)/tierC_check: tierC_check.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(STAGEA_HDR)
	$(CXX) $(DRVFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(STAGEA) -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
$(BUILD)/tierC_counts: tierC_check.cpp $(GOLD_OBJ) $(BUILD)/gold/globals.o $(STAGEA_HDR)
	$(CXX) $(DRVFLAGS) -DTIERC_COUNTS -I$(GOLD)/src -I$(REPO)/include -I$(STAGEA) -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)

# the faithful port of commit 58b9137 (switch snapped to MAGRATHEA's step-halving grid), kept for the
# documented derivative error: its headers in faithful/ shadow the repository's
$(BUILD)/tierC_check_faithful: tierC_check.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(wildcard faithful/src/forward/tierC/*.hpp)
	$(CXX) $(DRVFLAGS) -DTIERC_FAITHFUL -I$(MAG)/src -I$(REPO)/include -Ifaithful -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)

# log_likelihood_gradient (study/tierC/grad): -O2 as the brief's timing protocol; the counts build uses a
# copy of the forward headers with event counters (grad/instrument_counts.py; numerics unchanged)
GRADFLAGS := -std=c++20 -O2 -Wall -Wextra
ADJ_HDR := $(wildcard $(REPO)/src/adjoint/*.hpp)
$(BUILD)/tierC_grad: grad/tierC_grad.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(STAGEA_HDR)
	$(CXX) $(GRADFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(STAGEA) -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
$(BUILD)/instr/stamp: grad/instrument_counts.py $(STAGEA_HDR)
	python3 grad/instrument_counts.py $(STAGEA) $(BUILD)/instr && touch $@
$(BUILD)/tierC_grad_counts: grad/tierC_grad.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(BUILD)/instr/stamp $(STAGEA_HDR)
	$(CXX) $(GRADFLAGS) -DTIERC_GRAD_COUNTS -I$(MAG)/src -I$(REPO)/include -I$(BUILD)/instr -I$(STAGEA) -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
grad: $(BUILD)/tierC_grad $(BUILD)/tierC_grad_counts

# the C3 inference demonstration (study/tierC/infer): includes grad/tierC_grad.cpp for its solve and gradient
$(BUILD)/infer: infer/infer.cpp grad/tierC_grad.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(STAGEA_HDR)
	$(CXX) $(GRADFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(STAGEA) -I$(REPO) $(filter-out grad/tierC_grad.cpp,$(filter %.cpp %.o,$^)) -o $@ $(LIBS)
$(BUILD)/infer_counts: infer/infer.cpp grad/tierC_grad.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(BUILD)/instr/stamp $(STAGEA_HDR)
	$(CXX) $(GRADFLAGS) -DTIERC_GRAD_COUNTS -I$(MAG)/src -I$(REPO)/include -I$(BUILD)/instr -I$(STAGEA) -I$(REPO) $(filter-out grad/tierC_grad.cpp,$(filter %.cpp %.o,$^)) -o $@ $(LIBS)
infer: $(BUILD)/infer $(BUILD)/infer_counts

# where shot_residual_adj's time goes (prof) and the peak heap of the host-only adjoints (memory): Session C3;
# prof builds against a profiling copy of the headers (prof/instrument_prof.py), memory against the originals
$(BUILD)/prof/stamp: prof/instrument_prof.py $(STAGEA_HDR)
	python3 prof/instrument_prof.py $(STAGEA) $(BUILD)/prof && touch $@
$(BUILD)/tierC_prof: prof/prof.cpp prof/prof.hpp $(BUILD)/prof/stamp
	$(CXX) $(GRADFLAGS) -include prof/prof.hpp -I$(BUILD)/prof -I$(REPO)/include -I$(REPO) prof/prof.cpp -o $@
$(BUILD)/tierC_memory: prof/memory.cpp $(STAGEA_HDR)
	$(CXX) $(GRADFLAGS) -I$(REPO)/include -I$(STAGEA) -I$(REPO) prof/memory.cpp -o $@
prof: $(BUILD)/tierC_prof $(BUILD)/tierC_memory

# Stage B (Session C4): the three-layer gradient driver, its event-counting build, the inference driver; built
# against the repository's Stage B headers and installed adjoints (-DTIERC_B_DUAL_ONLY: the dual/implicit route only)
BFLAGS ?=
$(BUILD)/tierC_grad_B: grad/tierC_grad_B.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(TIERC_HDR) $(ADJ_HDR)
	$(CXX) $(GRADFLAGS) $(BFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
$(BUILD)/instrB/stamp: grad/instrument_counts.py $(TIERC_HDR)
	python3 grad/instrument_counts.py $(REPO) $(BUILD)/instrB && touch $@
$(BUILD)/tierC_grad_B_counts: grad/tierC_grad_B.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(BUILD)/instrB/stamp $(ADJ_HDR)
	$(CXX) $(GRADFLAGS) $(BFLAGS) -DTIERC_GRAD_COUNTS -I$(MAG)/src -I$(REPO)/include -I$(BUILD)/instrB -I$(REPO) $(filter %.cpp %.o,$^) -o $@ $(LIBS)
$(BUILD)/infer_B: infer/infer_B.cpp grad/tierC_grad_B.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(TIERC_HDR) $(ADJ_HDR)
	$(CXX) $(GRADFLAGS) $(BFLAGS) -I$(MAG)/src -I$(REPO)/include -I$(REPO) $(filter-out grad/tierC_grad_B.cpp,$(filter %.cpp %.o,$^)) -o $@ $(LIBS)
$(BUILD)/infer_B_counts: infer/infer_B.cpp grad/tierC_grad_B.cpp $(MAG_OBJ) $(BUILD)/orig/globals.o $(BUILD)/instrB/stamp $(ADJ_HDR)
	$(CXX) $(GRADFLAGS) $(BFLAGS) -DTIERC_GRAD_COUNTS -I$(MAG)/src -I$(REPO)/include -I$(BUILD)/instrB -I$(REPO) $(filter-out grad/tierC_grad_B.cpp,$(filter %.cpp %.o,$^)) -o $@ $(LIBS)
$(BUILD)/profB/stamp: prof/instrument_prof.py $(TIERC_HDR) $(ADJ_HDR)
	python3 prof/instrument_prof.py $(REPO) $(BUILD)/profB && touch $@
$(BUILD)/tierC_prof_B: prof/prof_B.cpp prof/prof.hpp $(BUILD)/profB/stamp
	$(CXX) $(GRADFLAGS) -include prof/prof.hpp -I$(BUILD)/profB -I$(REPO)/include -I$(REPO) prof/prof_B.cpp -o $@
$(BUILD)/tierC_memory_B: prof/memory_B.cpp $(TIERC_HDR) $(ADJ_HDR)
	$(CXX) $(GRADFLAGS) -I$(REPO)/include -I$(REPO) prof/memory_B.cpp -o $@
stageB: $(BUILD)/tierC_grad_B $(BUILD)/tierC_grad_B_counts $(BUILD)/infer_B $(BUILD)/infer_B_counts $(BUILD)/tierC_prof_B $(BUILD)/tierC_memory_B

clean:
	rm -rf $(BUILD)
.PHONY: all clean grad infer prof stageB
