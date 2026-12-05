# ==============================================================================
# Makefile for Standalone Pythia 8 + HepMC3 ttbar Generators
# ==============================================================================

SHELL := /usr/bin/env bash

CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra

# Automatically detect PYTHIA8 path (check PYTHIA8, then PYTHIA8_DIR)
PYTHIA8_PATH := $(if $(PYTHIA8),$(PYTHIA8),$(PYTHIA8_DIR))

# Automatically detect HEPMC3 path (check HEPMC3, then HEPMC3_DIR)
HEPMC3_PATH  := $(if $(HEPMC3),$(HEPMC3),$(HEPMC3_DIR))

# Header and Library Flags
PYTHIA8_INC := -I$(PYTHIA8_PATH)/include
PYTHIA8_LIB := -L$(PYTHIA8_PATH)/lib -Wl,-rpath,$(PYTHIA8_PATH)/lib -lpythia8 -ldl

HEPMC3_INC  := -I$(HEPMC3_PATH)/include
HEPMC3_LIB  := -L$(HEPMC3_PATH)/lib -Wl,-rpath,$(HEPMC3_PATH)/lib -lHepMC3

INCLUDES    := $(PYTHIA8_INC) $(HEPMC3_INC)
LIBS        := $(PYTHIA8_LIB) $(HEPMC3_LIB)

TARGETS := main_ap_ttbar_atlas main_Xp_PomSet_05_ttbar main_MGPy8EG_ap_ttbar_atlas

.PHONY: all clean check-env

all: check-env $(TARGETS)

check-env:
	@if [ -z "$(PYTHIA8_PATH)" ] || [ ! -d "$(PYTHIA8_PATH)/include/Pythia8" ]; then \
		echo "ERROR: Pythia8 headers not found under '$(PYTHIA8_PATH)'"; \
		exit 1; \
	fi
	@if [ -z "$(HEPMC3_PATH)" ] || [ ! -d "$(HEPMC3_PATH)/include/HepMC3" ]; then \
		echo "ERROR: HepMC3 headers not found under '$(HEPMC3_PATH)'"; \
		exit 1; \
	fi
	@echo "Using PYTHIA8 : $(PYTHIA8_PATH)"
	@echo "Using HEPMC3  : $(HEPMC3_PATH)"

main_ap_ttbar_atlas: main_ap_ttbar_atlas.cc
	$(CXX) $(CXXFLAGS) $(INCLUDES) $< -o $@ $(LIBS)

main_Xp_PomSet_05_ttbar: main_Xp_PomSet_05_ttbar.cc
	$(CXX) $(CXXFLAGS) $(INCLUDES) $< -o $@ $(LIBS)

main_MGPy8EG_ap_ttbar_atlas: main_MGPy8EG_ap_ttbar_atlas.cc
	$(CXX) $(CXXFLAGS) $(INCLUDES) $< -o $@ $(LIBS)

clean:
	rm -f $(TARGETS) *.o *.d
