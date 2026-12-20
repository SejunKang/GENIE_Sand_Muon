# Use the GENIE source build environment, including its configured dependencies.
.DEFAULT_GOAL := all
.PHONY: all clean
SAND_OPT ?= -O2
ROOT_CFLAGS ?= $(shell root-config --cflags)
ifndef GENIE
$(error Set GENIE to the GENIE R-3_06_02 source/build directory)
endif
ifeq ($(origin GENIE_DEPS),undefined)
include $(GENIE)/src/make/Make.include
GENIE_DEPS := $(LIBRARIES) $(PYTHIA6_LIBRARIES) $(PYTHIA8_LIBRARIES)
endif
GENIE_FLAGS ?= -I$(GENIE)/src $(CPP_INCLUDES)
GENIE_LIBS ?= $(shell $(GENIE)/src/scripts/setup/genie-config --libs)

all: force
force: force.cc Makefile
	$(CXX) $(SAND_OPT) -std=c++17 $(GENIE_FLAGS) $(ROOT_CFLAGS) $< -o $@ \
	    -Wl,--no-as-needed $(GENIE_LIBS) $(GENIE_DEPS) -Wl,--as-needed
clean:
	rm -f force
