# PanGate: the native index module and its command-line tools.
#
#   make VG_DIR=/path/to/vg            builds liftover_ext.so and bin/*
#   make VG_DIR=/path/to/vg module     only the Python module
#   make VG_DIR=/path/to/vg tools      only the tools
#
# VG_DIR is a built vg source tree. Its include/ and lib/ provide gbwt (with
# SequenceLocate), gbwtgraph, libhandlegraph and sdsl, the same versions the
# vg giraffe-server next to PanGate uses.

VG_DIR ?=
ifeq ($(strip $(VG_DIR)),)
$(error Set VG_DIR to a built vg tree, e.g. make VG_DIR=/path/to/vg)
endif

CXX ?= g++
PYTHON ?= python3

CXXFLAGS ?= -O3
ALL_CXXFLAGS = -std=c++17 $(CXXFLAGS) -fopenmp -pthread -fPIC -Isrc -I$(VG_DIR)/include

# gbwtgraph before gbwt, so the static libraries resolve in order.
LIBS = $(VG_DIR)/lib/libgbwtgraph.a $(VG_DIR)/lib/libgbwt.a \
       $(VG_DIR)/lib/libhandlegraph.a $(VG_DIR)/lib/libsdsl.a -lzstd -lcrypto

PYBIND11_INCLUDES = $(shell $(PYTHON) -m pybind11 --includes)
PYTHON_EXT_SUFFIX = $(shell $(PYTHON)-config --extension-suffix)
MODULE = liftover_ext$(PYTHON_EXT_SUFFIX)

CORE = src/index.hpp src/lift_fold.hpp src/sequence_translation.cpp src/sri_anchor_builder.cpp
TOOLS = bin/sri_build bin/sri_anchors bin/sequence_translate

.PHONY: all module tools test clean

all: module tools

module: liftover_ext.so

tools: $(TOOLS)

obj/index.o: src/index.cpp $(CORE)
	@mkdir -p obj
	$(CXX) $(ALL_CXXFLAGS) -c -o $@ $<

obj/bindings.o: src/bindings.cpp src/index.hpp
	@mkdir -p obj
	$(CXX) $(ALL_CXXFLAGS) $(PYBIND11_INCLUDES) -c -o $@ $<

$(MODULE): obj/index.o obj/bindings.o
	$(CXX) $(ALL_CXXFLAGS) -shared -o $@ $^ $(LIBS)

liftover_ext.so: $(MODULE)
	@if [ "$(MODULE)" != "liftover_ext.so" ]; then ln -sf $(MODULE) liftover_ext.so; fi

bin/sri_build: tools/sri_build.cpp
bin/sri_anchors: tools/sri_anchor_main.cpp src/sri_anchor_builder.cpp
bin/sequence_translate: tools/sequence_translate_main.cpp src/sequence_translation.cpp

$(TOOLS):
	@mkdir -p bin
	$(CXX) $(ALL_CXXFLAGS) -o $@ $< $(LIBS)

bin/test_lift_fold: tests/test_lift_fold.cpp src/lift_fold.hpp
	@mkdir -p bin
	$(CXX) -std=c++17 -O2 -Isrc -o $@ $<

# The Python tests that need reads or their own graphs use the vg in VG_DIR.
test: module tools bin/test_lift_fold
	bin/test_lift_fold
	VG=$(VG_DIR)/bin/vg LD_LIBRARY_PATH=$(VG_DIR)/lib:$$LD_LIBRARY_PATH \
		$(PYTHON) -m pytest tests/python -q

clean:
	rm -rf bin obj $(MODULE) liftover_ext.so
