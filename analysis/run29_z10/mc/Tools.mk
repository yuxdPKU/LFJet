# Additional Run 29 tools. Run from this subdirectory with make -f Tools.mk.
CXX ?= c++
CXXFLAGS ?= -O2
FLAGS := $(shell root-config --cflags) -I../include
LIBS := $(shell root-config --libs) -lRooFit -lRooFitCore
plots := pvz_counts control_panels edge_check conditional_migration report_panels compare_migration
all: $(plots) inclusive_closure post_data test_segment axes_plots
edge_check: match_io.o
$(plots) axes_plots: %: ../plot/%.cc
	$(CXX) $(CXXFLAGS) $(FLAGS) -MMD -MF $@.tool.d -MP $< $(filter %.o,$^) $(LIBS) -o $@
post_data test_segment: %: %.cc
	$(CXX) $(CXXFLAGS) $(FLAGS) -MMD -MF $@.tool.d -MP $< $(filter %.o,$^) $(LIBS) -o $@
test_segment: reader.o
inclusive_closure: ../closure/inclusive_closure.cc
	$(CXX) $(CXXFLAGS) $(FLAGS) -MMD -MF $@.tool.d -MP $< $(LIBS) -o $@
-include $(wildcard *.tool.d)
.PHONY: all
