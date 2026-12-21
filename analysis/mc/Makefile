CXX ?= c++
CXXFLAGS ?= -O2
ROOTFLAGS := $(shell root-config --cflags)
ROOTLIBS := $(shell root-config --libs) -lRooFit -lRooFitCore
CPPFLAGS += $(shell pkg-config --cflags libcrypto 2>/dev/null)
CRYPTO := $(shell pkg-config --libs libcrypto 2>/dev/null || echo -lcrypto)
ifeq ($(shell uname -s),Darwin)
CPPFLAGS += -I/opt/homebrew/include
endif

OBJECTS = reader.o match_io.o build_mc_matches.o run.o manifest.o summarize.o export_root.o fit_mass.o apply_mc.o plot_mc.o
all: lfjet_mc
lfjet_mc: main.o $(OBJECTS)
	$(CXX) $^ $(ROOTLIBS) $(CRYPTO) -o $@
scan: scan.o reader.o
	$(CXX) $^ $(ROOTLIBS) -o $@
test_scan: test.o
	$(CXX) $^ $(ROOTLIBS) -o $@
test_tables: test_tables.o $(OBJECTS)
	$(CXX) $^ $(ROOTLIBS) $(CRYPTO) -o $@
check: lfjet_mc test_scan test_tables
	./test_scan
	./test_tables
%.o: %.cc Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ROOTFLAGS) -MMD -MP -c $< -o $@
build_mc_matches.o: ../matching/build_mc_matches.cc Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ROOTFLAGS) -MMD -MP -c $< -o $@
export_root.o: export_root.C
fit_mass.o: ../closure/fit_mass.C
plot_mc.o: ../plot/plot_mc.C
apply_mc.o: ../ratio/apply_mc.C
export_root.o fit_mass.o plot_mc.o apply_mc.o: Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ROOTFLAGS) -MMD -MP -c $(filter %.C,$^) -o $@
-include $(wildcard *.d)
.PHONY: all check
