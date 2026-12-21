AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

pkginclude_HEADERS = \
  LFJetGlobalVertexReco.h \
  LFJetVertexSelection.h \
  caloTreeGen.h \
  JESMCTreeGen.h \
  LFJetMCEventKey.h \
  LFJetMCTruthWriter.h \
  LFJetMCTrackMatchWriter.h

lib_LTLIBRARIES = \
  libLFJetVertexSelection.la \
  libLFJetReco.la \
  libLFJetMCWriters.la

libLFJetVertexSelection_la_SOURCES = LFJetGlobalVertexReco.cc LFJetVertexSelection.cc
libLFJetVertexSelection_la_CXXFLAGS = $(AM_CXXFLAGS) $(shell $(ROOTSYS)/bin/root-config --cflags)
libLFJetVertexSelection_la_LDFLAGS = $(AM_LDFLAGS) -L$(ROOTSYS)/lib -avoid-version -no-undefined
libLFJetVertexSelection_la_LIBADD = -lffaobjects -lglobalvertex -lglobalvertex_io -lphool -lSubsysReco -lCore -lRIO -lTree

libLFJetReco_la_SOURCES = \
  caloTreeGen.cc \
  JESMCTreeGen.cc

libLFJetReco_la_CXXFLAGS = $(AM_CXXFLAGS) $(shell $(ROOTSYS)/bin/root-config --cflags)
libLFJetReco_la_LDFLAGS = $(AM_LDFLAGS) -L$(ROOTSYS)/lib -avoid-version -no-undefined
libLFJetReco_la_LIBADD = \
  -lffaobjects \
  -lglobalvertex_io \
  -lmbd_io \
  -lphg4hit \
  -lCore \
  -lRIO \
  -lTree \
  -lffarawobjects \
  -lphool \
  -lfun4all \
  -lSubsysReco \
  -lcalo_io \
  -ljetbase \
  -ljetbase_io \
  -lphparameter \
  -lphparameter_io

libLFJetMCWriters_la_SOURCES = \
  LFJetMCEventKey.cc \
  LFJetMCTruthWriter.cc \
  LFJetMCTrackMatchWriter.cc

libLFJetMCWriters_la_CXXFLAGS = $(AM_CXXFLAGS) $(shell $(ROOTSYS)/bin/root-config --cflags)
libLFJetMCWriters_la_LDFLAGS = $(AM_LDFLAGS) -L$(ROOTSYS)/lib -avoid-version -no-undefined
libLFJetMCWriters_la_LIBADD = \
  -lSubsysReco \
  -lfun4all \
  -lfun4allutils \
  -lffaobjects \
  -lphool \
  -ldecayfinder \
  -lg4dst \
  -ljetbase \
  -ljetbase_io \
  -lphhepmc \
  -lHepMC \
  -ltrack_io \
  -lphg4hit \
  -ltrackbase_historic \
  -ltrackbase_historic_io \
  -lCore \
  -lRIO \
  -lTree

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libLFJetVertexSelection.la libLFJetReco.la libLFJetMCWriters.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
