CXX       ?= g++
CXXFLAGS  ?= -O3 -std=c++11
PREFIX    ?= $(CONDA_PREFIX)/usr/local

INCLUDES  = -I$(PREFIX)/include
LDFLAGS   = -L$(PREFIX)/lib -Wl,-rpath,$(PREFIX)/lib
LDLIBS    = -ledlib -lpthread

SRC       = src/patho_dbit_demux.cpp
BIN       = patho-dbit-demux

.PHONY: all clean install

all: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $< $(LDFLAGS) $(LDLIBS)

clean:
	rm -f $(BIN)

install: $(BIN)
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 $(BIN) $(DESTDIR)$(PREFIX)/bin/
