# Voro++ makefile
# By Chris H. Rycroft and the Rycroft Group

# Load the common configuration file
include ../../config.mk

# List of executables
EXECUTABLES=degenerate degenerate2 asymmetry

# Makefile rules
all: $(EXECUTABLES)

degenerate: $(SOURCE) degenerate.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o degenerate degenerate.cc -lvoro++

degenerate2: $(SOURCE) degenerate2.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o degenerate2 degenerate2.cc -lvoro++

asymmetry: $(SOURCE) asymmetry.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o asymmetry asymmetry.cc -lvoro++

clean:
	rm -f $(EXECUTABLES) *.dat *.png

.PHONY: all clean
