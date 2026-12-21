# Voro++ makefile for the regression tests
# By Chris H. Rycroft and the Rycroft Group

# Load the common configuration file
include ../config.mk

# The test programs. Each one prints a summary and returns a non-zero exit
# status if any of its checks fail.
tests=cell_geometry cell_2d tessellation_3d tessellation_2d subset triclinic threads robustness_3d

all: $(tests)

# Build and run all of the tests, and report whether any failed
check: $(tests)
	@fail=0; for t in $(tests); do ./$$t || fail=1; done; \
	if [ $$fail -ne 0 ]; then echo "Some tests FAILED"; exit 1; \
	else echo "All tests passed"; fi

%: %.cc test_util.hh ../src/libvoro++.a
	$(CXX) $(CFLAGS) -I../src -o $@ $< -L../src -lvoro++

clean:
	rm -f $(tests)

.PHONY: all check clean
