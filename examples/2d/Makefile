# Voro++ makefile
# By Chris H. Rycroft and the Rycroft Group

# Load the common configuration file
include ../../config.mk

# List of executables
EXECUTABLES=single_cell_2d random_points_2d periodic_2d radical_2d circle_2d \
	lloyd_2d cell_statistics_2d custom_output_2d parallel_2d \
	asymmetry_2d

# Makefile rules
all: $(EXECUTABLES)

single_cell_2d: single_cell_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o single_cell_2d single_cell_2d.cc -lvoro++

random_points_2d: random_points_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o random_points_2d random_points_2d.cc -lvoro++

periodic_2d: periodic_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o periodic_2d periodic_2d.cc -lvoro++

radical_2d: radical_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o radical_2d radical_2d.cc -lvoro++

circle_2d: circle_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o circle_2d circle_2d.cc -lvoro++

lloyd_2d: lloyd_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o lloyd_2d lloyd_2d.cc -lvoro++

cell_statistics_2d: cell_statistics_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o cell_statistics_2d cell_statistics_2d.cc -lvoro++

custom_output_2d: custom_output_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o custom_output_2d custom_output_2d.cc -lvoro++

parallel_2d: parallel_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o parallel_2d parallel_2d.cc -lvoro++

asymmetry_2d: asymmetry_2d.cc
	$(CXX) $(CFLAGS) $(E_INC) $(E_LIB) -o asymmetry_2d asymmetry_2d.cc -lvoro++

# Runs every example program and then its Gnuplot script, to create the PNG
# images shown on the Voro++ website
images: $(EXECUTABLES)
	for e in $(EXECUTABLES); do ./$$e && gnuplot $$e.gnuplot || exit 1; done

clean:
	rm -f $(EXECUTABLES) *.gnu *.dat *.vol *.png

.PHONY: all images clean
