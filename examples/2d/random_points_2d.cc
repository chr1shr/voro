// Random points in a square example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>

#include "voro++.hh"
using namespace voro;

// Set up constants for the container geometry
const double x_min=0,x_max=1;
const double y_min=0,y_max=1;
const double carea=(x_max-x_min)*(y_max-y_min);

// Set up the number of blocks that the container is divided into
const int n_x=6,n_y=6;

// Set the number of particles that are going to be randomly introduced
const int particles=200;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

int main() {
    double x,y;

    // Create a container with the geometry given above, and make it
    // non-periodic in both coordinates. Allocate space for eight particles
    // within each computational block.
    container_2d con(x_min,x_max,y_min,y_max,n_x,n_y,false,false,8);

    // Randomly add particles into the container
    for(int i=0;i<particles;i++) {
        x=rnd(x_min,x_max);
        y=rnd(y_min,y_max);
        con.put(i,x,y);
    }

    // Sum up the areas, and check that this matches the container area
    double varea=con.sum_cell_areas();
    printf("Container area : %g\n"
           "Voronoi area   : %g\n"
           "Difference     : %g\n",carea,varea,varea-carea);

    // Output the particle positions in Gnuplot format
    con.draw_particles("random_points_2d_p.gnu");

    // Output the Voronoi cells in Gnuplot format
    con.draw_cells_gnuplot("random_points_2d_v.gnu");
}
