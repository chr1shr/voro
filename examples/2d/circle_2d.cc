// Circular wall example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

const double pi=3.1415926535897932384626433832795;

// The radius of the circular wall, and the number of particles to insert
const double radius=0.9;
const int particles=400;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

int main() {
    int i=0;
    double x,y;

    // Create a non-periodic container for the square [-1,1]^2, divided into a
    // 10 by 10 grid of blocks
    container_2d con(-1,1,-1,1,10,10,false,false,8);

    // Add a circular wall centered on the origin. It is given the ID number
    // -5, so that it can be distinguished from the four sides of the
    // container, which have IDs -1 to -4 in the neighbor information.
    wall_circle wc(0,0,radius,-5);
    con.add_wall(wc);

    // Add particles at random positions inside the circle
    while(i<particles) {
        x=rnd(-1,1);
        y=rnd(-1,1);
        if(con.point_inside(x,y)) con.put(i++,x,y);
    }

    // Compute the cells with neighbor information, and count the cells that
    // have an edge on the circular wall
    int on_wall=0;
    voronoicell_neighbor_2d c(con);
    std::vector<int> neigh;
    for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
        if(con.compute_cell(c,cli)) {
            c.neighbors(neigh);
            for(int k=0;k<(int) neigh.size();k++)
                if(neigh[k]==-5) {on_wall++;break;}
        }
    }

    // Sum the Voronoi cell areas and compare to the area of the circle
    double carea=pi*radius*radius,varea=con.sum_cell_areas();
    printf("Cells touching the wall : %d\n"
           "Circle area             : %g\n"
           "Total Voronoi cell area : %g\n"
           "Difference              : %g\n",on_wall,carea,varea,varea-carea);

    // Save the particles and the Voronoi cells in Gnuplot format, and save
    // the particle IDs, positions, cell areas, and neighbors to a file
    con.draw_particles("circle_2d_p.gnu");
    con.draw_cells_gnuplot("circle_2d_v.gnu");
    con.print_custom("%i %q %a %n","circle_2d.vol");
}
