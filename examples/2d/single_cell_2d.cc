// Single 2D Voronoi cell example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "voro++.hh"
using namespace voro;

const double pi=3.1415926535897932384626433832795;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

int main() {
    double x,y,rsq,r;
    voronoicell_2d c;

    // Initialize the Voronoi cell to be a square of side length 2, centered
    // on the origin
    c.init(-1,1,-1,1);

    // Cut the cell by 250 lines in random directions. Each line is the
    // perpendicular bisector between the origin and a point at distance 1, so
    // all of the lines are a distance 0.5 from the origin, and the cell
    // approaches a circle of radius 0.5
    for(int i=0;i<250;i++) {
        x=rnd(-1,1);
        y=rnd(-1,1);
        rsq=x*x+y*y;
        if(rsq>0.01&&rsq<1) {
            r=1/sqrt(rsq);x*=r;y*=r;
            c.plane(x,y);
        }
    }

    // Print statistics about the cell, and compare its area and perimeter to
    // those of the circle
    double cx,cy;
    c.centroid(cx,cy);
    printf("Number of vertices : %d\n"
           "Area               : %g (circle: %g)\n"
           "Perimeter          : %g (circle: %g)\n"
           "Centroid           : (%g,%g)\n",
           c.p,c.area(),0.25*pi,c.perimeter(),pi,cx,cy);

    // Output the cell to a file in Gnuplot format
    c.draw_gnuplot(0,0,"single_cell_2d.gnu");
}
