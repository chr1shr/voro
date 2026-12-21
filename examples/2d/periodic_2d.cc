// Periodic random points example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

// Set the number of particles that are going to be randomly introduced
const int particles=400;

// The largest number of sides to record in the histogram
const int max_sides=16;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

int main() {
    int i,hist[max_sides+1];
    double x,y,area=0,perim=0;
    std::vector<double> v;

    // Create a container for the unit square that is periodic in both
    // coordinates, divided into a 9 by 9 grid of blocks
    container_2d con(0,1,0,1,9,9,true,true,8);

    // Randomly add particles into the container
    for(i=0;i<particles;i++) con.put(i,rnd(0,1),rnd(0,1));

    // Open a file for the cell polygons, and clear the histogram
    FILE *fp=safe_fopen("periodic_2d_v.gnu","w");
    for(i=0;i<=max_sides;i++) hist[i]=0;

    // Loop over all of the particles, and compute the Voronoi cell for each
    voronoicell_2d c(con);
    for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
        if(con.compute_cell(c,cli)) {

            // Add the area and perimeter to the running totals, and record
            // the number of sides, which equals the number of vertices
            area+=c.area();
            perim+=c.perimeter();
            hist[c.p<max_sides?c.p:max_sides]++;

            // Save the vertices of the cell in the global coordinate system,
            // with the number of sides in a third column, so that Gnuplot can
            // color the cell. The first vertex is repeated to close the
            // polygon.
            con.pos(cli,x,y);
            c.vertices(x,y,v);
            for(int k=0;k<c.p;k++) fprintf(fp,"%g %g %d\n",v[2*k],v[2*k+1],c.p);
            fprintf(fp,"%g %g %d\n\n",v[0],v[1],c.p);
        }
    }
    fclose(fp);

    // Print the total area, the mean perimeter, and the distribution of the
    // number of sides
    double ms=0;
    printf("Total area     : %g\n"
           "Mean perimeter : %g\n\n"
           "Sides  Cells\n",area,perim/particles);
    for(i=3;i<=max_sides;i++) if(hist[i]>0) {
        printf("%5d  %5d\n",i,hist[i]);
        ms+=i*hist[i];
    }
    printf("\nMean number of sides : %g\n",ms/particles);

    // Save the particle positions and the outline of the domain
    con.draw_particles("periodic_2d_p.gnu");
    con.draw_domain_gnuplot("periodic_2d_d.gnu");
}
