// Lloyd's algorithm example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

// The number of particles and the number of iterations of Lloyd's algorithm
const int particles=400;
const int iterations=200;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

// Saves each Voronoi cell as a polygon in global coordinates, with the number
// of sides in a third column, so that Gnuplot can color the cells
void save_polygons(container_2d &con,const char *filename) {
    double x,y;
    std::vector<double> v;
    voronoicell_2d c(con);
    FILE *fp=safe_fopen(filename,"w");
    for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
        if(con.compute_cell(c,cli)) {
            con.pos(cli,x,y);
            c.vertices(x,y,v);
            for(int k=0;k<c.p;k++) fprintf(fp,"%g %g %d\n",v[2*k],v[2*k+1],c.p);
            fprintf(fp,"%g %g %d\n\n",v[0],v[1],c.p);
        }
    }
    fclose(fp);
}

int main() {
    int i,it;
    double x,y,cx,cy;
    std::vector<double> px(particles),py(particles);

    // Create a container for the unit square that is periodic in both
    // directions, divided into a 9 by 9 grid of blocks
    container_2d con(0,1,0,1,9,9,true,true,8);

    // Choose random initial positions for the particles
    for(i=0;i<particles;i++) {px[i]=rnd(0,1);py[i]=rnd(0,1);}

    // Carry out the iterations of Lloyd's algorithm
    voronoicell_2d c(con);
    FILE *fp=safe_fopen("lloyd_2d_energy.dat","w");
    for(it=0;it<=iterations;it++) {

        // Put the particles into the container. At the start, save the
        // initial Voronoi tessellation.
        con.clear();
        for(i=0;i<particles;i++) con.put(i,px[i],py[i]);
        if(it==0) save_polygons(con,"lloyd_2d_initial.gnu");

        // Compute each Voronoi cell, move its particle to the centroid of the
        // cell, and add the second moment of the cell to the energy. The
        // centroid is computed relative to the particle position, and the
        // container maps any particle that moves outside the square back
        // into it when it is next added.
        double energy=0;
        for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
            if(con.compute_cell(c,cli)) {
                i=con.pid(cli);
                con.pos(cli,x,y);
                c.centroid(cx,cy);
                px[i]=x+cx;py[i]=y+cy;
                energy+=c.second_moment();
            }
        }

        // Print a normalized energy, which equals the dimensionless second
        // moment of the cells if they all have the same area. For a hexagonal
        // arrangement, this is 5/(36 sqrt(3)) = 0.0801875...
        energy*=0.5*particles;
        fprintf(fp,"%d %.10g\n",it,energy);
        if(it%20==0)
            printf("Iteration %3d: normalized energy %.8f\n",it,energy);
    }
    fclose(fp);

    // Save the final Voronoi tessellation and the particle positions
    save_polygons(con,"lloyd_2d_final.gnu");
    con.draw_particles("lloyd_2d_p.gnu");
}
