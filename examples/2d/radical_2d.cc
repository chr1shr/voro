// Radical Voronoi tessellation example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

// The number of disks to try and place, and the range of disk radii
const int disks=150;
const double r_min=0.02,r_max=0.07;

// This function returns a random number uniformly distributed over the range
// from a to b
inline double rnd(double a,double b) {
    return a+(b-a)/RAND_MAX*static_cast<double>(rand());
}

// Counts the number of disks that are not entirely inside their Voronoi cells.
// The disk is inside its cell if the distance from the center to every edge
// is at least the radius. This distance is the dot product of the outward
// normal of the edge with either vertex of the edge.
template<class c_class>
int crossings(c_class &con,std::vector<double> &r) {
    int count=0;
    voronoicell_2d c(con);
    std::vector<double> v,n;
    for(typename c_class::iterator cli=con.begin();cli<con.end();cli++) {
        if(con.compute_cell(c,cli)) {
            double rad=r[con.pid(cli)];
            c.vertices(v);
            c.normals(n);
            for(int k=0;k<c.p;k++)
                if(v[2*k]*n[2*k]+v[2*k+1]*n[2*k+1]<rad) {count++;break;}
        }
    }
    return count;
}

int main() {
    int i,j,n=0;
    double x,y,r,dx,dy;
    std::vector<double> px,py,pr;

    // Create a packing of non-overlapping disks in the unit square by random
    // sequential addition: each new disk is kept only if it does not overlap
    // any of the previous disks
    for(i=0;i<100000&&n<disks;i++) {
        r=rnd(r_min,r_max);
        x=rnd(r,1-r);y=rnd(r,1-r);
        for(j=0;j<n;j++) {
            dx=x-px[j];dy=y-py[j];
            if(dx*dx+dy*dy<(r+pr[j])*(r+pr[j])) break;
        }
        if(j==n) {px.push_back(x);py.push_back(y);pr.push_back(r);n++;}
    }

    // Create two containers for the unit square. The first computes the
    // standard Voronoi tessellation, and the second, which also stores a
    // radius for each particle, computes the radical Voronoi tessellation.
    container_2d con(0,1,0,1,6,6,false,false,8);
    container_poly_2d conp(0,1,0,1,6,6,false,false,8);
    for(i=0;i<n;i++) {
        con.put(i,px[i],py[i]);
        conp.put(i,px[i],py[i],pr[i]);
    }

    // Check that both tessellations fill the square, and count the disks
    // that cross the boundaries of their cells
    printf("Number of disks : %d\n\n"
           "                  Total area  Disks crossing their cell\n"
           "Voronoi         : %10g  %d\n"
           "Radical Voronoi : %10g  %d\n",n,con.sum_cell_areas(),
           crossings(con,pr),conp.sum_cell_areas(),crossings(conp,pr));

    // Save the disks, and the cells of both tessellations, in Gnuplot format
    conp.draw_particles("radical_2d_p.gnu");
    con.draw_cells_gnuplot("radical_2d_v.gnu");
    conp.draw_cells_gnuplot("radical_2d_r.gnu");
}
