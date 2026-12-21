// 2D cell statistics example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <vector>

#include "voro++.hh"
using namespace voro;

// The positions of six neighboring particles, relative to the particle at the
// origin
const int neighbors=6;
const double nx[neighbors]={1.6,0.5,-1.2,-1.5,0.1,1.3};
const double ny[neighbors]={0.3,1.5,1.0,-0.5,-1.6,-1.1};

int main() {
    int k;
    double x,y;
    std::vector<int> neigh;
    std::vector<double> vert,len,norm;

    // Create a Voronoi cell that tracks neighbor information, and initialize
    // it as a square of side length 2 centered on the origin. The edges of
    // the square are given the IDs -1 to -4.
    voronoicell_neighbor_2d c;
    c.init(-1,1,-1,1);

    // Cut the cell by the perpendicular bisectors between the origin and each
    // neighboring particle, labeling each cut with the ID of the particle
    for(k=0;k<neighbors;k++) c.nplane(nx[k],ny[k],k+1);

    // Print statistics about the whole cell
    double m[3];
    c.centroid(x,y);
    c.second_moment(m);
    printf("Number of vertices    : %d\n"
           "Area                  : %g\n"
           "Perimeter             : %g\n"
           "Centroid              : (%g,%g)\n"
           "Max. radius squared   : %g\n"
           "Second moment         : %g\n"
           "Second moment tensor  : [%g %g; %g %g]\n\n",
           c.p,c.area(),c.perimeter(),x,y,0.25*c.max_radius_squared(),
           c.second_moment(),m[0],m[1],m[1],m[2]);

    // Print information about each vertex and edge. The vertices are listed
    // counter-clockwise, and edge k joins vertex k to vertex k+1. The edge
    // lengths, outward normals, and neighbors follow the same order.
    c.vertices(vert);
    c.edge_lengths(len);
    c.normals(norm);
    c.neighbors(neigh);
    puts(" k  Vertex k              Edge length  Normal"
         "                Neighbor");
    for(k=0;k<c.p;k++)
        printf("%2d  (%8.5f,%8.5f)  %11.5f  (%8.5f,%8.5f)  %8d\n",k,
               vert[2*k],vert[2*k+1],len[k],norm[2*k],norm[2*k+1],neigh[k]);

    // Save the cell outline in Gnuplot format, and save the edge midpoints,
    // normals, and neighbors in a separate file for drawing the arrows
    c.draw_gnuplot(0,0,"cell_statistics_2d.gnu");
    FILE *fp=safe_fopen("cell_statistics_2d_e.gnu","w");
    for(k=0;k<c.p;k++) {
        int l=(k+1)%c.p;
        fprintf(fp,"%d %g %g %g %g %g %g %d\n",k,vert[2*k],vert[2*k+1],
                0.5*(vert[2*k]+vert[2*l]),0.5*(vert[2*k+1]+vert[2*l+1]),
                norm[2*k],norm[2*k+1],neigh[k]);
    }
    fclose(fp);
}
