// 2D custom output example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>

#include "voro++.hh"
using namespace voro;

// The positions of five particles in the unit square
const int particles=5;
const double px[particles]={0.2,0.75,0.5,0.15,0.8};
const double py[particles]={0.25,0.2,0.55,0.8,0.75};

int main() {

    // Create a non-periodic container for the unit square, divided into a 2 by
    // 2 grid of blocks, and add the particles to it
    container_2d con(0,1,0,1,2,2,false,false,8);
    for(int i=0;i<particles;i++) con.put(i,px[i],py[i]);

    // Print the particle IDs, positions, and cell areas to the screen
    puts("ID, position, and area:");
    con.print_custom("%i %q %a",stdout);

    // Print the particle IDs, the number of vertices, and the vertices in the
    // global coordinate system
    puts("\nID, number of vertices, and vertices:");
    con.print_custom("%i %w %P",stdout);

    // Print the particle IDs, the edge lengths, and the neighbors across each
    // edge. Negative neighbor IDs correspond to the sides of the container.
    puts("\nID, edge lengths, and neighbors:");
    con.print_custom("%i | %e | %n",stdout);

    // Print the perimeter and the centroid with four significant figures
    puts("\nID, perimeter, and centroid, to four significant figures:");
    con.print_custom("%i %.4E %.4C",stdout);

    // Save the particles and the cells for plotting
    con.draw_particles("custom_output_2d_p.gnu");
    con.draw_cells_gnuplot("custom_output_2d_v.gnu");
}
