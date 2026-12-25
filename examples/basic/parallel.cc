// Multithreaded 3D computation example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "voro++.hh"
using namespace voro;

// The number of particles, and the number of blocks in each direction, chosen
// so that there are about five particles per block
const int particles=100000;
const int n=27;

// This function returns a random number uniformly distributed over [0,1]
inline double rnd() {
    return (1./RAND_MAX)*static_cast<double>(rand());
}

int main() {

    // Use all of the available threads
#ifdef _OPENMP
    int nt=omp_get_max_threads();
#else
    int nt=1;
#endif

    // Create a container for the unit cube that is periodic in all three
    // directions. The final argument sets the maximum number of threads that
    // can compute Voronoi cells.
    container_3d con(0,1,0,1,0,1,n,n,n,true,true,true,8,nt);

    // Generate the particle positions in serial, since the rand() function is
    // not designed to be called from several threads at once. Then add them to
    // the container in parallel. The particles are given IDs from 0 upward.
    std::vector<double> pos(3*particles);
    for(int i=0;i<3*particles;i++) pos[i]=rnd();
    con.add_parallel(&pos[0],particles,nt);

    // Compute the Voronoi cells in parallel, and store the volume and the
    // neighbors of each one. Each particle has its own entry in the arrays, so
    // the threads never write to the same place.
    std::vector<double> vol(particles,0.);
    std::vector<std::vector<int> > neigh(particles);
#pragma omp parallel num_threads(nt)
    {
        // Each thread needs its own Voronoi cell
        voronoicell_neighbor_3d c(con);

        // Divide the particles between the threads
#pragma omp for schedule(dynamic,100)
        for(container_3d::iterator cli=con.begin();cli<con.end();cli++) {
            if(con.compute_cell(c,cli)) {
                int id=con.pid(cli);
                vol[id]=c.volume();
                c.neighbors(neigh[id]);
            }
        }
    }

    // Use the stored information to find the total volume, the average number
    // of faces, and the particles with the smallest and largest cells
    double tvol=0,faces=0;
    int small=0,large=0;
    for(int i=0;i<particles;i++) {
        tvol+=vol[i];
        faces+=neigh[i].size();
        if(vol[i]<vol[small]) small=i;
        if(vol[i]>vol[large]) large=i;
    }
    printf("Number of threads       : %d\n"
           "Total volume            : %.12g\n"
           "Average number of faces : %.6g\n",nt,tvol,faces/particles);
    printf("Smallest cell           : particle %d, volume %g, %d faces\n",
           small,vol[small],int(neigh[small].size()));
    printf("Largest cell            : particle %d, volume %g, %d faces\n",
           large,vol[large],int(neigh[large].size()));
}
