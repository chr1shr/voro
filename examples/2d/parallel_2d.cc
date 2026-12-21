// Multithreaded 2D computation example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "voro++.hh"
using namespace voro;

// The number of particles, and the number of blocks in each direction, chosen
// so that there are about five particles per block
const int particles=1000000;
const int n=447;

// The largest number of sides to record in the histogram
const int max_sides=16;

// This function returns a random number uniformly distributed over [0,1]
inline double rnd() {
    return (1./RAND_MAX)*static_cast<double>(rand());
}

// Returns the wall clock time in seconds if OpenMP is available, and the
// processor time otherwise
inline double wall_time() {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return double(clock())/CLOCKS_PER_SEC;
#endif
}

// Computes all of the Voronoi cells using a given number of threads, and
// prints their total area, their mean perimeter, and the distribution of the
// number of sides. The distribution is also stored in the hist array.
void statistics(container_2d &con,int nt,int *hist) {
    double area=0,perim=0,t0=wall_time();
    for(int k=0;k<=max_sides;k++) hist[k]=0;

#pragma omp parallel num_threads(nt)
    {
        // Each thread has its own Voronoi cell, and its own running totals
        voronoicell_2d c(con);
        int lhist[max_sides+1];
        double larea=0,lperim=0;
        for(int k=0;k<=max_sides;k++) lhist[k]=0;

        // Divide the particles between the threads
#pragma omp for schedule(dynamic,1000)
        for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
            if(con.compute_cell(c,cli)) {
                larea+=c.area();
                lperim+=c.perimeter();
                lhist[c.p<max_sides?c.p:max_sides]++;
            }
        }

        // Add the thread's totals to the overall totals, one thread at a time
#pragma omp critical
        {
            area+=larea;
            perim+=lperim;
            for(int k=0;k<=max_sides;k++) hist[k]+=lhist[k];
        }
    }

    printf("\nThreads: %d, time: %.3f s\n"
           "Total area: %.10f, mean perimeter: %.10f\n"
           "Cells with 4 to 9 sides:",nt,wall_time()-t0,area,perim/particles);
    for(int k=4;k<=9;k++) printf(" %d",hist[k]);
    puts("");
}

int main() {

    // Use all of the available threads
#ifdef _OPENMP
    int nt=omp_get_max_threads();
#else
    int nt=1;
#endif

    // Create a container for the unit square that is periodic in both
    // directions. The final argument sets up one Voronoi computation object
    // for each thread.
    container_2d con(0,1,0,1,n,n,true,true,8,nt);

    // Generate the particle positions in serial, since the rand() function is
    // not designed to be called from several threads at once
    std::vector<double> pos(2*particles);
    for(int i=0;i<2*particles;i++) pos[i]=rnd();

    // Add the particles to the container in parallel. Any particles that do not
    // fit into the memory of their block are put in an overflow buffer, and
    // are moved into the container afterwards.
    double t0=wall_time();
#pragma omp parallel for num_threads(nt)
    for(int i=0;i<particles;i++) con.put_parallel(i,pos[2*i],pos[2*i+1]);
    con.put_reconcile_overflow();
    printf("Added %d particles in %.3f s\n",particles,wall_time()-t0);

    // Compute the cell statistics with one thread, and with all threads
    int hist[max_sides+1];
    statistics(con,1,hist);
    if(nt>1) statistics(con,nt,hist);

    // Save the fraction of cells with each number of sides
    FILE *fp=safe_fopen("parallel_2d.dat","w");
    for(int k=3;k<max_sides;k++)
        fprintf(fp,"%d %g\n",k,double(hist[k])/particles);
    fclose(fp);
}
