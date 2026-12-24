// Asymmetric neighbor relations example code
// Example code for Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

const double pi=3.1415926535897932384626433832795;

// The particles are on an m by m square lattice with unit spacing. In the
// perfect lattice, four Voronoi cells meet at each of the interior vertices.
const int m=4;
const int particles=m*m;
const int vertices=(m-1)*(m-1);

// The number of tests to perform for each perturbation size
const int trials=100000;

// The perturbation sizes to test, which are 10^(k/4) for this range of k
const int k_min=-60,k_max=-48;

// This function returns a random number from a Gaussian distribution with mean
// zero and standard deviation one, using the Box-Muller method
double gaussian() {
    double u=(rand()+1.)/(RAND_MAX+1.),v=(rand()+1.)/(RAND_MAX+1.);
    return sqrt(-2*log(u))*cos(2*pi*v);
}

int main() {
    int i,j,k,t;

    // Create a container for the square [-2,2]^2, divided into a 2 by 2 grid
    // of blocks
    container_2d con(-0.5*m,0.5*m,-0.5*m,0.5*m,2,2,false,false,8);

    // Create a Voronoi cell that records its neighbors, with a tolerance that
    // is set by the size of the container
    voronoicell_neighbor_2d c(con);
    std::vector<int> v;

    // A table of the neighbor relations. Entry i*particles+j is one if
    // particle i lists particle j as a neighbor.
    std::vector<char> nb(particles*particles);

    puts("Perturbation  Trials with      One-sided   Vertices split  Largest error\n"
         "size          one-sided pairs  pairs       consistently    in total area");
    FILE *fp=safe_fopen("asymmetry_2d.dat","w");
    for(k=k_min;k<=k_max;k++) {
        double eps=pow(10.,0.25*k),max_err=0;
        int bad_trials=0,one_sided=0,split=0;
        for(t=0;t<trials;t++) {

            // Add the particles, perturbing each lattice position
            con.clear();
            for(i=0;i<particles;i++)
                con.put(i,0.5*(1-m)+i%m+eps*gaussian(),
                          0.5*(1-m)+i/m+eps*gaussian());

            // Compute the Voronoi cells, and record the neighbors of each one.
            // Negative neighbor IDs are the sides of the container.
            double area=0;
            nb.assign(particles*particles,0);
            for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
                if(con.compute_cell(c,cli)) {
                    i=con.pid(cli);
                    c.neighbors(v);
                    for(size_t l=0;l<v.size();l++)
                        if(v[l]>=0) nb[i*particles+v[l]]=1;
                    area+=c.area();
                }
            }
            max_err=std::max(max_err,fabs(area-m*m));

            // Examine each pair of particles. If only one of them lists the
            // other, then the pair is one-sided. If both of them do, and they
            // are diagonally opposite each other, then a vertex of the perfect
            // lattice has split into two vertices joined by a short edge.
            int one=0;
            for(i=1;i<particles;i++) for(j=0;j<i;j++) {
                bool a=nb[i*particles+j],b=nb[j*particles+i];
                if(a!=b) one++;
                else if(a&&i%m!=j%m&&i/m!=j/m) split++;
            }
            one_sided+=one;
            if(one>0) bad_trials++;
        }

        // Print the results, and save them to a file
        double p=100./trials;
        printf("%-12.3g  %8.3f%%        %6d      %8.3f%%       %.2g\n",
               eps,p*bad_trials,one_sided,p*split/vertices,max_err);
        fprintf(fp,"%g %g %d %g %g\n",
                eps,p*bad_trials,one_sided,p*split/vertices,max_err);
    }
    fclose(fp);
}
