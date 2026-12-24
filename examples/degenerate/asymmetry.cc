// Asymmetric neighbor relations example code
// By Chris H. Rycroft and the Rycroft Group

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "voro++.hh"
using namespace voro;

const double pi=3.1415926535897932384626433832795;

// Six particles are placed at a distance L from the origin along the positive
// and negative coordinate axes, so that all six Voronoi cells meet there
const double L=0.5;
const int particles=6;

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

    // Create a container for the cube [-1,1]^3. Since there are only six
    // particles, a single computational block is used.
    container_3d con(-1,1,-1,1,-1,1,1,1,1,false,false,false,8);

    // Create a Voronoi cell that records its neighbors, with a tolerance that
    // is set by the size of the container
    voronoicell_neighbor_3d c(con);
    std::vector<int> v;

    // A table of the neighbor relations. Entry i*particles+j is one if
    // particle i lists particle j as a neighbor.
    std::vector<char> nb(particles*particles);

    puts("Perturbation  Trials with      One-sided   Opposite cells  Largest error\n"
         "size          one-sided pairs  pairs       share a face    in total volume");
    FILE *fp=safe_fopen("asymmetry.dat","w");
    for(k=k_min;k<=k_max;k++) {
        double eps=pow(10.,0.25*k),max_err=0;
        int bad_trials=0,one_sided=0,opposite=0;
        for(t=0;t<trials;t++) {

            // Add the particles, perturbing each position. Particles 0 and 1
            // are on the x axis, 2 and 3 are on the y axis, and 4 and 5 are on
            // the z axis.
            con.clear();
            for(i=0;i<particles;i++) {
                double r[3];
                for(j=0;j<3;j++) r[j]=eps*gaussian();
                r[i/2]+=i%2==0?L:-L;
                con.put(i,r[0],r[1],r[2]);
            }

            // Compute the Voronoi cells, and record the neighbors of each one.
            // Negative neighbor IDs are the sides of the container.
            double vol=0;
            nb.assign(particles*particles,0);
            for(container_3d::iterator cli=con.begin();cli<con.end();cli++) {
                if(con.compute_cell(c,cli)) {
                    i=con.pid(cli);
                    c.neighbors(v);
                    for(size_t l=0;l<v.size();l++)
                        if(v[l]>=0) nb[i*particles+v[l]]=1;
                    vol+=c.volume();
                }
            }
            max_err=std::max(max_err,fabs(vol-8));

            // Examine each pair of particles. If only one of them lists the
            // other, then the pair is one-sided. If both of them do, and they
            // are on opposite sides of the origin, then the vertex at the
            // origin has split to make a small face between their cells.
            int one=0;
            for(i=1;i<particles;i++) for(j=0;j<i;j++) {
                bool a=nb[i*particles+j],b=nb[j*particles+i];
                if(a!=b) one++;
                else if(a&&i/2==j/2) opposite++;
            }
            one_sided+=one;
            if(one>0) bad_trials++;
        }

        // Print the results, and save them to a file
        double p=100./trials;
        printf("%-12.3g  %8.3f%%        %6d      %8.3f%%       %.2g\n",
               eps,p*bad_trials,one_sided,p*opposite,max_err);
        fprintf(fp,"%g %g %d %g %g\n",
                eps,p*bad_trials,one_sided,p*opposite,max_err);
    }
    fclose(fp);
}
