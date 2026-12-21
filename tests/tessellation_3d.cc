// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for complete 3D Voronoi tessellations. They check that the
// cell volumes add up to the container volume, that the neighbor relations
// are symmetric, that particles on the container boundary are kept, and that
// find_voronoi_cell returns the nearest particle.

#include <vector>
#include <algorithm>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// The container used for all of the tests. It deliberately does not start at
// the origin and has unequal side lengths, so that errors in the scaling are
// caught.
const double ax=-1,bx=1.5,ay=0.5,by=1.5,az=-0.25,bz=1.25;
const double cvol=(bx-ax)*(by-ay)*(bz-az);

// Stores the information about a cell that is needed for the checks.
struct cell_record {
    bool computed;
    double vol;
    std::vector<int> nb;
    std::vector<double> fa;
};

// Computes the cells of all particles in a container, storing their volumes,
// neighbors, and face areas.
template<class c_class>
void compute_records(c_class &con,std::vector<cell_record> &rec) {
    voronoicell_neighbor_3d c(con);
    for(typename c_class::iterator cli=con.begin();cli<con.end();cli++) {
        cell_record &r=rec[con.pid(cli)];
        r.computed=con.compute_cell(c,cli);
        if(r.computed) {
            r.vol=c.volume();
            c.neighbors(r.nb);
            c.face_areas(r.fa);
        }
    }
}

// Checks that each face between two particles appears in both cells, with the
// same area. Faces on the container walls have negative IDs and are skipped.
void check_symmetry(std::vector<cell_record> &rec) {
    int bad=0;
    for(unsigned int i=0;i<rec.size();i++) {
        if(!rec[i].computed) continue;
        for(unsigned int f=0;f<rec[i].nb.size();f++) {
            int j=rec[i].nb[f];
            if(j<0) continue;
            if(j>=int(rec.size())||!rec[j].computed) {bad++;continue;}

            // Find the face of j that points back to i with the closest area.
            // In a small periodic container a pair of particles can share
            // more than one face, so the areas are matched, not just the IDs.
            double best=1e100;
            for(unsigned int g=0;g<rec[j].nb.size();g++) if(rec[j].nb[g]==int(i)) {
                double d=fabs(rec[j].fa[g]-rec[i].fa[f]);
                if(d<best) best=d;
            }
            if(best>1e-9*(1+rec[i].fa[f])) bad++;
        }
    }
    if(bad>0) printf("  %d neighbor mismatches\n",bad);
    check(bad==0,"neighbor relations are symmetric");
}

// Tests a container of equal-sized particles with a given periodicity.
void test_mono(bool xp,bool yp,bool zp,int n,unsigned int seed) {
    std::ostringstream os;
    os << "mono, periodicity (" << xp << "," << yp << "," << zp << "), " << n << " particles";
    set_context(os);
    test_rng r(seed);
    container_3d con(ax,bx,ay,by,az,bz,6,3,4,xp,yp,zp,8);
    for(int i=0;i<n;i++) con.put(i,r.rnd(ax,bx),r.rnd(ay,by),r.rnd(az,bz));
    check(con.total_particles()==n,"all particles are stored");

    std::vector<cell_record> rec(n);
    compute_records(con,rec);
    double vsum=0;
    int nc=0;
    for(int i=0;i<n;i++) if(rec[i].computed) {vsum+=rec[i].vol;nc++;}
    check(nc==n,"all cells are computed");
    check_close(vsum,cvol,1e-11,"cell volumes add up to the container volume");
    check_close(con.sum_cell_volumes(),cvol,1e-11,"sum_cell_volumes gives the container volume");
    check_symmetry(rec);
}

// Tests a container of particles with different radii, for the radical
// Voronoi tessellation.
void test_poly(bool xp,bool yp,bool zp,int n,unsigned int seed) {
    std::ostringstream os;
    os << "poly, periodicity (" << xp << "," << yp << "," << zp << "), " << n << " particles";
    set_context(os);
    test_rng r(seed);
    container_poly_3d con(ax,bx,ay,by,az,bz,5,2,3,xp,yp,zp,8);
    for(int i=0;i<n;i++) con.put(i,r.rnd(ax,bx),r.rnd(ay,by),r.rnd(az,bz),r.rnd(0,0.15));

    std::vector<cell_record> rec(n);
    compute_records(con,rec);
    double vsum=0;
    for(int i=0;i<n;i++) if(rec[i].computed) vsum+=rec[i].vol;
    check_close(vsum,cvol,1e-11,"cell volumes add up to the container volume");
    check_symmetry(rec);
}

// Tests that particles exactly on the walls of a non-periodic container are
// kept, including those on the upper walls, and that the cells still fill the
// container.
void test_boundary_particles() {
    test_context="particles on the walls";
    container_3d con(ax,bx,ay,by,az,bz,5,5,5,false,false,false,8);
    test_rng r(7);
    int n=0;
    for(int i=0;i<200;i++) con.put(n++,r.rnd(ax,bx),r.rnd(ay,by),r.rnd(az,bz));
    con.put(n++,bx,by,bz);
    con.put(n++,ax,ay,az);
    con.put(n++,bx,r.rnd(ay,by),r.rnd(az,bz));
    con.put(n++,r.rnd(ax,bx),by,r.rnd(az,bz));
    con.put(n++,r.rnd(ax,bx),r.rnd(ay,by),bz);
    check(con.total_particles()==n,"particles on the container walls are kept");
    check_close(con.sum_cell_volumes(),cvol,1e-11,"volume with particles on the walls");

    // A particle just outside the container should be rejected
    con.put(n,bx+1e-9,0.5*(ay+by),0.5*(az+bz));
    check(con.total_particles()==n,"particle outside the container is rejected");
}

// Tests that find_voronoi_cell returns the particle nearest to the query
// point, in non-periodic and periodic containers.
void test_find_cell(bool prd) {
    test_context=prd?"find_voronoi_cell, periodic":"find_voronoi_cell, non-periodic";
    const int n=300;
    test_rng r(99);
    container_3d con(ax,bx,ay,by,az,bz,5,3,4,prd,prd,prd,8);
    std::vector<double> pts(3*n);
    for(int i=0;i<n;i++) {
        pts[3*i]=r.rnd(ax,bx);pts[3*i+1]=r.rnd(ay,by);pts[3*i+2]=r.rnd(az,bz);
        con.put(i,pts[3*i],pts[3*i+1],pts[3*i+2]);
    }
    int bad=0;
    const double lx=bx-ax,ly=by-ay,lz=bz-az;
    for(int t=0;t<500;t++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by),z=r.rnd(az,bz),rx,ry,rz;
        int pid;
        if(!con.find_voronoi_cell(x,y,z,rx,ry,rz,pid)) {bad++;continue;}

        // Find the nearest particle by brute force, including periodic
        // images if needed
        double dmin=1e100;
        for(int i=0;i<n;i++) for(int a=-1;a<=1;a++) for(int b=-1;b<=1;b++) for(int c=-1;c<=1;c++) {
            if(!prd&&(a||b||c)) continue;
            double dx=pts[3*i]+a*lx-x,dy=pts[3*i+1]+b*ly-y,dz=pts[3*i+2]+c*lz-z,d=dx*dx+dy*dy+dz*dz;
            if(d<dmin) dmin=d;
        }
        double dx=rx-x,dy=ry-y,dz=rz-z;
        if(fabs(dx*dx+dy*dy+dz*dz-dmin)>1e-12) bad++;
    }
    check(bad==0,prd?"find_voronoi_cell, periodic":"find_voronoi_cell, non-periodic");
}

int main() {
    unsigned int seed=1;
    for(int p=0;p<8;p++) {
        test_mono(p&1,(p>>1)&1,(p>>2)&1,500,seed++);
        test_poly(p&1,(p>>1)&1,(p>>2)&1,300,seed++);
    }

    // Small systems, where cells interact with many periodic images
    test_mono(true,true,true,1,seed++);
    test_mono(true,true,true,3,seed++);
    test_mono(true,false,true,2,seed++);
    test_poly(true,true,true,4,seed++);

    test_boundary_particles();
    test_find_cell(false);
    test_find_cell(true);
    return test_summary("tessellation_3d");
}
