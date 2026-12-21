// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for multithreading. Particles are added in parallel with
// put_parallel, using a small initial memory so that many blocks overflow and
// go through put_reconcile_overflow. The cells are then computed in parallel,
// and the results are compared with a serial calculation. Without OpenMP, the
// same code runs on one thread.

#include <vector>
#include "voro++.hh"
#include "test_util.hh"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace voro;

const int nt=4;

// Compares two sets of cell volumes, which may differ by round-off because
// the planes can be cut in a different order.
void compare(const std::vector<double> &a,const std::vector<double> &b,const char *msg) {
    int bad=0;
    for(unsigned int i=0;i<a.size();i++) {

        // In a radical tessellation, a small particle can have an empty cell,
        // which is marked with a negative value. It should be empty in both.
        if(a[i]<0||b[i]<0) {if(a[i]>=0||b[i]>=0) bad++;}
        else if(fabs(a[i]-b[i])>1e-12*(1+a[i])) bad++;
    }
    if(bad>0) printf("  %d cells differ\n",bad);
    check(bad==0,msg);
}

void test_3d(bool poly,bool prd) {
    std::ostringstream os;
    os << "3D " << (poly?"poly":"mono") << (prd?", periodic":", non-periodic");
    set_context(os);
    const int n=20000;
    test_rng r(poly?11:12);
    std::vector<double> pts(4*n);
    for(int i=0;i<n;i++) {
        pts[4*i]=r.rnd();pts[4*i+1]=r.rnd();pts[4*i+2]=r.rnd();pts[4*i+3]=r.rnd(0,0.03);
    }
    std::vector<double> vs(n,-1),vp(n,-1);
    if(poly) {
        container_poly_3d cs(0,1,0,1,0,1,15,15,15,prd,prd,prd,8);
        for(int i=0;i<n;i++) cs.put(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
        voronoicell_3d c(cs);
        for(container_poly_3d::iterator cli=cs.begin();cli<cs.end();cli++)
            if(cs.compute_cell(c,cli)) vs[cs.pid(cli)]=c.volume();

        container_poly_3d cp(0,1,0,1,0,1,15,15,15,prd,prd,prd,2,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
        cp.put_reconcile_overflow();
        check(cp.total_particles()==n,"all particles are stored");
#pragma omp parallel num_threads(nt)
        {
            voronoicell_3d c(cp);
            container_poly_3d::iterator cli;
#pragma omp for schedule(dynamic)
            for(cli=cp.begin();cli<cp.end();cli++)
                if(cp.compute_cell(c,cli)) vp[cp.pid(cli)]=c.volume();
        }
    } else {
        container_3d cs(0,1,0,1,0,1,15,15,15,prd,prd,prd,8);
        for(int i=0;i<n;i++) cs.put(i,pts[4*i],pts[4*i+1],pts[4*i+2]);
        voronoicell_3d c(cs);
        for(container_3d::iterator cli=cs.begin();cli<cs.end();cli++)
            if(cs.compute_cell(c,cli)) vs[cs.pid(cli)]=c.volume();

        container_3d cp(0,1,0,1,0,1,15,15,15,prd,prd,prd,2,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2]);
        cp.put_reconcile_overflow();
        check(cp.total_particles()==n,"all particles are stored");
#pragma omp parallel num_threads(nt)
        {
            voronoicell_3d c(cp);
            container_3d::iterator cli;
#pragma omp for schedule(dynamic)
            for(cli=cp.begin();cli<cp.end();cli++)
                if(cp.compute_cell(c,cli)) vp[cp.pid(cli)]=c.volume();
        }
    }
    compare(vs,vp,"parallel and serial volumes agree");
}

void test_2d(bool poly,bool prd) {
    std::ostringstream os;
    os << "2D " << (poly?"poly":"mono") << (prd?", periodic":", non-periodic");
    set_context(os);
    const int n=20000;
    test_rng r(poly?13:14);
    std::vector<double> pts(3*n);
    for(int i=0;i<n;i++) {pts[3*i]=r.rnd();pts[3*i+1]=r.rnd();pts[3*i+2]=r.rnd(0,0.005);}
    std::vector<double> vs(n,-1),vp(n,-1);
    if(poly) {
        container_poly_2d cs(0,1,0,1,70,70,prd,prd,8);
        for(int i=0;i<n;i++) cs.put(i,pts[3*i],pts[3*i+1],pts[3*i+2]);
        voronoicell_2d c(cs);
        for(container_poly_2d::iterator cli=cs.begin();cli<cs.end();cli++)
            if(cs.compute_cell(c,cli)) vs[cs.pid(cli)]=c.area();

        container_poly_2d cp(0,1,0,1,70,70,prd,prd,2,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts[3*i],pts[3*i+1],pts[3*i+2]);
        cp.put_reconcile_overflow();
        check(cp.total_particles()==n,"all particles are stored");
#pragma omp parallel num_threads(nt)
        {
            voronoicell_2d c(cp);
            container_poly_2d::iterator cli;
#pragma omp for schedule(dynamic)
            for(cli=cp.begin();cli<cp.end();cli++)
                if(cp.compute_cell(c,cli)) vp[cp.pid(cli)]=c.area();
        }
    } else {
        container_2d cs(0,1,0,1,70,70,prd,prd,8);
        for(int i=0;i<n;i++) cs.put(i,pts[3*i],pts[3*i+1]);
        voronoicell_2d c(cs);
        for(container_2d::iterator cli=cs.begin();cli<cs.end();cli++)
            if(cs.compute_cell(c,cli)) vs[cs.pid(cli)]=c.area();

        container_2d cp(0,1,0,1,70,70,prd,prd,2,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts[3*i],pts[3*i+1]);
        cp.put_reconcile_overflow();
        check(cp.total_particles()==n,"all particles are stored");
#pragma omp parallel num_threads(nt)
        {
            voronoicell_2d c(cp);
            container_2d::iterator cli;
#pragma omp for schedule(dynamic)
            for(cli=cp.begin();cli<cp.end();cli++)
                if(cp.compute_cell(c,cli)) vp[cp.pid(cli)]=c.area();
        }
    }
    compare(vs,vp,"parallel and serial areas agree");
}

int main() {
#ifdef _OPENMP
    printf("threads: running with OpenMP, %d threads\n",nt);
#else
    printf("threads: running without OpenMP, on one thread\n");
#endif
    for(int k=0;k<4;k++) {
        test_3d(k&1,(k>>1)&1);
        test_2d(k&1,(k>>1)&1);
    }
    return test_summary("threads");
}
