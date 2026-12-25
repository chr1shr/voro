// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for unusual inputs and less common routines in the 3D
// containers: non-finite and huge coordinates, points on the upper walls,
// parallel insertion without an explicit reconciliation, mixing put() and
// put_parallel(), negative iterator offsets, particle orderings, and walls at
// small length scales.

#include <vector>
#include <limits>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// Tests that non-finite and huge coordinates are rejected without crashing,
// for periodic and non-periodic containers.
void test_bad_coordinates() {
    test_context="non-finite and huge coordinates";
    const double nan=std::numeric_limits<double>::quiet_NaN(),
                 inf=std::numeric_limits<double>::infinity();
    for(int prd=0;prd<2;prd++) {
        container_3d con(0,1,0,1,0,1,5,5,5,prd,prd,prd,8);
        con.put(0,0.5,0.5,nan);
        con.put(1,inf,0.5,0.5);
        con.put(2,0.5,-inf,0.5);
        con.put(3,1e300,0.5,0.5);
        con.put(4,0.2,0.3,0.4);
        check(con.total_particles()==1,"bad particles are rejected");
        double rx,ry,rz;int pid;
        check(!con.find_voronoi_cell(nan,0.5,0.5,rx,ry,rz,pid),"find_voronoi_cell rejects NaN");
        check_close(con.sum_cell_volumes(),1,1e-12,"remaining particle fills the container");
    }

    // Periodic containers should still accept finite coordinates many
    // periods away
    container_3d con(0,1,0,1,0,1,5,5,5,true,true,true,8);
    con.put(0,1000.25,-2000.5,0.75);
    check(con.total_particles()==1,"a particle many periods away is accepted");

    // Subset iterators with invalid regions should cover no particles
    subset_info_3d si(con);
    si.setup_sphere(nan,0.5,0.5,0.1);
    check(con.begin(si)==con.end(si),"a sphere with a NaN center is empty");
    si.setup_box(0.6,0.4,0,1,0,1);
    check(con.begin(si)==con.end(si),"an inverted box is empty");
    si.setup_sphere(0.5,0.5,0.5,inf);
    check(con.begin(si)==con.end(si),"a sphere of infinite radius is empty");
}

// Tests find_voronoi_cell for points on the upper walls of a non-periodic
// container, which put() accepts.
void test_upper_wall() {
    test_context="find_voronoi_cell on the upper walls";
    container_3d con(0,1,0,1,0,1,4,4,4,false,false,false,8);
    con.put(0,0.9,0.9,0.9);
    con.put(1,0.1,0.1,0.1);
    double rx,ry,rz;int pid;
    check(con.find_voronoi_cell(1,1,1,rx,ry,rz,pid)&&pid==0,"corner (1,1,1) is found");
    check(con.find_voronoi_cell(1,0.95,0.9,rx,ry,rz,pid)&&pid==0,"face x=1 is found");
    check(!con.find_voronoi_cell(1.0001,0.5,0.5,rx,ry,rz,pid),"point outside is rejected");
}

// Tests add_parallel, which should leave the container ready to use, and
// mixing put() with put_parallel().
void test_parallel_insertion() {
    test_context="parallel insertion";
    const int n=3000;
    test_rng r(31);
    std::vector<double> pts(4*n);
    for(int i=0;i<n;i++) {pts[4*i]=r.rnd();pts[4*i+1]=r.rnd();pts[4*i+2]=r.rnd();pts[4*i+3]=r.rnd(0,0.05);}

    // A radical tessellation needs the maximum radius, which add_parallel
    // must compute by reconciling at the end
    container_poly_3d con(0,1,0,1,0,1,6,6,6,false,false,false,1,4);
    const double *cpts=&pts[0];
    con.add_parallel(cpts,n,8);
    check(con.total_particles()==n,"add_parallel stores all particles");
    check_close(con.sum_cell_volumes(),1,1e-11,"volumes after add_parallel");

    // Test the version without radii, which takes three values per particle
    std::vector<double> pts3(3*n);
    for(int i=0;i<n;i++) for(int k=0;k<3;k++) pts3[3*i+k]=pts[4*i+k];
    const double *cpts3=&pts3[0];
    container_3d con3(0,1,0,1,0,1,6,6,6,false,false,false,1,4);
    con3.add_parallel(cpts3,n,8);
    check(con3.total_particles()==n,"add_parallel stores all particles (mono)");
    check_close(con3.sum_cell_volumes(),1,1e-11,"volumes after add_parallel (mono)");

    // Calling put() after put_parallel() has overflowed some blocks must
    // still work, as long as the overflow is reconciled afterwards
    container_3d con2(0,1,0,1,0,1,4,4,4,true,true,true,1,2);
    for(int i=0;i<n;i++) con2.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2]);
    con2.put(n,0.5,0.5,0.5);
    con2.put_reconcile_overflow();
    check(con2.total_particles()==n+1,"put after put_parallel stores all particles");
    check_close(con2.sum_cell_volumes(),1,1e-11,"volumes after mixing put and put_parallel");
}

// Tests iterator arithmetic, including negative offsets.
void test_iterators() {
    test_context="iterator arithmetic";
    container_3d con(0,1,0,1,0,1,3,3,3,false,false,false,8);
    test_rng r(8);
    particle_order po(3);
    for(int i=0;i<40;i++) con.put(po,i,r.rnd(),r.rnd(),r.rnd());
    container_3d::iterator b=con.begin(),e=con.end();
    check(e-b==40,"end()-begin() equals the number of particles");
    container_3d::iterator it=b;
    it+=10;it+=-3;
    check(it-b==7,"+= with a negative offset moves backward");
    it-=-5;
    check(it-b==12,"-= with a negative offset moves forward");
    check(b[12].ijk==it->ijk&&b[12].q==it->q,"operator[] matches +=");

    // The particle ordering was created with an odd initial size, which
    // previously caused a buffer overflow
    container_3d::iterator_order ob=con.begin(po),oe=con.end(po);
    check(oe-ob==40,"ordered iterator covers every particle");
    container_3d::iterator_order oi=ob;
    oi+=20;oi+=-25;
    check(oi-ob==-1,"ordered iterator stops one before the start");
    oi=ob;oi-=-39;
    check(oi-ob==39,"ordered iterator -= with a negative offset");
    int k=0;
    for(oi=ob;oi<oe;oi++) {
        if(con.id[oi->ijk][oi->q]!=k) break;
        k++;
    }
    check(k==40,"ordered iterator visits particles in insertion order");
}

// Tests that a spherical wall works at a small length scale, where a fixed
// absolute tolerance previously caused the wall to be ignored.
void test_small_wall() {
    test_context="spherical wall at a small length scale";
    const double L=1e-3;
    container_3d con(-L,L,-L,L,-L,L,4,4,4,false,false,false,8);
    wall_sphere ws(0,0,0,L);
    con.add_wall(ws);
    test_rng r(9);
    int n=0;
    while(n<500) {
        double x=r.rnd(-L,L),y=r.rnd(-L,L),z=r.rnd(-L,L);
        if(x*x+y*y+z*z<L*L) con.put(n++,x,y,z);
    }

    // The cut planes are tangent to the sphere, so the cells cover a region
    // slightly larger than the sphere, but much smaller than the box
    const double pi=3.1415926535897932384626433832795;
    double v=con.sum_cell_volumes(),vs=4/3.*pi*L*L*L;
    check(v>vs&&v<1.1*vs,"cells approximately fill the sphere");
}

// Tests nearly regular lattices and nearly coincident plane walls. Many vertices
// lie close to the edge of the tolerance of a cutting plane, and the plane
// cutting routine can access invalid memory if repeated tests of a vertex
// disagree. The compiler's use of fused multiply-add instructions can cause
// this, so this test is most useful when built with a command such as
//   make clean; make check CXX=clang++ CFLAGS="-O3 -mfma -ffp-contract=fast"
// where -mfma is only needed for x86 processors.
void test_marginal_vertices() {
    test_context="perturbed cubic lattice";
    for(int s=0;s<100;s++) {
        const int n=8;
        const double e=pow(10.,-14.5+0.5*(s%5));
        test_rng r(s+1);
        container_3d con(0,n,0,n,0,n,4,4,4,true,true,true,8);
        for(int i=0,l=0;i<n;i++) for(int j=0;j<n;j++) for(int k=0;k<n;k++) {
            double x=i+0.5+r.rnd(-e,e),y=j+0.5+r.rnd(-e,e),z=k+0.5+r.rnd(-e,e);
            con.put(l++,x,y,z);
        }
        check_close(con.sum_cell_volumes(),n*n*n,1e-9,"cells fill the container");
    }

    // The normal vectors have unit length, which is much larger than the box.
    // The volume is not checked exactly, since the cell can be removed when
    // several walls coincide.
    test_context="nearly coincident plane walls in a small box";
    const double L=1e-4;
    for(int s=0;s<2000;s++) {
        test_rng r(s+1);
        container_3d con(-L,L,-L,L,-L,L,2,2,2,false,false,false,8);
        std::vector<wall_plane*> w;
        for(int g=0;g<6;g++) {
            double a=r.rnd(-1,1),b=r.rnd(-1,1),c=r.rnd(-1,1),
                   f=1/sqrt(a*a+b*b+c*c),d=L*r.rnd(0.4,0.7);
            for(int q=0;q<4;q++) {
                double e=1e-16*pow(10.,r.rnd(0,2)),x=a*f+e*r.rnd(-0.5,0.5),
                       y=b*f+e*r.rnd(-0.5,0.5),z=c*f+e*r.rnd(-0.5,0.5);
                w.push_back(new wall_plane(x,y,z,d*(1+e*r.rnd(-0.5,0.5)),-1-g));
                con.add_wall(w.back());
            }
        }
        con.put(0,0,0,0);
        double v=con.sum_cell_volumes();
        check(v>=0&&v<=8*L*L*L*(1+1e-9),"cell lies within the box");
        for(size_t q=0;q<w.size();q++) delete w[q];
    }
}

int main() {
    test_bad_coordinates();
    test_upper_wall();
    test_parallel_insertion();
    test_iterators();
    test_small_wall();
    test_marginal_vertices();
    return test_summary("robustness_3d");
}
