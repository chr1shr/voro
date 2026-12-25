// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for complete 2D Voronoi tessellations. They check that the
// cell areas add up to the container area, that the neighbor relations are
// symmetric, that particles on the container boundary are kept, and that
// find_voronoi_cell returns the nearest particle.

#include <limits>
#include <vector>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// The container used for all of the tests. It deliberately does not start at
// the origin and has unequal side lengths, so that errors in the scaling are
// caught.
const double ax=-1,bx=1.5,ay=0.5,by=1.75;
const double carea=(bx-ax)*(by-ay);

// Stores the information about a cell that is needed for the checks.
struct cell_record {
    bool computed;
    double area;
    std::vector<int> nb;
    std::vector<double> el;
};

// Computes the cells of all particles in a container, storing their areas,
// neighbors, and edge lengths.
template<class c_class>
void compute_records(c_class &con,std::vector<cell_record> &rec) {
    voronoicell_neighbor_2d c(con);
    for(typename c_class::iterator cli=con.begin();cli<con.end();cli++) {
        cell_record &r=rec[con.pid(cli)];
        r.computed=con.compute_cell(c,cli);
        if(r.computed) {
            r.area=c.area();
            // The neighbors and edge lengths are both listed
            // counter-clockwise around the cell, so entry k of each refers to
            // the same edge
            c.neighbors(r.nb);
            c.edge_lengths(r.el);
        }
    }
}

// Checks that each edge between two particles appears in both cells, with
// the same length. Edges on the container walls have negative IDs and are
// skipped.
void check_symmetry(std::vector<cell_record> &rec) {
    int bad=0;
    for(unsigned int i=0;i<rec.size();i++) {
        if(!rec[i].computed) continue;
        for(unsigned int f=0;f<rec[i].nb.size();f++) {
            int j=rec[i].nb[f];
            if(j<0) continue;
            if(j>=int(rec.size())||!rec[j].computed) {bad++;continue;}

            // Find the edge of j that points back to i with the closest
            // length, since in a small periodic container a pair of particles
            // can share more than one edge
            double best=1e100;
            for(unsigned int g=0;g<rec[j].nb.size();g++) if(rec[j].nb[g]==int(i)) {
                double d=fabs(rec[j].el[g]-rec[i].el[f]);
                if(d<best) best=d;
            }
            if(best>1e-9*(1+rec[i].el[f])) bad++;
        }
    }
    if(bad>0) printf("  %d neighbor mismatches\n",bad);
    check(bad==0,"neighbor relations are symmetric");
}

// Tests a container of equal-sized particles with a given periodicity.
void test_mono(bool xp,bool yp,int n,unsigned int seed) {
    std::ostringstream os;
    os << "2D mono, periodicity (" << xp << "," << yp << "), " << n << " particles";
    set_context(os);
    test_rng r(seed);
    container_2d con(ax,bx,ay,by,7,4,xp,yp,8);
    for(int i=0;i<n;i++) con.put(i,r.rnd(ax,bx),r.rnd(ay,by));
    check(con.total_particles()==n,"all particles are stored");

    std::vector<cell_record> rec(n);
    compute_records(con,rec);
    double asum=0;
    int nc=0;
    for(int i=0;i<n;i++) if(rec[i].computed) {asum+=rec[i].area;nc++;}
    check(nc==n,"all cells are computed");
    check_close(asum,carea,1e-11,"cell areas add up to the container area");
    check_close(con.sum_cell_areas(),carea,1e-11,"sum_cell_areas gives the container area");
    check_symmetry(rec);
}

// Tests a container of particles with different radii, for the radical
// Voronoi tessellation.
void test_poly(bool xp,bool yp,int n,unsigned int seed) {
    std::ostringstream os;
    os << "2D poly, periodicity (" << xp << "," << yp << "), " << n << " particles";
    set_context(os);
    test_rng r(seed);
    container_poly_2d con(ax,bx,ay,by,5,3,xp,yp,8);
    for(int i=0;i<n;i++) con.put(i,r.rnd(ax,bx),r.rnd(ay,by),r.rnd(0,0.1));

    std::vector<cell_record> rec(n);
    compute_records(con,rec);
    double asum=0;
    for(int i=0;i<n;i++) if(rec[i].computed) asum+=rec[i].area;
    check_close(asum,carea,1e-11,"cell areas add up to the container area");
    check_symmetry(rec);
}

// Tests that the container routines that compute all of the cells internally,
// such as sum_cell_areas, work at very small and very large length scales.
// This requires them to use cells whose tolerance is based on the container
// size, rather than on a fixed default length scale.
void test_scale(double L,bool prd) {
    std::ostringstream os;
    os << "2D container with side lengths " << L << " and " << 2*L
       << (prd?", periodic":", non-periodic");
    set_context(os);
    const int n=2000;
    const double sarea=2*L*L;
    test_rng r(5);
    container_2d con(0,L,0,2*L,20,20,prd,prd,8);
    container_poly_2d pcon(0,L,0,2*L,20,20,prd,prd,8);
    for(int i=0;i<n;i++) {
        double x=r.rnd(0,L),y=r.rnd(0,2*L);
        con.put(i,x,y);
        pcon.put(i,x,y,r.rnd(0,0.02*L));
    }
    check_close(con.sum_cell_areas()/sarea,1,1e-11,"sum_cell_areas gives the container area");
    check_close(pcon.sum_cell_areas()/sarea,1,1e-11,"sum_cell_areas gives the container area (poly)");

    // The areas printed by print_custom should also add up to the container
    // area
    FILE *fp=tmpfile();
    if(fp==NULL) {check(false,"temporary file can be opened");return;}
    con.print_custom("%.17a",fp);
    rewind(fp);
    double a,asum=0;int nc=0;
    while(fscanf(fp,"%lg",&a)==1) {asum+=a;nc++;}
    fclose(fp);
    check(nc==n,"print_custom prints every cell");
    check_close(asum/sarea,1,1e-11,"print_custom areas add up to the container area");
}

// Tests that particles exactly on the walls of a non-periodic container are
// kept, including those on the upper walls, and that the cells still fill the
// container.
void test_boundary_particles() {
    test_context="2D particles on the walls";
    container_2d con(ax,bx,ay,by,5,5,false,false,8);
    test_rng r(7);
    int n=0;
    for(int i=0;i<100;i++) con.put(n++,r.rnd(ax,bx),r.rnd(ay,by));
    con.put(n++,bx,by);
    con.put(n++,ax,ay);
    con.put(n++,bx,r.rnd(ay,by));
    con.put(n++,r.rnd(ax,bx),by);
    check(con.total_particles()==n,"particles on the container walls are kept");
    check_close(con.sum_cell_areas(),carea,1e-11,"area with particles on the walls");

    // A particle just outside the container should be rejected
    con.put(n,bx+1e-9,0.5*(ay+by));
    check(con.total_particles()==n,"particle outside the container is rejected");
}

// Tests that find_voronoi_cell returns the particle nearest to the query
// point, in non-periodic and periodic containers.
void test_find_cell(bool prd) {
    test_context=prd?"2D find_voronoi_cell, periodic":"2D find_voronoi_cell, non-periodic";
    const int n=200;
    test_rng r(99);
    container_2d con(ax,bx,ay,by,6,3,prd,prd,8);
    std::vector<double> pts(2*n);
    for(int i=0;i<n;i++) {
        pts[2*i]=r.rnd(ax,bx);pts[2*i+1]=r.rnd(ay,by);
        con.put(i,pts[2*i],pts[2*i+1]);
    }
    int bad=0;
    const double lx=bx-ax,ly=by-ay;
    for(int t=0;t<600;t++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by),rx,ry;

        // Some of the points are put exactly on the walls of the
        // container, including the upper walls and the corners, which are
        // part of the container even when it is not periodic
        if(t>=500) {
            int w=t%6;
            if(w==0) x=bx;else if(w==1) y=by;else if(w==2) x=ax;
            else if(w==3) y=ay;else if(w==4) {x=bx;y=by;} else {x=ax;y=by;}
        }
        int pid;
        if(!con.find_voronoi_cell(x,y,rx,ry,pid)) {bad++;continue;}
        double dmin=1e100;
        for(int i=0;i<n;i++) for(int a=-1;a<=1;a++) for(int b=-1;b<=1;b++) {
            if(!prd&&(a||b)) continue;
            double dx=pts[2*i]+a*lx-x,dy=pts[2*i+1]+b*ly-y,d=dx*dx+dy*dy;
            if(d<dmin) dmin=d;
        }
        double dx=rx-x,dy=ry-y;
        if(fabs(dx*dx+dy*dy-dmin)>1e-12) bad++;
    }
    check(bad==0,"the nearest particle is found");
}

// Tests that put() can be called after put_parallel() has placed particles in
// the overflow buffer, before put_reconcile_overflow() is called.
void test_put_after_put_parallel() {
    test_context="2D put after put_parallel";
    test_rng r(31);
    container_2d con(ax,bx,ay,by,1,1,false,false,2);
    container_poly_2d pcon(ax,bx,ay,by,1,1,false,false,2);
    int n=0;
    for(;n<10;n++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by);
        con.put_parallel(n,x,y);
        pcon.put_parallel(n,x,y,0.01);
    }
    for(;n<20;n++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by);
        con.put(n,x,y);
        pcon.put(n,x,y,0.01);
    }
    con.put_reconcile_overflow();
    pcon.put_reconcile_overflow();
    check(con.total_particles()==n,"all particles are stored");
    check(pcon.total_particles()==n,"all particles are stored (poly)");
    check_close(con.sum_cell_areas(),carea,1e-11,"cell areas add up to the container area");
    check_close(pcon.sum_cell_areas(),carea,1e-11,"cell areas add up to the container area (poly)");
}

// Tests add_parallel, which must reconcile the overflow buffer itself, and
// must limit the number of threads to the maximum number given when the
// container was created.
void test_add_parallel() {
    test_context="2D add_parallel";
    const int n=500;
    test_rng r(37);
    std::vector<double> pts(2*n),ptsr(3*n);
    double maxr=0;
    for(int i=0;i<n;i++) {
        ptsr[3*i]=pts[2*i]=r.rnd(ax,bx);
        ptsr[3*i+1]=pts[2*i+1]=r.rnd(ay,by);
        ptsr[3*i+2]=r.rnd(0,0.02);
        if(ptsr[3*i+2]>maxr) maxr=ptsr[3*i+2];
    }

    // Containers with a small amount of memory per block, so that the
    // overflow buffer is used, and that allow at most two threads
    container_2d con(ax,bx,ay,by,4,4,false,false,2,2);
    container_poly_2d pcon(ax,bx,ay,by,4,4,false,false,2,2);
    const double *cpts=&pts[0],*cptsr=&ptsr[0];
    con.add_parallel(cpts,n,16);
    pcon.add_parallel(cptsr,n,16);
    check(con.total_particles()==n,"all particles are stored");
    check(pcon.total_particles()==n,"all particles are stored (poly)");
    int bad=0;
    for(container_2d::iterator cli=con.begin();cli<con.end();cli++) {
        int i=con.pid(cli);
        double x,y;
        con.pos(cli,x,y);
        if(i<0||i>=n||x!=pts[2*i]||y!=pts[2*i+1]) bad++;
    }
    for(container_poly_2d::iterator cli=pcon.begin();cli<pcon.end();cli++) {
        int i=pcon.pid(cli);
        double x,y;
        pcon.pos(cli,x,y);
        if(i<0||i>=n||x!=ptsr[3*i]||y!=ptsr[3*i+1]) bad++;
    }
    check(bad==0,"the particles are stored with the right IDs and positions");
    check(pcon.max_radius==maxr,"the maximum radius is updated");
    check_close(con.sum_cell_areas(),carea,1e-11,"cell areas add up to the container area");
    check_close(pcon.sum_cell_areas(),carea,1e-11,"cell areas add up to the container area (poly)");
}

// Tests that clear() discards any particles in the overflow buffer, so that
// they are not added back when the overflow buffer is next reconciled.
void test_clear_overflow() {
    test_context="2D clear with particles in the overflow buffer";
    test_rng r(41);
    container_2d con(ax,bx,ay,by,1,1,false,false,2);
    container_poly_2d pcon(ax,bx,ay,by,1,1,false,false,2);
    for(int i=0;i<6;i++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by);
        con.put_parallel(i,x,y);
        pcon.put_parallel(i,x,y,0.5);
    }
    con.clear();pcon.clear();
    for(int i=10;i<16;i++) {
        double x=r.rnd(ax,bx),y=r.rnd(ay,by);
        con.put(i,x,y);
        pcon.put(i,x,y,0.01);
    }
    con.put_reconcile_overflow();pcon.put_reconcile_overflow();
    int bad=0;
    for(container_2d::iterator cli=con.begin();cli<con.end();cli++) if(con.pid(cli)<10) bad++;
    for(container_poly_2d::iterator cli=pcon.begin();cli<pcon.end();cli++) if(pcon.pid(cli)<10) bad++;
    check(con.total_particles()==6&&pcon.total_particles()==6&&bad==0,"only the new particles are stored");
    check(pcon.max_radius==0.01,"the maximum radius is reset");
}

// Tests that positions that are not finite numbers, or that are extremely far
// from the container, are rejected without crashing, both when particles are
// added and when find_voronoi_cell is called.
void test_bad_input(bool prd) {
    test_context=prd?"2D bad input, periodic":"2D bad input, non-periodic";
    const double nan=std::numeric_limits<double>::quiet_NaN(),
                 inf=std::numeric_limits<double>::infinity();
    const double bad[6]={nan,inf,-inf,1e300,-1e300,1e15};
    const double gx=0.5*(ax+bx),gy=0.5*(ay+by);
    container_2d con(ax,bx,ay,by,3,2,prd,prd,8);
    container_poly_2d pcon(ax,bx,ay,by,3,2,prd,prd,8);
    int n=0,found=0,inside=0;
    for(int k=0;k<6;k++) {
        double v=bad[k],rx,ry;
        int pid;
        con.put(n,v,gy);con.put(n,gx,v);con.put(n,v,v);
        con.put_parallel(n,v,gy);con.put_parallel(n,gx,v);
        pcon.put(n,v,gy,0.1);pcon.put(n,gx,v,0.1);
        pcon.put_parallel(n,v,gy,0.1);pcon.put_parallel(n,gx,v,0.1);
        n++;

        // Add a valid particle so that the containers are not empty
        double x=ax+(k+0.5)*(bx-ax)/6,y=ay+(k+0.3)*(by-ay)/6;
        con.put(100+k,x,y);
        pcon.put(100+k,x,y,0.1);
        if(con.find_voronoi_cell(v,gy,rx,ry,pid)) found++;
        if(con.find_voronoi_cell(gx,v,rx,ry,pid)) found++;
        if(pcon.find_voronoi_cell(v,gy,rx,ry,pid)) found++;
        if(pcon.find_voronoi_cell(gx,v,rx,ry,pid)) found++;
        if(con.point_inside(v,gy)) inside++;
        if(con.point_inside(gx,v)) inside++;
    }
    con.put_reconcile_overflow();
    pcon.put_reconcile_overflow();
    check(con.total_particles()==6&&pcon.total_particles()==6,"the bad particles are rejected");
    check(found==0,"find_voronoi_cell rejects the bad positions");
    check(inside==0,"point_inside rejects the bad positions");
    check_close(con.sum_cell_areas(),carea,1e-11,"the valid particles fill the container");
    check_close(pcon.sum_cell_areas(),carea,1e-11,"the valid particles fill the container (poly)");
}

// Tests the circular wall for a single particle close to the center of the
// circle, at a given length scale. The wall should cut the cell by the line
// tangent to the circle at the point closest to the particle.
void test_wall_circle(double L) {
    std::ostringstream os;
    os << "2D circular wall at length scale " << L;
    set_context(os);
    const double rc=0.8*L;
    for(int k=0;k<3;k++) {
        double dx=k==0?1e-3*L:(k==1?1e-9*L:0);
        container_2d con(-L,L,-L,L,1,1,false,false,8);
        wall_circle wc(0,0,rc);
        con.add_wall(wc);
        con.put(0,dx,0);
        voronoicell_2d c(con);
        container_2d::iterator cli=con.begin();
        if(!con.compute_cell(c,cli)) {check(false,"the cell is computed");continue;}

        // Find the largest x coordinate of the cell, which should be at the
        // tangent line x=rc, unless the particle is exactly at the center
        std::vector<double> v;
        c.vertices(dx,0,v);
        double xmax=-L;
        for(unsigned int i=0;i<v.size();i+=2) if(v[i]>xmax) xmax=v[i];
        if(k<2) {
            check_close(xmax/L,rc/L,1e-12,"the wall cuts the cell at the tangent line");
            check_close(c.area()/(L*L),2*(rc+L)/L,1e-12,"the cut cell has the right area");
        } else check_close(c.area()/(L*L),4,1e-12,"the wall does not cut a particle at its center");
    }
}

// Tests that the subset iterator covers no particles if its region is empty
// or is not given by finite numbers, rather than reading outside the
// container.
void test_bad_subset(bool prd) {
    test_context=prd?"2D subset with a bad region, periodic":"2D subset with a bad region, non-periodic";
    const double nan=std::numeric_limits<double>::quiet_NaN(),
                 inf=std::numeric_limits<double>::infinity();
    container_2d con(ax,bx,ay,by,5,4,prd,prd,8);
    test_rng r(43);
    for(int i=0;i<100;i++) con.put(i,r.rnd(ax,bx),r.rnd(ay,by));
    subset_info_2d si(con);
    int bad=0;
    for(int k=0;k<12;k++) {
        bool bt=k&1;
        switch(k>>1) {
            case 0: si.setup_circle(nan,0.5,0.3,bt);break;
            case 1: si.setup_circle(0,1,inf,bt);break;
            case 2: si.setup_circle(0,1,-0.2,bt);break;
            case 3: si.setup_box(-inf,0,0.5,1,bt);break;
            case 4: si.setup_box(0,nan,0.5,1,bt);break;
            default: si.setup_box(0.5,0,0.5,1,bt);
        }
        int n=0;
        for(container_2d::iterator_subset it=con.begin(si);it!=con.end(si)&&n<1000;++it) n++;
        if(n!=0) bad++;
    }
    check(bad==0,"a bad region covers no particles");
}

// Checks the arithmetic of an iterator type, given the begin and end
// iterators of a loop: moving by a negative amount must move in the opposite
// direction, and moving past either end of the loop must stop just beyond it.
template<class c_iter>
void check_iterator_arithmetic(c_iter b,c_iter e,const char *name) {
    test_context=name;
    std::vector<c_iter> list;
    for(c_iter it=b;it!=e;++it) list.push_back(it);
    int m=list.size(),bad=0;
    check(m>=10,"the loop has enough particles for the test");
    check(e-b==m,"the difference between the end and begin iterators is the number of particles");
    for(int k=0;k<m;k++) for(int d=-k;d<m-k;d++) {
        c_iter it=b+k,a=it;
        a+=d;if(a!=list[k+d]) bad++;
        a=it;a-=-d;if(a!=list[k+d]) bad++;
        a=it+d;if(a!=list[k+d]||a-it!=d) bad++;
        a=it-(-d);if(a!=list[k+d]) bad++;
        c_info ci=it[d];
        if(ci.ijk!=list[k+d]->ijk||ci.q!=list[k+d]->q) bad++;
    }
    check(bad==0,"moving by positive and negative amounts reaches the right particle");

    // Moving past either end stops just beyond it, and moving back by one
    // returns to the first or last particle
    c_iter it=b;it+=m+3;check(it==e,"moving forward past the end stops at the end");
    it=e;it-=-3;check(it==e,"moving backward by a negative amount past the end stops at the end");
    --it;check(it==list[m-1],"moving back from the end reaches the last particle");
    it=b;it+=-3;++it;check(it==b,"moving backward past the start stops just before it");
    it=e;it-=m+3;++it;check(it==b,"moving backward from the end past the start stops just before it");
    it=b;it--;it++;check(it==b,"decrementing and incrementing the first iterator returns to it");
}

// Tests the arithmetic of the container, subset, and ordered iterators.
void test_iterator_arithmetic() {
    container_2d con(0,1,0,1,4,4,true,false,8);
    particle_order po;
    test_rng r(23);
    for(int i=0;i<40;i++) con.put(po,i,r.rnd(),r.rnd());
    check_iterator_arithmetic(con.begin(),con.end(),"2D container iterator arithmetic");
    check_iterator_arithmetic(con.begin(po),con.end(po),"2D ordered iterator arithmetic");

    // A circle that wraps across the periodic boundary in x, and that has
    // blocks with no particles in it at the start and end
    subset_info_2d si(con);
    si.setup_circle(0.05,0.5,0.4,true);
    check_iterator_arithmetic(con.begin(si),con.end(si),"2D subset iterator arithmetic, circle");
    si.setup_box(-0.3,0.6,0.1,0.9,false);
    check_iterator_arithmetic(con.begin(si),con.end(si),"2D subset iterator arithmetic, box without checks");
}

// Tests that a cell spanning the whole width of a periodic direction reports
// its own ID for the edges shared with its periodic images, as in 3D
void test_self_neighbor() {
    test_context="2D self-neighbor in a periodic direction";
    container_2d con(0,1,0,1,1,1,true,false,8);
    con.put(5,0.5,0.5);
    voronoicell_neighbor_2d c(con);
    std::vector<int> nb;
    int self=0,walls=0;
    for(container_2d::iterator it=con.begin();it<con.end();it++) if(con.compute_cell(c,it)) {
        c.neighbors(nb);
        for(unsigned int i=0;i<nb.size();i++) {
            if(nb[i]==5) self++;
            else if(nb[i]==-3||nb[i]==-4) walls++;
        }
    }
    check(self==2&&walls==2,"two edges have the particle's own ID and two are walls");
}

int main() {
    unsigned int seed=101;
    for(int p=0;p<4;p++) {
        test_mono(p&1,(p>>1)&1,1000,seed++);
        test_poly(p&1,(p>>1)&1,500,seed++);
    }

    // Small systems, where cells interact with many periodic images
    test_mono(true,true,1,seed++);
    test_mono(true,true,3,seed++);
    test_mono(true,false,2,seed++);
    test_poly(true,true,4,seed++);

    // Very small and very large containers
    for(int p=0;p<2;p++) {
        test_scale(1e-4,p==1);
        test_scale(1e6,p==1);
    }

    test_boundary_particles();
    test_find_cell(false);
    test_find_cell(true);
    test_iterator_arithmetic();
    test_bad_subset(false);
    test_bad_subset(true);
    test_put_after_put_parallel();
    test_add_parallel();
    test_clear_overflow();
    test_bad_input(false);
    test_bad_input(true);
    test_wall_circle(1);
    test_wall_circle(1e-4);
    test_wall_circle(1e5);
    test_self_neighbor();
    return test_summary("tessellation_2d");
}
