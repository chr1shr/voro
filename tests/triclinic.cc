// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for the triclinic containers, which are periodic in all
// three directions with a sheared unit cell. They check that the cell volumes
// add up to the unit cell volume, and that the cells don't change when the
// particles are moved by a lattice vector.

#include <vector>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// Computes the volumes of all cells, indexed by particle ID.
template<class c_class>
void cell_volumes(c_class &con,int n,std::vector<double> &vol) {
    vol.assign(n,-1);
    voronoicell_3d c(con);
    for(typename c_class::iterator cli=con.begin();cli<con.end();cli++)
        if(con.compute_cell(c,cli)) vol[con.id[cli->ijk][cli->q]]=c.volume();
}

// Tests a container with a given shape, filled with random particles.
void test_shape(double bx,double bxy,double by,double bxz,double byz,double bz,int n,bool poly,unsigned int seed) {
    std::ostringstream os;
    os << (poly?"poly":"mono") << ", cell (" << bx << "," << bxy << "," << by << ","
       << bxz << "," << byz << "," << bz << "), " << n << " particles";
    set_context(os);
    test_rng r(seed);
    std::vector<double> pts(4*n);
    for(int i=0;i<n;i++) {
        double u=r.rnd(),v=r.rnd(),w=r.rnd();
        pts[4*i]=u*bx+v*bxy+w*bxz;
        pts[4*i+1]=v*by+w*byz;
        pts[4*i+2]=w*bz;
        pts[4*i+3]=r.rnd(0,0.2);
    }
    const double V=bx*by*bz;
    int nb=int(pow(n/5.6,1/3.))+1;
    std::vector<double> vol,vol2;
    if(poly) {
        container_triclinic_poly con(bx,bxy,by,bxz,byz,bz,nb,nb,nb,8);
        for(int i=0;i<n;i++) con.put(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
        cell_volumes(con,n,vol);

        // Move every particle by a random combination of lattice vectors
        container_triclinic_poly con2(bx,bxy,by,bxz,byz,bz,nb,nb,nb,8);
        for(int i=0;i<n;i++) {
            int a=r.irnd(5)-2,b=r.irnd(5)-2,c=r.irnd(5)-2;
            con2.put(i,pts[4*i]+a*bx+b*bxy+c*bxz,pts[4*i+1]+b*by+c*byz,pts[4*i+2]+c*bz,pts[4*i+3]);
        }
        cell_volumes(con2,n,vol2);
    } else {
        container_triclinic con(bx,bxy,by,bxz,byz,bz,nb,nb,nb,8);
        for(int i=0;i<n;i++) con.put(i,pts[4*i],pts[4*i+1],pts[4*i+2]);
        cell_volumes(con,n,vol);
        check_close(con.sum_cell_volumes(),V,1e-11,"sum_cell_volumes gives the unit cell volume");
        container_triclinic con2(bx,bxy,by,bxz,byz,bz,nb,nb,nb,8);
        for(int i=0;i<n;i++) {
            int a=r.irnd(5)-2,b=r.irnd(5)-2,c=r.irnd(5)-2;
            con2.put(i,pts[4*i]+a*bx+b*bxy+c*bxz,pts[4*i+1]+b*by+c*byz,pts[4*i+2]+c*bz);
        }
        cell_volumes(con2,n,vol2);
    }
    double vsum=0;
    int missing=0,moved=0;
    for(int i=0;i<n;i++) {
        if(vol[i]<0) {missing++;continue;}
        vsum+=vol[i];
        if(fabs(vol[i]-vol2[i])>1e-11*V) moved++;
    }
    check(missing==0||poly,"every cell is computed");
    check_close(vsum,V,1e-11,"cell volumes add up to the unit cell volume");
    check(moved==0,"volumes are unchanged by moving particles by lattice vectors");
}

// Returns whether an iterator points at a given particle.
template<class c_iter>
inline bool points_at(c_iter it,const c_info &ci) {
    return it->ijk==ci.ijk&&it->q==ci.q;
}

// Checks the iterator of a triclinic container against a list of particles
// made by looping over the primary blocks directly.
void check_iterator(container_triclinic &con) {
    typedef container_triclinic::iterator c_iter;
    std::vector<c_info> ref;
    for(int k=con.ez;k<con.wz;k++) for(int j=con.ey;j<con.wy;j++) for(int i=0;i<con.nx;i++) {
        int ijk=i+con.nx*(j+con.oy*k);
        for(int q=0;q<con.co[ijk];q++) ref.push_back(c_info(ijk,q));
    }
    int n=ref.size(),bad=0,l;
    c_iter b=con.begin(),e=con.end();
    check(e-b==n,"end()-begin() is the number of particles");
    check(b-e==-n,"begin()-end() is minus the number of particles");
    check((n==0)==(b==e),"begin() equals end() only for an empty container");

    // Loop using the != comparison, which only stops if ++ reaches end()
    l=0;
    for(c_iter it=con.begin();it!=con.end()&&l<=n;++it,l++) if(l<n&&!points_at(it,ref[l])) bad++;
    check(l==n&&bad==0,"a loop with != visits every particle in order");

    // Check random access, using both positive and negative offsets
    for(int k=0;k<=n;k++) {
        c_iter it=b+k;
        if(k<n&&(!points_at(it,ref[k])||it[0].ijk!=ref[k].ijk||b[k].q!=ref[k].q)) bad++;
        if(it-b!=k||b-it!=-k||e-it!=n-k) bad++;
        if(e-(n-k)!=it||e+(k-n)!=it) bad++;
        c_iter it2=e;it2-=n-k;
        if(it2!=it) bad++;
        it2=b;it2-=-k;
        if(it2!=it) bad++;
        if(k>0&&(it-1)!=b+(k-1)) bad++;
        if(k<n&&b[k].ijk!=e[k-n].ijk) bad++;
    }
    check(bad==0,"random access agrees with the list of particles");

    // Check stepping beyond the ends
    c_iter it=e;it++;
    check(it==e,"incrementing end() leaves it unchanged");
    it=b+(n+5);
    check(it==e,"adding too much gives end()");
    it=e-(n+5);
    check(it<b&&it-b==-1,"subtracting too much gives one-before-the-start");
    it++;
    check(it==b,"incrementing one-before-the-start gives begin()");
    if(n>0) {
        it=e;--it;
        check(points_at(it,ref[n-1]),"decrementing end() gives the last particle");
    }
}

// Tests the iterators of a triclinic container, before and after the periodic
// images have been created, and for an empty container.
void test_iterators() {
    std::ostringstream os;
    os << "iterators";
    set_context(os);
    test_rng r(17);

    // Check an empty container. It is set up for three threads, for the
    // parallel loop below.
    container_triclinic con(1,0.2,1,0.1,0.3,1,3,3,3,8,3);
    check_iterator(con);
    con.compute_all_cells();
    check_iterator(con);

    // Check a container with some empty blocks, including a particle in the
    // last primary block
    for(int i=0;i<40;i++) con.put(i,r.rnd(),r.rnd(),r.rnd());
    con.put(40,0.99,0.99,0.99);
    check_iterator(con);
    con.compute_all_cells();
    check_iterator(con);
    double vol=0;
    voronoicell_3d c(con);
    for(container_triclinic::iterator it=con.begin();it!=con.end();++it)
        if(con.compute_cell(c,it)) vol+=c.volume();
    check_close(vol,1,1e-11,"a loop with != gives the correct volume");

    // Check a loop over iterators with OpenMP
    double vol2=0;
#pragma omp parallel for num_threads(3) reduction(+:vol2)
    for(container_triclinic::iterator it=con.begin();it<con.end();it++) {
        voronoicell_3d c2(con);
        if(con.compute_cell(c2,it)) vol2+=c2.volume();
    }
    check_close(vol2,1,1e-11,"a parallel loop over iterators gives the correct volume");

    // Check the iterator over a particle_order class, including the case when
    // it is empty
    particle_order po;
    container_triclinic con2(1,0.2,1,0.1,0.3,1,3,3,3,8);
    check(con2.end(po)-con2.begin(po)==0&&con2.begin(po)==con2.end(po),"empty particle_order");
    for(int i=0;i<10;i++) con2.put(po,i,r.rnd(),r.rnd(),r.rnd());
    int l=0,bad=0;
    for(container_triclinic::iterator_order it=con2.begin(po);it!=con2.end(po)&&l<=10;++it,l++)
        if(con2.id[it->ijk][it->q]!=l) bad++;
    check(l==10&&bad==0,"an ordered loop visits the particles in order");
    container_triclinic::iterator_order ob=con2.begin(po),oe=con2.end(po),oi=ob;
    check(oe-ob==10,"end()-begin() for the ordered iterator");
    oi+=15;
    check(oi==oe,"adding too much to the ordered iterator gives end()");
    oi-=-3;
    check(oi==oe,"subtracting a negative number from end() gives end()");
    oi+=-12;
    check(oi<ob&&oi-ob==-1,"moving before the start gives one-before-the-start");
    check(con2.id[ob[4].ijk][ob[4].q]==4&&con2.id[oe[-1].ijk][oe[-1].q]==9,"offset dereference");
}

// Computes the volumes of all cells, indexed by particle ID, and checks that
// each particle ID from 0 to n-1 appears exactly once.
template<class c_class>
void cell_volumes_checked(c_class &con,int n,std::vector<double> &vol) {
    std::vector<int> seen(n,0);
    vol.assign(n,-1);
    voronoicell_3d c(con);
    int bad=0;
    for(typename c_class::iterator cli=con.begin();cli<con.end();cli++) {
        int i=con.id[cli->ijk][cli->q];
        if(i<0||i>=n) {bad++;continue;}
        seen[i]++;
        if(con.compute_cell(c,cli)) vol[i]=c.volume();
    }
    for(int i=0;i<n;i++) if(seen[i]!=1) bad++;
    check(bad==0&&con.end()-con.begin()==n&&con.total_particles()==n,"every particle is stored exactly once");
}

// Compares two sets of cell volumes, which may differ by round-off because
// the planes can be cut in a different order.
void compare_volumes(const std::vector<double> &a,const std::vector<double> &b,const char *msg) {
    int bad=0;
    for(unsigned int i=0;i<a.size();i++) {
        if(a[i]<0||b[i]<0) {if(a[i]>=0||b[i]>=0) bad++;}
        else if(fabs(a[i]-b[i])>1e-12*(1+a[i])) bad++;
    }
    check(bad==0,msg);
}

// Tests multithreaded insertion with put_parallel and add_parallel. The blocks
// start with space for one particle, so that most particles go through the
// overflow buffer. The results are compared with serial insertion.
void test_parallel_insert(bool poly) {
    std::ostringstream os;
    os << "parallel insertion, " << (poly?"poly":"mono");
    set_context(os);
    const int n=3000,nt=4;
    const double g[6]={1,0.3,1,0.2,-0.1,1};
    test_rng r(poly?19:20);

    // Make random particles, some of which lie outside the primary domain
    std::vector<double> pts(4*n),pts3(3*n);
    for(int i=0;i<n;i++) {
        for(int k=0;k<3;k++) pts3[3*i+k]=pts[4*i+k]=r.rnd(-1,2);
        pts[4*i+3]=r.rnd(0,0.05);
    }
    std::vector<double> vs,vp,va;
    if(poly) {
        container_triclinic_poly cs(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8);
        for(int i=0;i<n;i++) cs.put(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
        cell_volumes_checked(cs,n,vs);
        container_triclinic_poly cp(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,1,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
        cp.put_reconcile_overflow();
        cell_volumes_checked(cp,n,vp);
        check(cp.max_radius==cs.max_radius,"the maximum radius is found");

        // Call add_parallel with more threads than the container was set up
        // for, which should be reduced to the container's number of threads
        container_triclinic_poly ca(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,1,nt);
        const double *cpts=&pts[0];
        ca.add_parallel(cpts,n,2*nt);
        cell_volumes_checked(ca,n,va);
        check(ca.max_radius==cs.max_radius,"the maximum radius is found by add_parallel");
    } else {
        container_triclinic cs(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8);
        for(int i=0;i<n;i++) cs.put(i,pts3[3*i],pts3[3*i+1],pts3[3*i+2]);
        cell_volumes_checked(cs,n,vs);
        container_triclinic cp(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,1,nt);
#pragma omp parallel for num_threads(nt)
        for(int i=0;i<n;i++) cp.put_parallel(i,pts3[3*i],pts3[3*i+1],pts3[3*i+2]);
        cp.put_reconcile_overflow();
        cell_volumes_checked(cp,n,vp);
        container_triclinic ca(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,1,nt);
        const double *cpts3=&pts3[0];
        ca.add_parallel(cpts3,n,2*nt);
        cell_volumes_checked(ca,n,va);
    }
    compare_volumes(vs,vp,"put_parallel and serial volumes agree");
    compare_volumes(vs,va,"add_parallel and serial volumes agree");

    // Check that clear() removes particles waiting in the overflow buffer
    container_triclinic_poly cc(g[0],g[1],g[2],g[3],g[4],g[5],2,2,2,1);
    for(int i=0;i<50;i++) cc.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2],0.5);
    cc.clear();
    for(int i=0;i<3;i++) cc.put_parallel(i,pts[4*i],pts[4*i+1],pts[4*i+2],pts[4*i+3]);
    cc.put_reconcile_overflow();
    cell_volumes_checked(cc,3,vs);
    check_close(cc.sum_cell_volumes(),1,1e-11,"volumes are correct after clearing the overflow buffer");
    check(cc.max_radius<0.05,"clear() resets the maximum radius");
}

// Functions to add a particle, add a particle in parallel, and compute a
// ghost cell, for both types of triclinic container. The particle is given as
// an array of four numbers (x,y,z,r), and the radius is ignored for the
// container_triclinic class.
inline void put_pt(container_triclinic &con,int i,const double *q) {con.put(i,q[0],q[1],q[2]);}
inline void put_pt(container_triclinic_poly &con,int i,const double *q) {con.put(i,q[0],q[1],q[2],q[3]);}
inline void put_par_pt(container_triclinic &con,int i,const double *q) {con.put_parallel(i,q[0],q[1],q[2]);}
inline void put_par_pt(container_triclinic_poly &con,int i,const double *q) {con.put_parallel(i,q[0],q[1],q[2],q[3]);}
inline bool ghost_pt(container_triclinic &con,voronoicell_3d &c,const double *q) {return con.compute_ghost_cell(c,q[0],q[1],q[2]);}
inline bool ghost_pt(container_triclinic_poly &con,voronoicell_3d &c,const double *q) {return con.compute_ghost_cell(c,q[0],q[1],q[2],q[3]);}

// Tests that the periodic images stay correct when the particles change after
// some cells have been computed, and that ghost cells leave the container
// unchanged.
template<class c_class>
void test_images(bool poly) {
    std::ostringstream os;
    os << "periodic images, " << (poly?"poly":"mono");
    set_context(os);
    const double g[6]={1,0.3,1,0.2,-0.1,1};
    const int n=60;
    test_rng r(poly?23:24);
    std::vector<double> pts(4*n);
    for(int i=0;i<n;i++) {
        for(int k=0;k<3;k++) pts[4*i+k]=r.rnd();
        pts[4*i+3]=r.rnd(0.01,0.1);
    }
    c_class con(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8),
            ref(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8),
            fresh(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8);

    // Add some particles and compute all cells, which makes periodic images.
    // Then add the remaining particles, with put and with put_parallel.
    for(int i=0;i<10;i++) put_pt(con,i,&pts[4*i]);
    check_close(con.sum_cell_volumes(),1,1e-11,"volumes add up before adding particles");
    for(int i=10;i<20;i++) put_pt(con,i,&pts[4*i]);
    check_close(con.sum_cell_volumes(),1,1e-11,"volumes add up after put");
    for(int i=20;i<n;i++) put_par_pt(con,i,&pts[4*i]);
    con.put_reconcile_overflow();
    check_close(con.sum_cell_volumes(),1,1e-11,"volumes add up after put_parallel");

    // Compare the cells with a container where the particles were added at
    // the start
    for(int i=0;i<n;i++) {put_pt(ref,i,&pts[4*i]);put_pt(fresh,i,&pts[4*i]);}
    std::vector<double> v1,v2;
    cell_volumes(ref,n,v1);
    cell_volumes(con,n,v2);
    compare_volumes(v1,v2,"cells agree with adding all particles at the start");

    // Compute ghost cells in a container where the images have been made,
    // and in one where they have not. Compare them with the cell of a
    // particle that is really added at the same place.
    voronoicell_3d c(con);
    int bad=0;
    for(int l=0;l<6;l++) {
        double q[4]={r.rnd(-1,2),r.rnd(-1,2),r.rnd(-1,2),r.rnd(0.01,0.1)},vg=0,vf=0,va=0;
        if(l==0) {q[0]=0.97;q[1]=0.02;q[2]=0.98;}
        if(ghost_pt(con,c,q)) vg=c.volume();
        if(ghost_pt(fresh,c,q)) vf=c.volume();
        c_class add(g[0],g[1],g[2],g[3],g[4],g[5],4,4,4,8);
        for(int i=0;i<n;i++) put_pt(add,i,&pts[4*i]);
        put_pt(add,n,q);
        for(typename c_class::iterator cli=add.begin();cli<add.end();cli++)
            if(add.id[cli->ijk][cli->q]==n&&add.compute_cell(c,cli)) va=c.volume();
        if(fabs(vg-va)>1e-12||fabs(vf-va)>1e-12) bad++;
    }
    check(bad==0,"ghost cells agree with the cells of added particles");

    // Check that the ghost cells have not changed the containers
    check(con.end()-con.begin()==n&&fresh.end()-fresh.begin()==n,"ghost cells do not change the particle count");
    cell_volumes(con,n,v2);
    compare_volumes(v1,v2,"cells are unchanged after computing ghost cells");
    cell_volumes(fresh,n,v2);
    compare_volumes(v1,v2,"cells are unchanged after computing ghost cells first");
    check_close(fresh.sum_cell_volumes(),1,1e-11,"volumes add up after computing ghost cells");
}

// Checks the unit Voronoi cell for a domain. Its volume should equal the
// domain volume, and the fractions of it that lie in each periodic image of
// the domain should add up to one. The second check is optional, since a
// strongly skewed domain has a large number of images that overlap the cell.
void check_unit_cell(const double *g,bool images) {
    unitcell uc(g[0],g[1],g[2],g[3],g[4],g[5]);
    double V=g[0]*g[2]*g[5],s=0;
    check_close(uc.unit_voro.volume()/V,1,1e-10,"the unit Voronoi cell has the domain volume");
    if(!images) return;
    std::vector<int> vi;
    std::vector<double> vd;
    uc.images(vi,vd);
    for(unsigned int i=0;i<vd.size();i++) s+=vd[i];
    check_close(s,1,1e-10,"the image fractions of the unit Voronoi cell add up to one");
}

// Tests the unit Voronoi cell for skewed domains, where the domain vectors
// are far from the shortest vectors of the lattice of periodic images.
void test_unit_cell() {
    std::ostringstream os;
    os << "unit cell";
    set_context(os);
    const double gs[7][6]={{1,3.5,0.1,0,0,1},{1,25,1,0,0,1},{1,0.5,1,0.5,0.5,0.1},{1,0,1,0,0,20},
                           {0.01,0.005,1,0.003,0.4,1},{2,1.7,1,-3.1,2.2,1.5},{1,7.3,0.4,-12.1,4.4,0.3}};
    for(int i=0;i<7;i++) check_unit_cell(gs[i],true);

    // Check random shears of different sizes
    test_rng r(29);
    for(int i=0;i<300;i++) {
        double g[6],sc=i<100?1:(i<200?10:100);
        g[0]=r.rnd(0.3,1.3);g[2]=r.rnd(0.3,1.3);g[5]=r.rnd(0.3,1.3);
        g[1]=r.rnd(-1,1)*sc*g[0];g[3]=r.rnd(-1,1)*sc*g[0];g[4]=r.rnd(-1,1)*sc*g[2];
        check_unit_cell(g,i<150);
    }

    // Check that a sheared domain that is equivalent to a cube needs the same
    // number of image blocks as the cube, and gives the right cell volumes
    container_triclinic cube(1,0,1,0,0,1,3,3,3,8),sh(1,25,1,-7,3,1,3,3,3,8);
    check(cube.ey==sh.ey&&cube.ez==sh.ez,"a sheared domain needs no extra image blocks");
    for(int i=0;i<20;i++) sh.put(i,r.rnd(),r.rnd(),r.rnd());
    check_close(sh.sum_cell_volumes(),1,1e-11,"volumes add up for a strongly sheared domain");
    container_triclinic thin(1,3.5,0.1,0.3,-0.2,1,3,3,3,8);
    for(int i=0;i<20;i++) thin.put(i,r.rnd(),r.rnd(0,0.1),r.rnd());
    check_close(thin.sum_cell_volumes()/0.1,1,1e-11,"volumes add up for a thin sheared domain");
}

// Tests that particles with positions that are not finite, or are very far
// from the primary domain, are not added, and that positions which are far
// away but still acceptable are remapped correctly.
void test_bad_input() {
    std::ostringstream os;
    os << "bad input";
    set_context(os);
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    const double bad[12][3]={{nan,0.5,0.5},{0.5,nan,0.5},{0.5,0.5,nan},{inf,0.5,0.5},{0.5,-inf,0.5},
                             {0.5,0.5,inf},{1e300,0.5,0.5},{0.5,1e300,0.5},{0.5,0.5,-1e300},
                             {3e9,0.5,0.5},{0.5,0.5,1e10},{0.5,1e15,0.5}};
    container_triclinic con(1,0.3,1,0.2,-0.1,1,3,3,3,8);
    container_triclinic_poly conp(1,0.3,1,0.2,-0.1,1,3,3,3,8);
    particle_order po;
    for(int i=0;i<12;i++) {
        const double *b=bad[i];
        int ai,aj,ak;
        con.put(i,b[0],b[1],b[2]);
        con.put(i,b[0],b[1],b[2],ai,aj,ak);
        con.put(po,i,b[0],b[1],b[2]);
        con.put_parallel(i,b[0],b[1],b[2]);
        con.put_parallel(i,b[0],b[1],b[2],ai,aj,ak);
        conp.put(i,b[0],b[1],b[2],0.1);
        conp.put(i,b[0],b[1],b[2],0.1,ai,aj,ak);
        conp.put(po,i,b[0],b[1],b[2],0.1);
        conp.put_parallel(i,b[0],b[1],b[2],0.1);
        conp.put_parallel(i,b[0],b[1],b[2],0.1,ai,aj,ak);
    }
    con.put_reconcile_overflow();
    conp.put_reconcile_overflow();
    check(con.end()-con.begin()==0&&conp.end()-conp.begin()==0&&po.op==po.o,"bad particles are not added");

    // Check that ghost cells and searches at bad positions are rejected
    con.put(0,0.5,0.5,0.5);con.put(1,0.1,0.2,0.3);
    conp.put(0,0.5,0.5,0.5,0.1);conp.put(1,0.1,0.2,0.3,0.1);
    voronoicell_3d c(con);
    int found=0;
    for(int i=0;i<12;i++) {
        const double *b=bad[i];
        double rx,ry,rz;
        int pid;
        if(con.compute_ghost_cell(c,b[0],b[1],b[2])) found++;
        if(conp.compute_ghost_cell(c,b[0],b[1],b[2],0.1)) found++;
        if(con.find_voronoi_cell(b[0],b[1],b[2],rx,ry,rz,pid)) found++;
        if(conp.find_voronoi_cell(b[0],b[1],b[2],rx,ry,rz,pid)) found++;
    }
    check(found==0,"ghost cells and searches at bad positions are rejected");
    check_close(con.sum_cell_volumes(),1,1e-11,"volumes add up after bad input");
    check_close(conp.sum_cell_volumes(),1,1e-11,"volumes add up after bad input (poly)");

    // Check that a particle far away, but within the accepted range, is
    // remapped by the right lattice vector
    container_triclinic con2(1,0.3,1,0.2,-0.1,1,3,3,3,8);
    int ai,aj,ak;
    con2.put(0,0.45+1e6*0.3-2e6*0.2-3e6,0.35+1e6-2e6*(-0.1),0.25-2e6,ai,aj,ak);
    container_triclinic::iterator it=con2.begin();
    double *pp=con2.p[it->ijk]+3*it->q;
    check(ai==-3000000&&aj==1000000&&ak==-2000000,"the image displacement of a distant particle");
    check(fabs(pp[0]-0.45)<1e-6&&fabs(pp[1]-0.35)<1e-6&&fabs(pp[2]-0.25)<1e-6,"a distant particle is remapped");
}

// Tests the output routines, by writing to a temporary file and reading the
// output back.
void test_output() {
    std::ostringstream os;
    os << "output";
    set_context(os);

    // Check that the particle radii are written in POV-Ray format
    container_triclinic_poly con(1,0,1,0,0,1,1,1,1,8);
    const double q[3][4]={{0.1,0.2,0.3,0.4},{0.5,0.6,0.7,0.8},{0.15,0.25,0.35,0.45}};
    for(int i=0;i<3;i++) con.put(i,q[i][0],q[i][1],q[i][2],q[i][3]);
    FILE *fp=tmpfile();
    con.draw_particles_pov(fp);
    rewind(fp);
    int i,l=0,bad=0;
    double x,y,z,rad;
    while(fscanf(fp," // id %d sphere{<%lg,%lg,%lg>,%lg}",&i,&x,&y,&z,&rad)==5) {
        if(i<0||i>2||x!=q[i][0]||y!=q[i][1]||z!=q[i][2]||rad!=q[i][3]) bad++;
        l++;
    }
    fclose(fp);
    check(l==3&&bad==0,"draw_particles_pov writes the particle positions and radii");

    // Check that the domain outline in POV-Ray format has twelve cylinders and
    // eight spheres, and that each vector is written as <x,y,z>
    fp=tmpfile();
    con.draw_domain_pov(fp);
    rewind(fp);
    char buf[256];
    int cyl=0,sph=0;
    bad=0;
    while(fgets(buf,256,fp)!=NULL) {
        double v[6];
        if(sscanf(buf,"cylinder{<%lg,%lg,%lg>,<%lg,%lg,%lg>,rr}",v,v+1,v+2,v+3,v+4,v+5)==6) cyl++;
        else if(sscanf(buf,"sphere{<%lg,%lg,%lg>,rr}",v,v+1,v+2)==3) sph++;
        else bad++;
    }
    fclose(fp);
    check(cyl==12&&sph==8&&bad==0,"draw_domain_pov writes valid POV-Ray objects");
}

int main() {
    unsigned int seed=500;
    test_shape(1,0,1,0,0,1,300,false,seed++);
    test_shape(1.2,0.3,0.9,-0.2,0.4,1.1,300,false,seed++);
    test_shape(1.2,0.3,0.9,-0.2,0.4,1.1,300,true,seed++);
    test_shape(1,0.9,1,0.8,-0.7,1,200,false,seed++);
    test_shape(2,1.7,0.5,-1.5,0.45,0.6,200,false,seed++);
    test_shape(2,1.7,0.5,-1.5,0.45,0.6,200,true,seed++);

    // Small systems, where a cell interacts with many periodic images
    test_shape(1,0.3,1,0.2,0.1,1,1,false,seed++);
    test_shape(1,0.3,1,0.2,0.1,1,2,false,seed++);
    test_shape(1,0.5,0.7,0.2,0.3,0.8,5,true,seed++);

    test_iterators();
    test_parallel_insert(false);
    test_parallel_insert(true);
    test_images<container_triclinic>(false);
    test_images<container_triclinic_poly>(true);
    test_unit_cell();
    test_bad_input();
    test_output();
    return test_summary("triclinic");
}
