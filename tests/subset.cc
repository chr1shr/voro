// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

// Regression tests for the iterators that loop over the particles within a
// sphere, circle, or box. The particles found by the iterators are compared
// with a brute-force search over the periodic images. The regions are placed
// anywhere, including across the container boundaries and several periods
// away, which tests the periodic wrapping (see GitHub issue #47). Regions
// with no particles in them are included as well.

#include <vector>
#include "voro++.hh"
#include "test_util.hh"
using namespace voro;

// A region to search: a sphere or circle if sph is true, a box otherwise.
struct region {
    bool sph;
    double c[3],r,lo[3],hi[3];
    bool inside(const double *x,int dim) const {
        if(sph) {
            double d=0;
            for(int k=0;k<dim;k++) d+=(x[k]-c[k])*(x[k]-c[k]);
            return d<=r*r;
        }
        for(int k=0;k<dim;k++) if(x[k]<lo[k]||x[k]>hi[k]) return false;
        return true;
    }
};

// Makes a random region, which may lie outside the primary domain [0,1]^dim.
region random_region(test_rng &r,int dim) {
    region R;
    R.sph=r.irnd(2)==0;
    R.r=r.rnd(0.02,0.6);
    for(int k=0;k<3;k++) {
        R.c[k]=r.rnd(-2,3);
        R.lo[k]=r.rnd(-2,3);
        R.hi[k]=R.lo[k]+r.rnd(0.02,0.8);
    }
    return R;
}

// Counts the periodic images of the particles that lie in a region, by brute
// force.
int brute_count(const std::vector<double> &pts,int dim,const region &R,const bool *prd) {
    int n=pts.size()/dim,c=0,m=4;
    for(int q=0;q<n;q++) for(int a=-m;a<=m;a++) for(int b=-m;b<=m;b++) for(int e=-m;e<=m;e++) {
        int s[3]={a,b,e};
        double x[3];
        bool ok=true;
        for(int k=0;k<3;k++) {
            if(k>=dim) {if(s[k]!=0) ok=false;continue;}
            if(!prd[k]&&s[k]!=0) ok=false;
            x[k]=pts[dim*q+k]+s[k];
        }
        if(ok&&R.inside(x,dim)) c++;
    }
    return c;
}

void test_3d(test_rng &r) {
    test_context="3D subset iterator";
    int bad=0,trials=0;
    for(int t=0;t<150;t++) {
        bool prd[3]={r.irnd(2)==1,r.irnd(2)==1,r.irnd(2)==1};
        int n=1+r.irnd(60),nb=1+r.irnd(7);
        container_3d con(0,1,0,1,0,1,nb,nb,nb,prd[0],prd[1],prd[2],8);
        std::vector<double> pts(3*n);
        for(int i=0;i<3*n;i++) pts[i]=r.rnd();
        for(int i=0;i<n;i++) con.put(i,pts[3*i],pts[3*i+1],pts[3*i+2]);
        for(int k=0;k<20;k++) {
            region R=random_region(r,3);
            subset_info_3d si(con);
            if(R.sph) si.setup_sphere(R.c[0],R.c[1],R.c[2],R.r,true);
            else si.setup_box(R.lo[0],R.hi[0],R.lo[1],R.hi[1],R.lo[2],R.hi[2],true);
            int expected=brute_count(pts,3,R,prd),c1=0,c2=0;
            container_3d::iterator_subset it=con.begin(si),e=con.end(si);
            for(;it!=e;++it) c1++;
            for(it=con.begin(si);it<e;it++) c2++;
            int c3=e-con.begin(si);
            trials++;
            if(c1!=expected||c2!=expected||c3!=expected) bad++;
        }
    }
    if(bad>0) printf("  %d of %d regions gave the wrong count\n",bad,trials);
    check(bad==0,"particle counts match a brute-force search");
}

void test_2d(test_rng &r) {
    test_context="2D subset iterator";
    int bad=0,trials=0;
    for(int t=0;t<150;t++) {
        bool prd[3]={r.irnd(2)==1,r.irnd(2)==1,false};
        int n=1+r.irnd(40),nb=1+r.irnd(7);
        container_2d con(0,1,0,1,nb,nb,prd[0],prd[1],8);
        std::vector<double> pts(2*n);
        for(int i=0;i<2*n;i++) pts[i]=r.rnd();
        for(int i=0;i<n;i++) con.put(i,pts[2*i],pts[2*i+1]);
        for(int k=0;k<20;k++) {
            region R=random_region(r,2);
            subset_info_2d si(con);
            if(R.sph) si.setup_circle(R.c[0],R.c[1],R.r,true);
            else si.setup_box(R.lo[0],R.hi[0],R.lo[1],R.hi[1],true);
            int expected=brute_count(pts,2,R,prd),c1=0,c2=0;
            container_2d::iterator_subset it=con.begin(si),e=con.end(si);
            for(;it!=e;++it) c1++;
            for(it=con.begin(si);it<e;it++) c2++;
            int c3=e-con.begin(si);
            trials++;
            if(c1!=expected||c2!=expected||c3!=expected) bad++;
        }
    }
    if(bad>0) printf("  %d of %d regions gave the wrong count\n",bad,trials);
    check(bad==0,"particle counts match a brute-force search");
}

// Checks that the cells computed through a subset iterator are the same as
// those computed by looping over the whole container.
void test_compute_3d() {
    test_context="3D cells computed through a subset iterator";
    const int n=200;
    test_rng r(5);
    container_3d con(0,1,0,1,0,1,6,6,6,true,true,true,8);
    for(int i=0;i<n;i++) con.put(i,r.rnd(),r.rnd(),r.rnd());
    std::vector<double> vol(n);
    voronoicell_3d c(con);
    for(container_3d::iterator cli=con.begin();cli<con.end();cli++)
        if(con.compute_cell(c,cli)) vol[con.pid(cli)]=c.volume();
    int bad=0,tot=0;
    double centers[4][3]={{0.01,0.5,0.5},{0.99,0.5,0.5},{1.3,1.6,-0.2},{-0.95,0.02,0.98}};
    for(int s=0;s<4;s++) {
        subset_info_3d si(con);
        si.setup_sphere(centers[s][0],centers[s][1],centers[s][2],0.45,true);
        for(container_3d::iterator_subset it=con.begin(si);it!=con.end(si);++it) {
            tot++;
            if(!con.compute_cell(c,it)||fabs(c.volume()-vol[con.pid(it)])>1e-12) bad++;
        }
    }
    check(tot>0&&bad==0,"volumes match");
}

int main() {
    test_rng r(2024);
    test_3d(r);
    test_2d(r);
    test_compute_3d();
    return test_summary("subset");
}
