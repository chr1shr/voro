// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file unitcell.cc
 * \brief Function implementations for the unitcell class. */

#include <cmath>
#include <limits>
#include <queue>
#include <set>

#include "unitcell.hh"
#include "cell_3d.hh"

namespace voro {

/** The maximum number of passes over the pairs of basis vectors when reducing
 * the lattice basis. */
static const int max_reduce_sweeps=100;

/** The largest integer coefficient allowed in a reduced basis vector, so that
 * the coefficients stay well within the range of exactly representable
 * integers. */
static const double max_reduce_coeff=1073741824.;

/** The maximum number of candidate lattice vectors to consider when completing
 * the unit Voronoi cell. This is only reached for extremely elongated or
 * skewed domains. */
static const double max_unit_voro_candidates=1e7;

/** Returns the dot product of two vectors.
 * \param[in] (u,v) pointers to the two vectors.
 * \return The dot product. */
static inline double dot3(const double *u,const double *v) {
    return u[0]*v[0]+u[1]*v[1]+u[2]*v[2];
}

/** Cuts a cell by the plane associated with a lattice vector, if any vertex
 * of the cell lies beyond the plane by more than the cell's tolerance.
 * Checking this first makes sure that a plane that only touches the cell
 * leaves it exactly as it was.
 * \param[in,out] c the cell to cut.
 * \param[in] (x,y,z) the lattice vector.
 * \param[in] rsq the squared length of the lattice vector.
 * \return True if the cell was cut, false otherwise. */
static bool cell_cut(voronoicell_3d &c,double x,double y,double z,double rsq) {
    for(double *pp=c.pts,*pe=c.pts+3*c.p;pp<pe;pp+=3)
        if(x*pp[0]+y*pp[1]+z*pp[2]-rsq>c.tol) {
            c.plane(x,y,z,rsq);
            return true;
        }
    return false;
}

/** Computes the half-widths of the smallest box centered on the origin that
 * contains a cell. The vertex positions in the cell are stored at twice their
 * actual values, and this is corrected for.
 * \param[in] c the cell to consider.
 * \param[out] (hx,hy,hz) the half-widths of the box. */
static void cell_bounds(voronoicell_3d &c,double &hx,double &hy,double &hz) {
    hx=hy=hz=0;
    for(double *pp=c.pts,*pe=c.pts+3*c.p;pp<pe;pp+=3) {
        if(fabs(pp[0])>hx) hx=fabs(pp[0]);
        if(fabs(pp[1])>hy) hy=fabs(pp[1]);
        if(fabs(pp[2])>hz) hz=fabs(pp[2]);
    }
    hx*=0.5;hy*=0.5;hz*=0.5;
}

/** Initializes the unit cell class for a particular non-orthogonal periodic
 * geometry, corresponding to a parallelepiped with sides given by three
 * vectors. The class constructs the unit Voronoi cell corresponding to this
 * geometry.
 * \param[in] (bx_) The x coordinate of the first unit vector.
 * \param[in] (bxy_,by_) The x and y coordinates of the second unit vector.
 * \param[in] (bxz_,byz_,bz_) The x, y, and z coordinates of the third unit
 *                            vector. */
unitcell::unitcell(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_)
    : bx(bx_), bxy(bxy_), by(by_), bxz(bxz_), byz(byz_), bz(bz_),
    unit_voro(max_unit_voro_shells*max_unit_voro_shells*4*(bx*bx+by*by+bz*bz)) {
    int i,j,l=1;

    // Check that the vectors are finite, and that the domain has a positive
    // size in each direction. The comparisons are written so that they also
    // fail for NaN.
    const double big=std::numeric_limits<double>::max();
    if(!(bx>0&&bx<=big&&by>0&&by<=big&&bz>0&&bz<=big&&fabs(bxy)<=big&&fabs(bxz)<=big&&fabs(byz)<=big))
        voro_fatal_error("The periodic domain vectors must be finite, and bx, by, and bz must be positive",VOROPP_MEMORY_ERROR);

    // Find a short basis for the lattice of periodic images, and use it to
    // find a box that is known to contain the unit Voronoi cell
    reduce_basis();
    double px,py,pz;
    reduced_bounds(px,py,pz);

    // Initialize the Voronoi cell to be a very large rectangular box. If
    // needed, the box is enlarged so that it contains the unit Voronoi cell
    // with a wide margin.
    double ucx=max_unit_voro_shells*bx,ucy=max_unit_voro_shells*by,ucz=max_unit_voro_shells*bz;
    if(ucx<2*px) ucx=2*px;
    if(ucy<2*py) ucy=2*py;
    if(ucz<2*pz) ucz=2*pz;
    unit_voro.init(-ucx,ucx,-ucy,ucy,-ucz,ucz);

    // Repeatedly cut the cell by shells of periodic image particles, until a
    // shell is found that does not cut the cell. For a skewed domain this can
    // stop too early, since a later shell may still contain image particles
    // that cut the cell, so the cell is completed afterwards.
    while(l<2*max_unit_voro_shells&&unit_voro_intersect(l)) {
        unit_voro_apply(l,0,0);
        for(i=1;i<l;i++) {
            unit_voro_apply(l,i,0);
            unit_voro_apply(-l,i,0);
        }
        for(i=-l;i<=l;i++) unit_voro_apply(i,l,0);
        for(i=1;i<l;i++) for(j=-l+1;j<=l;j++) {
            unit_voro_apply(l,j,i);
            unit_voro_apply(-j,l,i);
            unit_voro_apply(-l,-j,i);
            unit_voro_apply(j,-l,i);
        }
        for(i=-l;i<=l;i++) for(j=-l;j<=l;j++) unit_voro_apply(i,j,l);
        l++;
    }
    unit_voro_complete();

    // Calculate a bound on the maximum y and z coordinates that could possibly
    // cut the cell. This is based upon a geometric result that particles with
    // z>l can't cut a cell lying within the paraboloid
    // z<=(l*l-x*x-y*y)/(2*l). It is always a tighter bound than the one based
    // on computing the maximum radius of a Voronoi cell vertex.
    max_uv_y=max_uv_z=0;
    double y,z,q,*pts=unit_voro.pts,*pp=pts;
    while(pp<pts+3*unit_voro.p) {
        q=*(pp++);y=*(pp++);z=*(pp++);q=sqrt(q*q+y*y+z*z);
        if(y+q>max_uv_y) max_uv_y=y+q;
        if(z+q>max_uv_z) max_uv_z=z+q;
    }
    max_uv_z*=0.5;
    max_uv_y*=0.5;
}

/** Finds a short basis for the lattice of periodic images. First, integer
 * multiples of earlier domain vectors are added to later ones, giving a
 * triangular basis (bx,0,0), (sxy,by,0), and (sxz,syz,bz) for the same
 * lattice, where |sxy| and |sxz| are at most bx/2, and |syz| is at most by/2.
 * Then the basis is shortened further, by repeatedly subtracting the nearest
 * integer multiple of one vector from another whenever this makes it shorter.
 * The short vectors are stored in rc by their integer coefficients with
 * respect to the triangular basis, so that every lattice vector is computed in
 * the same way. */
void unitcell::reduce_basis() {
    double m=floor(byz/by+0.5),t,v[9],nc[3],nv[3];
    int a,b,q,sweep;
    sxy=bxy-bx*floor(bxy/bx+0.5);
    syz=byz-m*by;
    t=bxz-m*sxy;
    sxz=t-bx*floor(t/bx+0.5);

    // Start from the triangular basis, and shorten the vectors
    for(a=0;a<9;a++) rc[a]=a%4==0?1:0;
    for(a=0;a<3;a++) lattice_vector(rc+3*a,v+3*a);
    for(sweep=0;sweep<max_reduce_sweeps;sweep++) {
        bool changed=false;
        for(a=0;a<3;a++) for(b=0;b<3;b++) if(a!=b) {
            double *va=v+3*a,*vb=v+3*b,mu=floor(dot3(va,vb)/dot3(vb,vb)+0.5);
            if(mu==0) continue;
            for(q=0;q<3;q++) nc[q]=rc[3*a+q]-mu*rc[3*b+q];
            if(fabs(nc[0])>max_reduce_coeff||fabs(nc[1])>max_reduce_coeff||fabs(nc[2])>max_reduce_coeff) continue;
            lattice_vector(nc,nv);
            if(dot3(nv,nv)<dot3(va,va)*(1-1e-12)) {
                for(q=0;q<3;q++) {rc[3*a+q]=nc[q];va[q]=nv[q];}
                changed=true;
            }
        }
        if(!changed) break;
    }
}

/** Computes a lattice vector from its integer coefficients with respect to the
 * triangular basis (bx,0,0), (sxy,by,0), and (sxz,syz,bz).
 * \param[in] c a pointer to the three coefficients.
 * \param[out] v a pointer to the three components of the lattice vector. */
inline void unitcell::lattice_vector(const double *c,double *v) {
    v[0]=c[0]*bx+c[1]*sxy+c[2]*sxz;
    v[1]=c[1]*by+c[2]*syz;
    v[2]=c[2]*bz;
}

/** Cuts a cell by the planes from the 26 combinations of the short basis
 * vectors with coefficients -1, 0, and 1. For a well-shortened basis, these
 * planes usually give the unit Voronoi cell exactly.
 * \param[in,out] c the cell to cut. */
void unitcell::cut_reduced(voronoicell_3d &c) {
    double cf[3],v[3];
    for(int i=-1;i<=1;i++) for(int j=-1;j<=1;j++) for(int k=-1;k<=1;k++) if(i!=0||j!=0||k!=0) {
        for(int q=0;q<3;q++) cf[q]=i*rc[q]+j*rc[3+q]+k*rc[6+q];
        lattice_vector(cf,v);
        cell_cut(c,v[0],v[1],v[2],dot3(v,v));
    }
}

/** Computes the half-widths of a box that contains the unit Voronoi cell.
 * Every point is within (|r1|+|r2|+|r3|)/2 of a lattice point, where r1, r2,
 * and r3 are the short basis vectors, so the unit Voronoi cell lies inside a
 * cube of this half-width. The routine cuts a cube of twice this size by the
 * planes from the short basis vectors, and returns the bounding box of the
 * result.
 * \param[out] (px,py,pz) the half-widths of the box. */
void unitcell::reduced_bounds(double &px,double &py,double &pz) {
    double v[3],l=0;
    for(int a=0;a<3;a++) {lattice_vector(rc+3*a,v);l+=sqrt(dot3(v,v));}
    voronoicell_3d c(4*l*l);
    c.init(-l,l,-l,l,-l,l);
    cut_reduced(c);
    cell_bounds(c,px,py,pz);
}

/** Completes the computation of the unit Voronoi cell, by cutting it with
 * every lattice vector that could possibly cut it. The cell is first cut by
 * the planes from the short basis vectors. Then, since the cell is symmetric
 * about the origin, it lies inside a box [-hx,hx]x[-hy,hy]x[-hz,hz]. A lattice
 * vector w can only cut the cell if w.v>|w|^2/2 for some point v in the cell,
 * and since w.v is at most |wx|hx+|wy|hy+|wz|hz, this requires that
 * (|wx|-hx)^2+(|wy|-hy)^2+(|wz|-hz)^2<hx^2+hy^2+hz^2. The routine loops over
 * all lattice vectors that satisfy this, using the triangular basis to find
 * the range of each coefficient in turn. If the cell already has its final
 * shape, then none of the cuts change it. */
void unitcell::unit_voro_complete() {
    cut_reduced(unit_voro);
    double hx,hy,hz;
    cell_bounds(unit_voro,hx,hy,hz);
    const double hsq=(hx*hx+hy*hy+hz*hz)*(1+1e-8),h=sqrt(hsq);
    double mrs=unit_voro.max_radius_squared(),cand=0,c[3],v[3];

    // Loop over the third coefficient
    double kb=(hz+h)/bz;
    if(kb>max_unit_voro_candidates) voro_fatal_error("Periodic cell computation failed; the domain is too skewed or elongated",VOROPP_MEMORY_ERROR);
    for(c[2]=-floor(kb);c[2]<=kb;c[2]++) {
        double dz=fabs(c[2]*bz)-hz,rz=hsq-dz*dz;
        if(rz<=0) continue;
        rz=sqrt(rz);

        // Loop over the second coefficient
        double off=c[2]*syz,jlo=ceil((-hy-rz-off)/by),jhi=floor((hy+rz-off)/by);
        cand+=jhi-jlo+1;
        if(cand>max_unit_voro_candidates) voro_fatal_error("Periodic cell computation failed; the domain is too skewed or elongated",VOROPP_MEMORY_ERROR);
        for(c[1]=jlo;c[1]<=jhi;c[1]++) {
            double dy=fabs(c[1]*by+off)-hy,ry=rz*rz-dy*dy;
            if(ry<=0) continue;
            ry=sqrt(ry);

            // Loop over the first coefficient, and cut the cell with each
            // lattice vector that could cut it
            double offx=c[1]*sxy+c[2]*sxz,ilo=ceil((-hx-ry-offx)/bx),ihi=floor((hx+ry-offx)/bx);
            cand+=ihi-ilo+1;
            if(cand>max_unit_voro_candidates) voro_fatal_error("Periodic cell computation failed; the domain is too skewed or elongated",VOROPP_MEMORY_ERROR);
            for(c[0]=ilo;c[0]<=ihi;c[0]++) {
                if(c[0]==0&&c[1]==0&&c[2]==0) continue;
                lattice_vector(c,v);

                // Skip vectors that are too long to cut the cell. The vertex
                // positions are stored at twice their values, so mrs is four
                // times the squared distance to the farthest vertex.
                double rsq=dot3(v,v);
                if(rsq>=mrs) continue;
                if(cell_cut(unit_voro,v[0],v[1],v[2],rsq)) mrs=unit_voro.max_radius_squared();
            }
        }
    }
}

/** Applies a pair of opposing plane cuts from a periodic image point to the
 * unit Voronoi cell.
 * \param[in] (i,j,k) the index of the periodic image to consider. */
inline void unitcell::unit_voro_apply(int i,int j,int k) {
    double x=i*bx+j*bxy+k*bxz,y=j*by+k*byz,z=k*bz;
    unit_voro.plane(x,y,z);
    unit_voro.plane(-x,-y,-z);
}

/** Cuts a cell to the slab where a lattice coordinate n.x lies between d-1/2
 * and d+1/2, by applying two plane cuts. The normal vector n is rescaled to a
 * given length first, so that the cell's tolerance, which is set for that
 * length scale, is applied in the same way to every plane.
 * \param[in,out] c the cell to cut.
 * \param[in] (nx,ny,nz) the vector n.
 * \param[in] d the center of the slab.
 * \param[in] l the length to rescale n to.
 * \return False if the cell was removed entirely, true otherwise. */
static bool image_cut(voronoicell_3d &c,double nx,double ny,double nz,double d,double l) {
    double f=l/sqrt(nx*nx+ny*ny+nz*nz);
    nx*=f;ny*=f;nz*=f;
    return c.plane(nx,ny,nz,f*(2*d+1))&&c.plane(-nx,-ny,-nz,f*(1-2*d));
}

/** Calculates whether the unit Voronoi cell intersects a given periodic image
 * of the domain.
 * \param[in] (dx,dy,dz) the displacement of the periodic image.
 * \param[out] vol the proportion of the unit cell volume within this image,
 *                 only computed in the case that the two intersect.
 * \return True if they intersect, false otherwise. */
bool unitcell::intersects_image(double dx,double dy,double dz,double &vol) {
    const double bxinv=1/bx,byinv=1/by,bzinv=1/bz,ivol=bxinv*byinv*bzinv;

    // Copy the unit Voronoi cell into a cell whose tolerance is set for the
    // size of the unit Voronoi cell. The tolerance must be set when the cell
    // is created, since the assignment only copies the vertices and edges.
    const double lsq=unit_voro.max_radius_squared();
    voronoicell_3d c(lsq);
    c=unit_voro;

    // Cut the cell to the given periodic image of the domain. Each pair of
    // planes bounds one of the coordinates of the position with respect to
    // the three domain vectors.
    const double l=sqrt(lsq);
    if(!image_cut(c,0,0,bzinv,dz,l)) return false;
    if(!image_cut(c,0,byinv,-byz*byinv*bzinv,dy,l)) return false;
    if(!image_cut(c,bxinv,-bxy*bxinv*byinv,(bxy*byz-by*bxz)*ivol,dx,l)) return false;

    // If the image only touches the cell, for example at a corner, then
    // round-off error can leave a tiny piece. Pieces with a volume below the
    // cell's volume tolerance are not counted as an intersection.
    vol=c.volume();
    if(vol<c.tol_cu) return false;
    vol*=ivol;
    return true;
}

/** \brief The index of a periodic image of the domain, which can be stored in
 * a std::set. */
struct unitcell_image {
    /** The index of the image. */
    int i,j,k;
    /** Initializes the index.
     * \param[in] (i_,j_,k_) the index. */
    unitcell_image(int i_,int j_,int k_) : i(i_), j(j_), k(k_) {}
    /** Compares two indices in lexicographic order.
     * \param[in] o the index to compare with.
     * \return True if this index comes first, false otherwise. */
    inline bool operator<(const unitcell_image &o) const {
        return k<o.k||(k==o.k&&(j<o.j||(j==o.j&&i<o.i)));
    }
};

/** Adds a periodic image to a queue, if it has not been added before.
 * \param[in,out] q the queue, holding each image as three integers.
 * \param[in,out] seen the set of images that have been added to the queue.
 * \param[in] (i,j,k) the index of the image. */
static inline void queue_image(std::queue<int> &q,std::set<unitcell_image> &seen,int i,int j,int k) {
    if(seen.insert(unitcell_image(i,j,k)).second) {q.push(i);q.push(j);q.push(k);}
}

/** Computes a list of periodic domain images that intersect the unit Voronoi
 * cell. The images are found by a breadth-first search, starting from the
 * (0,0,0) image and moving to neighboring images, so that only the images that
 * intersect the cell and their neighbors are tested.
 * \param[out] vi a vector containing triplets (i,j,k) corresponding to domain
 *                images that intersect the unit Voronoi cell, when it is
 *                centered in the middle of the primary domain.
 * \param[out] vd a vector containing the fraction of the Voronoi cell volume
 *                within each corresponding image listed in vi. */
void unitcell::images(std::vector<int> &vi,std::vector<double> &vd) {
    int i,j,k;
    double vol;
    std::set<unitcell_image> seen;

    // Set up the queue and add (0,0,0) image to it
    std::queue<int> q;
    queue_image(q,seen,0,0,0);

    while(!q.empty()) {

        // Read the next entry on the queue
        i=q.front();q.pop();
        j=q.front();q.pop();
        k=q.front();q.pop();

        // Check intersection of this image
        if(intersects_image(i,j,k,vol)) {

            // Add this entry to the output vectors
            vi.push_back(i);
            vi.push_back(j);
            vi.push_back(k);
            vd.push_back(vol);

            // Add neighbors to the queue if they have not been tested
            queue_image(q,seen,i,j,k-1);
            queue_image(q,seen,i,j-1,k);
            queue_image(q,seen,i-1,j,k);
            queue_image(q,seen,i+1,j,k);
            queue_image(q,seen,i,j+1,k);
            queue_image(q,seen,i,j,k+1);
        }
    }
}

/** Tests to see if a shell of periodic images could possibly cut the periodic
 * unit cell.
 * \param[in] l the index of the shell to consider.
 * \return True if a point in the shell cuts the cell, false otherwise. */
bool unitcell::unit_voro_intersect(int l) {
    int i,j;
    if(unit_voro_test(l,0,0)) return true;
    for(i=1;i<l;i++) {
        if(unit_voro_test(l,i,0)) return true;
        if(unit_voro_test(-l,i,0)) return true;
    }
    for(i=-l;i<=l;i++) if(unit_voro_test(i,l,0)) return true;
    for(i=1;i<l;i++) for(j=-l+1;j<=l;j++) {
        if(unit_voro_test(l,j,i)) return true;
        if(unit_voro_test(-j,l,i)) return true;
        if(unit_voro_test(-l,-j,i)) return true;
        if(unit_voro_test(j,-l,i)) return true;
    }
    for(i=-l;i<=l;i++) for(j=-l;j<=l;j++) if(unit_voro_test(i,j,l)) return true;
    return false;
}

/** Tests to see if a plane cut from a particular periodic image will cut the
 * unit Voronoi cell.
 * \param[in] (i,j,k) the index of the periodic image to consider.
 * \return True if the image cuts the cell, false otherwise. */
inline bool unitcell::unit_voro_test(int i,int j,int k) {
    double x=i*bx+j*bxy+k*bxz,y=j*by+k*byz,z=k*bz;
    double rsq=x*x+y*y+z*z;
    return unit_voro.plane_intersects(x,y,z,rsq);
}

/** Draws the periodic domain in gnuplot format.
 * \param[in] fp the file handle to write to. */
void unitcell::draw_domain_gnuplot(FILE *fp) {
    fprintf(fp,"0 0 0\n%g 0 0\n%g %g 0\n%g %g 0\n",bx,bx+bxy,by,bxy,by);
    fprintf(fp,"%g %g %g\n%g %g %g\n%g %g %g\n%g %g %g\n",bxy+bxz,by+byz,bz,bx+bxy+bxz,by+byz,bz,bx+bxz,byz,bz,bxz,byz,bz);
    fprintf(fp,"0 0 0\n%g %g 0\n\n%g %g %g\n%g %g %g\n\n",bxy,by,bxz,byz,bz,bxy+bxz,by+byz,bz);
    fprintf(fp,"%g 0 0\n%g %g %g\n\n%g %g 0\n%g %g %g\n\n",bx,bx+bxz,byz,bz,bx+bxy,by,bx+bxy+bxz,by+byz,bz);
}

/** Draws the periodic domain in POV-Ray format.
 * \param[in] fp the file handle to write to. */
void unitcell::draw_domain_pov(FILE *fp) {
    fprintf(fp,"cylinder{<0,0,0>,<%g,0,0>,rr}\n"
           "cylinder{<%g,%g,0>,<%g,%g,0>,rr}\n",bx,bxy,by,bx+bxy,by);
    fprintf(fp,"cylinder{<%g,%g,%g>,<%g,%g,%g>,rr}\n"
           "cylinder{<%g,%g,%g>,<%g,%g,%g>,rr}\n",bxz,byz,bz,bx+bxz,byz,bz,bxy+bxz,by+byz,bz,bx+bxy+bxz,by+byz,bz);
    fprintf(fp,"cylinder{<0,0,0>,<%g,%g,0>,rr}\n"
           "cylinder{<%g,0,0>,<%g,%g,0>,rr}\n",bxy,by,bx,bx+bxy,by);
    fprintf(fp,"cylinder{<%g,%g,%g>,<%g,%g,%g>,rr}\n"
           "cylinder{<%g,%g,%g>,<%g,%g,%g>,rr}\n",bxz,byz,bz,bxy+bxz,by+byz,bz,bx+bxz,byz,bz,bx+bxy+bxz,by+byz,bz);
    fprintf(fp,"cylinder{<0,0,0>,<%g,%g,%g>,rr}\n"
           "cylinder{<%g,0,0>,<%g,%g,%g>,rr}\n",bxz,byz,bz,bx,bx+bxz,byz,bz);
    fprintf(fp,"cylinder{<%g,%g,0>,<%g,%g,%g>,rr}\n"
           "cylinder{<%g,%g,0>,<%g,%g,%g>,rr}\n",bxy,by,bxy+bxz,by+byz,bz,bx+bxy,by,bx+bxy+bxz,by+byz,bz);
    fprintf(fp,"sphere{<0,0,0>,rr}\nsphere{<%g,0,0>,rr}\n"
           "sphere{<%g,%g,0>,rr}\nsphere{<%g,%g,0>,rr}\n",bx,bxy,by,bx+bxy,by);
    fprintf(fp,"sphere{<%g,%g,%g>,rr}\nsphere{<%g,%g,%g>,rr}\n"
           "sphere{<%g,%g,%g>,rr}\nsphere{<%g,%g,%g>,rr}\n",bxz,byz,bz,bx+bxz,byz,bz,bxy+bxz,by+byz,bz,bx+bxy+bxz,by+byz,bz);
}

}
