// Voro++,a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include "iter_3d.hh"

namespace voro {

/** Initializes the iterator, setting it to point at the first particle in the
 * container. If the container is empty, then the iterator points
 * one-past-the-end, defined as (nxyz,0).
 * \param[in] co_ a pointer to the particle count array.
 * \param[in] _nxyz the total number of blocks. */
container_base_3d::iterator::iterator(int* co_,int _nxyz) : co(co_), nxyz(_nxyz) {
    int ijk=0;
    while(ijk<nxyz&&co[ijk]==0) ijk++;
    ptr.set(ijk,0);
}

/** Moves a particle position forward by a given number of particles. If this
 * goes past the last particle, then the position is set to one-past-the-end,
 * defined as (nxyz,0). The particle count array is never read outside its
 * bounds.
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_base_3d::iterator::advance(int &ijk_,int &q_,int n) const {
    q_+=n;
    while(ijk_<nxyz&&q_>=co[ijk_]) {q_-=co[ijk_];ijk_++;}
    if(ijk_>=nxyz) {ijk_=nxyz;q_=0;}
}

/** Moves a particle position backward by a given number of particles. If
 * this goes before the first particle, then the position is set to
 * one-before-the-start, defined as (0,-1).
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_base_3d::iterator::retreat(int &ijk_,int &q_,int n) const {
    q_-=n;
    while(q_<0&&ijk_>0) {ijk_--;q_+=co[ijk_];}
    if(q_<0) {ijk_=0;q_=-1;}
}

/** Increments the iterator by one element. */
container_base_3d::iterator& container_base_3d::iterator::operator++() {
    advance(ptr.ijk,ptr.q,1);
    return *this;
}

/** Increments the iterator by one element. */
container_base_3d::iterator container_base_3d::iterator::operator++(int) {
    iterator tmp(*this);
    advance(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator& container_base_3d::iterator::operator--() {
    retreat(ptr.ijk,ptr.q,1);
    return *this;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator container_base_3d::iterator::operator--(int) {
    iterator tmp(*this);
    retreat(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Calculates the number of elements between this iterator and another.
 * \param[in] rhs a reference to another iterator. */
container_base_3d::iterator::difference_type container_base_3d::iterator::operator-(const iterator& rhs) const {
    if(ptr.ijk==rhs.ptr.ijk) return ptr.q-rhs.ptr.q;
    bool negative=ptr.ijk<rhs.ptr.ijk;
    const c_info &lo=negative?ptr:rhs.ptr,&hi=negative?rhs.ptr:ptr;

    // Count the particles from lo to the end of its block, the particles in
    // the blocks in between, and the particles in hi's block before hi
    difference_type diff=co[lo.ijk]-lo.q+hi.q;
    for(int ijk_=lo.ijk+1;ijk_<hi.ijk;ijk_++) diff+=co[ijk_];
    return negative?-diff:diff;
}

/** Increments the iterator.
 * \param[in] incre the number of elements to increment by. */
container_base_3d::iterator& container_base_3d::iterator::operator+=(const difference_type& incre) {
    if(incre>=0) advance(ptr.ijk,ptr.q,incre);
    else retreat(ptr.ijk,ptr.q,-incre);
    return *this;
}

/** Decrements the iterator.
 * \param[in] decre the number of elements to decrement by. */
container_base_3d::iterator& container_base_3d::iterator::operator-=(const difference_type& decre) {
    if(decre>=0) retreat(ptr.ijk,ptr.q,decre);
    else advance(ptr.ijk,ptr.q,-decre);
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_3d::iterator::operator[](const difference_type& incre) const {
    c_info ci(ptr);
    if(incre>=0) advance(ci.ijk,ci.q,incre);
    else retreat(ci.ijk,ci.q,-incre);
    return ci;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_3d::iterator container_base_3d::begin() {return iterator(co,nxyz);}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_3d::iterator container_base_3d::end() {
    c_info ci(nxyz,0);
    return iterator(co,ci,nxyz);
}

/** Sets up the class constants to loop over all particles inside a sphere.
 * \param[in] (vx,vy,vz) the center of the sphere.
 * \param[in] r the radius of the sphere.
 * \param[in] bounds_test whether to do detailed bounds checking. If this is
 *                        false then the class will loop over all particles in
 *                        blocks that overlap the given sphere. If it is true,
 *                        the particle will only loop over the particles which
 *                        actually lie within the sphere. If the sphere is not
 *                        given by finite numbers, or is so large or so far
 *                        away that its block indices would not fit in an
 *                        int, then the loop covers no particles. */
void subset_info_3d::setup_sphere(double vx,double vy,double vz,double r,bool bounds_test) {
    double xlo=(vx-ax-r)*xsp,xhi=(vx-ax+r)*xsp,ylo=(vy-ay-r)*ysp,yhi=(vy-ay+r)*ysp,
           zlo=(vz-az-r)*zsp,zhi=(vz-az+r)*zsp;
    if(!range_ok(xlo,xhi)||!range_ok(ylo,yhi)||!range_ok(zlo,zhi)) {setup_empty();return;}
    if(bounds_test) {mode=sphere;v0=vx;v1=vy;v2=vz;v3=r*r;} else mode=no_check;
    ai=step_int(xlo);bi=step_int(xhi);
    aj=step_int(ylo);bj=step_int(yhi);
    ak=step_int(zlo);bk=step_int(zhi);
    setup_common();
}

/** Initializes the class to loop over all particles in a rectangular box.
 * \param[in] (xmin,xmax) the minimum and maximum x coordinates of the box.
 * \param[in] (ymin,ymax) the minimum and maximum y coordinates of the box.
 * \param[in] (zmin,zmax) the minimum and maximum z coordinates of the box.
 * \param[in] bounds_test whether to do detailed bounds checking. If this is
 *                        false then the class will loop over all particles in
 *                        blocks that overlap the given box. If it is true, the
 *                        particle will only loop over the particles which
 *                        actually lie within the box. */
void subset_info_3d::setup_box(double xmin,double xmax,double ymin,double ymax,double zmin,double zmax,bool bounds_test) {
    double xlo=(xmin-ax)*xsp,xhi=(xmax-ax)*xsp,ylo=(ymin-ay)*ysp,yhi=(ymax-ay)*ysp,
           zlo=(zmin-az)*zsp,zhi=(zmax-az)*zsp;
    if(!range_ok(xlo,xhi)||!range_ok(ylo,yhi)||!range_ok(zlo,zhi)) {setup_empty();return;}
    if(bounds_test) {mode=box;v0=xmin;v1=xmax;v2=ymin;v3=ymax;v4=zmin;v5=zmax;} else mode=no_check;
    ai=step_int(xlo);bi=step_int(xhi);
    aj=step_int(ylo);bj=step_int(yhi);
    ak=step_int(zlo);bk=step_int(zhi);
    setup_common();
}

/** Sets up the class constants for a loop that covers no particles. It scans
 * the first block with a box test that no particle can pass. This is used
 * when the region given to setup_sphere or setup_box is invalid. */
void subset_info_3d::setup_empty() {
    mode=box;v0=v2=v4=1;v1=v3=v5=0;
    ai=bi=aj=bj=ak=bk=0;
    setup_common();
}

/** Sets up all of the common constants used for the loop. */
void subset_info_3d::setup_common() {

    // For any non-periodic directions, truncate the block ranges so that they
    // lie within the container grid
    if(!x_prd) {
            if(ai<0) {ai=0;if(bi<0) bi=0;}
            if(bi>=nx) {bi=nx-1;if(ai>=nx) ai=nx-1;}
    }
    if(!y_prd) {
            if(aj<0) {aj=0;if(bj<0) bj=0;}
            if(bj>=ny) {bj=ny-1;if(aj>=ny) aj=ny-1;}
    }
    if(!z_prd) {
            if(ak<0) {ak=0;if(bk<0) bk=0;}
            if(bk>=nz) {bk=nz-1;if(ak>=nz) ak=nz-1;}
    }

    // Set (di,dj,dk) to be the initial block in the main container grid to
    // consider (taking into account wrapping from periodicity). Set
    // (apx,apy,apz) to be the periodic displacement vector to apply for this
    // initial block.
    di=step_mod(ai,nx);
    apx=step_div(ai,nx)*sx;
    dj=step_mod(aj,ny);
    apy=step_div(aj,ny)*sy;
    dk=step_mod(ak,nz);
    apz=step_div(ak,nz)*sz;

    // Compute block increments that are frequently used during the loop
    inc1=di-step_mod(bi,nx);
    inc2=nx*(ny+dj-step_mod(bj,ny))+inc1;
    inc1+=nx;

    // Set (ddi,ddj,ddk) to be the final block in the main container grid to
    // consider, and set (aapx,aapy,aapz) to be the periodic displacement
    // vector to apply for this final block
    ddi=step_mod(bi,nx);
    ddj=step_mod(bj,ny);
    ddk=step_mod(bk,nz);
    aapx=step_div(bi,nx)*sx;
    aapy=step_div(bj,ny)*sy;
    aapz=step_div(bk,nz)*sz;
}

/** Computes whether the current point is out of bounds, relative to the
 * current loop setup.
 * \param[in] ijk_ the current block.
 * \param[in] q_ the index of the particle in the current block.
 * \param[in] (px_,py_,pz_) the periodicity vector.
 * \return True if the point is out of bounds, false otherwise. */
bool container_base_3d::iterator_subset::out_of_bounds() {
    int ijk_=ptr.ijk;
    int q_=ptr.q;
    double *pp=cl_iter->p[ijk_]+cl_iter->ps*q_;
    if(cl_iter->mode==sphere) {
            double fx=*pp+px-cl_iter->v0,fy=pp[1]+py-cl_iter->v1,fz=pp[2]+pz-cl_iter->v2;
            return fx*fx+fy*fy+fz*fz>cl_iter->v3;
    }
    double f=*pp+px;if(f<cl_iter->v0||f>cl_iter->v1) return true;
    f=pp[1]+py;if(f<cl_iter->v2||f>cl_iter->v3) return true;
    f=pp[2]+pz;return f<cl_iter->v4||f>cl_iter->v5;
}

/** Moves to the next block, updating all of the required vectors and indices.
 * \param[in,out] ijk_ the index of the block. */
bool container_base_3d::iterator_subset::next_block() {
    int &ijk_=ptr.ijk;
    if(i<cl_iter->bi) {
        i++;
        if(ci<cl_iter->nx-1) {ci++;ijk_++;}
        else {ci=0;ijk_+=1-cl_iter->nx;px+=cl_iter->sx;}
        return true;
    } else if(j<cl_iter->bj) {
        i=cl_iter->ai;ci=cl_iter->di;px=cl_iter->apx;j++;
        if(cj<cl_iter->ny-1) {cj++;ijk_+=cl_iter->inc1;}
        else {cj=0;ijk_+=cl_iter->inc1-cl_iter->nxy;py+=cl_iter->sy;}
        return true;
    } else if(k<cl_iter->bk) {
        i=cl_iter->ai;ci=cl_iter->di;j=cl_iter->aj;cj=cl_iter->dj;px=cl_iter->apx;py=cl_iter->apy;k++;
        if(ck<cl_iter->nz-1) {ck++;ijk_+=cl_iter->inc2;}
        else {ck=0;ijk_+=cl_iter->inc2-cl_iter->nxyz;pz+=cl_iter->sz;}
        return true;
    }
    else{ //out of range! now already at i=bi,j=bj,k=bk: define the next as one-past-the-end P: (bi,bj,bk, co[bijk])
        return false;
    }
}

/** Moves to the next block, updating all of the required vectors and indices.
 * \param[in,out] ijk_ the index of the block. */
bool container_base_3d::iterator_subset::previous_block() {
    int &ijk_=ptr.ijk;
    if(i>cl_iter->ai) {
        i--;
        if(ci>0) {ci--;ijk_--;} else {ci=cl_iter->nx-1;ijk_+=cl_iter->nx-1;px-=cl_iter->sx;}
        return true;
    } else if(j>cl_iter->aj) {
        i=cl_iter->bi;ci=cl_iter->ddi;px=cl_iter->aapx;j--;
        if(cj>0) {cj--;ijk_-=cl_iter->inc1;} else {cj=cl_iter->ny-1;ijk_+=cl_iter->nxy-cl_iter->inc1;py-=cl_iter->sy;}
        return true;
    } else if(k>cl_iter->ak) {
        i=cl_iter->bi;ci=cl_iter->ddi;px=cl_iter->aapx;
        j=cl_iter->bj;cj=cl_iter->ddj;py=cl_iter->aapy;k--;
        if(ck>0) {ck--;ijk_-=cl_iter->inc2;} else {ck=cl_iter->nz-1;ijk_+=cl_iter->nxyz-cl_iter->inc2;pz-=cl_iter->sz;}
        return true;
    }
    else { //out of range! Already at i=ai, j=aj, k=ak; Define 1-before-the-start M: (ai,aj,ak,-1)
        return false;
    }
}

/** Initializes the iterator, setting it to point at the first particle in the
 * container.
 * \param[in] si_ a pointer to the information about the particle subset to
 *                consider. */
container_base_3d::iterator_subset::iterator_subset(subset_info_3d* si_)
    : cl_iter(si_), i(cl_iter->ai), j(cl_iter->aj), k(cl_iter->ak) {

    ci=cl_iter->step_mod(i,cl_iter->nx);
    cj=cl_iter->step_mod(j,cl_iter->ny);
    ck=cl_iter->step_mod(k,cl_iter->nz);

    px=cl_iter->step_div(i,cl_iter->nx)*cl_iter->sx;
    py=cl_iter->step_div(j,cl_iter->ny)*cl_iter->sy;
    pz=cl_iter->step_div(k,cl_iter->nz)*cl_iter->sz;

    ptr.set(ci+cl_iter->nx*(cj+cl_iter->ny*ck),0);
    int &q_=ptr.q,&ijk_=ptr.ijk;
    bool continue_check_ijk=true;

    while(cl_iter->co[ijk_]==0 && continue_check_ijk) {
        continue_check_ijk=next_block();
    }
    //if(continue_check_ijk==false){ //empty subset grids, point to 1-past-the-end P, defined by (bijk,co[bijk]), here co[bijk]=0
    //    ptr.set(ijk_,0);
    //}
    if(continue_check_ijk==true){ //normal case, find the first particle to point to
        while(cl_iter->mode!=no_check&&out_of_bounds()) {
            q_++;
            while(q_>=cl_iter->co[ijk_]) {
                q_=0;

                // If there are no more blocks to search, then no particle
                // lies within the region. Set the iterator to point past the
                // last particle, so that it equals the end() iterator.
                if(!next_block()) {q_=cl_iter->co[ijk_];return;}
            }
        }
        //ptr.set(ijk_,q_);
    }
}

/** Initializes the iterator.
 * \param[in] si_ a pointer to the information about the particle subset to
 *                consider.
 * \param[in] (ptr_,i_,j_,k_) information about the particle for the iterator
 *                            to point to. */
container_base_3d::iterator_subset::iterator_subset(subset_info_3d* si_,c_info ptr_,int i_,int j_,int k_)
    : ptr(ptr_), cl_iter(si_), i(i_), j(j_), k(k_) {
    ci=cl_iter->step_mod(i,cl_iter->nx);
    cj=cl_iter->step_mod(j,cl_iter->ny);
    ck=cl_iter->step_mod(k,cl_iter->nz);
    px=cl_iter->step_div(i,cl_iter->nx)*cl_iter->sx;
    py=cl_iter->step_div(j,cl_iter->ny)*cl_iter->sy;
    pz=cl_iter->step_div(k,cl_iter->nz)*cl_iter->sz;
}

/** Sets the iterator to equal another.
 * \param[in] other the iterator to copy. */
container_base_3d::iterator_subset& container_base_3d::iterator_subset::operator=(iterator_subset other) {
    cl_iter=other.cl_iter;
    ptr=other.ptr;
    i=other.i;
    j=other.j;
    k=other.k;
    ci=other.ci;
    cj=other.cj;
    ck=other.ck;
    px=other.px;
    py=other.py;
    pz=other.pz;
    return *this;
}

/** Increments the iterator by one element. */
container_base_3d::iterator_subset& container_base_3d::iterator_subset::operator++() {
    return *this+=1;
}

/** Increments the iterator by one element. */
container_base_3d::iterator_subset container_base_3d::iterator_subset::operator++(int) {
    iterator_subset tmp=*this;
    *this+=1;
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator_subset& container_base_3d::iterator_subset::operator--() {
    return *this-=1;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator_subset container_base_3d::iterator_subset::operator--(int) {
    iterator_subset tmp=*this;
    *this-=1;
    return tmp;
}

/** Calculates the difference in the number of elements between two iterators.
 * \param[in] rhs the other iterator to compare to.
 * \return The difference. */
container_base_3d::iterator_subset::difference_type container_base_3d::iterator_subset::operator-(const iterator_subset& rhs) const {
    difference_type diff=0;
    if(*this==rhs) {
        diff=0;
    }
    else if(*this<rhs) {
        iterator_subset tmp(*this);
        while(tmp!=rhs) {
            tmp++;
            diff--;
        }
    }
    else {
        iterator_subset tmp(*this);
        while(tmp!=rhs) {
            tmp--;
            diff++;
        }
    }
    return diff;
}

/** Increments the iterator.
 * \param[in] incre the number of elements to increment by, which may be
 *                  negative. */
container_base_3d::iterator_subset& container_base_3d::iterator_subset::operator+=(const difference_type& incre) {
    if(incre<0) return *this-=-incre;
    int &q_=ptr.q,&ijk_=ptr.ijk,n=incre;
    bool continue_check=true;
    while(n>0 && continue_check) {
        q_++;
        bool continue_check_ijk=true;
        while(q_>=cl_iter->co[ijk_] && continue_check_ijk) {
            q_=0;
            continue_check_ijk=next_block();
        }
        if(continue_check_ijk==false){ //Subset grids have all checked, and no next particle found.
                                       //Now ijk_ is at bijk, we just set q=co[ijk_] to let ptr point to 1-over-the-last P
            continue_check=false;
            q_=cl_iter->co[ijk_];
        }
        else{  //particles exist in the remaining sebset grids, but need to further check if they are within the shape bound
            bool continue_check_ijk_2=true;
            while(continue_check_ijk_2&&cl_iter->mode!=no_check&&out_of_bounds()) {
                q_++;
                while(q_>=cl_iter->co[ijk_] && continue_check_ijk_2) {
                    q_=0;
                    continue_check_ijk_2=next_block();
                }
            }
            if(continue_check_ijk_2==false){//Subset grids have all checked, and no next particle found. They are all out of shape bound
                                       //Now ijk_ is at bijk, we just set q=co[ijk_] to let ptr point to 1-over-the-last P
                continue_check=false;
                q_=cl_iter->co[ijk_];
            }
            else{
                n--; //have found the next particle, decrement the difference
            }
        }
    }
    //ptr.set(ijk_,q_);
    return *this;
}

/** Decrements the iterator.
 * \param[in] decre the number of elements to decrement by, which may be
 *                  negative. */
container_base_3d::iterator_subset& container_base_3d::iterator_subset::operator-=(const difference_type& decre) {
    if(decre<0) return *this+=-decre;
    int &q_=ptr.q,&ijk_=ptr.ijk,n=decre;
    bool continue_check=true;
    while(n>0 && continue_check) {
        q_--;
        bool continue_check_ijk=true;
        while(q_<0 && continue_check_ijk) {
            continue_check_ijk=previous_block();
            q_=cl_iter->co[ijk_]-1;
        }
        if(continue_check_ijk==false){ //Subset grids have all checked, and no previous particle found.
                                       //Now ijk_ is at aijk, q_=-1
            continue_check=false;
            q_=-1;
        }
        else{ //particles exist in the remaining sebset grids, but need to further check if they are within the shape bound
            bool continue_check_ijk_2=true;
            while(continue_check_ijk_2&&cl_iter->mode!=no_check&&out_of_bounds()) {
                q_--;
                while(q_<0&&continue_check_ijk_2) {
                    continue_check_ijk_2=previous_block();
                    q_=cl_iter->co[ijk_]-1;
                }
            }
            if(continue_check_ijk_2==false){//Subset grids have all checked, and no previous particle found. They are all out of shape bound
                                       //Now ijk_ is at aijk, q=-1
                continue_check=false;
                q_=-1;
            }
            else{
                n--; //have found the previous particle, decrement the difference
            }
        }
    }
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_3d::iterator_subset::operator[](const difference_type& incre) const {
    c_info ci;
    iterator_subset tmp(*this);
    if(incre>0){tmp+=incre;}
    else{tmp-=abs(incre);}
    ci.set(tmp.ptr.ijk,tmp.ptr.q);
    return ci;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_3d::iterator_subset container_base_3d::begin(subset_info_3d& si) {
    return iterator_subset(&si);
}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_3d::iterator_subset container_base_3d::end(subset_info_3d& si) {
    //Point to one-past-the-end, defined as (bi,bj,bk,co[bi,bj,bk])
    int i_=si.bi,j_=si.bj,k_=si.bk,
    ijk_=si.ddi+si.nx*(si.ddj+si.ny*si.ddk);
    return iterator_subset(&si,c_info(ijk_,si.co[ijk_]),i_,j_,k_);
}

/** Moves the iterator to a given position in the particle ordering. If the
 * position is past the last particle, then the iterator is set to
 * one-past-the-end, defined as (nxyz,0). If the position is before the first
 * particle, then it is set to one-before-the-start, defined as (0,-1).
 * \param[in] n the position in the ordering. */
void container_base_3d::iterator_order::set_position(int n) {
    if(n>=pn_upper_bound) {ptr_n=pn_upper_bound;ptr.set(nxyz,0);}
    else if(n<0) {ptr_n=-1;ptr.set(0,-1);}
    else {ptr_n=n;ptr.set(cp_iter[2*n],cp_iter[2*n+1]);}
}

/** Increments the iterator by one element. */
container_base_3d::iterator_order& container_base_3d::iterator_order::operator++() {
    set_position(ptr_n+1);
    return *this;
}

/** Increments the iterator by one element. */
container_base_3d::iterator_order container_base_3d::iterator_order::operator++(int) {
    iterator_order tmp(*this);
    set_position(ptr_n+1);
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator_order& container_base_3d::iterator_order::operator--() {
    set_position(ptr_n-1);
    return *this;
}

/** Decrements the iterator by one element. */
container_base_3d::iterator_order container_base_3d::iterator_order::operator--(int) {
    iterator_order tmp(*this);
    set_position(ptr_n-1);
    return tmp;
}

/** Calculates the number of elements between this iterator and another.
 * \param[in] rhs a reference to another iterator. */
container_base_3d::iterator_order::difference_type container_base_3d::iterator_order::operator-(const iterator_order& rhs) const {
    return ptr_n-rhs.ptr_n;
}

/** Increments the iterator.
 * \param[in] incre the number of elements to increment by, which may be
 *                  negative. */
container_base_3d::iterator_order& container_base_3d::iterator_order::operator+=(const difference_type& incre) {
    set_position(ptr_n+incre);
    return *this;
}

/** Decrements the iterator.
 * \param[in] decre the number of elements to decrement by, which may be
 *                  negative. */
container_base_3d::iterator_order& container_base_3d::iterator_order::operator-=(const difference_type& decre) {
    set_position(ptr_n-decre);
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_3d::iterator_order::operator[](const difference_type& incre) const {
    iterator_order tmp(*this);
    tmp.set_position(ptr_n+incre);
    return tmp.ptr;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_3d::iterator_order container_base_3d::begin(particle_order &vo) {
    return iterator_order(vo,nxyz);
}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_3d::iterator_order container_base_3d::end(particle_order &vo) {
    int ptr_n_=(vo.op-vo.o)/2;
    return iterator_order(vo,ptr_n_,nxyz);
}

//--------------------------iterator triclinic---------------------

/** Initializes the iterator, setting it to point at the first particle in the
 * primary domain of a triclinic container. If the container is empty, then
 * the iterator points one-past-the-end.
 * \param[in] co_ a pointer to the particle count array.
 * \param[in] nx_ the number of blocks in the x direction.
 * \param[in] oy_ the total number of blocks in the y direction, including
 *                image blocks.
 * \param[in] (ey_,wy_) the lower (inclusive) and upper (exclusive) y indices
 *                      of the primary domain.
 * \param[in] wz_ the upper (exclusive) z index of the primary domain.
 * \param[in] ez_ the lower (inclusive) z index of the primary domain. */
container_triclinic_base::iterator::iterator(int *co_,int nx_,int oy_,int ey_,int wy_,int wz_,int ez_)
    : ptr(nx_*(ey_+oy_*ez_),0), co_iter(co_), nxoy(nx_*oy_), nxey(nx_*ey_),
    nxwy(nx_*wy_), ijk0(ptr.ijk), inc2(2*nx_*ey_+1), ijk_end(nx_*(wy_+oy_*(wz_-1))) {
    advance(ptr.ijk,ptr.q,0);
}

/** Initializes the iterator, setting it to point at a given particle.
 * \param[in] co_ a pointer to the particle count array.
 * \param[in] nx_ the number of blocks in the x direction.
 * \param[in] oy_ the total number of blocks in the y direction, including
 *                image blocks.
 * \param[in] (ey_,wy_) the lower (inclusive) and upper (exclusive) y indices
 *                      of the primary domain.
 * \param[in] wz_ the upper (exclusive) z index of the primary domain.
 * \param[in] ez_ the lower (inclusive) z index of the primary domain.
 * \param[in] ptr_ the particle to point to. */
container_triclinic_base::iterator::iterator(int *co_,int nx_,int oy_,int ey_,int wy_,int wz_,int ez_,c_info ptr_)
    : ptr(ptr_), co_iter(co_), nxoy(nx_*oy_), nxey(nx_*ey_), nxwy(nx_*wy_),
    ijk0(nx_*(ey_+oy_*ez_)), inc2(2*nx_*ey_+1), ijk_end(nx_*(wy_+oy_*(wz_-1))) {}

/** Moves a particle position forward by a given number of particles, visiting
 * only the primary blocks. If this goes past the last particle, then the
 * position is set to one-past-the-end, defined as (ijk_end,0). The particle
 * count array is only read for primary blocks.
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_triclinic_base::iterator::advance(int &ijk_,int &q_,int n) const {
    q_+=n;
    while(ijk_<ijk_end&&q_>=co_iter[ijk_]) {q_-=co_iter[ijk_];ijk_=next_block(ijk_);}
    if(ijk_>=ijk_end) {ijk_=ijk_end;q_=0;}
}

/** Moves a particle position backward by a given number of particles,
 * visiting only the primary blocks. If this goes before the first particle,
 * then the position is set to one-before-the-start, defined as (ijk0,-1).
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_triclinic_base::iterator::retreat(int &ijk_,int &q_,int n) const {
    q_-=n;
    while(q_<0&&ijk_>ijk0) {ijk_=prev_block(ijk_);q_+=co_iter[ijk_];}
    if(q_<0) {ijk_=ijk0;q_=-1;}
}

/** Increments the iterator by one element. */
container_triclinic_base::iterator& container_triclinic_base::iterator::operator++() {
    advance(ptr.ijk,ptr.q,1);
    return *this;
}

/** Increments the iterator by one element. */
container_triclinic_base::iterator container_triclinic_base::iterator::operator++(int) {
    iterator tmp(*this);
    advance(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Decrements the iterator by one element. */
container_triclinic_base::iterator& container_triclinic_base::iterator::operator--() {
    retreat(ptr.ijk,ptr.q,1);
    return *this;
}

/** Decrements the iterator by one element. */
container_triclinic_base::iterator container_triclinic_base::iterator::operator--(int) {
    iterator tmp(*this);
    retreat(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Calculates the number of elements between this iterator and another. Only
 * particles in the primary blocks are counted, so that end()-begin() is the
 * number of particles in the container.
 * \param[in] rhs a reference to another iterator. */
container_triclinic_base::iterator::difference_type container_triclinic_base::iterator::operator-(const iterator& rhs) const {
    if(ptr.ijk==rhs.ptr.ijk) return ptr.q-rhs.ptr.q;
    bool negative=ptr.ijk<rhs.ptr.ijk;
    const c_info &lo=negative?ptr:rhs.ptr,&hi=negative?rhs.ptr:ptr;

    // Count the particles from lo to the end of its block, the particles in
    // the primary blocks in between, and the particles in hi's block before
    // hi
    difference_type diff=co_iter[lo.ijk]-lo.q+hi.q;
    for(int ijk_=next_block(lo.ijk);ijk_<hi.ijk;ijk_=next_block(ijk_)) diff+=co_iter[ijk_];
    return negative?-diff:diff;
}

/** Increments the iterator.
 * \param[in] incre the number of elements to increment by, which may be
 *                  negative. */
container_triclinic_base::iterator& container_triclinic_base::iterator::operator+=(const difference_type& incre) {
    if(incre>=0) advance(ptr.ijk,ptr.q,incre);
    else retreat(ptr.ijk,ptr.q,-incre);
    return *this;
}

/** Decrements the iterator.
 * \param[in] decre the number of elements to decrement by, which may be
 *                  negative. */
container_triclinic_base::iterator& container_triclinic_base::iterator::operator-=(const difference_type& decre) {
    if(decre>=0) retreat(ptr.ijk,ptr.q,decre);
    else advance(ptr.ijk,ptr.q,-decre);
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_triclinic_base::iterator::operator[](const difference_type& incre) const {
    c_info ci(ptr);
    if(incre>=0) advance(ci.ijk,ci.q,incre);
    else retreat(ci.ijk,ci.q,-incre);
    return ci;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_triclinic_base::iterator container_triclinic_base::begin() {
    return iterator(co,nx,oy,ey,wy,wz,ez);
}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_triclinic_base::iterator container_triclinic_base::end() {
    return iterator(co,nx,oy,ey,wy,wz,ez,c_info(nx*(wy+oy*(wz-1)),0));
}

/** Returns an iterator pointing to the first particle in a particle_order
 * list.
 * \param[in] vo the particle_order class to follow.
 * \return The iterator. */
container_triclinic_base::iterator_order container_triclinic_base::begin(particle_order &vo) {
    return iterator_order(vo,0,nx*(ey+oy*ez),nx*(wy+oy*(wz-1)));
}

/** Returns an iterator pointing past the last particle in a particle_order
 * list.
 * \param[in] vo the particle_order class to follow.
 * \return The iterator. */
container_triclinic_base::iterator_order container_triclinic_base::end(particle_order &vo) {
    return iterator_order(vo,int(vo.op-vo.o)/2,nx*(ey+oy*ez),nx*(wy+oy*(wz-1)));
}

}
