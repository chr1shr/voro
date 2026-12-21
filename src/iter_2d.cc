// Voro++,a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

#include "iter_2d.hh"

namespace voro {

/** Initializes the iterator, setting it to point at the first particle in the
 * container. If the container is empty, then the iterator points
 * one-past-the-end, defined as (nxy,0).
 * \param[in] co_ a pointer to the particle count array.
 * \param[in] _nxy the total number of blocks. */
container_base_2d::iterator::iterator(int* co_, int _nxy) : co(co_), nxy(_nxy) {
    int ijk=0;
    while(ijk<nxy&&co[ijk]==0) ijk++;
    ptr.set(ijk,0);
}

/** Moves a particle position forward by a given number of particles. If this
 * goes past the last particle, then the position is set to one-past-the-end,
 * defined as (nxy,0). The particle count array is never read outside its
 * bounds.
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_base_2d::iterator::advance(int &ijk_,int &q_,int n) const {
    q_+=n;
    while(ijk_<nxy&&q_>=co[ijk_]) {q_-=co[ijk_];ijk_++;}
    if(ijk_>=nxy) {ijk_=nxy;q_=0;}
}

/** Moves a particle position backward by a given number of particles. If
 * this goes before the first particle, then the position is set to
 * one-before-the-start, defined as (0,-1).
 * \param[in,out] (ijk_,q_) the block and the index within the block.
 * \param[in] n the number of particles to move by, which must not be
 *              negative. */
void container_base_2d::iterator::retreat(int &ijk_,int &q_,int n) const {
    q_-=n;
    while(q_<0&&ijk_>0) {ijk_--;q_+=co[ijk_];}
    if(q_<0) {ijk_=0;q_=-1;}
}

/** Increments the iterator by one element. */
container_base_2d::iterator& container_base_2d::iterator::operator++() {
    advance(ptr.ijk,ptr.q,1);
    return *this;
}

/** Increments the iterator by one element. */
container_base_2d::iterator container_base_2d::iterator::operator++(int) {
    iterator tmp(*this);
    advance(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator& container_base_2d::iterator::operator--() {
    retreat(ptr.ijk,ptr.q,1);
    return *this;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator container_base_2d::iterator::operator--(int) {
    iterator tmp(*this);
    retreat(ptr.ijk,ptr.q,1);
    return tmp;
}

/** Calculates the number of elements between this iterator and another.
 * \param[in] rhs a reference to another iterator. */
container_base_2d::iterator::difference_type container_base_2d::iterator::operator-(const iterator& rhs) const {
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
container_base_2d::iterator& container_base_2d::iterator::operator+=(const difference_type& incre) {
    if(incre>=0) advance(ptr.ijk,ptr.q,incre);
    else retreat(ptr.ijk,ptr.q,-incre);
    return *this;
}

/** Decrements the iterator.
 * \param[in] decre the number of elements to decrement by. */
container_base_2d::iterator& container_base_2d::iterator::operator-=(const difference_type& decre) {
    if(decre>=0) retreat(ptr.ijk,ptr.q,decre);
    else advance(ptr.ijk,ptr.q,-decre);
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_2d::iterator::operator[](const difference_type& incre) const {
    c_info ci(ptr);
    if(incre>=0) advance(ci.ijk,ci.q,incre);
    else retreat(ci.ijk,ci.q,-incre);
    return ci;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_2d::iterator container_base_2d::begin() {return iterator(co,nxy);}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_2d::iterator container_base_2d::end() {
    c_info ci(nxy,0);
    return iterator(co,ci,nxy);
}

/** Sets up the class constants to loop over all particles inside a circle. If
 * the radius is negative, or the circle is not given by finite numbers, or it
 * is so large or so far from the container that its block indices would not
 * fit in an int, then the loop is set up to cover no particles.
 * \param[in] (vx,vy) the center of the circle.
 * \param[in] r the radius of the circle.
 * \param[in] bounds_test whether to do detailed bounds checking. If this is
 *                        false then the class will loop over all particles in
 *                        blocks that overlap the given circle. If it is true,
 *                        the particle will only loop over the particles which
 *                        actually lie within the circle. */
void subset_info_2d::setup_circle(double vx,double vy,double r,bool bounds_test) {
    double xlo=(vx-ax-r)*xsp,xhi=(vx-ax+r)*xsp,ylo=(vy-ay-r)*ysp,yhi=(vy-ay+r)*ysp;
    if(!range_ok(xlo,xhi)||!range_ok(ylo,yhi)) {setup_empty();return;}
    if(bounds_test) {mode=circle;v0=vx;v1=vy;v2=r*r;} else mode=no_check;
    ai=step_int(xlo);bi=step_int(xhi);
    aj=step_int(ylo);bj=step_int(yhi);
    setup_common();
}

/** Initializes the class to loop over all particles in a rectangular box. If
 * a minimum coordinate is larger than the corresponding maximum, or the box is
 * not given by finite numbers, or it is so large or so far from the container
 * that its block indices would not fit in an int, then the loop is set up to
 * cover no particles.
 * \param[in] (xmin,xmax) the minimum and maximum x coordinates of the box.
 * \param[in] (ymin,ymax) the minimum and maximum y coordinates of the box.
 * \param[in] bounds_test whether to do detailed bounds checking. If this is
 *                        false then the class will loop over all particles in
 *                        blocks that overlap the given box. If it is true, the
 *                        particle will only loop over the particles which
 *                        actually lie within the box. */
void subset_info_2d::setup_box(double xmin,double xmax,double ymin,double ymax,bool bounds_test) {
    double xlo=(xmin-ax)*xsp,xhi=(xmax-ax)*xsp,ylo=(ymin-ay)*ysp,yhi=(ymax-ay)*ysp;
    if(!range_ok(xlo,xhi)||!range_ok(ylo,yhi)) {setup_empty();return;}
    if(bounds_test) {mode=box;v0=xmin;v1=xmax;v2=ymin;v3=ymax;} else mode=no_check;
    ai=step_int(xlo);bi=step_int(xhi);
    aj=step_int(ylo);bj=step_int(yhi);
    setup_common();
}

/** Sets up the class constants for a loop over no particles, which is used
 * when the region is empty or invalid. The loop covers the first block of the
 * container, with a box test that no particle can pass. */
void subset_info_2d::setup_empty() {
    mode=box;v0=v2=1;v1=v3=0;
    ai=bi=aj=bj=0;
    setup_common();
}

/** Sets up all of the common constants used for the loop. */
void subset_info_2d::setup_common() {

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

    // Set (di,dj) to be the initial block in the main container grid to
    // consider (taking into account wrapping from periodicity). Set (apx,apy)
    // to be the periodic displacement vector to apply for this initial block.
    di=step_mod(ai,nx);
    apx=step_div(ai,nx)*sx;
    dj=step_mod(aj,ny);
    apy=step_div(aj,ny)*sy;

    // Compute block increment that is frequently used in the loop
    inc1=nx+di-step_mod(bi,nx);

    // Set (ddi,ddj) to be the final block in the main container grid to
    // consider, and set (aapx,aapy) to be the periodic displacement vector to
    // apply for this final block
    ddi=step_mod(bi,nx);
    ddj=step_mod(bj,ny);
    aapx=step_div(bi,nx)*sx;
    aapy=step_div(bj,ny)*sy;
}

/** Computes whether the current point is out of bounds, relative to the
 * current loop setup.
 * \param[in] ijk_ the current block.
 * \param[in] q_ the index of the particle in the current block.
 * \param[in] (px_,py_,) the periodicity vector.
 * \return True if the point is out of bounds, false otherwise. */
bool container_base_2d::iterator_subset::out_of_bounds() {
    int ijk_=ptr.ijk;
    int q_=ptr.q;
    double *pp=cl_iter->p[ijk_]+cl_iter->ps*q_;
    if(cl_iter->mode==circle) {
        double fx=*pp+px-cl_iter->v0,fy=pp[1]+py-cl_iter->v1;
        return fx*fx+fy*fy>cl_iter->v2;
    }
    double f=*pp+px;if(f<cl_iter->v0||f>cl_iter->v1) return true;
    f=pp[1]+py;return f<cl_iter->v2||f>cl_iter->v3;
}

/** Moves to the next block, updating all of the required vectors and indices.
 * \param[in,out] ijk_ the index of the block. */
bool container_base_2d::iterator_subset::next_block() {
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
    }
    else{ //out of range! now already at i=bi,j=bj: define the next as one-past-the-end P: (bij, co[bij])
        return false;
    }
}

/** Moves to the next block, updating all of the required vectors and indices.
 * \param[in,out] ijk_ the index of the block. */
bool container_base_2d::iterator_subset::previous_block() {
    int &ijk_=ptr.ijk;
    if(i>cl_iter->ai) {
        i--;
        if(ci>0) {ci--;ijk_--;} else {ci=cl_iter->nx-1;ijk_+=cl_iter->nx-1;px-=cl_iter->sx;}
        return true;
    } else if(j>cl_iter->aj) {
        i=cl_iter->bi;ci=cl_iter->ddi;px=cl_iter->aapx;j--;
        if(cj>0) {cj--;ijk_-=cl_iter->inc1;} else {cj=cl_iter->ny-1;ijk_+=cl_iter->nxy-cl_iter->inc1;py-=cl_iter->sy;}
        return true;
    }
    else{ //out of range! Already at i=ai, j=aj; Define 1-before-the-start M: (aij,-1)
        return false;
    }
}

/** Initializes the iterator, setting it to point at the first particle in the
 * subset. If there are no particles in the subset, then the iterator points
 * one-past-the-end, so that it equals the end() iterator.
 * \param[in] si_ a pointer to the information about the particle subset to
 *                consider. */
container_base_2d::iterator_subset::iterator_subset(subset_info_2d* si_) :
    cl_iter(si_), i(cl_iter->ai), j(cl_iter->aj) {
    ci=cl_iter->step_mod(i,cl_iter->nx);
    cj=cl_iter->step_mod(j,cl_iter->ny);
    px=cl_iter->step_div(i,cl_iter->nx)*cl_iter->sx;
    py=cl_iter->step_div(j,cl_iter->ny)*cl_iter->sy;

    // Start one before the first particle of the first block, and move
    // forward to the first particle in the subset
    ptr.set(ci+cl_iter->nx*cj,-1);
    step_forward();
}

/** Initializes the iterator.
 * \param[in] si_ a pointer to the information about the particle subset to
 *                consider.
 * \param[in] (ptr_,i_,j_) information about the particle for the iterator
 *                         to point to. */
container_base_2d::iterator_subset::iterator_subset(subset_info_2d* si_,c_info ptr_,int i_,int j_)
  : ptr(ptr_), cl_iter(si_), i(i_), j(j_) {
    ci=cl_iter->step_mod(i,cl_iter->nx);
    cj=cl_iter->step_mod(j,cl_iter->ny);
    px=cl_iter->step_div(i,cl_iter->nx)*cl_iter->sx;
    py=cl_iter->step_div(j,cl_iter->ny)*cl_iter->sy;
}

/** Sets the iterator to equal another.
 * \param[in] other the iterator to copy. */
container_base_2d::iterator_subset& container_base_2d::iterator_subset::operator=(iterator_subset other){
    cl_iter=other.cl_iter;
    ptr=other.ptr;
    i=other.i;
    j=other.j;
    ci=other.ci;
    cj=other.cj;
    px=other.px;
    py=other.py;
    return *this;
}

/** Moves the iterator forward to the next particle in the subset. If there
 * is no such particle, then the iterator is set to one-past-the-end, which is
 * the last block of the subset with an index equal to the number of particles
 * in that block.
 * \return True if a particle was found, false if the end was reached. */
bool container_base_2d::iterator_subset::step_forward() {
    int &q_=ptr.q,&ijk_=ptr.ijk;
    do {
        q_++;

        // Move through the blocks until one is found that contains the
        // index q_. The particle position is only read once this succeeds,
        // so that no particle outside the blocks is ever read.
        while(q_>=cl_iter->co[ijk_]) {
            if(!next_block()) {q_=cl_iter->co[ijk_];return false;}
            q_=0;
        }
    } while(cl_iter->mode!=no_check&&out_of_bounds());
    return true;
}

/** Moves the iterator backward to the previous particle in the subset. If
 * there is no such particle, then the iterator is set to one-before-the-start,
 * which is the first block of the subset with an index of -1.
 * \return True if a particle was found, false if the start was reached. */
bool container_base_2d::iterator_subset::step_backward() {
    int &q_=ptr.q,&ijk_=ptr.ijk;
    do {
        q_--;

        // Move back through the blocks until one is found that contains the
        // index q_
        while(q_<0) {
            if(!previous_block()) {q_=-1;return false;}
            q_=cl_iter->co[ijk_]-1;
        }
    } while(cl_iter->mode!=no_check&&out_of_bounds());
    return true;
}

/** Increments the iterator by one element. */
container_base_2d::iterator_subset& container_base_2d::iterator_subset::operator++() {
    step_forward();
    return *this;
}

/** Increments the iterator by one element. */
container_base_2d::iterator_subset container_base_2d::iterator_subset::operator++(int) {
    iterator_subset tmp(*this);
    step_forward();
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator_subset& container_base_2d::iterator_subset::operator--() {
    step_backward();
    return *this;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator_subset container_base_2d::iterator_subset::operator--(int) {
    iterator_subset tmp(*this);
    step_backward();
    return tmp;
}

/** Calculates the difference in the number of elements between two iterators.
 * \param[in] rhs the other iterator to compare to.
 * \return The difference. */
container_base_2d::iterator_subset::difference_type container_base_2d::iterator_subset::operator-(const iterator_subset& rhs) const {
    difference_type diff=0;
    iterator_subset tmp(*this);
    if(tmp<rhs) {
        while(tmp!=rhs) {++tmp;diff--;}
    } else {
        while(tmp!=rhs) {--tmp;diff++;}
    }
    return diff;
}

/** Moves the iterator forward by a given number of elements. If the number is
 * negative, then the iterator moves backward instead. The iterator stops at
 * one-past-the-end or one-before-the-start if there are not enough particles.
 * \param[in] incre the number of elements to increment by. */
container_base_2d::iterator_subset& container_base_2d::iterator_subset::operator+=(const difference_type& incre) {
    difference_type n=incre;
    if(n>=0) {while(n>0&&step_forward()) n--;}
    else {while(n<0&&step_backward()) n++;}
    return *this;
}

/** Moves the iterator backward by a given number of elements. If the number
 * is negative, then the iterator moves forward instead. The iterator stops at
 * one-past-the-end or one-before-the-start if there are not enough particles.
 * \param[in] decre the number of elements to decrement by. */
container_base_2d::iterator_subset& container_base_2d::iterator_subset::operator-=(const difference_type& decre) {
    difference_type n=decre;
    if(n>=0) {while(n>0&&step_backward()) n--;}
    else {while(n<0&&step_forward()) n++;}
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_2d::iterator_subset::operator[](const difference_type& incre) const {
    iterator_subset tmp(*this);
    tmp+=incre;
    return tmp.ptr;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_2d::iterator_subset container_base_2d::begin(subset_info_2d& si) {
    return iterator_subset(&si);
}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_2d::iterator_subset container_base_2d::end(subset_info_2d& si) {
    //Point to one-past-the-end, defined as (bij,co[bij])
    int i_=si.bi,j_=si.bj,
    ijk_=si.ddi+si.nx*si.ddj;
    return iterator_subset(&si,c_info(ijk_,si.co[ijk_]),i_,j_);
}

/** Sets the particle information to match the position ptr_n in the ordering
 * class. If ptr_n is past the last particle, then it is set to
 * one-past-the-end, and if it is before the first particle, then it is set to
 * one-before-the-start, so that the ordering class is never read outside its
 * bounds. */
void container_base_2d::iterator_order::set_ptr() {
    if(ptr_n>=pn_upper_bound) {ptr_n=pn_upper_bound;ptr.set(nxy,0);}
    else if(ptr_n<0) {ptr_n=-1;ptr.set(0,-1);}
    else ptr.set(cp_iter[2*ptr_n],cp_iter[2*ptr_n+1]);
}

/** Increments the iterator by one element. */
container_base_2d::iterator_order& container_base_2d::iterator_order::operator++() {
    ptr_n++;set_ptr();
    return *this;
}

/** Increments the iterator by one element. */
container_base_2d::iterator_order container_base_2d::iterator_order::operator++(int) {
    iterator_order tmp(*this);
    ptr_n++;set_ptr();
    return tmp;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator_order& container_base_2d::iterator_order::operator--() {
    ptr_n--;set_ptr();
    return *this;
}

/** Decrements the iterator by one element. */
container_base_2d::iterator_order container_base_2d::iterator_order::operator--(int) {
    iterator_order tmp(*this);
    ptr_n--;set_ptr();
    return tmp;
}

/** Calculates the difference in the number of elements between two iterators.
 * \param[in] rhs the other iterator to compare to.
 * \return The difference. */
container_base_2d::iterator_order::difference_type container_base_2d::iterator_order::operator-(const iterator_order& rhs) const {
    return ptr_n-rhs.ptr_n;
}

/** Moves the iterator forward by a given number of elements, or backward if
 * the number is negative. The iterator stops at one-past-the-end or
 * one-before-the-start if there are not enough particles.
 * \param[in] incre the number of elements to increment by. */
container_base_2d::iterator_order& container_base_2d::iterator_order::operator+=(const difference_type& incre) {
    ptr_n+=incre;set_ptr();
    return *this;
}

/** Moves the iterator backward by a given number of elements, or forward if
 * the number is negative. The iterator stops at one-past-the-end or
 * one-before-the-start if there are not enough particles.
 * \param[in] decre the number of elements to decrement by. */
container_base_2d::iterator_order& container_base_2d::iterator_order::operator-=(const difference_type& decre) {
    ptr_n-=decre;set_ptr();
    return *this;
}

/** Returns information about the particle a given number of elements away
 * from this iterator. It is returned by value, so that the function can be
 * called safely from several threads at once.
 * \param[in] incre the number of elements to offset by.
 * \return The block and index of the particle. */
c_info container_base_2d::iterator_order::operator[](const difference_type& incre) const {
    iterator_order tmp(*this);
    tmp+=incre;
    return tmp.ptr;
}

/** Returns an iterator pointing to the first particle in the container.
 * \return The iterator. */
container_base_2d::iterator_order container_base_2d::begin(particle_order &vo) {
    return iterator_order(vo,nxy);
}

/** Returns an iterator pointing past the last particle in the container.
 * \return The iterator. */
container_base_2d::iterator_order container_base_2d::end(particle_order &vo) {    //vo, ptr, n
    int ptr_n_=(vo.op-vo.o)/2;//1-over-the-last-particle, eg. if 0,1,2,3,4 particle, here, ptr_n=5
    return iterator_order(vo,ptr_n_,nxy);
}

}
