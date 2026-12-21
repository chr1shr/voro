// Voro++,a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file iter_3d.hh
 * \brief Header file for the 3D container iterators and related classes. */

#ifndef VOROPP_ITER_3D_HH
#define VOROPP_ITER_3D_HH

#include <algorithm>
#include <iterator>

#include "particle_order.hh"
#include "container_3d.hh"
#include "container_tri.hh"
#include "c_info.hh"

namespace voro {

class container_base_3d::iterator {
    public:
        c_info ptr;
        int* co;
        int nxyz;
        typedef std::random_access_iterator_tag iterator_category;
        typedef c_info value_type;
        typedef int difference_type;
        typedef c_info* pointer;
        typedef c_info& reference;
        iterator() {}
        iterator(int* _co,int _nxyz);
        /** Initializes the iterator.
         * \param[in] co_ a pointer to the particle count array.
         * \param[in] ptr_ information on the particle to point to. */
        iterator(int* co_,c_info ptr_,int _nxyz) : ptr(ptr_), co(co_), nxyz(_nxyz) {}
        /** Initializes the iterator as a copy of another.
         * \param[in] ci a reference to an existing iterator. */
        iterator(const iterator& ci) : ptr(ci.ptr), co(ci.co),nxyz(ci.nxyz) {}
        /** Sets the iterator to equal another.
         * \param[in] other the iterator to copy. */
        inline iterator& operator=(iterator other) {
            co=other.co;
            ptr=other.ptr;
            nxyz=other.nxyz;
            return *this;
        }
        /** Evaluates if this iterator is equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they are equal, false otherwise. */
        inline bool operator==(const iterator& rhs) const {
            return ptr.ijk==rhs.ptr.ijk&&ptr.q==rhs.ptr.q;
        }
        /** Evaluates if this iterator is not equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they aren't equal, false if they are. */
        inline bool operator!=(const iterator& rhs) const {
            return ptr.ijk!=rhs.ptr.ijk||ptr.q!=rhs.ptr.q;
        }
        /** Dereferences the iterator as an rvalue. */
        inline c_info& operator*() {return ptr;}
        /** Dereferences the iterator as an rvalue. */
        inline c_info* operator->() {return &ptr;}
        iterator& operator++();
        iterator operator++(int);
        iterator& operator--();
        iterator operator--(int);
        difference_type operator-(const iterator& rhs) const;
        /** Calculates a new iterator by adding elements.
         * \param[in] incre the number of elements to increment by. */
        inline iterator operator+(const difference_type& incre) const {
            iterator tmp(*this);
            return tmp+=incre;
        }
        /** Calculates a new iterator by subtracting elements.
         * \param[in] decre the number of elements to decrement by. */
        inline iterator operator-(const difference_type& decre) const {
            iterator tmp(*this);
            return tmp-=decre;
        }
        /** Evaluates if this iterator is greater than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater, false otherwise. */
        inline bool operator>(const iterator& rhs) const {
            return ptr.ijk>rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q>rhs.ptr.q);
        }
        /** Evaluates if this iterator is less than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less, false otherwise. */
        inline bool operator<(const iterator& rhs) const {
            return ptr.ijk<rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q<rhs.ptr.q);
        }
        /** Evaluates if this iterator is greater than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater or equal, false otherwise. */
        inline bool operator>=(const iterator& rhs) const {
            return ptr.ijk>rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q>=rhs.ptr.q);
        }
        /** Evaluates if this iterator is less than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less or equal, false otherwise. */
        inline bool operator<=(const iterator& rhs) const {
            return ptr.ijk<rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q<=rhs.ptr.q);
        }
        iterator& operator+=(const difference_type& incre);
        iterator& operator-=(const difference_type& decre);
        c_info operator[](const difference_type& incre) const;
        friend class container_base_3d;
        friend void swap(iterator& a, iterator& b){
            std::swap(a.ptr.ijk, b.ptr.ijk);std::swap(a.ptr.q, b.ptr.q);
        }
    private:
        void advance(int &ijk_,int &q_,int n) const;
        void retreat(int &ijk_,int &q_,int n) const;
};

class subset_info_3d {
    public:
        friend class container_base_3d::iterator_subset;
        friend class container_base_3d;
        template<class c_class>
        subset_info_3d(c_class& con) : nx(con.nx), ny(con.ny), nz(con.nz),
            nxy(con.nxy), nxyz(con.nxyz), ps(con.ps), p(con.p), id(con.id),
            co(con.co), ax(con.ax), ay(con.ay), az(con.az), sx(con.bx-ax),
            sy(con.by-ay), sz(con.bz-az), xsp(con.xsp), ysp(con.ysp),
            zsp(con.zsp), x_prd(con.x_prd), y_prd(con.y_prd), z_prd(con.z_prd) {}
        ~subset_info_3d() {}
        subset_mode mode;
        int nx;
        int ny;
        int nz;
        int nxy;
        int nxyz;
        int ps;
        double **p;
        int **id;
        int *co;
        double apx,apy,apz;
        void setup_sphere(double vx,double vy,double vz,double r,bool bounds_test=true);
        void setup_box(double xmin,double xmax,double ymin,double ymax,double zmin,double zmax,bool bounds_test=true);
        /** Sets up the class constants to loop over all particles in a
         * rectangular subgrid of blocks.
         * \param[in] (ai_,bi_) the subgrid range in the x direction, inclusive
         *                      of both ends.
         * \param[in] (aj_,bj_) the subgrid range in the y direction, inclusive
         *                      of both ends.
         * \param[in] (ak_,bk_) the subgrid range in the z direction, inclusive
         *                      of both ends. */
        void setup_intbox(int ai_,int bi_,int aj_,int bj_,int ak_,int bk_) {
            ai=ai_;bi=bi_;aj=aj_;bj=bj_;ak=ak_;bk=bk_;
            mode=no_check;
            setup_common();
        }
    private:
        double ax,ay,az,sx,sy,sz,xsp,ysp,zsp;
        bool x_prd,y_prd,z_prd;
        double v0,v1,v2,v3,v4,v5;
        int ai,bi,aj,bj,ak,bk;
        int di,dj,dk,inc1,inc2;
        int ddi,ddj,ddk;
        double aapx,aapy,aapz;
        inline int step_mod(int a,int b) {return a>=0?a%b:b-1-(b-1-a)%b;}
        inline int step_div(int a,int b) {return a>=0?a/b:-1+(a+1)/b;}
        inline int step_int(double a) {return a<0?int(a)-1:int(a);}
        /** Checks that a range of scaled coordinates is valid: that it is
         * given by finite numbers in increasing order, and that the block
         * indices will fit in an int. The test is written so that NaN fails
         * it. */
        inline bool range_ok(double lo,double hi) {
            return lo<=hi&&lo>-max_block_offset&&hi<max_block_offset;
        }
        void setup_common();
        void setup_empty();
};

class container_base_3d::iterator_subset {
    public:
        typedef std::random_access_iterator_tag iterator_category;
        typedef c_info value_type;
        typedef int difference_type;
        typedef c_info* pointer;
        typedef c_info& reference;
        c_info ptr;
        subset_info_3d* cl_iter;
        int i,j,k,ci,cj,ck;
        double px,py,pz;
        /** Computes whether the current point is out of bounds, relative to the
         * current loop setup.
         * \return True if the point is out of bounds, false otherwise. */
        bool out_of_bounds();
        bool next_block();
        bool previous_block();
        iterator_subset(){}
        iterator_subset(subset_info_3d* si_);
        iterator_subset(subset_info_3d* si_,c_info ptr_,int i_,int j_,int k_);
        /** Initializes the iterator as a copy of another.
         * \param[in] ci_ a reference to an existing iterator. */
        iterator_subset(const iterator_subset& ci_) : ptr(ci_.ptr),
            cl_iter(ci_.cl_iter), i(ci_.i), j(ci_.j), k(ci_.k), ci(ci_.ci),
            cj(ci_.cj), ck(ci_.ck), px(ci_.px), py(ci_.py), pz(ci_.pz) {}
        iterator_subset& operator=(iterator_subset other);
        /** Evaluates if this iterator is equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they are equal, false otherwise. */
        inline bool operator==(const iterator_subset& rhs) const {
            return ptr.q==rhs.ptr.q&&i==rhs.i&&j==rhs.j&&k==rhs.k;
        }
        /** Evaluates if this iterator is not equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they aren't equal, false if they are. */
        inline bool operator!=(const iterator_subset& rhs) const {
            return ptr.q!=rhs.ptr.q||i!=rhs.i||j!=rhs.j||k!=rhs.k;
        }
        /** Dereferences the iterator as an rvalue. */
        c_info& operator*() {return ptr;}
        /** Dereferences the iterator as an rvalue. */
        c_info* operator->() {return &ptr;}
        iterator_subset& operator++();
        iterator_subset operator++(int);
        iterator_subset& operator--();
        iterator_subset operator--(int);
        difference_type operator-(const iterator_subset& rhs) const;
        iterator_subset& operator+=(const difference_type& incre);
        iterator_subset& operator-=(const difference_type& decre);
        c_info operator[](const difference_type& incre) const;
        /** Calculates a new iterator by adding elements.
         * \param[in] incre the number of elements to increment by. */
        inline iterator_subset operator+(const difference_type& incre) const {
            iterator_subset tmp(*this);
            return tmp+=incre;
        }
        /** Calculates a new iterator by subtracting elements.
         * \param[in] decre the number of elements to decrement by. */
        inline iterator_subset operator-(const difference_type& decre) const {
            iterator_subset tmp(*this);
            return tmp-=decre;
        }
        /** Evaluates if this iterator is greater than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater, false otherwise. */
        inline bool operator>(const iterator_subset& rhs) const {
            return k>rhs.k||(k==rhs.k&&(j>rhs.j||(j==rhs.j&&(i>rhs.i||(i==rhs.i&&ptr.q>rhs.ptr.q)))));
        }
        /** Evaluates if this iterator is less than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less, false otherwise. */
        inline bool operator<(const iterator_subset& rhs) const {
            return k<rhs.k||(k==rhs.k&&(j<rhs.j||(j==rhs.j&&(i<rhs.i||(i==rhs.i&&ptr.q<rhs.ptr.q)))));
        }
        /** Evaluates if this iterator is greater than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater or equal, false otherwise. */
        inline bool operator>=(const iterator_subset& rhs) const {
            return k>rhs.k||(k==rhs.k&&(j>rhs.j||(j==rhs.j&&(i>rhs.i||(i==rhs.i&&ptr.q>=rhs.ptr.q)))));
        }
        /** Evaluates if this iterator is less than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less or equal, false otherwise. */
        inline bool operator<=(const iterator_subset& rhs) const {
            return k<rhs.k||(k==rhs.k&&(j<rhs.j||(j==rhs.j&&(i<rhs.i||(i==rhs.i&&ptr.q<=rhs.ptr.q)))));
        }
        friend class container_base_3d;
        friend void swap(iterator_subset& a, iterator_subset& b){
            std::swap(a.ptr.ijk, b.ptr.ijk);std::swap(a.ptr.q, b.ptr.q);
            std::swap(a.i,b.i);std::swap(a.j,b.j);std::swap(a.k,b.k);
            std::swap(a.ci,b.ci);std::swap(a.cj,b.cj);std::swap(a.ck,b.ck);
            std::swap(a.px,b.px);std::swap(a.py,b.py);std::swap(a.pz,b.pz);
        }
};

class container_base_3d::iterator_order {
    public:
        typedef std::random_access_iterator_tag iterator_category;
        typedef c_info value_type;
        typedef int difference_type;
        typedef c_info* pointer;
        typedef c_info& reference;
        c_info ptr;
        int* cp_iter;
        int* op_iter;
        int ptr_n;
        int pn_upper_bound; //(op_iter-cp_iter)/2, ie. number of particles; ptr_n< than this number to be in range
        int nxyz;
        iterator_order(){}
        /** Initializes the iterator.
         * \param[in] vo_ a reference to the particle_order class to follow. */
        iterator_order(particle_order& vo_, int _nxyz) : cp_iter(vo_.o), op_iter(vo_.op), ptr_n(0), pn_upper_bound((op_iter-cp_iter)/2),
        nxyz(_nxyz)
        {
            if(pn_upper_bound!=0){ptr.set(cp_iter[0],cp_iter[1]);} else{ptr.set(nxyz,0);} //if empty particle_order, set to one over the end
        }
        /** Initializes the iterator, and sets it to point at a given particle.
         * \param[in] vo_ a reference to the particle_order class to follow.
         * \param[in] ptr_ the particle to point to.
         * \param[in] ptr_n_ the position in the particle_order class of the
         *                   particle. */
        iterator_order(particle_order& vo_,int ptr_n_,int _nxyz)
            : cp_iter(vo_.o), op_iter(vo_.op), ptr_n(ptr_n_),pn_upper_bound((op_iter-cp_iter)/2),nxyz(_nxyz)
        {
            if(ptr_n>=0 && ptr_n<pn_upper_bound){ptr.set(cp_iter[2*ptr_n],cp_iter[2*ptr_n+1]);}
            else if(ptr_n<0){ptr_n=-1;ptr.set(0,-1);} //out of range, return 1-before-the-start
            else{ptr_n=pn_upper_bound; ptr.set(nxyz,0);} //out of range, return 1-over-the-last
        }
        /** Initializes the iterator as a copy of another.
         * \param[in] ci a reference to an existing iterator. */
        iterator_order(const iterator_order& ci) : ptr(ci.ptr),
            cp_iter(ci.cp_iter), op_iter(ci.op_iter), ptr_n(ci.ptr_n), pn_upper_bound(ci.pn_upper_bound), nxyz(ci.nxyz)
        {}
        /** Initializes the iterator as a copy of another.
         * \param[in] other an existing iterator. */
        iterator_order& operator=(iterator_order other) {
            cp_iter=other.cp_iter;
            op_iter=other.op_iter;
            ptr_n=other.ptr_n;
            ptr=other.ptr;
            pn_upper_bound=other.pn_upper_bound;
            nxyz=other.nxyz;
            return *this;
        }
        /** Evaluates if this iterator is equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they are equal, false otherwise. */
        inline bool operator==(const iterator_order& rhs) const {
            return ptr_n==rhs.ptr_n;
        }
        /** Evaluates if this iterator is not equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they aren't equal, false if they are. */
        inline bool operator!=(const iterator_order& rhs) const {
            return ptr_n!=rhs.ptr_n;
        }
        /** Dereferences the iterator as an rvalue. */
        inline c_info& operator*(){return ptr;}
        /** Dereferences the iterator as an rvalue. */
        inline c_info* operator->(){return &ptr;}
        iterator_order& operator++();
        iterator_order operator++(int);
        iterator_order& operator--();
        iterator_order operator--(int);
        difference_type operator-(const iterator_order& rhs) const;
        /** Calculates a new iterator by adding elements.
         * \param[in] incre the number of elements to increment by. */
        inline iterator_order operator+(const difference_type& incre) const {
            iterator_order tmp(*this);
            return tmp+=incre;
        }
        /** Calculates a new iterator by subtracting elements.
         * \param[in] decre the number of elements to decrement by. */
        inline iterator_order operator-(const difference_type& decre) const {
            iterator_order tmp(*this);
            return tmp-=decre;
        }
        /** Evaluates if this iterator is greater than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater, false otherwise. */
        inline bool operator>(const iterator_order& rhs) const {
            return ptr_n>rhs.ptr_n;
        }
        /** Evaluates if this iterator is less than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less, false otherwise. */
        inline bool operator<(const iterator_order& rhs) const {
            return ptr_n<rhs.ptr_n;
        }
        /** Evaluates if this iterator is greater than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater or equal, false otherwise. */
        inline bool operator>=(const iterator_order& rhs) const {
            return ptr_n>=rhs.ptr_n;
        }
        /** Evaluates if this iterator is less than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less or equal, false otherwise. */
        inline bool operator<=(const iterator_order& rhs) const {
            return ptr_n<=rhs.ptr_n;
        }
        iterator_order& operator+=(const difference_type& incre);
        iterator_order& operator-=(const difference_type& decre);
        c_info operator[](const difference_type& incre) const;
        friend class container_base_3d;
        friend void swap(iterator_order& a, iterator_order& b){
            std::swap(a.ptr.ijk, b.ptr.ijk);std::swap(a.ptr.q, b.ptr.q);std::swap(a.ptr_n,b.ptr_n);
        }
    private:
        void set_position(int n);
};

/** \brief An iterator over the particles in the primary domain of a triclinic
 * container.
 *
 * The triclinic container stores its particles in a grid of blocks that
 * includes extra layers of image blocks around the primary domain. This
 * iterator only visits the blocks of the primary domain, in order of
 * increasing block index. Its one-past-the-end position is the block index
 * ijk_end that follows the last primary block, with q=0. Its
 * one-before-the-start position is the first primary block, ijk0, with q=-1.
 * Only the particle counts of primary blocks are ever read, so the iterator
 * can be used while other threads create periodic images. */
class container_triclinic_base::iterator {
    public:
        typedef std::random_access_iterator_tag iterator_category;
        typedef c_info value_type;
        typedef int difference_type;
        typedef c_info* pointer;
        typedef c_info& reference;
        /** The block and index within the block of the current particle. */
        c_info ptr;
        /** A pointer to the particle count array of the container. */
        int* co_iter;
        /** The number of blocks in one z layer of the block structure, nx*oy.
         */
        int nxoy;
        /** The number of blocks in a z layer that come before the first
         * primary block of that layer, nx*ey. */
        int nxey;
        /** The number of blocks in a z layer that come before the first image
         * block above the primary domain in y, nx*wy. */
        int nxwy;
        /** The index of the first primary block. */
        int ijk0;
        /** The jump in block index from the last primary block of one z
         * layer to the first primary block of the next z layer. */
        int inc2;
        /** The block index of the one-past-the-end position, which is one
         * more than the index of the last primary block. */
        int ijk_end;
        iterator() {}
        iterator(int *co_,int nx_,int oy_,int ey_,int wy_,int wz_,int ez_);
        iterator(int *co_,int nx_,int oy_,int ey_,int wy_,int wz_,int ez_,c_info ptr_);
        /** Initializes the iterator as a copy of another.
         * \param[in] ci a reference to an existing iterator. */
        iterator(const iterator& ci) : ptr(ci.ptr), co_iter(ci.co_iter),
            nxoy(ci.nxoy), nxey(ci.nxey), nxwy(ci.nxwy), ijk0(ci.ijk0),
            inc2(ci.inc2), ijk_end(ci.ijk_end) {}
        /** Sets the iterator to equal another.
         * \param[in] other the iterator to copy. */
        inline iterator& operator=(iterator other) {
            ptr=other.ptr;co_iter=other.co_iter;nxoy=other.nxoy;
            nxey=other.nxey;nxwy=other.nxwy;ijk0=other.ijk0;
            inc2=other.inc2;ijk_end=other.ijk_end;
            return *this;
        }
        /** Evaluates if this iterator is equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they are equal, false otherwise. */
        inline bool operator==(const iterator& rhs) const {
            return ptr.ijk==rhs.ptr.ijk&&ptr.q==rhs.ptr.q;
        }
        /** Evaluates if this iterator is not equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they aren't equal, false if they are. */
        inline bool operator!=(const iterator& rhs) const {
            return ptr.ijk!=rhs.ptr.ijk||ptr.q!=rhs.ptr.q;
        }
        /** Dereferences the iterator as an rvalue. */
        inline c_info& operator*() {return ptr;}
        /** Dereferences the iterator as an rvalue. */
        inline c_info* operator->() {return &ptr;}
        iterator& operator++();
        iterator operator++(int);
        iterator& operator--();
        iterator operator--(int);
        difference_type operator-(const iterator& rhs) const;
        /** Calculates a new iterator by adding elements.
         * \param[in] incre the number of elements to increment by. */
        inline iterator operator+(const difference_type& incre) const {
            iterator tmp(*this);
            return tmp+=incre;
        }
        /** Calculates a new iterator by subtracting elements.
         * \param[in] decre the number of elements to decrement by. */
        inline iterator operator-(const difference_type& decre) const {
            iterator tmp(*this);
            return tmp-=decre;
        }
        /** Evaluates if this iterator is greater than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater, false otherwise. */
        inline bool operator>(const iterator& rhs) const {
            return ptr.ijk>rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q>rhs.ptr.q);
        }
        /** Evaluates if this iterator is less than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less, false otherwise. */
        inline bool operator<(const iterator& rhs) const {
            return ptr.ijk<rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q<rhs.ptr.q);
        }
        /** Evaluates if this iterator is greater than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater or equal, false otherwise. */
        inline bool operator>=(const iterator& rhs) const {
            return ptr.ijk>rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q>=rhs.ptr.q);
        }
        /** Evaluates if this iterator is less than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less or equal, false otherwise. */
        inline bool operator<=(const iterator& rhs) const {
            return ptr.ijk<rhs.ptr.ijk||(ptr.ijk==rhs.ptr.ijk&&ptr.q<=rhs.ptr.q);
        }
        iterator& operator+=(const difference_type& incre);
        iterator& operator-=(const difference_type& decre);
        c_info operator[](const difference_type& incre) const;
        friend class container_triclinic_base;
    private:
        /** Returns the index of the primary block that follows a given
         * primary block. At the end of a z layer, this skips over the image
         * blocks to the first primary block of the next layer.
         * \param[in] ijk_ the index of a primary block.
         * \return The index of the next primary block. After the last primary
         * block, the returned index is larger than ijk_end. */
        inline int next_block(int ijk_) const {
            return (ijk_+1-nxwy)%nxoy==0?ijk_+inc2:ijk_+1;
        }
        /** Returns the index of the primary block that comes before a given
         * primary block. At the start of a z layer, this skips over the image
         * blocks to the last primary block of the previous layer.
         * \param[in] ijk_ the index of a primary block after the first one,
         *                 or ijk_end.
         * \return The index of the previous primary block. */
        inline int prev_block(int ijk_) const {
            return (ijk_-nxey)%nxoy==0?ijk_-inc2:ijk_-1;
        }
        void advance(int &ijk_,int &q_,int n) const;
        void retreat(int &ijk_,int &q_,int n) const;
};

/** \brief An iterator over the particles of a triclinic container, in the
 * order recorded by a particle_order class.
 *
 * The iterator's position is the index ptr_n in the particle_order list. Its
 * one-past-the-end position is ptr_n equal to the number of particles in the
 * list, and its one-before-the-start position is ptr_n=-1. In these two
 * positions, ptr is set to the same values that the container_triclinic_base
 * iterator uses, and the particle_order list is not read. */
class container_triclinic_base::iterator_order {
    public:
        typedef std::random_access_iterator_tag iterator_category;
        typedef c_info value_type;
        typedef int difference_type;
        typedef c_info* pointer;
        typedef c_info& reference;
        /** The block and index within the block of the current particle. */
        c_info ptr;
        /** A pointer to the array of (block, index) pairs in the
         * particle_order class. */
        int* cp_iter;
        /** The position of the current particle in the particle_order list. */
        int ptr_n;
        /** The number of particles in the particle_order list. */
        int pn_upper_bound;
        /** The index of the first primary block, used for the
         * one-before-the-start position. */
        int ijk0;
        /** The block index used for the one-past-the-end position. */
        int ijk_end;
        iterator_order() {}
        /** Initializes the iterator.
         * \param[in] vo_ a reference to the particle_order class to follow.
         * \param[in] ptr_n_ the position in the particle_order list to point
         *                   to. If it is out of range, the iterator is set to
         *                   one-before-the-start or one-past-the-end.
         * \param[in] ijk0_ the index of the first primary block.
         * \param[in] ijk_end_ the block index used for the one-past-the-end
         *                     position. */
        iterator_order(particle_order &vo_,int ptr_n_,int ijk0_,int ijk_end_)
            : cp_iter(vo_.o), ptr_n(ptr_n_), pn_upper_bound(int(vo_.op-vo_.o)/2),
            ijk0(ijk0_), ijk_end(ijk_end_) {set_ptr();}
        /** Initializes the iterator as a copy of another.
         * \param[in] ci a reference to an existing iterator. */
        iterator_order(const iterator_order& ci) : ptr(ci.ptr), cp_iter(ci.cp_iter),
            ptr_n(ci.ptr_n), pn_upper_bound(ci.pn_upper_bound), ijk0(ci.ijk0),
            ijk_end(ci.ijk_end) {}
        /** Sets the iterator to equal another.
         * \param[in] other the iterator to copy. */
        inline iterator_order& operator=(iterator_order other) {
            ptr=other.ptr;cp_iter=other.cp_iter;ptr_n=other.ptr_n;
            pn_upper_bound=other.pn_upper_bound;ijk0=other.ijk0;
            ijk_end=other.ijk_end;
            return *this;
        }
        /** Evaluates if this iterator is equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they are equal, false otherwise. */
        inline bool operator==(const iterator_order& rhs) const {return ptr_n==rhs.ptr_n;}
        /** Evaluates if this iterator is not equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if they aren't equal, false if they are. */
        inline bool operator!=(const iterator_order& rhs) const {return ptr_n!=rhs.ptr_n;}
        /** Dereferences the iterator as an rvalue. */
        inline c_info& operator*() {return ptr;}
        /** Dereferences the iterator as an rvalue. */
        inline c_info* operator->() {return &ptr;}
        /** Increments the iterator by one element. */
        inline iterator_order& operator++() {ptr_n++;set_ptr();return *this;}
        /** Increments the iterator by one element. */
        inline iterator_order operator++(int) {
            iterator_order tmp(*this);
            ptr_n++;set_ptr();
            return tmp;
        }
        /** Decrements the iterator by one element. */
        inline iterator_order& operator--() {ptr_n--;set_ptr();return *this;}
        /** Decrements the iterator by one element. */
        inline iterator_order operator--(int) {
            iterator_order tmp(*this);
            ptr_n--;set_ptr();
            return tmp;
        }
        /** Calculates the number of elements between this iterator and
         * another.
         * \param[in] rhs a reference to another iterator. */
        inline difference_type operator-(const iterator_order& rhs) const {return ptr_n-rhs.ptr_n;}
        /** Calculates a new iterator by adding elements.
         * \param[in] incre the number of elements to increment by. */
        inline iterator_order operator+(const difference_type& incre) const {
            iterator_order tmp(*this);
            return tmp+=incre;
        }
        /** Calculates a new iterator by subtracting elements.
         * \param[in] decre the number of elements to decrement by. */
        inline iterator_order operator-(const difference_type& decre) const {
            iterator_order tmp(*this);
            return tmp-=decre;
        }
        /** Evaluates if this iterator is greater than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater, false otherwise. */
        inline bool operator>(const iterator_order& rhs) const {return ptr_n>rhs.ptr_n;}
        /** Evaluates if this iterator is less than another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less, false otherwise. */
        inline bool operator<(const iterator_order& rhs) const {return ptr_n<rhs.ptr_n;}
        /** Evaluates if this iterator is greater than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is greater or equal, false otherwise. */
        inline bool operator>=(const iterator_order& rhs) const {return ptr_n>=rhs.ptr_n;}
        /** Evaluates if this iterator is less than or equal to another.
         * \param[in] rhs a reference to another iterator.
         * \return True if it is less or equal, false otherwise. */
        inline bool operator<=(const iterator_order& rhs) const {return ptr_n<=rhs.ptr_n;}
        /** Increments the iterator.
         * \param[in] incre the number of elements to increment by, which may
         *                  be negative. */
        inline iterator_order& operator+=(const difference_type& incre) {
            ptr_n+=incre;set_ptr();
            return *this;
        }
        /** Decrements the iterator.
         * \param[in] decre the number of elements to decrement by, which may
         *                  be negative. */
        inline iterator_order& operator-=(const difference_type& decre) {
            ptr_n-=decre;set_ptr();
            return *this;
        }
        /** Returns information about the particle a given number of elements
         * away from this iterator. It is returned by value, so that the
         * function can be called safely from several threads at once.
         * \param[in] incre the number of elements to offset by.
         * \return The block and index of the particle. */
        inline c_info operator[](const difference_type& incre) const {
            iterator_order tmp(*this);
            return *(tmp+=incre);
        }
        friend class container_triclinic_base;
    private:
        /** Sets ptr to match the position ptr_n. If ptr_n is out of range,
         * then it is moved to one-before-the-start or one-past-the-end, and
         * ptr is set to the corresponding sentinel value. */
        inline void set_ptr() {
            if(ptr_n<0) {ptr_n=-1;ptr.set(ijk0,-1);}
            else if(ptr_n>=pn_upper_bound) {ptr_n=pn_upper_bound;ptr.set(ijk_end,0);}
            else ptr.set(cp_iter[2*ptr_n],cp_iter[2*ptr_n+1]);
        }
};

}

#endif
