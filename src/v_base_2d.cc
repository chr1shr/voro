// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file v_base_2d.cc
 * \brief Function implementations for the base 2D Voronoi container class. */

#include <climits>

#include "v_base_2d.hh"
#include "config.hh"
#include "common.hh"

namespace voro {

/** This function is called during container construction. The routine scans
 * all of the worklists in the wl[] array. For a given worklist of blocks
 * labeled \f$w_1\f$ to \f$w_n\f$, it computes a sequence \f$r_0\f$ to
 * \f$r_n\f$ so that $r_i$ is the minimum distance to all the blocks
 * \f$w_{j}\f$ where \f$j>i\f$ and all blocks outside the worklist. The values
 * of \f$r_n\f$ is calculated first, as the minimum distance to any block in
 * the shell surrounding the worklist. The \f$r_i\f$ are then computed in
 * reverse order by considering the distance to \f$w_{i+1}\f$. */
voro_base_2d::voro_base_2d(int nx_,int ny_,double boxx_,double boxy_) :
    nx(nx_), ny(ny_), nxy(total_blocks(nx_,ny_)), boxx(boxx_), boxy(boxy_),
    xsp(1/boxx_), ysp(1/boxy_), mrad(new double[wl_hgridsq_2d*wl_seq_length_2d]) {
    const unsigned int b1=1<<21,b2=1<<22,b3=1<<24,b4=1<<25;
    const double xstep=boxx/wl_fgrid_2d,ystep=boxy/wl_fgrid_2d;
    int i,j,lx,ly,q;
    unsigned int f,*e=const_cast<unsigned int*> (wl);
    double xlo,ylo,xhi,yhi,minr,*radp=mrad;
    for(ylo=0,yhi=ystep,ly=0;ly<wl_hgrid_2d;ylo=yhi,yhi+=ystep,ly++) {
        for(xlo=0,xhi=xstep,lx=0;lx<wl_hgrid_2d;xlo=xhi,xhi+=xstep,lx++) {
            minr=large_number;
            for(q=e[0]+1;q<wl_seq_length_2d;q++) {
                f=e[q];
                i=(f&127)-64;
                j=(f>>7&127)-64;
                if((f&b2)==b2) {
                    compute_minimum(minr,xlo,xhi,ylo,yhi,i-1,j);
                    if((f&b1)==0) compute_minimum(minr,xlo,xhi,ylo,yhi,i+1,j);
                } else if((f&b1)==b1) compute_minimum(minr,xlo,xhi,ylo,yhi,i+1,j);
                if((f&b4)==b4) {
                    compute_minimum(minr,xlo,xhi,ylo,yhi,i,j-1);
                    if((f&b3)==0) compute_minimum(minr,xlo,xhi,ylo,yhi,i,j+1);
                } else if((f&b3)==b3) compute_minimum(minr,xlo,xhi,ylo,yhi,i,j+1);
            }
            q--;
            while(q>0) {
                radp[q]=minr;
                f=e[q];
                i=(f&127)-64;
                j=(f>>7&127)-64;
                compute_minimum(minr,xlo,xhi,ylo,yhi,i,j);
                q--;
            }
            *radp=minr;
            e+=wl_seq_length_2d;
            radp+=wl_seq_length_2d;
        }
    }
}

/** Checks that the numbers of blocks in the x and y directions are positive,
 * and that the total number of blocks fits in an int. If not, the routine
 * stops with a fatal error. The total is computed in floating point for the
 * check, so that it cannot overflow.
 * \param[in] (nx_,ny_) the numbers of blocks in the x and y directions.
 * \return The total number of blocks. */
int voro_base_2d::total_blocks(int nx_,int ny_) {
    if(nx_<1||ny_<1)
        voro_fatal_error("The number of blocks in each direction must be at least one",VOROPP_INTERNAL_ERROR);
    if(double(nx_)*double(ny_)>double(INT_MAX))
        voro_fatal_error("The total number of blocks is too large",VOROPP_MEMORY_ERROR);
    return nx_*ny_;
}

/** Computes the minimum distance from a subregion to a given block. If this
 * distance is smaller than the value of minr, then it passes
 * \param[in,out] minr a pointer to the current minimum distance. If the
 *                     distance computed in this function is smaller, then this
 *                     distance is set to the new one.
 * \param[out] (xlo,ylo) the lower coordinates of the subregion being
 *                       considered.
 * \param[out] (xhi,yhi) the upper coordinates of the subregion being
 *                       considered.
 * \param[in] (ti,tj) the coordinates of the block. */
void voro_base_2d::compute_minimum(double &minr,double &xlo,double &xhi,double &ylo,double &yhi,int ti,int tj) {
    double radsq,temp;
    if(ti>0) {temp=boxx*ti-xhi;radsq=temp*temp;}
    else if(ti<0) {temp=xlo-boxx*(1+ti);radsq=temp*temp;}
    else radsq=0;

    if(tj>0) {temp=boxy*tj-yhi;radsq+=temp*temp;}
    else if(tj<0) {temp=ylo-boxy*(1+tj);radsq+=temp*temp;}

    if(radsq<minr) minr=radsq;
}

#include "v_base_wl_2d.cc"

}
