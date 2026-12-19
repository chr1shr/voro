// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file c_info.hh
 * \brief Header file for c_info class for pointing at particles in the
 * container. */

#ifndef VOROPP_C_INFO_HH
#define VOROPP_C_INFO_HH

namespace voro {

/** The types of geometrical region that a subset iterator can loop over. */
enum subset_mode {
    /** Particles inside a sphere, set up with subset_info_3d::setup_sphere.
     */
    sphere,
    /** Particles inside a circle, set up with subset_info_2d::setup_circle.
     */
    circle,
    /** Particles inside a rectangular box, set up with setup_box. */
    box,
    /** All particles in a range of blocks, without testing the position of
     * each particle. This is used by setup_intbox, and by setup_sphere,
     * setup_circle, and setup_box when their bounds_test argument is false.
     */
    no_check
};

/** \brief A structure that points at a particle in a container.
 *
 * Containers store particles in a grid of blocks. This structure holds the
 * index of a particle's block, and the position of the particle within that
 * block. Dereferencing a container iterator gives a c_info structure, so that
 * it->ijk and it->q give the block and the position for the iterator it. */
struct c_info {
    /** A particle block index. */
    int ijk;
    /** The index of a particle within the block. */
    int q;
    /** Constructs the structure without setting its values. */
    c_info() {}
    /** Constructs the structure for a given particle.
     * \param[in] ijk_ the block index.
     * \param[in] q_ the index of the particle within the block. */
    c_info(int ijk_,int q_) : ijk(ijk_), q(q_) {}
    /** Sets the structure to point at a given particle.
     * \param[in] ijk_ the block index.
     * \param[in] q_ the index of the particle within the block. */
    inline void set(int ijk_,int q_) {
        ijk=ijk_;q=q_;
    }
};

}

#endif
