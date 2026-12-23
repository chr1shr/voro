// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file config.hh
 * \brief Global configuration file for setting various compile-time options.
 */

#ifndef VOROPP_CONFIG_HH
#define VOROPP_CONFIG_HH

#include <limits>

/** The version of Voro++, as a string and as separate numbers, so that other
 * programs can check which version they are compiled against. */
#define VOROPP_VERSION "1.0.0"
#define VOROPP_VERSION_MAJOR 1
#define VOROPP_VERSION_MINOR 0
#define VOROPP_VERSION_PATCH 0

namespace voro {

// These constants set the initial memory allocation for the Voronoi cell
/** The initial memory allocation for the number of vertices. */
const int init_vertices=256;
/** The initial memory allocation for the maximum vertex order. */
const int init_vertex_order=64;
/** The initial memory allocation for the number of regular vertices of order
 * 3. */
const int init_3_vertices=256;
/** The initial memory allocation for the number of vertices of higher order.
 */
const int init_n_vertices=8;
/** The initial size for the delete stack. */
const int init_delete_size=256;
/** The initial size for the auxiliary delete stack. */
const int init_delete2_size=256;
/** The initial size for the extra search stack. */
const int init_xsearch_size=32;
/** The initial size for the wall pointer array. */
const int init_wall_size=32;
/** The default initial size for the ordering class. */
const int init_ordering_size=4096;
/** The initial size of the particle_list chunk index. */
const int init_chunk_size=256;
/** The initial size of the overflow buffer for adding particles to the
 * container using multithreading. */
const int init_overflow_size=32;

// If the initial memory is too small, the program dynamically allocates more.
// However, if the limits below are reached, then the program bails out.
/** The maximum memory allocation for the number of vertices. */
const int max_vertices=67108864;
/** The maximum memory allocation for the maximum vertex order. */
const int max_vertex_order=2048;
/** The maximum memory allocation for any particular order of vertex. */
const int max_n_vertices=67108864;
/** The maximum size for the delete stack. */
const int max_delete_size=67108864;
/** The maximum size for the auxiliary delete stack. */
const int max_delete2_size=67108864;
/** The maximum size for the extra search stack. */
const int max_xsearch_size=67108864;
/** The maximum amount of particle memory allocated for a single region. */
const int max_particle_memory=67108864;
/** The maximum size for the wall pointer array. */
const int max_wall_size=2048;
/** The maximum size for the ordering class. */
const int max_ordering_size=67108864;
/** The maximum size for the particle_list chunk index. */
const int max_chunk_size=65536;
/** The maximum size of the overflow buffer for adding particles to
 * the container using multithreading. */
const int max_overflow_size=67108864;

/** The chunk size in the particle_list classes. */
const int particle_list_chunk_size=4096;

#ifndef VOROPP_VERBOSE
/** Voro++ can print a number of different status and debugging messages to
 * notify the user of special behavior, and this macro sets the amount which
 * are displayed. At level 0, no messages are printed. At level 1, messages
 * about unusual cases during cell construction are printed, such as when the
 * plane routine bails out due to floating point problems. At level 2, general
 * messages about memory expansion are printed. At level 3, technical details
 * about memory management are printed. */
#define VOROPP_VERBOSE 2
#endif

/** The relative tolerance used to decide whether a vertex lies exactly on a
 * cutting plane. It is not a distance. Each Voronoi cell multiplies it by the
 * square of the cell's length scale (see default_length) to obtain its own
 * tolerance tol, which has units of squared length, and compares tol to the
 * plane test quantities that it computes, which also have units of squared
 * length. Hence the tolerance grows and shrinks with the size of the system,
 * and the results do not depend on the units used for the particle positions.
 */
const double tolerance=10.*std::numeric_limits<double>::epsilon();

/** The ratio of a three-dimensional Voronoi cell's larger tolerance big_tol to
 * its tolerance tol. The larger tolerance is used when deciding whether a
 * cutting plane cannot possibly intersect the cell. */
const double big_tolerance_fac=20.;

/** The length scale assumed by a Voronoi cell that is created without a
 * container or a length scale. The cell's tolerances are set relative to the
 * square of this length, so a cell with a very different size should be
 * created with its own length scale, as in voronoicell_3d c(con) or
 * voronoicell_3d c(max_len_sq). */
const double default_length=1000.;

/** Particle positions are rejected if they lie further than this number of
 * blocks outside the container, or if they are not finite numbers, since the
 * block indices would otherwise overflow the integer type. */
const double max_block_offset=1073741824.;

/** The maximum total number of blocks in a container's grid. The block
 * arrays are indexed with the int type, so the total must stay well below
 * the largest int. */
const int max_blocks=1<<30;

/** A macro that stops the compiler from making inlined copies of a function.
 * There is no standard way to do this in C++98, so on an unrecognized compiler
 * it has no effect. */
#if defined(__GNUC__)
#define VOROPP_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define VOROPP_NOINLINE __declspec(noinline)
#else
#define VOROPP_NOINLINE
#endif

/** A large number that is used in the computation. */
const double large_number=std::numeric_limits<double>::max();

/** A radius to use as a placeholder when no other information is available. */
const double default_radius=0.5;

/** The maximum number of shells of periodic images to test over. */
const int max_unit_voro_shells=10;

/** A guess for the optimal number of particles per block in two-dimensional
 * computations, used to set up the container grid. */
const double optimal_particles_2d=4.2;

/** A guess for the optimal number of particles per block in three-dimensional
 * computations, used to set up the container grid. */
const double optimal_particles_3d=5.6;

/** If this is set to 1, then the code reports any instances of particles being
 * put outside of the container geometry. */
#define VOROPP_REPORT_OUT_OF_BOUNDS 0

/** Voro++ returns this status code if there is a file-related error, such as
 * not being able to open file. */
#define VOROPP_FILE_ERROR 1

/** Voro++ returns this status code if there is a memory allocation error, if
 * one of the safe memory limits is exceeded. */
#define VOROPP_MEMORY_ERROR 2

/** Voro++ returns this status code if there is any type of internal error, if
 * it detects that representation of the Voronoi cell is inconsistent. This
 * status code will generally indicate a bug, and the developer should be
 * contacted. */
#define VOROPP_INTERNAL_ERROR 3

/** Voro++ returns this status code if it could not interpret the command line
 * arguments passed to the command line utility. */
#define VOROPP_CMD_LINE_ERROR 4

}

#endif
