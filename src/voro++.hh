// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file voro++.hh
 * \brief A file that loads all of the Voro++ header files. */

/** \mainpage Voro++ class reference manual
 * \section intro Introduction
 * Voro++ is a software library for computing the Voronoi tessellation in two
 * and three dimensions. A distinguishing feature of the Voro++ library is that
 * it carries out cell-based calculations, computing the Voronoi cell for each
 * particle individually, rather than computing the Voronoi tessellation as a
 * global network of vertices and edges. It is particularly well-suited for
 * applications that rely on cell-based statistics, where features of Voronoi
 * cells (eg. volume, centroid, number of faces) can be used to analyze a
 * system of particles.
 *
 * Voro++ is written in C++ and can be built as a static or shared library
 * that can be linked to. This manual provides a reference for every function
 * in the class structure. For a general overview of the program, see the
 * Voro++ website at https://math.lbl.gov/voro++/ and in particular the
 * example programs at https://math.lbl.gov/voro++/examples/ that demonstrate
 * many of the library's features. The example programs are also included in
 * the examples directory of the source code.
 *
 * Version 1.0 makes several changes that affect programs written for version
 * 0.4.6. The three-dimensional classes have been renamed with a "_3d" suffix,
 * so that for example the container class is now container_3d. The c_loop
 * classes have been replaced with C++ iterators, the pre_container classes
 * have been replaced with the particle_list classes, and the
 * container_periodic classes have been replaced with the container_triclinic
 * classes. Version 1.0 also adds two-dimensional computations, multithreading
 * with OpenMP, and tolerances that scale with the size of the system. All of
 * these features are described below.
 *
 * \section class C++ class structure
 * The code is structured around several C++ classes. The names of classes for
 * three-dimensional computations end in "_3d", and the names of classes for
 * two-dimensional computations end in "_2d". The voronoicell_base_3d class
 * contains all of the routines for constructing a single Voronoi cell. It
 * represents the cell as a collection of vertices that are connected by
 * edges, and there are routines for initializing, making, and outputting the
 * cell. The voronoicell_base_3d class forms the base of the voronoicell_3d
 * and voronoicell_neighbor_3d classes, which add specialized routines
 * depending on whether neighboring particle ID information for each face must
 * be tracked or not. Collectively, these classes are referred to as
 * "voronoicell classes" within the documentation.
 *
 * There is a hierarchy of classes that represent three-dimensional particle
 * systems. All of these are derived from the voro_base_3d class, which
 * contains constants that divide a three-dimensional system into a
 * rectangular grid of equally-sized rectangular blocks; this grid is used for
 * computational efficiency during the Voronoi calculations.
 *
 * The container_base_3d, container_3d, and container_poly_3d classes are then
 * derived from the voro_base_3d class to represent a particle system in a
 * specific three-dimensional rectangular box using both periodic and
 * non-periodic boundary conditions. In addition, the container_triclinic_base,
 * container_triclinic, and container_triclinic_poly classes represent a
 * particle system in a three-dimensional periodic domain, defined by three
 * periodicity vectors that represent a parallelepiped. Collectively, these
 * classes are referred to as "container classes" within the documentation.
 *
 * The voro_compute_3d template encapsulates all of the routines for computing
 * Voronoi cells. Each container class holds voro_compute_3d objects, one for
 * each thread, that access the container's particle system and compute the
 * Voronoi cells.
 *
 * There are several wall classes that can be used to apply certain boundary
 * conditions using additional plane cuts during the Voronoi cell computation.
 * Each container class provides iterators that can be used to loop over all of
 * the particles, over the particles in a certain region, or over a list of
 * particles that was stored in a particle_order class. The library also
 * contains the particle_list2, particle_list3, and particle_list4 classes,
 * that can be used as temporary storage when importing data of unknown size.
 * The two-dimensional classes follow the same structure, and they are
 * described in a separate section below.
 *
 * \section voronoicell The voronoicell classes
 * The voronoicell_3d class represents a single Voronoi cell as a convex
 * polyhedron, with a set of vertices that are connected by edges. The class
 * contains a variety of functions that can be used to compute and output the
 * Voronoi cell corresponding to a particular particle. The command init() can
 * be used to initialize a cell as a large rectangular box. The Voronoi cell
 * can then be computed by repeatedly cutting it with planes that correspond
 * to the perpendicular bisectors between that particle and its neighbors.
 *
 * This is achieved by using the plane() routine, which will recompute the
 * cell's vertices and edges after cutting it with a single plane. This is the
 * key routine in the voronoicell_3d class. It begins by exploiting the
 * convexity of the underlying cell, tracing between edges to work out if the
 * cell intersects the cutting plane. If it does not intersect, then the
 * routine immediately exits. Otherwise, it finds an edge or vertex that
 * intersects the plane, and from there, traces out a new face on the cell,
 * recomputing the edge and vertex structure accordingly.
 *
 * Once the cell is computed, there are many routines for computing features
 * of the Voronoi cell, such as its volume, surface area, centroid, or second
 * moment. There are also many routines for outputting features of the Voronoi
 * cell, or writing its shape in formats that can be read by Gnuplot or
 * POV-Ray.
 *
 * \subsection internal Internal data representation
 * The voronoicell_3d class has a public member p representing the number of
 * vertices. The polyhedral structure of the cell is stored in the following
 * arrays:
 *
 * - pts: a one-dimensional array of floating point numbers, that represent the
 *   position vectors x_0, x_1, ..., x_{p-1} of the polyhedron vertices
 *   relative to the particle. Each vertex uses three consecutive entries. The
 *   positions are stored at twice their true values, which simplifies the
 *   plane cutting calculations.
 * - nu: the order of each vertex n_0, n_1, ..., n_{p-1}, corresponding to
 *   the number of other vertices to which each is connected.
 * - ed: a two-dimensional table of edges and relations. For the ith vertex,
 *   ed[i] has 2n_i+1 elements. The first n_i elements are the edges e(j,i),
 *   where e(j,i) is the jth neighbor of vertex i. The edges are ordered
 *   according to a right-hand rule with respect to an outward-pointing normal.
 *   The next n_i elements are the relations l(j,i) which satisfy the property
 *   e(l(j,i),e(j,i)) = i. The final element of the ed[i] list is a back
 *   pointer used in memory allocation.
 *
 * In a very large number of cases, the values of n_i will be 3. This is
 * because the only way that a higher-order vertex can be created in the
 * plane() routine is if the cutting plane perfectly intersects an existing
 * vertex. For random particle arrangements with position vectors specified to
 * double precision this should happen very rarely. A preliminary version of
 * this code was quite successful with only making use of vertices of order 3.
 * However, when calculating millions of cells, it was found that this
 * approach is not robust, since a single floating point error can invalidate
 * the computation. This can also be a problem for cases featuring crystalline
 * arrangements of particles where the corresponding Voronoi cells may have
 * high-order vertices by construction.
 *
 * Because of this, Voro++ takes the approach that if an existing vertex is
 * within a small numerical tolerance of the cutting plane, it is treated as
 * being exactly on the plane, and the polyhedral topology is recomputed
 * accordingly. (The tolerance is described in the section on length scales
 * below.) However, while this improves robustness, it also adds the
 * complexity that n_i may no longer always be 3. This causes memory
 * management to be significantly more complicated, as different vertices
 * require a different number of elements in the ed[][] array. To accommodate
 * this, the voronoicell_3d class allocates edge memory in a different array
 * called mep[][], in such a way that all vertices of order k are held in
 * mep[k]. If vertex i has order k, then ed[i] points to memory within mep[k].
 * The array ed[][] is never directly initialized as a two-dimensional array
 * itself, but points at allocations within mep[][]. To the user, it appears
 * as though each row of ed[][] has a different number of elements. When
 * vertices are added or deleted, care must be taken to reorder and reassign
 * elements in these arrays.
 *
 * During the plane() routine, the code traces around the vertices of the
 * cell, and adds new vertices along edges which intersect the cutting plane
 * to create a new face. The values of l(j,i) are used in this computation, as
 * when the code is traversing from one vertex on the cell to another, this
 * information allows the code to immediately work out which edge of a vertex
 * points back to the one it came from. As new vertices are created, the
 * l(j,i) are also updated to ensure consistency. To ensure robustness, the
 * plane cutting algorithm should work with any possible combination of
 * vertices which are inside, outside, or exactly on the cutting plane.
 *
 * Vertices exactly on the cutting plane create some additional computational
 * difficulties. If there are two marginal vertices connected by an existing
 * edge, then it would be possible for duplicate edges to be created between
 * those two vertices, if the plane routine traces along both sides of this
 * edge while constructing the new face. The code recognizes these cases and
 * prevents the double edge from being formed. Another possibility is the
 * formation of vertices of order two or one. At the end of the plane cutting
 * routine, the code checks to see if any of these are present, removing the
 * order one vertices by just deleting them, and removing the order two
 * vertices by connecting the two neighbors of each vertex together. It is
 * possible that the removal of a single low-order vertex could result in the
 * creation of additional low-order vertices, so the process is applied
 * recursively until no more are left.
 *
 * \section two_d Two-dimensional computations
 * The library has a parallel set of classes for two-dimensional
 * computations. The voronoicell_2d and voronoicell_neighbor_2d classes
 * represent a single Voronoi cell as a convex polygon, which is computed by
 * repeatedly cutting it with lines. Since every vertex of a polygon is joined
 * to exactly two others, the data structure is much simpler than in three
 * dimensions: the vertices form a single loop, and for each vertex k, the
 * entries ed[2*k] and ed[2*k+1] hold the next and previous vertices
 * counter-clockwise around the cell. The routines vertices(),
 * edge_lengths(), normals(), and neighbors() all list their entries
 * counter-clockwise around the cell, starting from the same vertex, so that
 * entry k of each list refers to the edge from vertex k to vertex k+1. The
 * normal vectors point out of the cell.
 *
 * The container_2d and container_poly_2d classes represent a system of
 * particles in a rectangle that can be periodic or non-periodic in each
 * direction, and they compute the regular and radical Voronoi tessellations
 * respectively. They are derived from the voro_base_2d class, and they use
 * the voro_compute_2d template to compute the cells. Walls are derived from
 * the wall_2d class, and the library provides the wall_line and wall_circle
 * classes. The iterators, the multithreading routines, and the particle_list
 * classes work in the same way as in three dimensions, with the
 * subset_info_2d class used to select particles in a circle or a rectangle.
 * Routines that compute a volume in three dimensions compute an area in two
 * dimensions, so that for example area() and sum_cell_areas() take the place
 * of volume() and sum_cell_volumes().
 *
 * \section container The container classes
 * There are six container classes available for general usage. The
 * container_3d and container_poly_3d classes represent a system of particles
 * in a three-dimensional rectangular box, where each coordinate direction can
 * be periodic or non-periodic. The container_triclinic and
 * container_triclinic_poly classes represent a system of particles in a
 * three-dimensional domain that is periodic in all three directions, with
 * periodicity vectors (bx,0,0), (bxy,by,0), and (bxz,byz,bz). These classes
 * can represent any triclinic unit cell, and they replace the
 * container_periodic and container_periodic_poly classes of version 0.4.6.
 * The container_2d and container_poly_2d classes represent two-dimensional
 * systems. The classes with "poly" in their names store a radius for each
 * particle, and compute the radical Voronoi tessellation, in which the
 * cutting planes are shifted according to the particle radii.
 *
 * The container classes contain routines for importing particles from a text
 * file, and adding particles individually. They also contain a large number
 * of routines for analyzing and outputting the particle system, such as
 * sum_cell_volumes(), draw_cells_gnuplot(), draw_cells_pov(), and
 * print_custom(). Internally, the routines that compute Voronoi cells do so
 * by making use of the voro_compute_3d or voro_compute_2d template. Each
 * container class contains routines that tell the voro_compute template
 * about the specific geometry of this container.
 *
 * \subsection radical_precision Large radii in the radical tessellation
 * The power distance to a particle of radius r at distance d is
 * <tt>d*d-r*r</tt>. If r is much larger than d, rounding can remove the
 * contribution of d. For example, in double precision, subtracting the
 * square of 1e8 from either 0 or 0.25 gives the same result. In this regime
 * find_voronoi_cell() can return the wrong particle. A similar loss of
 * precision in compute_cell() can displace the cutting planes.
 *
 * If all radii are equal, use container_2d, container_3d, or
 * container_triclinic. The common squared radius cancels when comparing
 * power distances, so the regular tessellation gives the same cells.
 *
 * If the radii are large and nearly equal, let s be the smallest radius.
 * Using <tt>sqrt((r-s)*(r+s))</tt> in place of each radius r adds the same
 * constant <tt>s*s</tt> to every power distance. This preserves the cells
 * in exact arithmetic and avoids subtracting two large, rounded squares.
 * Keep the original radii separately if needed, since the container will
 * report the modified radii.
 *
 * \section voro_compute The voro_compute templates
 * The voro_compute_3d template encapsulates the routines for carrying out the
 * Voronoi cell computations. It contains data structures such as a mask and a
 * queue that are used in the computations. The voro_compute_3d template is
 * associated with a specific container class, and during the computation, it
 * calls routines in the container class to access the particle positions that
 * are stored there. The voro_compute_2d template carries out the same steps
 * in two dimensions.
 *
 * The key routine in this class is compute_cell(), which makes use of a
 * voronoicell class to construct a Voronoi cell for a specific particle in the
 * container. The basic approach that this function takes is to repeatedly cut
 * the Voronoi cell by planes corresponding to neighboring particles, and stop
 * when it recognizes that all the remaining particles in the container are
 * too far away to possibly influence the cell's shape. The code makes use of
 * two possible methods for working out when a cell computation is complete:
 *
 * - Radius test: if the maximum distance of a Voronoi cell
 *   vertex from the cell center is R, then no particles more than a distance
 *   2R away can possibly influence the cell. This a very fast computation to
 *   do, but it has no directionality: if the cell extends a long way in one
 *   direction then particles a long distance in other directions will still
 *   need to be tested.
 * - Region test: it is possible to test whether a specific region can
 *   possibly influence the cell by applying a series of plane tests at the
 *   point on the region which is closest to the Voronoi cell center. This is a
 *   slower computation to do, but it has directionality.
 *
 * Another useful observation is that the regions that need to be tested are
 * simply connected, meaning that if a particular region does not need to be
 * tested, then neighboring regions which are further away do not need to be
 * tested.
 *
 * For maximum efficiency, it was found that a hybrid approach making use of
 * both of the above tests worked well in practice. Radius tests work well for
 * the first few blocks, but switching to region tests after then prevent the
 * code from becoming extremely slow, due to testing over very large spherical
 * shells of particles. The compute_cell() routine therefore takes the
 * following approach:
 *
 * - Initialize the voronoicell class to fill the entire computational domain.
 * - Cut the cell by any wall objects that have been added to the container.
 * - Apply plane cuts to the cell corresponding to the other particles which
 *   are within the current particle's region.
 * - Test over a pre-computed worklist of neighboring regions, that have been
 *   ordered according to the minimum distance away from the particle's
 *   position. Apply radius tests after every few regions to see if the
 *   calculation can terminate.
 * - If the code reaches the end of the worklist, add all the neighboring
 *   regions to a new list.
 * - Carry out a region test on the first item of the list. If the region needs
 *   to be tested, apply the plane() routine for all of its particles, and then
 *   add any neighboring regions to the end of the list that need to be tested.
 *   Continue until the list has no elements left.
 *
 * The compute_cell() routine forms the basis of many other routines, such as
 * sum_cell_volumes() and draw_cells_gnuplot() that can be used to calculate
 * and draw the cells in a container.
 *
 * \section walls Wall computation
 * Wall computations are handled by making use of the pure virtual wall_3d
 * class. Specific wall types are derived from this class, and require the
 * specification of two routines: point_inside() that tests to see if a point
 * is inside a wall or not, and cut_cell() that cuts a cell according to the
 * wall's position. The walls can be added to the container using the
 * add_wall() command, and these are called each time a compute_cell() command
 * is carried out. At present, the wall_plane, wall_sphere, wall_cylinder, and
 * wall_cone classes are provided, although custom walls can be added by
 * creating new classes derived from the pure virtual class. In two
 * dimensions, walls are derived from the wall_2d class, and the wall_line and
 * wall_circle classes are provided. Walls can be added to container_3d,
 * container_poly_3d, container_2d, and container_poly_2d, but not to the
 * triclinic containers. Currently all wall types approximate the wall surface
 * with a single plane, which produces some small errors, but generally gives
 * good results for dense particle packings in direct contact with a wall
 * surface. It would be possible to create more accurate walls by making
 * cut_cell() routines that approximate the curved surface with multiple plane
 * cuts.
 *
 * The wall objects can be used for periodic calculations, although to obtain
 * valid results, the walls should also be periodic as well. For example, in a
 * domain that is periodic in the x direction, a cylinder aligned along the x
 * axis could be added. At present, the interior of all wall objects are
 * convex domains, and consequently any superposition of them will be a convex
 * domain also. Carrying out computations in non-convex domains poses some
 * problems, since this could theoretically lead to non-convex Voronoi cells,
 * which the internal data representation of the voronoicell classes does not
 * support. For non-convex cases where the wall surfaces feature just a small
 * amount of negative curvature (eg. a torus) approximating the curved surface
 * with a single plane cut may give an acceptable level of accuracy. For
 * non-convex cases that feature internal angles, the best strategy may be to
 * decompose the domain into several convex subdomains, carry out a
 * calculation in each, and then add the results together. The voronoicell
 * classes cannot be easily modified to handle non-convex cells as this would
 * fundamentally alter the algorithms that they use, and cases could arise
 * where a single plane cut could create several new faces as opposed to just
 * one.
 *
 * \section iterators Iterators
 * The container classes have a number of simple routines for calculating
 * Voronoi cells for all particles within them. However, in many situations it
 * is desirable to compute the cells directly, in order to analyze them in a
 * custom way, or to compute the cells for a specific subset of particles.
 * This can be achieved with the C++ iterators that each container provides,
 * which replace the c_loop classes of version 0.4.6. Each iterator points at a
 * c_info structure, which holds the block that a particle is stored in and
 * its position within the block. There are three iterators for use with the
 * container_3d and container_poly_3d classes:
 *
 * - iterator loops over all of the particles in a container. The range is
 *   given by con.begin() and con.end(), where con is the container.
 * - iterator_subset loops over a subset of particles in a container that lie
 *   within some geometrical region. The region is set up in a subset_info_3d
 *   object si, using setup_sphere() for particles in a sphere, setup_box()
 *   for particles in a rectangular box, or setup_intbox() for particles that
 *   lie within a range of internal computational blocks. The range is given
 *   by con.begin(si) and con.end(si).
 * - iterator_order loops over a specific list of particles that were
 *   previously stored in a particle_order object po, in the order in which
 *   they were stored. The range is given by con.begin(po) and con.end(po).
 *
 * For a given iterator it, the routine con.compute_cell(c,it) computes the
 * Voronoi cell of the particle and stores it in the voronoicell object c,
 * returning false if the cell could not be computed, for example because it
 * was removed entirely by a wall. The routines con.pos(it,x,y,z) and
 * con.pid(it) return the position and ID of the particle. For example, the
 * following code prints the ID and Voronoi cell volume of every particle in a
 * container_3d:
 * \code
 * voronoicell_3d c(con);
 * for(container_3d::iterator it=con.begin();it<con.end();it++)
 *     if(con.compute_cell(c,it)) printf("%d %g\n",con.pid(it),c.volume());
 * \endcode
 * The two-dimensional containers provide the same three iterators, using the
 * subset_info_2d class with setup_circle(), setup_box(), and setup_intbox().
 * The triclinic containers provide iterator and iterator_order. The
 * iterators are random-access iterators, so they can be used in OpenMP
 * loops, as described in the next section. The routines in the container
 * classes that draw or print all of the cells, such as draw_cells_gnuplot()
 * and print_custom(), loop over all of the particles; to draw or print a
 * subset of the cells, an iterator loop can be used with the corresponding
 * routines in the voronoicell classes, such as draw_gnuplot() and
 * output_custom().
 *
 * \section multithreading Multithreading
 * Voro++ can compute Voronoi cells using several threads at once, using
 * OpenMP. This requires the library to be compiled with OpenMP support, as
 * described in the README file. Programs that use multithreading should be
 * compiled with the same OpenMP flag, such as -fopenmp. If OpenMP is not
 * enabled, all of the routines below still work, using a single thread.
 *
 * The final argument to each container's constructor sets the maximum number
 * of threads that will be used for computing Voronoi cells, with a default of
 * one. The container creates a separate voro_compute object for each thread,
 * since these hold the working memory for computing a cell. The number of
 * threads can be changed later with change_number_thread(). If compute_cell()
 * is called from a thread whose OpenMP thread number is not smaller than this
 * maximum, the program stops with an error.
 *
 * Each thread also needs its own voronoicell object. A typical approach is to
 * create the cell inside an OpenMP parallel region, and then to use an OpenMP
 * loop over a container iterator, as in the following code, which computes
 * the total volume of the Voronoi cells using four threads:
 * \code
 * container_3d con(0,1,0,1,0,1,10,10,10,false,false,false,8,4);
 * // ... add particles to the container ...
 * double vol=0;
 * #pragma omp parallel num_threads(4)
 * {
 *     voronoicell_3d c(con);
 * #pragma omp for reduction(+:vol)
 *     for(container_3d::iterator it=con.begin();it<con.end();it++)
 *         if(con.compute_cell(c,it)) vol+=c.volume();
 * }
 * \endcode
 * The threads compute the cells in an unpredictable order, so care is needed
 * when writing output from several threads. The command-line utility uses an
 * OpenMP ordered loop, so that its output is the same for any number of
 * threads. In the container_3d and container_poly_3d classes, the
 * sum_cell_volumes() and compute_all_cells() routines use all of the threads
 * that the container was set up for. The other container routines that loop
 * over all of the cells, such as draw_cells_gnuplot() and print_custom(), use a
 * single thread.
 *
 * Particles can also be added to a container in parallel. The put() routines
 * must not be called from several threads at once, but put_parallel() can be.
 * If a block runs out of memory, put_parallel() stores the particle in an
 * overflow buffer. After all of the particles have been added,
 * put_reconcile_overflow() must be called from a single thread to move these
 * particles into the container, before any cells are computed and before
 * put() is used. The add_parallel() routine adds an array of particles in
 * parallel, giving them IDs from 0 upward, and calls put_reconcile_overflow()
 * itself. Routines that change the container, such as put(), clear(), and
 * compute_ghost_cell(), must not be called while other threads are using the
 * container.
 *
 * \section length_scale Length scales and tolerances
 * As described above, if a cutting plane passes within a small tolerance of
 * an existing vertex, then the vertex is treated as lying exactly on the
 * plane. In version 1.0, this tolerance is relative to the size of the
 * system. Each voronoicell object sets its tolerance when it is created, by
 * multiplying the tolerance constant in config.hh by the square of a length
 * scale. Cells that will be used with a container should therefore be created
 * with a reference to the container, as in voronoicell_3d c(con), which uses
 * a length scale based on the size of the container. A cell can also be
 * created with a given squared length scale, as in voronoicell_3d c(len_sq).
 * A cell created with no arguments assumes a length scale of default_length,
 * which is set to 1000 in config.hh. For a cell whose size is very different
 * from this, such as a cell in a container whose side lengths are 10^-6, the
 * length scale should be given explicitly. The same applies to the
 * two-dimensional voronoicell classes.
 *
 * \section particle_list The particle_list classes
 * Voro++ makes use of an internal computational grid of blocks that are used
 * to configure the code for maximum efficiency. As discussed on the library
 * website, the best performance is achieved for around 5 particles per block,
 * with anything in the range from 3 to 12 giving good performance. Usually
 * the size of the grid can be chosen by ensuring that the number of blocks is
 * equal to the number of particles divided by 5.
 *
 * However, this can be difficult to choose in cases when the number of
 * particles is not known a priori, and in these cases the particle_list
 * classes can be used. They replace the pre_container classes of version
 * 0.4.6. They can import an arbitrary number of particle positions from a
 * file, dynamically allocating memory in chunks as necessary. Once particles
 * are imported, the guess_optimal() routine can be called with the side
 * lengths of the container to guess an optimal block arrangement, and then
 * the setup() routine transfers the particles to a container that has been
 * created with this arrangement. By default, this procedure is used by the
 * command-line utility to enable it to work well with arbitrary sizes of
 * input data.
 *
 * The particle_list2 class stores two-dimensional positions, for use with the
 * container_2d class. The particle_list3 class stores either
 * three-dimensional positions, for use with the container_3d and
 * container_triclinic classes, or two-dimensional positions and radii, for
 * use with the container_poly_2d class. The particle_list4 class stores
 * three-dimensional positions and radii, for use with the container_poly_3d
 * and container_triclinic_poly classes. */

#ifndef VOROPP_HH
#define VOROPP_HH

#include "config.hh"
#include "common.hh"
#include "cell_2d.hh"
#include "cell_3d.hh"
#include "config.hh"
#include "container_2d.hh"
#include "container_3d.hh"
#include "container_tri.hh"
#include "particle_list.hh"
#include "rad_option.hh"
#include "unitcell.hh"
#include "v_base_2d.hh"
#include "v_base_3d.hh"
#include "v_compute_2d.hh"
#include "v_compute_3d.hh"
#include "wall.hh"
#include "wall_2d.hh"
#include "wall_3d.hh"
#include "worklist_2d.hh"
#include "worklist_3d.hh"
#include "iter_2d.hh"
#include "iter_3d.hh"

#endif
