// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file container_tri.hh
 * \brief Header file for the container_triclinic_base and related classes. */

#ifndef VOROPP_CONTAINER_TRI_HH
#define VOROPP_CONTAINER_TRI_HH

#include <cstdio>
#include <vector>

#include "config.hh"
#include "common.hh"
#include "rad_option.hh"
#include "particle_order.hh"
#include "cell_3d.hh"
#include "v_base_3d.hh"
#include "v_compute_3d.hh"
#include "unitcell.hh"

namespace voro {

/** \brief Class for representing a particle system in a 3D triclinic domain.
 *
 * This class represents a particle system in a three-dimensional triclinic
 * domain. The domain is defined by three periodicity vectors (bx,0,0),
 * (bxy,by,0), and (bxz,byz,bz) that represent a parallelepiped. Internally,
 * the class stores particles in the box 0<x<bx, 0<y<by, 0<z<bz, and constructs
 * periodic images of particles that are displaced by the three periodicity
 * vectors when they are necessary for the computation. The internal memory
 * structure for this class is significantly different from the
 * container_base_3d class in order to handle the dynamic construction of these
 * periodic images.
 *
 * The periodic images are made from the particles in the primary domain the
 * first time that they are needed, and are then kept for later computations.
 * If particles are added after some images have been made, then all of the
 * images are discarded, so that they are made again from the new set of
 * particles.
 *
 * The class is derived from the unitcell class, which encapsulates information
 * about the domain geometry, and the voro_base_3d class, which encapsulates
 * information about the underlying computational grid. */
class container_triclinic_base : public unitcell,  public voro_base_3d {
    public:
        const double max_len_sq;
        /** The lower y index (inclusive) of the primary domain within the
         * block structure. */
        int ey;
        /** The lower z index (inclusive) of the primary domain within the
         * block structure. */
        int ez;
        /** The upper y index (exclusive) of the primary domain within the
         * block structure. */
        int wy;
        /** The upper z index (exclusive) of the primary domain within the
         * block structure. */
        int wz;
        /** The total size of the block structure (including images) in the y
         * direction. */
        int oy;
        /** The total size of the block structure (including images) in the z
         * direction. */
        int oz;
        /** The total number of blocks. */
        int oxyz;
        /** This array holds the numerical IDs of each particle in each
         * computational box. */
        int **id;
        /** A two-dimensional array holding particle positions. For the derived
         * container_triclinic_poly class, this also holds particle radii. */
        double **p;
        /** This array holds the number of particles within each computational
         * box of the container. */
        int *co;
        /** This array holds the maximum amount of particle memory for each
         * computational box of the container. If the number of particles in a
         * particular box ever approaches this limit, more is allocated using
         * the add_particle_memory() function. */
        int *mem;
        /** An array holding information about periodic image construction at a
         * given location. */
        char *img;
        /** The initial amount of memory to allocate for particles for each
         * block. */
        const int init_mem;
        /** The amount of memory in the array structure for each particle. This
         * is set to 3 when the basic class is initialized, so that the array
         * holds (x,y,z) positions. If the container class is initialized as
         * part of the derived class container_triclinic_poly, then this is
         * set to 4, to also hold the particle radii. */
        const int ps;
        container_triclinic_base(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_,
                int nx_,int ny_,int nz_,int init_mem_,int ps_,int nt_);
        ~container_triclinic_base();
        /** Prints all particles in the container, including those that have
         * been constructed in image blocks. */
        inline void print_all_particles() {
            int ijk,q;
            for(ijk=0;ijk<oxyz;ijk++) for(q=0;q<co[ijk];q++)
                printf("%d %g %g %g\n",id[ijk][q],p[ijk][ps*q],p[ijk][ps*q+1],p[ijk][ps*q+2]);
        }
        void region_count();
        /** Initializes the Voronoi cell prior to a compute_cell operation for
         * a specific particle being carried out by a voro_compute class. The
         * cell is initialized to be the pre-computed unit Voronoi cell based
         * on planes formed by periodic images of the particle.
         * \param[in,out] c a reference to a voronoicell object.
         * \param[in] ijk the block that the particle is within.
         * \param[in] q the index of the particle within its block.
         * \param[in] (ci,cj,ck) the coordinates of the block in the container
         *                       coordinate system.
         * \param[out] (i,j,k) the coordinates of the test block relative to
         *                     the voro_compute coordinate system.
         * \param[out] (x,y,z) the position of the particle.
         * \param[out] disp a block displacement used internally by the
         *                  compute_cell routine.
         * \return True, since no walls are applied to the cell. */
        template<class v_cell>
        inline bool initialize_voronoicell(v_cell &c,int ijk,int q,int ci,int cj,int ck,int &i,int &j,int &k,double &x,double &y,double &z,int &disp) {
            c=unit_voro;
            double *pp=p[ijk]+ps*q;
            x=*(pp++);y=*(pp++);z=*pp;
            i=nx;j=ey;k=ez;
            return true;
        }
        /** Initializes parameters for a find_voronoi_cell call within the
         * voro_compute template.
         * \param[in] (ci,cj,ck) the coordinates of the test block in the
         *                       container coordinate system.
         * \param[in] ijk the index of the test block
         * \param[out] (i,j,k) the coordinates of the test block relative to
         *                     the voro_compute coordinate system.
         * \param[out] disp a block displacement used internally by the
         *                  find_voronoi_cell routine (but not needed in this
         *                  instance.) */
        inline void initialize_search(int ci,int cj,int ck,int ijk,int &i,int &j,int &k,int &disp) {
            i=nx;j=ey;k=ez;
        }
        /** Returns the position of a particle currently being computed
         * relative to the computational block that it is within. It is used to
         * select the optimal worklist entry to use.
         * \param[in] (x,y,z) the position of the particle.
         * \param[in] (ci,cj,ck) the block that the particle is within.
         * \param[out] (fx,fy,fz) the position relative to the block. */
        inline void frac_pos(double x,double y,double z,double ci,double cj,double ck,double &fx,double &fy,double &fz) {
            fx=x-boxx*ci;
            fy=y-boxy*(cj-ey);
            fz=z-boxz*(ck-ez);
        }
        /** Calculates the index of block in the container structure
         * corresponding to given coordinates.
         * \param[in] (ci,cj,ck) the coordinates of the original block in the
         *                       current computation, relative to the container
         *                       coordinate system.
         * \param[in] (ei,ej,ek) the displacement of the current block from the
         *                       original block.
         * \param[in,out] (qx,qy,qz) the periodic displacement that must be
         *                           added to the particles within the computed
         *                           block.
         * \param[in] disp a block displacement used internally by the
         *                 find_voronoi_cell and compute_cell routines (but not
         *                 needed in this instance.)
         * \return The block index. */
        inline int region_index(int ci,int cj,int ck,int ei,int ej,int ek,double &qx,double &qy,double &qz,int &disp) {
            int qi=ci+(ei-nx),qj=cj+(ej-ey),qk=ck+(ek-ez);
            int iv(step_div(qi,nx));if(iv!=0) {qx=iv*bx;qi-=nx*iv;} else qx=0;
            create_periodic_image(qi,qj,qk);
            return qi+nx*(qj+oy*qk);
        }
        void create_all_images();
        void check_compartmentalized();
        /** Sums up the total number of particles in the primary domain, not
         * counting any periodic images.
         * \return The number of particles. */
        inline int total_particles() {
            int tp=0;
            for(int k=ez;k<wz;k++)
                for(int *cop=co+nx*(ey+oy*k),*coe=cop+nx*ny;cop<coe;cop++) tp+=*cop;
            return tp;
        }
        /** Gets the position of the particle currently pointed at by an
         * iterator.
         * \param[in] cli a reference to the iterator.
         * \param[out] (x,y,z) the position of the particle. */
        template<class c_iter_3d>
        inline void pos(c_iter_3d &cli,double &x,double &y,double &z) {
            double *pp=p[cli->ijk]+ps*cli->q;
            x=*pp;y=pp[1];z=pp[2];
        }
        /** Returns the ID of the particle currently pointed at by an
         * iterator.
         * \param[in] cli a reference to the iterator.
         * \return The ID of the particle. */
        template<class c_iter_3d>
        inline int pid(c_iter_3d &cli) {
            return id[cli->ijk][cli->q];
        }

        friend class iterator;
        class iterator;
        iterator begin();
        iterator end();

        friend class iterator_order;
        class iterator_order;
        iterator_order begin(particle_order &vo);
        iterator_order end(particle_order &vo);
    protected:
        void add_particle_memory(int i,int m);
        void add_overflow_memory();
        bool put_locate_block(int &ijk,double &x,double &y,double &z);
        bool put_locate_block(int &ijk,double &x,double &y,double &z,int &ai,int &aj,int &ak);
        bool ghost_locate_block(int &ijk,double &x,double &y,double &z);
        void reset_images();
        /** Creates particles within an image block by copying them from the
         * primary domain and shifting them. If the given block is aligned with
         * the primary domain in the z-direction, the routine calls the simpler
         * create_side_image routine where the image block may comprise of
         * particles from up to two primary blocks. Otherwise is calls the more
         * complex create_vertical_image where the image block may comprise of
         * particles from up to four primary blocks.
         * \param[in] (di,dj,dk) the coordinates of the image block to create.
         */
        inline void create_periodic_image(int di,int dj,int dk) {
            if(di<0||di>=nx||dj<0||dj>=oy||dk<0||dk>=oz)
                voro_fatal_error("Constructing periodic image for nonexistent point",VOROPP_INTERNAL_ERROR);
#ifdef _OPENMP
            omp_set_lock(img_lock+dk);
#endif
            if(dk>=ez&&dk<wz) {
                if(dj<ey||dj>=wy) create_side_image(di,dj,dk);
            } else create_vertical_image(di,dj,dk);
#ifdef _OPENMP
            omp_unset_lock(img_lock+dk);
#endif
        }
        void create_side_image(int di,int dj,int dk);
        void create_vertical_image(int di,int dj,int dk);
        void put_image(int reg,int fijk,int l,double dx,double dy,double dz);
        /** Records that some periodic images have been made. Several threads
         * may do this at once, so the write is atomic. */
        inline void set_images_made() {
#pragma omp atomic write
            images_made=true;
        }
        inline bool remap(int &ai,int &aj,int &ak,int &ci,int &cj,int &ck,double &x,double &y,double &z,int &ijk);
        /** Returns the number of the current thread, checking that it is
         * less than the number of threads that the container was set up
         * for, so that it can safely be used to look up the per-thread
         * computation objects.
         * \return The thread number. */
        inline int t_num_checked() {
            const int tn=t_num();
            if(tn>=nt) voro_fatal_error("Thread number exceeds the number of threads given when the container was created; use change_number_thread to increase it",VOROPP_INTERNAL_ERROR);
            return tn;
        }
        /** Returns the number of threads to use for multithreaded insertion
         * of particles, which is at least one, and at most the number of
         * threads that the container was set up for.
         * \param[in] nt_ the requested number of threads.
         * \return The number of threads to use. */
        inline int insert_threads(int nt_) {
            return nt_<1?1:(nt_>nt?nt:nt_);
        }
        /** The maximum number of threads that can be used for computation. */
        int nt;
        /** The number of particles in the overflow buffer. */
        int oflow_co;
        /** The current size of the overflow buffer for multithreaded insertion
         * of particles. */
        int oflow_mem;
        /** An array of particle IDs and block information in the overflow
         * buffer. */
        int *ijk_m_id_oflow;
        /** An array of particle positions in the overflow buffer. */
        double *p_oflow;
        /** Whether any periodic images have been made since the particles in
         * the primary domain last changed. */
        bool images_made;
        /** The block containing a ghost particle while compute_ghost_cell is
         * running, or -1 otherwise. The ghost is the last particle in that
         * block, and it is left out when periodic images are made. */
        int ghost_ijk;
#ifdef _OPENMP
        omp_lock_t *img_lock;
#endif
};

/** \brief Extension of the container_triclinic_base class for computing regular
 * Voronoi tessellations.
 *
 * This class is an extension of the container_triclinic_base that has routines
 * specifically for computing the regular Voronoi tessellation with no
 * dependence on particle radii. */
class container_triclinic : public container_triclinic_base, public radius_mono {
    public:
        container_triclinic(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_,
                int nx_,int ny_,int nz_,int init_mem_,int number_thread=1);
        ~container_triclinic();
        void change_number_thread(int number_thread);
        void clear();
        void put(int i,double x,double y,double z);
        void put(int n,double x,double y,double z,int &ai,int &aj,int &ak);
        void put_parallel(int i,double x,double y,double z);
        void put_parallel(int i,double x,double y,double z,int &ai,int &aj,int &ak);
        void put(particle_order &vo,int n,double x,double y,double z);
        void put_reconcile_overflow();
        void add_parallel(const double *pt_list,int num,int nt_);
        void import(FILE *fp=stdin);
        void import(particle_order &vo,FILE *fp=stdin);
        /** Imports a list of particles from a file into the container.
         * Entries of four numbers (Particle ID, x position, y position, z
         * position) are searched for. If the file cannot be successfully
         * read, then the routine causes a fatal error.
         * \param[in] filename the name of the file to open and read from. */
        inline void import(const char* filename) {
            FILE *fp=safe_fopen(filename,"r");
            import(fp);
            fclose(fp);
        }
        /** Imports a list of particles from a file into the container.
         * Entries of four numbers (Particle ID, x position, y position, z
         * position) are searched for. In addition, the order in which
         * particles are read is saved into an ordering class. If the file
         * cannot be successfully read, then the routine causes a fatal
         * error.
         * \param[in,out] vo the ordering class to use.
         * \param[in] filename the name of the file to open and read from. */
        inline void import(particle_order &vo,const char* filename) {
            FILE *fp=safe_fopen(filename,"r");
            import(vo,fp);
            fclose(fp);
        }
        void compute_all_cells();
        double sum_cell_volumes();
        void draw_particles(FILE *fp=stdout);
        /** Dumps all of the particle IDs and positions to a file.
         * \param[in] filename the name of the file to write to. */
        inline void draw_particles(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_particles(fp);
            fclose(fp);
        }
        void draw_particles_pov(FILE *fp=stdout);
        /** Dumps all particle positions in POV-Ray format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_particles_pov(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_particles_pov(fp);
            fclose(fp);
        }
        void draw_cells_gnuplot(FILE *fp=stdout);
        /** Compute all Voronoi cells and saves the output in Gnuplot format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_cells_gnuplot(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_cells_gnuplot(fp);
            fclose(fp);
        }
        void draw_cells_pov(FILE *fp=stdout);
        /** Computes all Voronoi cells and saves the output in POV-Ray format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_cells_pov(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_cells_pov(fp);
            fclose(fp);
        }
        void print_custom(const char *format,FILE *fp=stdout);
        /** Computes all the Voronoi cells and saves customized information
         * about them.
         * \param[in] format the custom output string to use.
         * \param[in] filename the name of the file to write to. */
        inline void print_custom(const char *format,const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            print_custom(format,fp);
            fclose(fp);
        }
        bool find_voronoi_cell(double x,double y,double z,double &rx,double &ry,double &rz,int &pid);
        /** Computes the Voronoi cell for given particle.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] ijk the block that the particle is within.
         * \param[in] q the index of the particle within the block.
         * \return True if the cell was computed, and false if it was removed
         * entirely, because another particle has the same position. */
        template<class v_cell>
        inline bool compute_cell(v_cell &c,int ijk,int q) {
            int k=ijk/(nx*oy),ijkt=ijk-(nx*oy)*k,j=ijkt/nx,i=ijkt-j*nx;
            const int tn=t_num_checked();
            return vc[tn]->compute_cell(c,ijk,q,i,j,k);
        }
        /** Computes the Voronoi cell for a particle currently being referenced
         * by an iterator.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] cli the iterator to use.
         * \return True if the cell was computed, and false if it was removed
         * entirely, because another particle has the same position. */
        template<class v_cell,class c_iter_3d>
        inline bool compute_cell(v_cell &c,c_iter_3d &cli) {
            return compute_cell(c,cli->ijk,cli->q);
        }
        /** Computes the Voronoi cell for a ghost particle at a given location.
         * The ghost is added to the container temporarily, and it is left out
         * of any periodic images made during the computation, so that the
         * container is unchanged afterwards. Leaving it out of the images does
         * not change its cell, since the unit Voronoi cell that the
         * computation starts from already accounts for the ghost's own
         * periodic images. This routine changes the container while it runs,
         * so it must not be called while other threads are using the
         * container.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] (x,y,z) the location of the ghost particle.
         * \return True if the cell was computed, and false if it was removed
         * entirely, because another particle has the same position. */
        template<class v_cell>
        inline bool compute_ghost_cell(v_cell &c,double x,double y,double z) {
            int ijk;
            if(!ghost_locate_block(ijk,x,y,z)) return false;
            double *pp=p[ijk]+3*co[ijk]++;
            *(pp++)=x;*(pp++)=y;*pp=z;
            ghost_ijk=ijk;
            bool q=compute_cell(c,ijk,co[ijk]-1);
            ghost_ijk=-1;
            co[ijk]--;
            return q;
        }
    private:
        void put_parallel_internal(int i,int ijk,double x,double y,double z);
        /** An array of pointers to Voronoi computation objects for use by the
         * different threads. */
        voro_compute_3d<container_triclinic> **vc;
        friend class voro_compute_3d<container_triclinic>;
};

/** \brief Extension of the container_triclinic_base class for computing radical
 * Voronoi tessellations.
 *
 * This class is an extension of container_triclinic_base that has routines
 * specifically for computing the radical Voronoi tessellation that depends
 * on the particle radii.
 * \see \ref radical_precision */
class container_triclinic_poly : public container_triclinic_base, public radius_poly_3d {
    public:
        container_triclinic_poly(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_,
                int nx_,int ny_,int nz_,int init_mem_,int number_thread=1);
        ~container_triclinic_poly();
        void change_number_thread(int number_thread);
        void clear();
        void put(int n,double x,double y,double z,double r);
        void put(int n,double x,double y,double z,double r,int &ai,int &aj,int &ak);
        void put_parallel(int i,double x,double y,double z,double r);
        void put_parallel(int i,double x,double y,double z,double r,int &ai,int &aj,int &ak);
        void put(particle_order &vo,int n,double x,double y,double z,double r);
        void put_reconcile_overflow();
        void add_parallel(const double *pt_list,int num,int nt_);
        void import(FILE *fp=stdin);
        void import(particle_order &vo,FILE *fp=stdin);
        /** Imports a list of particles from a file into the container.
         * Entries of five numbers (Particle ID, x position, y position, z
         * position, radius) are searched for. If the file cannot be
         * successfully read, then the routine causes a fatal error.
         * \param[in] filename the name of the file to open and read from. */
        inline void import(const char* filename) {
            FILE *fp=safe_fopen(filename,"r");
            import(fp);
            fclose(fp);
        }
        /** Imports a list of particles from a file into the container.
         * Entries of five numbers (Particle ID, x position, y position, z
         * position, radius) are searched for. In addition, the order in which
         * particles are read is saved into an ordering class. If the file
         * cannot be successfully read, then the routine causes a fatal
         * error.
         * \param[in,out] vo the ordering class to use.
         * \param[in] filename the name of the file to open and read from. */
        inline void import(particle_order &vo,const char* filename) {
            FILE *fp=safe_fopen(filename,"r");
            import(vo,fp);
            fclose(fp);
        }
        void compute_all_cells();
        double sum_cell_volumes();
        void draw_particles(FILE *fp=stdout);
        /** Dumps all of the particle IDs, positions and radii to a file.
         * \param[in] filename the name of the file to write to. */
        inline void draw_particles(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_particles(fp);
            fclose(fp);
        }
        void draw_particles_pov(FILE *fp=stdout);
        /** Dumps all the particle positions in POV-Ray format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_particles_pov(const char *filename) {
            FILE *fp(safe_fopen(filename,"w"));
            draw_particles_pov(fp);
            fclose(fp);
        }
        void draw_cells_gnuplot(FILE *fp=stdout);
        /** Compute all Voronoi cells and saves the output in Gnuplot format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_cells_gnuplot(const char *filename) {
            FILE *fp(safe_fopen(filename,"w"));
            draw_cells_gnuplot(fp);
            fclose(fp);
        }
        void draw_cells_pov(FILE *fp=stdout);
        /** Computes all Voronoi cells and saves the output in POV-Ray format.
         * \param[in] filename the name of the file to write to. */
        inline void draw_cells_pov(const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            draw_cells_pov(fp);
            fclose(fp);
        }
        void print_custom(const char *format,FILE *fp=stdout);
        /** Computes all the Voronoi cells and saves customized information
         * about them.
         * \param[in] format the custom output string to use.
         * \param[in] filename the name of the file to write to. */
        inline void print_custom(const char *format,const char *filename) {
            FILE *fp=safe_fopen(filename,"w");
            print_custom(format,fp);
            fclose(fp);
        }
        /** Computes the Voronoi cell for given particle.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] ijk the block that the particle is within.
         * \param[in] q the index of the particle within the block.
         * \return True if the cell was computed, and false if it was removed
         * entirely. This can happen because of neighboring particles with
         * larger radii, or because another particle has the same position and
         * radius. */
        template<class v_cell>
        inline bool compute_cell(v_cell &c,int ijk,int q) {
            int k=ijk/(nx*oy),ijkt=ijk-(nx*oy)*k,j=ijkt/nx,i=ijkt-j*nx;
            const int tn=t_num_checked();
            return vc[tn]->compute_cell(c,ijk,q,i,j,k);
        }
        /** Computes the Voronoi cell for a particle currently being referenced
         * by an iterator.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] cli the iterator to use.
         * \return True if the cell was computed, and false if it was removed
         * entirely. This can happen because of neighboring particles with
         * larger radii, or because another particle has the same position and
         * radius. */
        template<class v_cell,class c_iter_3d>
        inline bool compute_cell(v_cell &c,c_iter_3d &cli) {
            return compute_cell(c,cli->ijk,cli->q);
        }
        /** Computes the Voronoi cell for a ghost particle at a given
         * location. The ghost is added to the container temporarily, and it
         * is left out of any periodic images made during the computation, so
         * that the container is unchanged afterwards. Leaving it out of the
         * images does not change its cell, since the unit Voronoi cell that
         * the computation starts from already accounts for the ghost's own
         * periodic images. This routine changes the container while it runs,
         * so it must not be called while other threads are using the
         * container.
         * \param[out] c a Voronoi cell class in which to store the computed
         *               cell.
         * \param[in] (x,y,z) the location of the ghost particle.
         * \param[in] r the radius of the ghost particle.
         * \return True if the cell was computed, and false if it was removed
         * entirely. This can happen because of neighboring particles with
         * larger radii, or because another particle has the same position and
         * radius. */
        template<class v_cell>
        inline bool compute_ghost_cell(v_cell &c,double x,double y,double z,double r) {
            int ijk;
            if(!ghost_locate_block(ijk,x,y,z)) return false;
            double *pp=p[ijk]+4*co[ijk]++,tm=max_radius;
            *(pp++)=x;*(pp++)=y;*(pp++)=z;*pp=r;
            if(r>max_radius) max_radius=r;
            ghost_ijk=ijk;
            bool q=compute_cell(c,ijk,co[ijk]-1);
            ghost_ijk=-1;
            co[ijk]--;max_radius=tm;
            return q;
        }
        bool find_voronoi_cell(double x,double y,double z,double &rx,double &ry,double &rz,int &pid);
    private:
        void put_parallel_internal(int i,int ijk,double x,double y,double z,double r);
        /** An array of pointers to Voronoi computation objects for use by the
         * different threads. */
        voro_compute_3d<container_triclinic_poly> **vc;
        /** An array for storing the maximum radii computed per thread. */
        double *max_r;
        friend class voro_compute_3d<container_triclinic_poly>;
};

}

#endif
