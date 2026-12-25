// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file container_tri.cc
 * \brief Function implementations for the container_triclinic_base and
 * related classes. */

#include <cmath>
#include <cstring>
#include <climits>

#include "container_tri.hh"
#include "iter_3d.hh"

namespace voro {

/** The largest magnitude of a particle coordinate, measured in units of the
 * block size, that is accepted when placing a particle into a triclinic
 * container. Positions are checked against this limit before they are
 * converted to block indices, so that the conversions to integers cannot
 * overflow. */
static const double max_block_coord=1073741824.;

/** Checks that the grid, memory, and thread parameters for a triclinic
 * container are valid, and stops with an error message if they are not.
 * \param[in] (nx_,ny_,nz_) the number of grid blocks in each of the three
 *                          coordinate directions.
 * \param[in] init_mem_ the initial memory allocation for each block.
 * \param[in] nt_ the maximum number of threads.
 * \return The number of grid blocks in the x direction. This allows the
 * routine to be called in the constructor's initializer list, so that the
 * checks are done before any memory is allocated. */
static int check_tri_parameters(int nx_,int ny_,int nz_,int init_mem_,int nt_) {
    if(nx_<1||ny_<1||nz_<1)
        voro_fatal_error("The number of blocks in each direction must be at least one",VOROPP_MEMORY_ERROR);
    if(init_mem_<1||init_mem_>max_particle_memory)
        voro_fatal_error("The initial memory per block must be at least one, and at most max_particle_memory",VOROPP_MEMORY_ERROR);
    if(nt_<1) voro_fatal_error("The number of threads must be at least one",VOROPP_MEMORY_ERROR);
    return nx_;
}

/** Computes the total number of blocks in a triclinic container, including
 * the image blocks, and stops with an error message if it is too large. The
 * limit ensures that the block indices, and the indices of the search mask
 * used by the voro_compute_3d class (which has at most three times as many
 * entries), can be stored as integers.
 * \param[in] (nx_,ny_,nz_) the number of blocks of the primary domain in each
 *                          direction.
 * \param[in] (ey_,ez_) the number of layers of image blocks on each side of
 *                      the primary domain in the y and z directions.
 * \return The total number of blocks. */
static int check_tri_blocks(int nx_,int ny_,int nz_,int ey_,int ez_) {
    if(double(nx_)*(double(ny_)+2.*ey_)*(double(nz_)+2.*ez_)>INT_MAX/3)
        voro_fatal_error("The total number of blocks, including the periodic images, is too large",VOROPP_MEMORY_ERROR);
    return nx_*(ny_+2*ey_)*(nz_+2*ez_);
}

/** The class constructor sets up the geometry of the container, computing
 * the unit Voronoi cell and the number of layers of image blocks that are
 * needed around the primary domain. It divides the primary domain into a
 * rectangular grid of blocks, and allocates memory for each of these for
 * storing particle positions and IDs. Memory for the image blocks is allocated
 * when the periodic images are made.
 * \param[in] (bx_) The x coordinate of the first unit vector.
 * \param[in] (bxy_,by_) The x and y coordinates of the second unit vector.
 * \param[in] (bxz_,byz_,bz_) The x, y, and z coordinates of the third unit
 *                            vector.
 * \param[in] (nx_,ny_,nz_) the number of grid blocks in each of the three
 *                       coordinate directions.
 * \param[in] init_mem_ the initial memory allocation for each block.
 * \param[in] ps_ the number of floating point entries to store for each
 *                particle.
 * \param[in] nt_ the maximum number of threads that will be used for Voronoi
 *                computations. */
container_triclinic_base::container_triclinic_base(double bx_,double bxy_,double by_,
        double bxz_,double byz_,double bz_,int nx_,int ny_,int nz_,int init_mem_,int ps_,int nt_)
    : unitcell(bx_,bxy_,by_,bxz_,byz_,bz_),
    voro_base_3d(check_tri_parameters(nx_,ny_,nz_,init_mem_,nt_),ny_,nz_,bx_/nx_,by_/ny_,bz_/nz_),
    max_len_sq(unit_voro.max_radius_squared()),
    ey(int(max_uv_y*ysp+1)), ez(int(max_uv_z*zsp+1)), wy(ny+ey), wz(nz+ez),
    oy(ny+2*ey), oz(nz+2*ez), oxyz(check_tri_blocks(nx,ny,nz,ey,ez)), id(new int*[oxyz]), p(new double*[oxyz]),
    co(new int[oxyz]), mem(new int[oxyz]), img(new char[oxyz]), init_mem(init_mem_), ps(ps_),
    nt(nt_), oflow_co(0), oflow_mem(init_overflow_size),
    ijk_m_id_oflow(new int[3*oflow_mem]), p_oflow(new double[ps*oflow_mem]),
    images_made(false), ghost_ijk(-1) {
    int i,j,k,l;

    // Clear the global arrays
    int *pp=co;while(pp<co+oxyz) *(pp++)=0;
    pp=mem;while(pp<mem+oxyz) *(pp++)=0;
    char *cp=img;while(cp<img+oxyz) *(cp++)=0;

    // Set up memory for the blocks in the primary domain
    for(k=ez;k<wz;k++) for(j=ey;j<wy;j++) for(i=0;i<nx;i++) {
        l=i+nx*(j+oy*k);
        mem[l]=init_mem;
        id[l]=new int[init_mem];
        p[l]=new double[ps*init_mem];
    }

    // Create the locks used to avoid race conditions in image creation
#ifdef _OPENMP
    img_lock=new omp_lock_t[oz];
    for(int i=0;i<oz;i++) omp_init_lock(img_lock+i);
#endif
}

/** The container destructor frees the dynamically allocated memory. */
container_triclinic_base::~container_triclinic_base() {

    // Delete the lock array
#ifdef _OPENMP
    for(int i=0;i<oz;i++){
        omp_destroy_lock(img_lock+i);
    }
    delete [] img_lock;
#endif

    // Delete the per-block arrays
    for(int l=oxyz-1;l>=0;l--) if(mem[l]>0) {
        delete [] p[l];
        delete [] id[l];
    }

    // Delete the overflow arrays
    delete [] p_oflow;
    delete [] ijk_m_id_oflow;

    // Delete the block arrays
    delete [] img;
    delete [] mem;
    delete [] co;
    delete [] p;
    delete [] id;
}

/** The class constructor sets up the geometry of the container.
 * \param[in] (bx_) The x coordinate of the first unit vector.
 * \param[in] (bxy_,by_) The x and y coordinates of the second unit vector.
 * \param[in] (bxz_,byz_,bz_) The x, y, and z coordinates of the third unit
 *                            vector.
 * \param[in] (nx_,ny_,nz_) the number of grid blocks in each of the three
 *                coordinate directions.
 * \param[in] init_mem_ the initial memory allocation for each block.
 * \param[in] nt_ the maximum number of threads that will be used for Voronoi
 *                computations. */
container_triclinic::container_triclinic(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_,
    int nx_,int ny_,int nz_,int init_mem_,int nt_)
    : container_triclinic_base(bx_,bxy_,by_,bxz_,byz_,bz_,nx_,ny_,nz_,init_mem_,3,nt_),
    vc(new voro_compute_3d<container_triclinic>*[nt]) {
    // Allocate one Voronoi computation object per thread. The loop runs in
    // parallel, so that each thread allocates its own object in nearby
    // memory, but every object is allocated even if fewer threads are
    // available or OpenMP is disabled.
#pragma omp parallel for num_threads(nt) schedule(static,1)
    for(int l=0;l<nt;l++) vc[l]=new voro_compute_3d<container_triclinic>(*this,2*nx_+1,2*ey+1,2*ez+1);
}

/** The class destructor frees the dynamically allocated memory. */
container_triclinic::~container_triclinic(){
    for(int l=0;l<nt;l++) delete vc[l];
    delete [] vc;
}

/** Changes the maximum number of threads that can be used in multithreaded
 * computations.
 * \param[in] nt_ the new maximum number of threads. */
void container_triclinic::change_number_thread(int nt_){
    if(nt_<1) voro_fatal_error("The number of threads must be at least one",VOROPP_MEMORY_ERROR);

    // Delete the previous Voronoi computation objects
    for(int l=0;l<nt;l++) delete vc[l];
    delete [] vc;

    // Allocate the new Voronoi computation objects
    nt=nt_;
    vc=new voro_compute_3d<container_triclinic>*[nt];
    // Allocate one Voronoi computation object per thread. The loop runs in
    // parallel, so that each thread allocates its own object in nearby
    // memory, but every object is allocated even if fewer threads are
    // available or OpenMP is disabled.
#pragma omp parallel for num_threads(nt) schedule(static,1)
    for(int l=0;l<nt;l++) vc[l]=new voro_compute_3d<container_triclinic>(*this,2*nx+1,2*ey+1,2*ez+1);
}

/** The class constructor sets up the geometry of the container.
 * \param[in] (bx_) The x coordinate of the first unit vector.
 * \param[in] (bxy_,by_) The x and y coordinates of the second unit vector.
 * \param[in] (bxz_,byz_,bz_) The x, y, and z coordinates of the third unit
 *                            vector.
 * \param[in] (nx_,ny_,nz_) the number of grid blocks in each of the three
 *                coordinate directions.
 * \param[in] init_mem_ the initial memory allocation for each block.
 * \param[in] nt_ the maximum number of threads that will be used for Voronoi
 *                computations. */
container_triclinic_poly::container_triclinic_poly(double bx_,double bxy_,double by_,double bxz_,double byz_,double bz_,
    int nx_,int ny_,int nz_,int init_mem_,int nt_)
    : container_triclinic_base(bx_,bxy_,by_,bxz_,byz_,bz_,nx_,ny_,nz_,init_mem_,4,nt_),
    vc(new voro_compute_3d<container_triclinic_poly>*[nt]), max_r(new double[nt]) {
    for(int j=0;j<nt;j++) max_r[j]=0.;
    // Allocate one Voronoi computation object per thread. The loop runs in
    // parallel, so that each thread allocates its own object in nearby
    // memory, but every object is allocated even if fewer threads are
    // available or OpenMP is disabled.
#pragma omp parallel for num_threads(nt) schedule(static,1)
    for(int l=0;l<nt;l++) vc[l]=new voro_compute_3d<container_triclinic_poly>(*this,2*nx_+1,2*ey+1,2*ez+1);
    ppr=p;
}

/** The class destructor frees the dynamically allocated memory. */
container_triclinic_poly::~container_triclinic_poly() {
    for(int l=0;l<nt;l++) delete vc[l];
    delete [] max_r;
    delete [] vc;
}

/** Changes the maximum number of threads that can be used in multithreaded
 * computations.
 * \param[in] nt_ the new maximum number of threads. */
void container_triclinic_poly::change_number_thread(int nt_){
    if(nt_<1) voro_fatal_error("The number of threads must be at least one",VOROPP_MEMORY_ERROR);

    // Fold the per-thread maximum radii into the global value, so that no
    // information from put_parallel calls is lost. Then delete the previous
    // Voronoi computation objects and maximum radius array.
    for(int l=0;l<nt;l++) if(max_radius<max_r[l]) max_radius=max_r[l];
    for(int l=0;l<nt;l++) delete vc[l];
    delete [] vc;
    delete [] max_r;

    // Allocate the new Voronoi computation objects and maximum radius array
    nt=nt_;
    max_r=new double[nt];
    for(int j=0;j<nt;j++) max_r[j]=0.;
    vc=new voro_compute_3d<container_triclinic_poly>*[nt];
    // Allocate one Voronoi computation object per thread. The loop runs in
    // parallel, so that each thread allocates its own object in nearby
    // memory, but every object is allocated even if fewer threads are
    // available or OpenMP is disabled.
#pragma omp parallel for num_threads(nt) schedule(static,1)
    for(int l=0;l<nt;l++) vc[l]=new voro_compute_3d<container_triclinic_poly>(*this,2*nx+1,2*ey+1,2*ez+1);
}

/** Puts a particle into the correct region of the container, using a
 * thread-safe routine that can be called by several threads at once. No memory
 * is allocated: if a block is full, the particle is stored in an overflow
 * buffer instead. After all particles have been added, put_reconcile_overflow()
 * must be called to move them into the blocks, before any Voronoi cells are
 * computed. This routine must not be called from more threads than the
 * container was set up for.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle. */
void container_triclinic::put_parallel(int i,double x,double y,double z) {
    int ai,aj,ak,ci,cj,ck,ijk;
    if(remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) put_parallel_internal(i,ijk,x,y,z);
}

/** Puts a particle into the correct region of the container, also returning
 * the periodic image that it was in. This uses a thread-safe routine that can
 * be called by several threads at once. No memory is allocated: if a block is
 * full, the particle is stored in an overflow buffer instead. After all
 * particles have been added, put_reconcile_overflow() must be called to move
 * them into the blocks, before any Voronoi cells are computed. This routine
 * must not be called from more threads than the container was set up for.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[out] (ai,aj,ak) the periodic image displacement that the particle is
 *                        in, with (0,0,0) corresponding to the primary domain.
 */
void container_triclinic::put_parallel(int i,double x,double y,double z,int &ai,int &aj,int &ak) {
    int ci,cj,ck,ijk;
    if(remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) put_parallel_internal(i,ijk,x,y,z);
}

/** Put a particle into the correct region of the container, after it has been
 * remapped into the primary domain.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] ijk the block that it is within.
 * \param[in] (x,y,z) the position vector of the inserted particle. */
void container_triclinic::put_parallel_internal(int i,int ijk,double x,double y,double z) {

    // Find the unique available slot number in the block, using an atomic
    // increment of the counter
    int m;
#pragma omp atomic capture
    m=co[ijk]++;

    // If the slot is within the available allocated memory, then add it
    // directly
    if(m<mem[ijk]){
        id[ijk][m]=i;
        double *pp=p[ijk]+3*m;
        *pp=x;pp[1]=y;pp[2]=z;
    } else {

        // Otherwise, store it into the overflow array to reconcile later.
        // This routine can only be accessed by one thread at a time, in
        // case the overflow buffer needs to be extended.
#pragma omp critical(voro_overflow)
        {
            if(oflow_co>=oflow_mem) add_overflow_memory();
            int *idp=ijk_m_id_oflow+3*oflow_co;
            *idp=ijk;idp[1]=m;idp[2]=i;
            double *pp=p_oflow+3*oflow_co++;
            *pp=x;pp[1]=y;pp[2]=z;
        }
    }
}

/** Increases the size of the overflow buffer for multithreaded insertion of
 * particles into the container. */
void container_triclinic_base::add_overflow_memory() {

    // Calculate the size of the extended array and check it is within the
    // limit
    oflow_mem<<=1;
    if(oflow_mem>max_overflow_size)
        voro_fatal_error("Maximum overflow memory size exceeded",VOROPP_MEMORY_ERROR);
#if VOROPP_VERBOSE >=3
    fprintf(stderr,"Overflow memory scaled up to %d\n",oflow_mem);
#endif

    // Copy integer information from old array to new
    int *ijk_m_id_new=new int[3*oflow_mem];
    memcpy(ijk_m_id_new,ijk_m_id_oflow,3*sizeof(int)*oflow_co);
    delete [] ijk_m_id_oflow;
    ijk_m_id_oflow=ijk_m_id_new;

    // Copy floating point information from old array to new
    double *p_new=new double[ps*oflow_mem];
    memcpy(p_new,p_oflow,sizeof(double)*ps*oflow_co);
    delete [] p_oflow;
    p_oflow=p_new;
}

/** Adds an array of particle positions to the container using multithreaded
 * insertion, giving the particles IDs 0, 1, 2, and so on. The overflow buffer
 * is reconciled at the end, so the container is ready for computing cells.
 * \param[in] pt_list a pointer to the array of positions, stored as (x,y,z)
 *                    triplets.
 * \param[in] num the number of particles.
 * \param[in] nt_ the number of threads to use. It is reduced to the number of
 *                threads that the container was set up for, if it is larger.
 */
void container_triclinic::add_parallel(const double *pt_list,int num,int nt_) {
#pragma omp parallel for num_threads(insert_threads(nt_))
    for(int i=0;i<num;i++){
        const double *pp=pt_list+3*i;
        put_parallel(i,*pp,pp[1],pp[2]);
    }
    put_reconcile_overflow();
}

/** Adds the particles stored in the overflow buffer to the container. This
 * must be called after particles have been added with put_parallel, and
 * before any Voronoi cells are computed. */
void container_triclinic::put_reconcile_overflow() {

    // Particles may have been added to the primary domain by put_parallel, so
    // any periodic images that have been made are out of date
    if(images_made) reset_images();

    // Consider each of the particles in the buffer
    double *op=p_oflow;
    for(int *idp=ijk_m_id_oflow;idp<ijk_m_id_oflow+3*oflow_co;) {

        // Add particle memory if needed to store this particle
        int ijk=*(idp++),m=*(idp++);
        if(m>=mem[ijk]) add_particle_memory(ijk,m);

        // Store the particle information
        id[ijk][m]=*(idp++);
        double *pp=p[ijk]+3*m;
        *pp=*(op++);pp[1]=*(op++);pp[2]=*(op++);
    }

    // All particles in the overflow buffer have been considered, so set the
    // overflow counter to zero
    oflow_co=0;
}

/** Puts a particle into the correct region of the container, using a
 * thread-safe routine that can be called by several threads at once. No memory
 * is allocated: if a block is full, the particle is stored in an overflow
 * buffer instead. After all particles have been added, put_reconcile_overflow()
 * must be called to move them into the blocks, before any Voronoi cells are
 * computed. This routine must not be called from more threads than the
 * container was set up for.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle. */
void container_triclinic_poly::put_parallel(int i,double x,double y,double z,double r) {
    int ai,aj,ak,ci,cj,ck,ijk;
    if(remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) put_parallel_internal(i,ijk,x,y,z,r);
}

/** Puts a particle into the correct region of the container, also returning
 * the periodic image that it was in. This uses a thread-safe routine that can
 * be called by several threads at once. No memory is allocated: if a block is
 * full, the particle is stored in an overflow buffer instead. After all
 * particles have been added, put_reconcile_overflow() must be called to move
 * them into the blocks, before any Voronoi cells are computed. This routine
 * must not be called from more threads than the container was set up for.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle.
 * \param[out] (ai,aj,ak) the periodic image displacement that the particle is
 *                        in, with (0,0,0) corresponding to the primary domain.
 */
void container_triclinic_poly::put_parallel(int i,double x,double y,double z,double r,int &ai,int &aj,int &ak) {
    int ci,cj,ck,ijk;
    if(remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) put_parallel_internal(i,ijk,x,y,z,r);
}

/** Put a particle into the correct region of the container, after it has been
 * remapped into the primary domain.
 * \param[in] i the numerical ID of the inserted particle.
 * \param[in] ijk the block that it is within.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle. */
void container_triclinic_poly::put_parallel_internal(int i,int ijk,double x,double y,double z,double r) {

    // Update the per-thread maximum radius
    int tn=t_num_checked();
    if(max_r[tn]<r) max_r[tn]=r;

    // Find the unique available slot number in the block, using an atomic
    // increment of the counter
    int m;
#pragma omp atomic capture
    m=co[ijk]++;

    // If the slot is within the available allocated memory, then add it directly
    if(m<mem[ijk]){
        id[ijk][m]=i;
        double *pp=p[ijk]+4*m;
        *pp=x;pp[1]=y;pp[2]=z;pp[3]=r;
    } else {

        // Otherwise, store it into the overflow array to reconcile later.
        // This routine can only be accessed by one thread at a time, in
        // case the overflow buffer needs to be extended.
#pragma omp critical(voro_overflow)
        {
            if(oflow_co>=oflow_mem) add_overflow_memory();
            int *idp=ijk_m_id_oflow+3*oflow_co;
            *idp=ijk;idp[1]=m;idp[2]=i;
            double *pp=p_oflow+4*oflow_co++;
            *pp=x;pp[1]=y;pp[2]=z;pp[3]=r;
        }
    }
}

/** Adds an array of particle positions to the container using multithreaded
 * insertion, giving the particles IDs 0, 1, 2, and so on. The overflow buffer
 * is reconciled at the end, so the container is ready for computing cells.
 * \param[in] pt_list a pointer to the array of positions, stored as (x,y,z,r)
 *                    quadruplets.
 * \param[in] num the number of particles.
 * \param[in] nt_ the number of threads to use. It is reduced to the number of
 *                threads that the container was set up for, if it is larger.
 */
void container_triclinic_poly::add_parallel(const double *pt_list,int num,int nt_){
#pragma omp parallel for num_threads(insert_threads(nt_))
    for(int i=0;i<num;i++) {
        const double *pp=pt_list+4*i;
        put_parallel(i,*pp,pp[1],pp[2],pp[3]);
    }
    put_reconcile_overflow();
}

/** Adds the particles stored in the overflow buffer to the container. This
 * must be called after particles have been added with put_parallel, and
 * before any Voronoi cells are computed. */
void container_triclinic_poly::put_reconcile_overflow() {

    // Particles may have been added to the primary domain by put_parallel, so
    // any periodic images that have been made are out of date
    if(images_made) reset_images();

    // Compute the global maximum radius using the per-thread values
    for(int i=0;i<nt;i++) {
        if(max_radius<max_r[i]) max_radius=max_r[i];
        max_r[i]=0.;
    }

    // Consider each of the particles in the buffer
    double *op=p_oflow;
    for(int *idp=ijk_m_id_oflow;idp<ijk_m_id_oflow+3*oflow_co;) {

        // Add particle memory if needed to store this particle
        int ijk=*(idp++),m=*(idp++);
        if(m>=mem[ijk]) add_particle_memory(ijk,m);

        // Store the particle information
        id[ijk][m]=*(idp++);
        double *pp=p[ijk]+4*m;
        *pp=*(op++);pp[1]=*(op++);
        pp[2]=*(op++);pp[3]=*(op++);
    }

    // All particles in the overflow buffer have been considered, so set the
    // overflow counter to zero
    oflow_co=0;
}

/** Put a particle into the correct region of the container.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle. */
void container_triclinic::put(int n,double x,double y,double z) {
    int ijk;
    if(put_locate_block(ijk,x,y,z)) {
        id[ijk][co[ijk]]=n;
        double *pp=p[ijk]+3*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*pp=z;
    }
}

/** Put a particle into the correct region of the container.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle. */
void container_triclinic_poly::put(int n,double x,double y,double z,double r) {
    int ijk;
    if(put_locate_block(ijk,x,y,z)) {
        id[ijk][co[ijk]]=n;
        double *pp=p[ijk]+4*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*(pp++)=z;*pp=r;
        if(max_radius<r) max_radius=r;
    }
}

/** Put a particle into the correct region of the container.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[out] (ai,aj,ak) the periodic image displacement that the particle is
 *                        in, with (0,0,0) corresponding to the primary domain.
 */
void container_triclinic::put(int n,double x,double y,double z,int &ai,int &aj,int &ak) {
    int ijk;
    if(put_locate_block(ijk,x,y,z,ai,aj,ak)) {
        id[ijk][co[ijk]]=n;
        double *pp=p[ijk]+3*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*pp=z;
    }
}

/** Put a particle into the correct region of the container.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle.
 * \param[out] (ai,aj,ak) the periodic image displacement that the particle is
 *                        in, with (0,0,0) corresponding to the primary domain.
 */
void container_triclinic_poly::put(int n,double x,double y,double z,double r,int &ai,int &aj,int &ak) {
    int ijk;
    if(put_locate_block(ijk,x,y,z,ai,aj,ak)) {
        id[ijk][co[ijk]]=n;
        double *pp=p[ijk]+4*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*(pp++)=z;*pp=r;
        if(max_radius<r) max_radius=r;
    }
}

/** Put a particle into the correct region of the container, also recording
 * into which region it was stored.
 * \param[in] vo the ordering class in which to record the region.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle. */
void container_triclinic::put(particle_order &vo,int n,double x,double y,double z) {
    int ijk;
    if(put_locate_block(ijk,x,y,z)) {
        id[ijk][co[ijk]]=n;
        vo.add(ijk,co[ijk]);
        double *pp=p[ijk]+3*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*pp=z;
    }
}

/** Put a particle into the correct region of the container, also recording
 * into which region it was stored.
 * \param[in] vo the ordering class in which to record the region.
 * \param[in] n the numerical ID of the inserted particle.
 * \param[in] (x,y,z) the position vector of the inserted particle.
 * \param[in] r the radius of the particle. */
void container_triclinic_poly::put(particle_order &vo,int n,double x,double y,double z,double r) {
    int ijk;
    if(put_locate_block(ijk,x,y,z)) {
        id[ijk][co[ijk]]=n;
        vo.add(ijk,co[ijk]);
        double *pp=p[ijk]+4*co[ijk]++;
        *(pp++)=x;*(pp++)=y;*(pp++)=z;*pp=r;
        if(max_radius<r) max_radius=r;
    }
}

/** Takes a particle position vector and computes the block into which it
 * should be stored, remapping the position into the primary domain. It makes
 * sure that the block has space for one more particle, and it discards any
 * periodic images that have been made, since they will be out of date once
 * the particle is added.
 * \param[out] ijk the block index.
 * \param[in,out] (x,y,z) the particle position, remapped into the primary
 *                        domain if necessary.
 * \return True if the particle can be placed into the container, and false
 * if its position is not finite or is too far from the primary domain. */
bool container_triclinic_base::put_locate_block(int &ijk,double &x,double &y,double &z) {
    int ai,aj,ak;
    return put_locate_block(ijk,x,y,z,ai,aj,ak);
}

/** Takes a particle position vector and computes the block into which it
 * should be stored, remapping the position into the primary domain. It makes
 * sure that the block has space for one more particle, and it discards any
 * periodic images that have been made, since they will be out of date once
 * the particle is added.
 * \param[out] ijk the block index.
 * \param[in,out] (x,y,z) the particle position, remapped into the primary
 *                        domain if necessary.
 * \param[out] (ai,aj,ak) the periodic image displacement that the particle is
 *                        in, with (0,0,0) corresponding to the primary domain.
 * \return True if the particle can be placed into the container, and false
 * if its position is not finite or is too far from the primary domain. */
bool container_triclinic_base::put_locate_block(int &ijk,double &x,double &y,double &z,int &ai,int &aj,int &ak) {
    int ci,cj,ck;
    if(!remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) return false;

    // A new particle is about to be added to the primary domain, so any
    // periodic images that have been made are out of date
    if(images_made) reset_images();
    if(co[ijk]==mem[ijk]) add_particle_memory(ijk,co[ijk]);
    return true;
}

/** Takes the position of a ghost particle and computes the block index into
 * which it should be temporarily stored, making sure that there is space for
 * it. The periodic images are kept, since the ghost is left out of them.
 * \param[out] ijk the block index.
 * \param[in,out] (x,y,z) the ghost position, remapped into the primary domain
 *                        if necessary.
 * \return True if the ghost can be placed into the container, and false if
 * its position is not finite or is too far from the primary domain. */
bool container_triclinic_base::ghost_locate_block(int &ijk,double &x,double &y,double &z) {
    int ai,aj,ak,ci,cj,ck;
    if(!remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) return false;
    if(co[ijk]==mem[ijk]) add_particle_memory(ijk,co[ijk]);
    return true;
}

/** Removes all of the periodic images, so that they will be made again from
 * the current particles in the primary domain when they are next needed. The
 * memory of the image blocks is kept for reuse. */
void container_triclinic_base::reset_images() {
    for(int k=0;k<oz;k++) for(int j=0;j<oy;j++) if(k<ez||k>=wz||j<ey||j>=wy) {
        int *cop=co+nx*(j+oy*k);
        for(int i=0;i<nx;i++) cop[i]=0;
    }
    for(char *cp=img;cp<img+oxyz;cp++) *cp=0;
    images_made=false;
}

/** Takes a position vector and remaps it into the primary domain. Before each
 * coordinate is converted to a block index, the routine checks that it is
 * finite and within max_block_coord blocks of the primary domain, so that the
 * conversion to an integer cannot overflow. The checks are written so that
 * they also fail for NaN.
 * \param[out] (ai,aj,ak) the periodic image displacement that the vector is in,
 *                        with (0,0,0) corresponding to the primary domain.
 * \param[out] (ci,cj,ck) the index of the block that the position vector is
 *                        within, once it has been remapped.
 * \param[in,out] (x,y,z) the position vector to consider, which is remapped
 *                        into the primary domain during the routine.
 * \param[out] ijk the block index that the vector is within.
 * \return True if the vector was remapped, and false if it is not finite or
 * is too far from the primary domain. In the latter case, (ai,aj,ak) are set
 * to zero, and the other outputs should not be used. */
inline bool container_triclinic_base::remap(int &ai,int &aj,int &ak,int &ci,int &cj,int &ck,double &x,double &y,double &z,int &ijk) {

    // Remap particle in the z direction if necessary
    double sc=z*zsp;
    if(!(fabs(sc)<max_block_coord)) {ai=aj=ak=0;return false;}
    ck=step_int(sc);
    if(ck<0||ck>=nz) {
        ak=step_div(ck,nz);
        z-=ak*bz;y-=ak*byz;x-=ak*bxz;ck-=ak*nz;
    } else ak=0;

    // Remap particle in the y direction if necessary
    sc=y*ysp;
    if(!(fabs(sc)<max_block_coord)) {ai=aj=ak=0;return false;}
    cj=step_int(sc);
    if(cj<0||cj>=ny) {
        aj=step_div(cj,ny);
        y-=aj*by;x-=aj*bxy;cj-=aj*ny;
    } else aj=0;

    // Remap particle in the x direction if necessary
    sc=x*xsp;
    if(!(fabs(sc)<max_block_coord)) {ai=aj=ak=0;return false;}
    ci=step_int(sc);
    if(ci<0||ci>=nx) {
        ai=step_div(ci,nx);
        x-=ai*bx;ci-=ai*nx;
    } else ai=0;

    cj+=ey;ck+=ez;
    ijk=ci+nx*(cj+oy*ck);
    return true;
}

/** Takes a vector and finds the particle whose Voronoi cell contains that
 * vector. This is equivalent to finding the particle which is nearest to the
 * vector.
 * \param[in] (x,y,z) the vector to test.
 * \param[out] (rx,ry,rz) the position of the particle whose Voronoi cell
 *                        contains the vector. This may point to a particle in
 *                        a periodic image of the primary domain.
 * \param[out] pid the ID of the particle.
 * \return True if a particle was found. If the container has no particles,
 * then the search will not find a Voronoi cell and false is returned. */
bool container_triclinic::find_voronoi_cell(double x,double y,double z,double &rx,double &ry,double &rz,int &pid) {
    int ai,aj,ak,ci,cj,ck,ijk;
    particle_record_3d w;
    double mrs;

    // Remap the vector into the primary domain and then search for the Voronoi
    // cell that it is within. If the vector is not finite or is too far from
    // the primary domain, then report that no cell was found.
    if(!remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) return false;
    vc[t_num_checked()]->find_voronoi_cell(x,y,z,ci,cj,ck,ijk,w,mrs);

    if(w.ijk!=-1) {

        // Assemble the position vector of the particle to be returned,
        // applying a periodic remapping if necessary
        ci+=w.di;if(ci<0||ci>=nx) ai+=step_div(ci,nx);
        rx=p[w.ijk][3*w.l]+ak*bxz+aj*bxy+ai*bx;
        ry=p[w.ijk][3*w.l+1]+ak*byz+aj*by;
        rz=p[w.ijk][3*w.l+2]+ak*bz;
        pid=id[w.ijk][w.l];
        return true;
    }
    return false;
}

/** Takes a vector and finds the particle whose Voronoi cell contains that
 * vector. Additional wall classes are not considered by this routine.
 * \param[in] (x,y,z) the vector to test.
 * \param[out] (rx,ry,rz) the position of the particle whose Voronoi cell
 *                        contains the vector. If the container is periodic,
 *                        this may point to a particle in a periodic image of
 *                        the primary domain.
 * \param[out] pid the ID of the particle.
 * \return True if a particle was found. If the container has no particles,
 * then the search will not find a Voronoi cell and false is returned. */
bool container_triclinic_poly::find_voronoi_cell(double x,double y,double z,double &rx,double &ry,double &rz,int &pid) {
    int ai,aj,ak,ci,cj,ck,ijk;
    particle_record_3d w;
    double mrs;

    // Remap the vector into the primary domain and then search for the Voronoi
    // cell that it is within. If the vector is not finite or is too far from
    // the primary domain, then report that no cell was found.
    if(!remap(ai,aj,ak,ci,cj,ck,x,y,z,ijk)) return false;
    vc[t_num_checked()]->find_voronoi_cell(x,y,z,ci,cj,ck,ijk,w,mrs);

    if(w.ijk!=-1) {

        // Assemble the position vector of the particle to be returned,
        // applying a periodic remapping if necessary
        ci+=w.di;if(ci<0||ci>=nx) ai+=step_div(ci,nx);
        rx=p[w.ijk][4*w.l]+ak*bxz+aj*bxy+ai*bx;
        ry=p[w.ijk][4*w.l+1]+ak*byz+aj*by;
        rz=p[w.ijk][4*w.l+2]+ak*bz;
        pid=id[w.ijk][w.l];
        return true;
    }
    return false;
}

/** Increase memory for a particular region.
 * \param[in] i the index of the region to reallocate.
 * \param[in] m a minimum size for the reallocated region. */
void container_triclinic_base::add_particle_memory(int i,int m) {

    // Calculate the new memory size. A block with no memory starts at the
    // initial size, and otherwise the size is doubled. In both cases, the
    // size is doubled further until the block can hold entry m. Carry out a
    // check on the memory allocation size, and print a status message if
    // requested.
    int omem=mem[i],nmem=omem==0?init_mem:omem<<1;
    while(m>=nmem&&nmem<=max_particle_memory) nmem<<=1;
    if(nmem>max_particle_memory)
        voro_fatal_error("Absolute maximum memory allocation exceeded",VOROPP_MEMORY_ERROR);
#if VOROPP_VERBOSE >=3
    fprintf(stderr,"Particle memory in region %d scaled up to %d\n",i,nmem);
#endif

    // Allocate new memory and copy in the contents of any old arrays
    int *idp=new int[nmem];
    double *pp=new double[ps*nmem];
    if(omem>0) {
        memcpy(idp,id[i],sizeof(int)*omem);
        memcpy(pp,p[i],ps*sizeof(double)*omem);
        delete [] id[i];
        delete [] p[i];
    }

    // Update the pointers and the memory size
    id[i]=idp;p[i]=pp;mem[i]=nmem;
}

/** Import a list of particles from an open file stream into the container.
 * Entries of four numbers (Particle ID, x position, y position, z position)
 * are searched for. If the file cannot be successfully read, then the routine
 * causes a fatal error.
 * \param[in] fp the file handle to read from. */
void container_triclinic::import(FILE *fp) {
    int i,j;
    double x,y,z;
    while((j=fscanf(fp,"%d %lg %lg %lg",&i,&x,&y,&z))==4) put(i,x,y,z);
    if(j!=EOF) voro_fatal_error("File import error",VOROPP_FILE_ERROR);
}

/** Import a list of particles from an open file stream, also storing the order
 * in which the particles are read. Entries of four numbers (Particle ID, x
 * position, y position, z position) are searched for. If the file cannot be
 * successfully read, then the routine causes a fatal error.
 * \param[in,out] vo a reference to an ordering class to use.
 * \param[in] fp the file handle to read from. */
void container_triclinic::import(particle_order &vo,FILE *fp) {
    int i,j;
    double x,y,z;
    while((j=fscanf(fp,"%d %lg %lg %lg",&i,&x,&y,&z))==4) put(vo,i,x,y,z);
    if(j!=EOF) voro_fatal_error("File import error",VOROPP_FILE_ERROR);
}

/** Import a list of particles from an open file stream into the container.
 * Entries of five numbers (Particle ID, x position, y position, z position,
 * radius) are searched for. If the file cannot be successfully read, then the
 * routine causes a fatal error.
 * \param[in] fp the file handle to read from. */
void container_triclinic_poly::import(FILE *fp) {
    int i,j;
    double x,y,z,r;
    while((j=fscanf(fp,"%d %lg %lg %lg %lg",&i,&x,&y,&z,&r))==5) put(i,x,y,z,r);
    if(j!=EOF) voro_fatal_error("File import error",VOROPP_FILE_ERROR);
}

/** Import a list of particles from an open file stream, also storing the order
 * in which the particles are read. Entries of four numbers (Particle ID, x
 * position, y position, z position, radius) are searched for. If the file
 * cannot be successfully read, then the routine causes a fatal error.
 * \param[in,out] vo a reference to an ordering class to use.
 * \param[in] fp the file handle to read from. */
void container_triclinic_poly::import(particle_order &vo,FILE *fp) {
    int i,j;
    double x,y,z,r;
    while((j=fscanf(fp,"%d %lg %lg %lg %lg",&i,&x,&y,&z,&r))==5) put(vo,i,x,y,z,r);
    if(j!=EOF) voro_fatal_error("File import error",VOROPP_FILE_ERROR);
}

/** Outputs a list of all the blocks in the primary domain along with the
 * number of particles stored within each. The image blocks are not included,
 * and the blocks are numbered from (0,0,0). */
void container_triclinic_base::region_count() {
    int i,j,k;
    for(k=0;k<nz;k++) for(j=0;j<ny;j++) for(i=0;i<nx;i++)
        printf("Region (%d,%d,%d): %d particles\n",i,j,k,co[i+nx*(j+ey+oy*(k+ez))]);
}

/** Clears a container of particles, including any particles waiting in the
 * overflow buffer. */
void container_triclinic::clear() {
    for(int *cop=co;cop<co+oxyz;cop++) *cop=0;
    char *cp=img;while(cp<img+oxyz) *(cp++)=0;
    oflow_co=0;images_made=false;
}

/** Clears a container of particles, including any particles waiting in the
 * overflow buffer, and also resets the maximum radius to zero. */
void container_triclinic_poly::clear() {
    for(int *cop=co;cop<co+oxyz;cop++) *cop=0;
    char *cp=img;while(cp<img+oxyz) *(cp++)=0;
    oflow_co=0;images_made=false;
    max_radius=0;
    for(int l=0;l<nt;l++) max_r[l]=0.;
}

/** This routine creates all periodic images of the particles. It is meant for
 * diagnostic purposes only, since usually periodic images are dynamically
 * created when they are referenced. */
void container_triclinic_base::create_all_images() {
    int i,j,k;
    for(k=0;k<oz;k++) for(j=0;j<oy;j++) for(i=0;i<nx;i++) create_periodic_image(i,j,k);
}

/** Checks that the particles within each block lie within that block's bounds.
 * This is useful for diagnosing problems with periodic image computation. */
void container_triclinic_base::check_compartmentalized() {
    int c,l,i,j,k;
    double mix,miy,miz,max,may,maz,*pp;
    for(k=l=0;k<oz;k++) for(j=0;j<oy;j++) for(i=0;i<nx;i++,l++) if(mem[l]>0) {

        // Compute the block's bounds, adding in a small tolerance
        mix=i*boxx-tolerance;max=mix+boxx+tolerance;
        miy=(j-ey)*boxy-tolerance;may=miy+boxy+tolerance;
        miz=(k-ez)*boxz-tolerance;maz=miz+boxz+tolerance;

        // Print entries for any particles that lie outside the block's
        // bounds
        for(pp=p[l],c=0;c<co[l];c++,pp+=ps) if(*pp<mix||*pp>max||pp[1]<miy||pp[1]>may||pp[2]<miz||pp[2]>maz)
            printf("%d %d %d %d %f %f %f %f %f %f %f %f %f\n",
                   id[l][c],i,j,k,*pp,pp[1],pp[2],mix,max,miy,may,miz,maz);
    }
}

/** Creates particles within an image block that is aligned with the primary
 * domain in the z axis. In this case, the image block may be comprised of
 * particles from two primary blocks. The routine considers these two primary
 * blocks, and adds the needed particles to the image. The remaining particles
 * from the primary blocks are also filled into the neighboring images.
 * \param[in] (di,dj,dk) the index of the block to consider. The z index must
 *             satisfy ez<=dk<wz. */
void container_triclinic_base::create_side_image(int di,int dj,int dk) {
    int l,dijk=di+nx*(dj+oy*dk),odijk,ima=step_div(dj-ey,ny);
    int qua=di+step_int(-ima*bxy*xsp),quadiv=step_div(qua,nx);
    int fi=qua-quadiv*nx,fijk=fi+nx*(dj-ima*ny+oy*dk);
    double dis=ima*bxy+quadiv*bx,switchx=di*boxx-ima*bxy-quadiv*bx,adis;
    if(img[dijk]==3) return;
    set_images_made();

    // Left image computation
    if((img[dijk]&1)==0) {
        if(di>0) {
            odijk=dijk-1;adis=dis;
        } else {
            odijk=dijk+nx-1;adis=dis+bx;
        }
        img[odijk]|=2;
        for(l=0;l<co[fijk];l++) {
            if(p[fijk][ps*l]>switchx) put_image(dijk,fijk,l,dis,by*ima,0);
            else put_image(odijk,fijk,l,adis,by*ima,0);
        }
    }

    // Right image computation
    if((img[dijk]&2)==0) {
        if(fi==nx-1) {
            fijk+=1-nx;switchx+=(1-nx)*boxx;dis+=bx;
        } else {
            fijk++;switchx+=boxx;
        }
        if(di==nx-1) {
            odijk=dijk-nx+1;adis=dis-bx;
        } else {
            odijk=dijk+1;adis=dis;
        }
        img[odijk]|=1;
        for(l=0;l<co[fijk];l++) {
            if(p[fijk][ps*l]<switchx) put_image(dijk,fijk,l,dis,by*ima,0);
            else put_image(odijk,fijk,l,adis,by*ima,0);
        }
    }

    // All contributions to the block now added, so set both two bits of the
    // image information
    img[dijk]=3;
}

/** Creates particles within an image block that is not aligned with the
 * primary domain in the z axis. In this case, the image block may be comprised
 * of particles from four primary blocks. The routine considers these four
 * primary blocks, and adds the needed particles to the image. The remaining
 * particles from the primary blocks are also filled into the neighboring
 * images.
 * \param[in] (di,dj,dk) the index of the block to consider. The z index must
 *             satisfy dk<ez or dk>=wz. */
void container_triclinic_base::create_vertical_image(int di,int dj,int dk) {
    int l,dijk=di+nx*(dj+oy*dk),dijkl,dijkr,ima=step_div(dk-ez,nz);
    int qj=dj+step_int(-ima*byz*ysp),qjdiv=step_div(qj-ey,ny);
    int qi=di+step_int((-ima*bxz-qjdiv*bxy)*xsp),qidiv=step_div(qi,nx);
    int fi=qi-qidiv*nx,fj=qj-qjdiv*ny,fijk=fi+nx*(fj+oy*(dk-ima*nz)),fijk2;
    double disy=ima*byz+qjdiv*by,switchy=(dj-ey)*boxy-ima*byz-qjdiv*by;
    double disx=ima*bxz+qjdiv*bxy+qidiv*bx,switchx=di*boxx-ima*bxz-qjdiv*bxy-qidiv*bx;
    double switchx2,disxl,disxr,disx2,disxr2;
    if(img[dijk]==15) return;
    set_images_made();

    if(di==0) {dijkl=dijk+nx-1;disxl=disx+bx;}
    else {dijkl=dijk-1;disxl=disx;}

    if(di==nx-1) {dijkr=dijk-nx+1;disxr=disx-bx;}
    else {dijkr=dijk+1;disxr=disx;}

    // Down-left image computation
    bool y_exist=dj!=0;
    if((img[dijk]&1)==0) {
        img[dijkl]|=2;
        if(y_exist) {
            img[dijkl-nx]|=8;
            img[dijk-nx]|=4;
        }
        for(l=0;l<co[fijk];l++) {
            if(p[fijk][ps*l+1]>switchy) {
                if(p[fijk][ps*l]>switchx) put_image(dijk,fijk,l,disx,disy,bz*ima);
                else put_image(dijkl,fijk,l,disxl,disy,bz*ima);
            } else {
                if(!y_exist) continue;
                if(p[fijk][ps*l]>switchx) put_image(dijk-nx,fijk,l,disx,disy,bz*ima);
                else put_image(dijkl-nx,fijk,l,disxl,disy,bz*ima);
            }
        }
    }

    // Down-right image computation
    if((img[dijk]&2)==0) {
        if(fi==nx-1) {
            fijk2=fijk+1-nx;switchx2=switchx+(1-nx)*boxx;disx2=disx+bx;disxr2=disxr+bx;
        } else {
            fijk2=fijk+1;switchx2=switchx+boxx;disx2=disx;disxr2=disxr;
        }
        img[dijkr]|=1;
        if(y_exist) {
            img[dijkr-nx]|=4;
            img[dijk-nx]|=8;
        }
        for(l=0;l<co[fijk2];l++) {
            if(p[fijk2][ps*l+1]>switchy) {
                if(p[fijk2][ps*l]>switchx2) put_image(dijkr,fijk2,l,disxr2,disy,bz*ima);
                else put_image(dijk,fijk2,l,disx2,disy,bz*ima);
            } else {
                if(!y_exist) continue;
                if(p[fijk2][ps*l]>switchx2) put_image(dijkr-nx,fijk2,l,disxr2,disy,bz*ima);
                else put_image(dijk-nx,fijk2,l,disx2,disy,bz*ima);
            }
        }
    }

    // Recomputation of some intermediate quantities for boundary cases
    if(fj==wy-1) {
        fijk+=nx*(1-ny)-fi;
        switchy+=(1-ny)*boxy;
        disy+=by;
        qi=di+step_int(-(ima*bxz+(qjdiv+1)*bxy)*xsp);
        int dqidiv=step_div(qi,nx)-qidiv;qidiv+=dqidiv;
        fi=qi-qidiv*nx;
        fijk+=fi;
        disx+=bxy+bx*dqidiv;
        disxl+=bxy+bx*dqidiv;
        disxr+=bxy+bx*dqidiv;
        switchx-=bxy+bx*dqidiv;
    } else {
        fijk+=nx;switchy+=boxy;
    }

    // Up-left image computation
    y_exist=dj!=oy-1;
    if((img[dijk]&4)==0) {
        img[dijkl]|=8;
        if(y_exist) {
            img[dijkl+nx]|=2;
            img[dijk+nx]|=1;
        }
        for(l=0;l<co[fijk];l++) {
            if(p[fijk][ps*l+1]>switchy) {
                if(!y_exist) continue;
                if(p[fijk][ps*l]>switchx) put_image(dijk+nx,fijk,l,disx,disy,bz*ima);
                else put_image(dijkl+nx,fijk,l,disxl,disy,bz*ima);
            } else {
                if(p[fijk][ps*l]>switchx) put_image(dijk,fijk,l,disx,disy,bz*ima);
                else put_image(dijkl,fijk,l,disxl,disy,bz*ima);
            }
        }
    }

    // Up-right image computation
    if((img[dijk]&8)==0) {
        if(fi==nx-1) {
            fijk2=fijk+1-nx;switchx2=switchx+(1-nx)*boxx;disx2=disx+bx;disxr2=disxr+bx;
        } else {
            fijk2=fijk+1;switchx2=switchx+boxx;disx2=disx;disxr2=disxr;
        }
        img[dijkr]|=4;
        if(y_exist) {
            img[dijkr+nx]|=1;
            img[dijk+nx]|=2;
        }
        for(l=0;l<co[fijk2];l++) {
            if(p[fijk2][ps*l+1]>switchy) {
                if(!y_exist) continue;
                if(p[fijk2][ps*l]>switchx2) put_image(dijkr+nx,fijk2,l,disxr2,disy,bz*ima);
                else put_image(dijk+nx,fijk2,l,disx2,disy,bz*ima);
            } else {
                if(p[fijk2][ps*l]>switchx2) put_image(dijkr,fijk2,l,disxr2,disy,bz*ima);
                else put_image(dijk,fijk2,l,disx2,disy,bz*ima);
            }
        }
    }

    // All contributions to the block now added, so set all four bits of
    // the image information
    img[dijk]=15;
}

/** Copies a particle position from the primary domain into an image block.
 * A ghost particle that is temporarily in the container is not copied.
 * \param[in] reg the index of the image block.
 * \param[in] fijk the block index within the primary domain that the particle
 *                 is within.
 * \param[in] l the index of the particle entry within the primary block.
 * \param[in] (dx,dy,dz) the displacement vector to add to the particle. */
void container_triclinic_base::put_image(int reg,int fijk,int l,double dx,double dy,double dz) {
    if(fijk==ghost_ijk&&l==co[fijk]-1) return;
    if(co[reg]==mem[reg]) add_particle_memory(reg,co[reg]);
    double *p1=p[reg]+ps*co[reg],*p2=p[fijk]+ps*l;
    *(p1++)=*(p2++)+dx;
    *(p1++)=*(p2++)+dy;
    *p1=*p2+dz;
    if(ps==4) *(++p1)=*(++p2);
    id[reg][co[reg]++]=id[fijk][l];
}

/** Dumps particle IDs and positions to a file.
 * \param[in] fp a file handle to write to. */
void container_triclinic::draw_particles(FILE *fp) {
    for(iterator cli=begin();cli<end();cli++) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+3*q;
        fprintf(fp,"%d %g %g %g\n",id[ijk][q],*pp,pp[1],pp[2]);
    }
}

/** Dumps particle positions in POV-Ray format.
 * \param[in] fp a file handle to write to. */
void container_triclinic::draw_particles_pov(FILE *fp) {
    for(iterator cli=begin();cli<end();cli++) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+3*q;
        fprintf(fp,"// id %d\nsphere{<%g,%g,%g>,s}\n",
                id[ijk][q],*pp,pp[1],pp[2]);
    }
}

/** Computes Voronoi cells and saves the output in Gnuplot format.
 * \param[in] fp a file handle to write to. */
void container_triclinic::draw_cells_gnuplot(FILE *fp) {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
        double *pp=p[cli->ijk]+3*cli->q;
        c.draw_gnuplot(*pp,pp[1],pp[2],fp);
    }
}

/** Computes all Voronoi cells and saves the output in POV-Ray format.
 * \param[in] fp a file handle to write to. */
void container_triclinic::draw_cells_pov(FILE *fp) {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+3*q;
        fprintf(fp,"// cell %d\n",id[ijk][q]);
        c.draw_pov(*pp,pp[1],pp[2],fp);
    }
}

/** Computes the Voronoi cells and saves customized information about
 * them.
 * \param[in] format the custom output string to use.
 * \param[in] fp a file handle to write to. */
void container_triclinic::print_custom(const char *format,FILE *fp) {
    int ij,q;double *pp;
    if(voro_contains_neighbor(format)) {
        voronoicell_neighbor_3d c(*this);
        for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
            ij=cli->ijk;q=cli->q;
            pp=p[ij]+3*q;
            c.output_custom(format,id[ij][q],*pp,pp[1],pp[2],default_radius,fp);
        }
    } else {
        voronoicell_3d c(*this);
        for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
            ij=cli->ijk;q=cli->q;
            pp=p[ij]+3*q;
            c.output_custom(format,id[ij][q],*pp,pp[1],pp[2],default_radius,fp);
        }
    }
}

/** Computes all of the Voronoi cells in the container, but does nothing with
 * the output. It is useful for measuring the pure computation time of the
 * Voronoi algorithm, without any additional calculations such as volume
 * evaluation or cell output. */
void container_triclinic::compute_all_cells() {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) compute_cell(c,cli);
}

/** Calculates all of the Voronoi cells and sums their volumes. In most cases
 * without walls, the sum of the Voronoi cell volumes should equal the volume
 * of the container to numerical precision.
 * \return The sum of all of the computed Voronoi volumes. */
double container_triclinic::sum_cell_volumes() {
    voronoicell_3d c(*this);
    double vol=0;
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) vol+=c.volume();
    return vol;
}

/** Dumps particle IDs and positions to a file.
 * \param[in] fp a file handle to write to. */
void container_triclinic_poly::draw_particles(FILE *fp) {
    for(iterator cli=begin();cli<end();cli++) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+4*q;
        fprintf(fp,"%d %g %g %g %g\n",id[ijk][q],*pp,pp[1],pp[2],pp[3]);
    }
}

/** Dumps particle positions in POV-Ray format.
 * \param[in] fp a file handle to write to. */
void container_triclinic_poly::draw_particles_pov(FILE *fp) {
    for(iterator cli=begin();cli<end();cli++) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+4*q;
        fprintf(fp,"// id %d\nsphere{<%g,%g,%g>,%g}\n",
                id[ijk][q],*pp,pp[1],pp[2],pp[3]);
    }
}

/** Computes Voronoi cells and saves the output in Gnuplot format.
 * \param[in] fp a file handle to write to. */
void container_triclinic_poly::draw_cells_gnuplot(FILE *fp) {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
        double *pp=p[cli->ijk]+4*cli->q;
        c.draw_gnuplot(*pp,pp[1],pp[2],fp);
    }
}

/** Computes all Voronoi cells and saves the output in POV-Ray format.
 * \param[in] fp a file handle to write to. */
void container_triclinic_poly::draw_cells_pov(FILE *fp) {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
        int ijk=cli->ijk,q=cli->q;
        double *pp=p[ijk]+4*q;
        fprintf(fp,"// cell %d\n",id[ijk][q]);
        c.draw_pov(*pp,pp[1],pp[2],fp);
    }
}

/** Computes the Voronoi cells and saves customized information about
 * them.
 * \param[in] format the custom output string to use.
 * \param[in] fp a file handle to write to. */
void container_triclinic_poly::print_custom(const char *format,FILE *fp) {
    int ij,q;double *pp;
    if(voro_contains_neighbor(format)) {
        voronoicell_neighbor_3d c(*this);
        for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
            ij=cli->ijk;q=cli->q;
            pp=p[ij]+4*q;
            c.output_custom(format,id[ij][q],*pp,pp[1],pp[2],pp[3],fp);
        }
    } else {
        voronoicell_3d c(*this);
        for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) {
            ij=cli->ijk;q=cli->q;
            pp=p[ij]+4*q;
            c.output_custom(format,id[ij][q],*pp,pp[1],pp[2],pp[3],fp);
        }
    }
}

/** Computes all of the Voronoi cells in the container, but does nothing with
 * the output. It is useful for measuring the pure computation time of the
 * Voronoi algorithm, without any additional calculations such as volume
 * evaluation or cell output. */
void container_triclinic_poly::compute_all_cells() {
    voronoicell_3d c(*this);
    for(iterator cli=begin();cli<end();cli++) compute_cell(c,cli);
}

/** Calculates all of the Voronoi cells and sums their volumes. In most cases
 * without walls, the sum of the Voronoi cell volumes should equal the volume
 * of the container to numerical precision.
 * \return The sum of all of the computed Voronoi volumes. */
double container_triclinic_poly::sum_cell_volumes() {
    voronoicell_3d c(*this);
    double vol=0;
    for(iterator cli=begin();cli<end();cli++) if(compute_cell(c,cli)) vol+=c.volume();
    return vol;
}

}
