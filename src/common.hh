// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file common.hh
 * \brief Header file for the small helper functions. */

#ifndef VOROPP_COMMON_HH
#define VOROPP_COMMON_HH

#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include "config.hh"

namespace voro {

/** \brief An exception for fatal errors.
 *
 * By default, Voro++ prints a message and exits the program when it finds a
 * fatal error, such as a memory limit being exceeded or a file that can't be
 * opened. If the library is compiled with the macro VOROPP_EXCEPTIONS defined
 * (for example with -DVOROPP_EXCEPTIONS), it throws this exception instead,
 * which is more convenient when Voro++ is part of a larger program. An
 * exception thrown inside an OpenMP parallel region must be caught within the
 * same region. */
class voro_error : public std::runtime_error {
    public:
        /** The status code, one of the VOROPP_*_ERROR values in config.hh. */
        const int status;
        /** Creates the exception.
         * \param[in] msg the error message.
         * \param[in] status_ the status code. */
        voro_error(const char *msg,int status_) : std::runtime_error(msg), status(status_) {}
};

void check_duplicate(int n,double x,double y,double z,int id,double *qp);
/** A marker telling GCC and clang that a function never returns, which helps
 * them analyze the code that calls it. Other compilers ignore it. */
#ifdef __GNUC__
#define VOROPP_NORETURN __attribute__((noreturn))
#else
#define VOROPP_NORETURN
#endif

void voro_fatal_error(const char *p,int status) VOROPP_NORETURN;
void voro_print_positions_2d(std::vector<double> &v,FILE *fp=stdout);
void voro_print_positions_2d(int pr,std::vector<double> &v,FILE *fp=stdout);
void voro_print_positions_3d(std::vector<double> &v,FILE *fp=stdout);
void voro_print_positions_3d(int pr,std::vector<double> &v,FILE *fp=stdout);
FILE* safe_fopen(const char *filename,const char *mode);
void voro_print_vector(std::vector<int> &v,FILE *fp=stdout);
void voro_print_vector(std::vector<double> &v,FILE *fp=stdout);
void voro_print_vector(int pr,std::vector<double> &v,FILE *fp=stdout);
void voro_print_face_vertices(std::vector<int> &v,FILE *fp=stdout);
bool voro_contains_neighbor(const char *format);
bool voro_read_precision(FILE *fp,char *&fmp,int &pr);
}

#endif
