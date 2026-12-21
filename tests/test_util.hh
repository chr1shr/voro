// Voro++, a cell-based Voronoi library
// By Chris H. Rycroft and the Rycroft Group

/** \file test_util.hh
 * \brief Helper functions shared by the regression tests. */

#ifndef VOROPP_TEST_UTIL_HH
#define VOROPP_TEST_UTIL_HH

#include <cstdio>
#include <cmath>
#include <string>
#include <sstream>

/** The number of checks that have failed so far. */
static int test_failures=0;

/** The number of checks that have been carried out so far. */
static int test_count=0;

/** A description of the current test, which is printed with any failures. */
static std::string test_context;

/** Sets the description of the current test.
 * \param[in] os a stream holding the description. */
inline void set_context(const std::ostringstream &os) {
    test_context=os.str();
}

/** Records the result of a check, printing a message if it failed.
 * \param[in] ok whether the check passed.
 * \param[in] msg a description of the check. */
inline void check(bool ok,const char *msg) {
    test_count++;
    if(!ok) {
        test_failures++;
        if(test_context.empty()) printf("  FAIL: %s\n",msg);
        else printf("  FAIL: [%s] %s\n",test_context.c_str(),msg);
    }
}

/** Checks that two numbers agree to within a relative tolerance, printing a
 * message if they do not.
 * \param[in] (a,b) the two numbers to compare.
 * \param[in] tol the relative tolerance, applied to the larger of |a|, |b|,
 *                and 1.
 * \param[in] msg a description of the check. */
inline void check_close(double a,double b,double tol,const char *msg) {
    double s=fabs(a)>fabs(b)?fabs(a):fabs(b);
    if(s<1) s=1;
    bool ok=fabs(a-b)<=tol*s;
    test_count++;
    if(!ok) {
        test_failures++;
        if(!test_context.empty()) printf("  FAIL: [%s] ",test_context.c_str());
        else printf("  FAIL: ");
        printf("%s (%.17g vs %.17g, difference %g)\n",msg,a,b,a-b);
    }
}

/** Prints a summary of the checks and returns the exit status for the test
 * program.
 * \param[in] name the name of the test program.
 * \return Zero if all checks passed, one otherwise. */
inline int test_summary(const char *name) {
    if(test_failures==0) {
        printf("%s: all %d checks passed\n",name,test_count);
        return 0;
    }
    printf("%s: %d of %d checks FAILED\n",name,test_failures,test_count);
    return 1;
}

/** A small pseudo-random number generator, so that the tests use the same
 * points on every platform. It is the 32-bit linear congruential generator
 * from Numerical Recipes. Its low bits are poor, but only the high bits are
 * used here, to make numbers in [0,1). */
class test_rng {
    public:
        test_rng(unsigned int seed) : x(seed&0xffffffffu) {
            for(int i=0;i<8;i++) next();
        }
        /** Returns a number uniformly distributed in [0,1). */
        inline double rnd() {
            next();
            return x*(1.0/4294967296.0);
        }
        /** Returns a number uniformly distributed in [a,b). */
        inline double rnd(double a,double b) {
            return a+(b-a)*rnd();
        }
        /** Returns an integer uniformly distributed in [0,n). */
        inline int irnd(int n) {
            return int(rnd()*n);
        }
    private:
        unsigned int x;
        inline void next() {
            x=(1664525u*x+1013904223u)&0xffffffffu;
        }
};

#endif
