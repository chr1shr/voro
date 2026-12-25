# Notes for AI agents

Voro++ is a C++ library for computing Voronoi cells in two and three
dimensions, with an optional command-line utility. It has no dependencies apart
from OpenMP, which is optional. These notes cover what is easy to get wrong.
The first part is about using the library in other programs, and the second
part is about changing the library itself.

## Check the version first

This is version 1.0. **Most Voro++ code on the internet is for the 0.4 series
and does not compile with it.** The macro `VOROPP_VERSION_MAJOR` in `config.hh`
is 1 in this version and 0 in version 0.5. It is not defined in version 0.4.

| Version 0.4 and 0.5 | Version 1.0 |
|---|---|
| `container`, `container_poly` | `container_3d`, `container_poly_3d` |
| `voronoicell`, `voronoicell_neighbor` | `voronoicell_3d`, `voronoicell_neighbor_3d` |
| `wall` | `wall_3d` (`wall_sphere`, `wall_plane`, etc. keep their names) |
| `container_periodic`, `container_periodic_poly` | `container_triclinic`, `container_triclinic_poly` |
| `pre_container`, `pre_container_poly` | `particle_list3`, `particle_list4` |
| `guess_optimal(nx,ny,nz)` | `guess_optimal(lx,ly,lz,nx,ny,nz)`, with the side lengths first |
| `c_loop_all`, `c_loop_all_periodic` | `iterator`, from `con.begin()` to `con.end()` |
| `c_loop_order cl(con,po)` | `iterator_order`, from `con.begin(po)` to `con.end(po)` |
| `c_loop_subset` and its `setup_sphere()` | `subset_info_3d si(con)` and its `setup_sphere()`, then `iterator_subset` from `con.begin(si)` to `con.end(si)` |
| `cl.pid()`, `cl.pos(x,y,z)` | `con.pid(it)`, `con.pos(it,x,y,z)` |
| the radius from `cl.pos(id,x,y,z,r)` | `con.p[it->ijk][con.ps*it->q+3]` in the 3D poly containers |

The two-dimensional classes have similar names, such as `container_2d` and
`voronoicell_neighbor_2d`. The walls are `wall_line` and `wall_circle`, and the
particle lists are `particle_list2`, or `particle_list3` with radii. There is no
two-dimensional triclinic container. The README has more on upgrading.

## Using the library

Build the library first, by typing `make` in the top-level directory. This
program then computes the cells using four threads:

```cpp
#include "voro++.hh"
#include <vector>
using namespace voro;

int main() {
    const int n=1000,nt=4;
    std::vector<double> vol(n,0.);
    std::vector<std::vector<int> > neigh(n);

    // The unit cube, periodic in x only, divided into 6 by 6 by 6 blocks. Each
    // block initially has memory for 8 particles, which grows if needed. The
    // last argument is the maximum number of threads.
    container_3d con(0,1,0,1,0,1,6,6,6,true,false,false,8,nt);
    for(int i=0;i<n;i++) con.put(i,rand()/(RAND_MAX+1.),
                                 rand()/(RAND_MAX+1.),rand()/(RAND_MAX+1.));

#pragma omp parallel num_threads(nt)
    {
        // Each thread needs its own cell
        voronoicell_neighbor_3d c(con);
#pragma omp for
        for(container_3d::iterator it=con.begin();it<con.end();it++)
            if(con.compute_cell(c,it)) {
                int id=con.pid(it);
                vol[id]=c.volume();
                c.neighbors(neigh[id]);
            }
    }

    double sum=0;
    for(int i=0;i<n;i++) sum+=vol[i];
    printf("%d particles, total volume %.12g\n",con.total_particles(),sum);
}
```

Compile it with
`g++ -O3 -fopenmp -I<voro>/src prog.cc -L<voro>/src -lvoro++`. The compiler and
the OpenMP flag must be the same as for the library. If the library was built
without OpenMP, leave out `-fopenmp`, and the program gives the same results
with one thread. CMake projects can use `find_package(VORO 1.0)` and link to
`VORO::voro++`, which sets the flag automatically.

This example reads particles with radii from a file with lines of the form
`id x y z r`, and prints their radical Voronoi cells inside a cylinder, in the
order of the file:

```cpp
#include "voro++.hh"
using namespace voro;

int main() {
    int nx,ny,nz;
    double x,y,z;
    particle_list4 plist;
    plist.import("particles.txt");
    plist.guess_optimal(10.4,10.4,10,nx,ny,nz);

    // The container is slightly larger than the cylinder of radius 5
    container_poly_3d con(-5.2,5.2,-5.2,5.2,0,10,nx,ny,nz,false,false,true,8);
    wall_cylinder cyl(0,0,0,0,0,1,5);
    con.add_wall(cyl);

    // Transfer the particles, and record their order
    particle_order po;
    plist.setup(po,con);

    voronoicell_3d c(con);
    for(container_poly_3d::iterator_order it=con.begin(po);it<con.end(po);it++)
        if(con.compute_cell(c,it)) {
            con.pos(it,x,y,z);
            double r=con.p[it->ijk][con.ps*it->q+3];
            printf("%d %g %g %g %g %g\n",con.pid(it),x,y,z,r,c.volume());
        }
}
```

### Rules that are easy to miss

- **Create cells from the container**, as in `voronoicell_3d c(con)`. This sets
  the numerical tolerances. A cell made with no arguments assumes a length
  scale of 1000, which is wrong for very small or very large systems.
- **Check the return value of `compute_cell()`.** If it is false, the particle
  has no cell, and the contents of the cell object are meaningless. This is
  normal for small particles in a radical tessellation. It also happens in 3D
  if two particles have the same position and radius, when neither has a cell.
  In 2D, both of their cells are computed instead, and they overlap. This is
  usually a mistake in the input.
- **`put()` does not check walls.** This is deliberate, since it is sometimes
  useful to compute the cell of a particle on the other side of a wall. The
  particle is stored, and its cell is cut by the wall like any other, so the
  cell may not contain the particle. To keep only the particles inside, add the
  walls first, and test `con.point_inside(x,y,z)` before calling `put()`.
- **`put()` returns nothing, and ignores particles outside a non-periodic
  container.** Compare `con.total_particles()` with the number expected. The
  total cell volume cannot reveal a missing particle, because the other cells
  expand to fill the space. In periodic directions, particles are wrapped into
  the container.
- **`neighbors()` needs a `voronoicell_neighbor` class.** With the plain
  classes it returns an empty list. Its entries are in the same order as those
  of `face_areas()`, `normals()`, and `face_vertices()`, or in 2D
  `edge_lengths()` and `normals()`.
- **Negative neighbor IDs are walls.** The container's faces are -1 and -2 for
  the lower and upper x faces, -3 and -4 for y, and -5 and -6 for z. Wall
  objects use the ID given to their constructor, which is -99 by default. Use
  particle IDs that are zero or more.
- **A cell's coordinates are relative to its particle.** Add the particle's
  position to the result of `centroid()`, and use `vertices(x,y,z,v)` for
  vertices in global coordinates.
- **Curved walls are approximate.** Each cell is cut by a single plane, so the
  total volume is slightly larger than that of the exact shape. The difference
  shrinks as particles are added. Make the container slightly larger than
  the walls, since otherwise it clips cells at the points where they touch.
- **A neighbor relation can occasionally be one-sided** when a vertex is almost
  exactly degenerate, as in a slightly perturbed lattice. Don't assume that if
  i lists j then j lists i. See `examples/degenerate/asymmetry.cc`.
- **The cost depends on the grid of blocks.** Aim for about 5 particles per
  block. For particles in a file, `particle_list3` can choose the grid, using
  `guess_optimal()`.

### Multithreading

- Pass the number of threads to the container's constructor. The default is
  one. Calling `compute_cell()` from more threads than this stops the program
  with an error.
- Apple's clang, which is also called `g++` on a Mac, does not accept
  `-fopenmp`. The build then turns threading off without an error. To use
  threads, install GCC and set `CXX` in `config.mk`, for example to `g++-15`.
  Run `make clean` after changing the compiler.
- `put()` must not be called from several threads. Use `put_parallel()`
  followed by one call to `put_reconcile_overflow()`, or use `add_parallel()`,
  which takes an array of positions and does both.
- To write output in the order of insertion, record it in a `particle_order`,
  using `con.put(po,i,x,y,z)` or the `setup(po,con)` function of a particle
  list. Then loop over an `iterator_order` with
  `#pragma omp for schedule(dynamic) ordered`, and print in an `ordered` block.
  The parallel insertion routines do not record the order.
- `sum_cell_volumes()` and `compute_all_cells()` use all of the threads in
  `container_3d` and `container_poly_3d`. The other routines that loop over
  every cell use one thread.

### Where to look

- `src/voro++.hh`: an overview of the library, in the comment at the top. Read
  this first.
- `src/container_3d.hh` and `src/cell_3d.hh`: the interface. Many routines are
  documented in the matching `.cc` file instead.
- `examples/`: `basic` to start with, including `basic/parallel.cc` for a
  multithreaded 3D computation, `interface` for iterators, `walls`,
  `custom` for radii and output formats, `2d`, and `degenerate`.
- `tests/triclinic.cc`: the triclinic containers, which have no example yet.
- `src/voro++ -h` and `src/voro++ -hc`: the command-line utility and its output
  format codes. For many tasks with particles in a text file, the utility is
  enough and no C++ is needed.

## Changing the library

```
make -j 8       # library, command-line utility, and examples
make check      # regression tests, which must all pass
```

The first `make` creates `config.mk`, which holds the compiler settings and is
not tracked by git. Set `CXX` there, rather than on the command line, so that
every step uses the same compiler. `README.md` describes the CMake build, whose
tests are run by `ctest`.

- **Language.** The library is C++98. The Make build uses
  `-Wall -ansi -pedantic`, and the library should compile without warnings
  using GCC and clang. Don't use `auto`, range-based loops, `nullptr`, or
  lambdas.
- **Style.** Indent with four spaces, and follow the compact style of the
  existing code. Document routines with Doxygen comments, in full sentences.
- **Parallel versions of the same code.** The 2D and 3D classes, the plain and
  poly containers, and the triclinic containers have similar code. A fix to one
  often applies to the others.
- **Adding files.** List a new library file in `src/Makefile` and
  `CMakeLists.txt`, and type `make depend` in `src`. List a new test program in
  `tests/Makefile` and `CMakeLists.txt`, and a new example in the `Makefile` and
  `README` of its directory. Add the names of new test and example programs to
  `.gitignore`.
- **Generated files.** `worklist_2d.hh`, `worklist_3d.hh`, `v_base_wl_2d.cc`,
  and `v_base_wl_3d.cc` in `src` are written by the `worklist_gen` Perl
  scripts. Edit the scripts instead.
- **Plane cutting is delicate.** `nplane()` in `cell_3d.cc` relies on every test
  of a vertex against a plane giving the same answer, so
  `m_test_marginal()` must not be inlined. Test changes on degenerate
  arrangements such as lattices, as well as on random points.
- **Speed matters.** Differences of one percent are of interest in the cell and
  container code. Time a change against the original in interleaved runs, and
  check that the results are the same.
- **Release notes.** Add changes that users will notice to `NEWS`.
- **`2d/`** is an old prototype that is not part of the main build. The
  two-dimensional classes in `src` replace it. **`zeo/`** is also built
  separately.
