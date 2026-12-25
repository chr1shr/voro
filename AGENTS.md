# Notes for AI agents

Voro++ is a C++ library for computing three-dimensional Voronoi cells, with a
command-line utility. These notes cover what is easy to get wrong.

## Check the version first

This is version 0.5. It keeps the interface of the 0.4 series, so examples
written for version 0.4.6 work with it. **Version 1.0, on the `dev` branch, has
a different interface.** Names such as `container_3d`, `voronoicell_3d`,
`particle_list3`, and `container_3d::iterator` do not exist here. This version
has `container`, `voronoicell`, `pre_container`, and the `c_loop` classes.

This version has no multithreading. Two-dimensional computations are only
available in a separate prototype library in the `2d` directory. Version 1.0
supports both in the main library.

## Using the library

Build the library first, by typing `make` in the top-level directory. This
program then prints the volume of each cell and its number of neighbors:

```cpp
#include "voro++.hh"
#include <vector>
using namespace voro;

int main() {

    // The unit cube, periodic in x only, divided into 6 by 6 by 6 blocks. Each
    // block initially has memory for 8 particles, which grows if needed.
    container con(0,1,0,1,0,1,6,6,6,true,false,false,8);
    for(int i=0;i<1000;i++) con.put(i,rand()/(RAND_MAX+1.),
                                    rand()/(RAND_MAX+1.),rand()/(RAND_MAX+1.));

    double x,y,z,sum=0;
    std::vector<int> neigh;
    voronoicell_neighbor c(con);
    c_loop_all cl(con);
    if(cl.start()) do if(con.compute_cell(c,cl)) {
        cl.pos(x,y,z);
        c.neighbors(neigh);
        printf("%d %g %g %g %g %d\n",cl.pid(),x,y,z,c.volume(),int(neigh.size()));
        sum+=c.volume();
    } while(cl.inc());
    printf("%d particles, total volume %.12g\n",con.total_particles(),sum);
}
```

Compile it with `g++ -O3 -I<voro>/src prog.cc -L<voro>/src -lvoro++`.

This example reads particles with radii from a file with lines of the form
`id x y z r`, and prints their radical Voronoi cells inside a cylinder, in the
order of the file:

```cpp
#include "voro++.hh"
using namespace voro;

int main() {
    int id,nx,ny,nz;
    double x,y,z,r;
    pre_container_poly pcon(-5.2,5.2,-5.2,5.2,0,10,false,false,true);
    pcon.import("particles.txt");
    pcon.guess_optimal(nx,ny,nz);

    // The container is slightly larger than the cylinder of radius 5
    container_poly con(-5.2,5.2,-5.2,5.2,0,10,nx,ny,nz,false,false,true,8);
    wall_cylinder cyl(0,0,0,0,0,1,5);
    con.add_wall(cyl);

    // Transfer the particles, and record their order
    particle_order po;
    pcon.setup(po,con);

    voronoicell c(con);
    c_loop_order cl(con,po);
    if(cl.start()) do if(con.compute_cell(c,cl)) {
        cl.pos(id,x,y,z,r);
        printf("%d %g %g %g %g %g\n",id,x,y,z,r,c.volume());
    } while(cl.inc());
}
```

### Rules that are easy to miss

- **Create cells from the container**, as in `voronoicell c(con)`. This sets
  the numerical tolerances to match the size of the system.
- **`put()` returns nothing, and ignores particles outside a non-periodic
  container.** This includes particles exactly on an upper face, such as x=1 in
  the unit cube, although those on a lower face are kept. Compare
  `con.total_particles()` with the number expected. The total cell volume
  cannot reveal a missing particle, because the other cells expand to fill the
  space. If particles can lie on the upper faces, make the container slightly
  larger.
- **Check the return value of `compute_cell()`.** If it is false, the particle
  has no cell, and the contents of the cell object are meaningless. This is
  normal for small particles in a radical tessellation. It also happens if two
  particles have the same position and radius, when neither has a cell, which
  is usually a mistake in the input.
- **`put()` does not check walls.** This is deliberate, since it is sometimes
  useful to compute the cell of a particle on the other side of a wall. The
  particle is stored, and its cell is cut by the wall like any other, so the
  cell may not contain the particle. To keep only the particles inside, add the
  walls first, and test `con.point_inside(x,y,z)` before calling `put()`.
- **`neighbors()` needs `voronoicell_neighbor`.** With `voronoicell` it returns
  an empty list. Its entries are in the same order as those of `face_areas()`,
  `normals()`, and `face_vertices()`.
- **Negative neighbor IDs are walls.** The container's faces are -1 and -2 for
  the lower and upper x faces, -3 and -4 for y, and -5 and -6 for z. Wall
  objects use the ID given to their constructor, which is -99 by default. Use
  particle IDs that are zero or more.
- **A cell's coordinates are relative to its particle.** Add the particle's
  position to the result of `centroid()`, and use `vertices(x,y,z,v)` for
  vertices in global coordinates.
- **Curved walls are approximate.** Each cell is cut by a single plane, so the
  total volume is slightly larger than that of the exact shape. Make the
  container slightly larger than the walls, since otherwise it clips cells at
  the points where they touch.
- **Don't share a container between threads.** `compute_cell()` uses working
  memory inside the container, even though it looks like a read-only call.
  Give each thread its own container, or use version 1.0.
- **The cost depends on the grid of blocks.** Aim for about 5 particles per
  block. For particles in a file, `pre_container` can choose the grid, using
  `guess_optimal()`.

### Where to look

- `src/voro++.hh`: an overview of the library, in the comment at the top.
- `src/container.hh`, `src/cell.hh`, and `src/c_loops.hh`: the interface. Many
  routines are documented in the matching `.cc` file instead.
- `examples/`: `basic` to start with, `interface` for loops, `walls`, and
  `custom` for radii and output formats.
- `src/voro++ -h` and `src/voro++ -hc`: the command-line utility and its output
  format codes. For many tasks with particles in a text file, the utility is
  enough and no C++ is needed.

## Changing the library

```
make -j 8       # library, command-line utility, and examples
make check      # regression tests, which must all pass
```

- **Only fix bugs.** This version exists so that existing programs keep
  working. Don't change the interface, the sizes of the classes, or documented
  behavior. New features belong in version 1.0.
- **Language and style.** The library is C++98, compiled with
  `-Wall -ansi -pedantic`. Don't introduce compiler warnings. Indent with tabs,
  and document routines with Doxygen comments.
- **`config.mk` is tracked by git.** Override its settings on the command line,
  as in `make CXX=g++-15`, instead of committing changes to it. Use the same
  settings for `make check`.
- **Generated files.** `worklist.hh` and `v_base_wl.cc` in `src` are written by
  `worklist_gen.pl`. Edit the script instead.
- **Release notes.** Add changes that users will notice to `NEWS`.
- **`2d/`** and **`zeo/`** are separate code that the main build does not
  include.
