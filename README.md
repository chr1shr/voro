# Voro++

**A three-dimensional Voronoi cell library in C++**

By [Chris H. Rycroft](https://people.math.wisc.edu/~chr/) (University of
Wisconsin–Madison / Lawrence Berkeley National Laboratory)

[Website](https://math.lbl.gov/voro++/) ·
[Examples](https://math.lbl.gov/voro++/examples/) ·
[Documentation](https://math.lbl.gov/voro++/doc/) ·
[Release notes](NEWS) ·
[Report an issue](https://github.com/chr1shr/voro/issues)

Voro++ is a software library for carrying out three-dimensional computations of
the Voronoi tessellation. A distinguishing feature of the Voro++ library is
that it carries out cell-based calculations, computing the Voronoi cell for
each particle individually, rather than computing the Voronoi tessellation as a
global network of vertices and edges. It is particularly well-suited for
applications that rely on cell-based statistics, where features of Voronoi
cells (such as volume, centroid, and number of faces) can be used to analyze a
system of particles.

- **C++ library.** Several C++ classes can be built as a static library and
  linked to other programs. No other libraries are needed.
- **Command-line utility.** The `voro++` program can analyze text files of
  particle positions, and use most of the features of the code.
- **Flexible geometry.** The library handles periodic and non-periodic
  containers, sheared periodic domains, walls, and the radical Voronoi
  tessellation for particles of different sizes.

## Which version should I use?

| Version | Description |
|---|---|
| **0.5** (this branch) | Keeps the interface of the 0.4 series, with fixes for memory errors, invalid input, and incorrect results. Programs written for version 0.4.6 can use it without changes. |
| **1.0** ([`dev`](https://github.com/chr1shr/voro/tree/dev) branch) | The next major version, which is being finalized. It adds multithreading with OpenMP and two-dimensional computations. Class names and loops over particles have changed, so existing programs need to be updated. |

## Quick start

```bash
git clone https://github.com/chr1shr/voro.git
cd voro
make            # build the library, command-line utility, and examples
make check      # run the regression tests
```

This program puts random particles in a box, and prints the volume of each
Voronoi cell:

```cpp
#include <cstdio>
#include <cstdlib>
#include "voro++.hh"
using namespace voro;

int main() {

    // Create a non-periodic unit cube, divided into a 6 by 6 by 6 grid of
    // blocks, with space for eight particles in each block
    container con(0,1,0,1,0,1,6,6,6,false,false,false,8);

    // Add particles at random positions
    for(int i=0;i<1000;i++)
        con.put(i,double(rand())/RAND_MAX,double(rand())/RAND_MAX,double(rand())/RAND_MAX);

    // Loop over the particles, and compute each Voronoi cell
    voronoicell c(con);
    c_loop_all cl(con);
    if(cl.start()) do if(con.compute_cell(c,cl))
        printf("Particle %d: volume %g\n",cl.pid(),c.volume());
    while(cl.inc());
}
```

If it is saved as `cells.cc` in the top-level directory, it can be built and
run with

```bash
g++ -Isrc -o cells cells.cc -Lsrc -lvoro++
./cells
```

The same calculation can be done with the command-line utility. Each line of
the input file has a particle ID followed by the *x*, *y*, and *z* coordinates:

```bash
src/voro++ -c "%i %v" 0 1 0 1 0 1 particles
```

This writes the particle IDs and cell volumes to `particles.vol`. Type
`src/voro++ -h` for a list of options.

## Compilation

### Linux, macOS, and Windows with WSL or Cygwin

The code is written in ANSI C++, and compiles on many system architectures
using GNU Make. First review the file [`config.mk`](config.mk) in the top-level
directory, to make sure that the compilation and installation settings are
appropriate for your system. Typing `make` will then compile the static
library, command-line utility, and examples. The library and command-line
utility will appear in the `src` directory. Parallel compilation is supported,
using `make -j <n>`.

The library, command-line utility, and man page can be installed with

```bash
sudo make install
```

By default, the files are installed into `/usr/local`. To use them, you may
need to set the following:

| To use | Setting |
|---|---|
| Command-line utility | `PATH` should contain `/usr/local/bin` |
| Man page | `MANPATH` should contain `/usr/local/man` |
| Header files | Compile with `-I/usr/local/include/voro++` |
| Static library | Link with `-L/usr/local/lib -lvoro++` |

If you do not have permission to install into `/usr/local`, then you can
install into your home directory by setting `PREFIX=$(HOME)` in `config.mk`.
The files can be removed with `sudo make uninstall`. It is also possible to use
the library and command-line utility without installing them, by using the files
in the `src` directory.

### CMake

```bash
cmake -S . -B build
cmake --build build
```

### Other development environments on Windows

The library can be imported and compiled in many standard C++ development
environments. Users have reported success with Microsoft Visual C++ and
Code::Blocks.

## Contents

| Directory | Description |
|---|---|
| [`src`](src) | Source code of the library and command-line utility |
| [`examples`](examples) | Many documented examples that use the library |
| [`tests`](tests) | Regression tests |
| [`man`](man) | The man page that is installed with the command-line utility |
| [`scripts`](scripts) | Miscellaneous helper scripts |
| [`2d`](2d) | A prototype library for two-dimensional computations |
| [`zeo`](zeo) | Code used in the Zeo++ software for analyzing porous materials |

## Related programs

No other software is required to compile and run the code, but several programs
may be useful for analyzing the output:

- [Gnuplot](http://www.gnuplot.info) can be used for rapid 2D and 3D
  visualization of the program output.
- [POV-Ray](https://www.povray.org) can be used for high-quality renderings of
  the program output.
- [Doxygen](https://www.doxygen.nl) generates the reference manual from comments
  in the source code. It is only needed if you are developing the library. The
  reference manual is
  [available online](https://math.lbl.gov/voro++/doc/refman/).

## Citing Voro++

Voro++ is released as free software through the Lawrence Berkeley National
Laboratory. I am very interested to hear from users of the software, so if you
find this useful, please email me at chr@alum.mit.edu. If you publish an
academic paper using this software, please consider citing one of the following
publications:

1. C. H. Rycroft, *Voro++: A three-dimensional Voronoi cell library in C++*,
   Chaos **19**, 041111 (2009).
   [doi:10.1063/1.3215722](https://doi.org/10.1063/1.3215722)
2. C. H. Rycroft, G. S. Grest, J. W. Landry, and M. Z. Bazant, *Analysis of
   granular flow in a pebble-bed nuclear reactor*, Phys. Rev. E **74**, 021306
   (2006).
   [doi:10.1103/PhysRevE.74.021306](https://doi.org/10.1103/PhysRevE.74.021306)
3. C. H. Rycroft, *Multiscale modeling in granular flow*, PhD thesis,
   Massachusetts Institute of Technology (2007).
   [Thesis website](https://people.math.wisc.edu/~chr/publish/phd.html)

The first reference contains a one-page overview of the library. The second
contains some of the initial images that were made using a very early version of
this code, to track small changes in packing fraction in a large particle
simulation. The third discusses the use of 3D Voronoi cells, and describes the
algorithms that were employed in the early version of this code. Since these
were published, the algorithms in Voro++ have been significantly improved.

## License and copyright

The complete terms of the license are in the [LICENSE](LICENSE) file.

Voro++ Copyright (c) 2008, The Regents of the University of California, through
Lawrence Berkeley National Laboratory (subject to receipt of any required
approvals from the U.S. Dept. of Energy). All rights reserved.

If you have questions about your rights to use or distribute this software,
please contact Berkeley Lab's Technology Transfer Department at TTD@lbl.gov.

NOTICE. This software was developed under partial funding from the U.S.
Department of Energy. As such, the U.S. Government has been granted for itself
and others acting on its behalf a paid-up, nonexclusive, irrevocable, worldwide
license in the Software to reproduce, prepare derivative works, and perform
publicly and display publicly. Beginning five (5) years after the date
permission to assert copyright is obtained from the U.S. Department of Energy,
and subject to any subsequent five (5) year renewals, the U.S. Government is
granted for itself and others acting on its behalf a paid-up, nonexclusive,
irrevocable, worldwide license in the Software to reproduce, prepare derivative
works, distribute copies to the public, perform publicly and display publicly,
and to permit others to do so.

## Acknowledgments

This work was supported by the Director, Office of Science, Computational and
Technology Research, U.S. Department of Energy under Contract No.
DE-AC02-05CH11231.
