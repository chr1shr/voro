# Voro++, a 2D and 3D cell-based Voronoi library (https://math.lbl.gov/voro++/)
## By Chris H. Rycroft and the Rycroft Group
Voro++ is a software library for performing computations of the Voronoi
tessellation in two and three dimensions. A distinguishing feature of the
Voro++ library is that it performs cell-based calculations, computing the
Voronoi cell for each particle individually, rather than computing the Voronoi
tessellation as a global network of vertices and edges. It is particularly
well-suited for applications that rely on cell-based statistics, where
features of Voronoi cells (e.g. volume, centroid, number of faces) can be used
to analyze a system of particles.

Voro++ comprises of several C++ classes that can be built as a static or
shared library and linked to. The library can compute Voronoi cells using
several threads at once with OpenMP. A command-line utility is also provided
that can analyze text files of particle configurations and use most of the
three-dimensional features of the code. Numerous examples are provided to
demonstrate the library's features and all of these are discussed in detail on
the library website.

## Compilation - Linux / Mac OS / Windows with WSL
The code is written in ANSI C++, and compiles on many system architectures. The
package contains the C++ source code, example files, miscellaneous utilities
and documentation. On Linux, Mac OS, and Windows (using the
[WSL](https://learn.microsoft.com/en-us/windows/wsl/install)), the compilation
and installation can be carried out using GNU Make, as described in this
section, or using CMake, as described in the next section.

To begin, the user should make a local copy of the configuration file using
the following terminal command from within the top-level directory:
```
cp config.mk.template config.mk
```
If this step is skipped, then typing `make` creates **config.mk** by copying
the template. The user should then check this file to make sure that the
compilation and installation settings are appropriate for their system. In
particular, the `CXX` variable sets the C++ compiler. By default, the build
checks whether the compiler accepts the `-fopenmp` flag, and if it does, it
enables multithreading support via the OpenMP library. To override this, set
the `OPENMP` variable in **config.mk**: for example, `OPENMP=` turns
multithreading off.

After this, typing `make` will then compile the static library, command-line
utility, and examples. The command-line utility and library will appear within
the **src** directory. Typing `make check` compiles the library and then runs
the regression tests in the **tests** directory, which should all pass. Voro++
supports parallel compilation by using the `make -j <n>` command where `n` is
the number of processes to use.

Following successful compilation, the library, command-line utility, and
documentation can be installed by typing `sudo make install`. By default, the
program files are installed into **/usr/local**, as follows:

- the command-line utility is installed in **/usr/local/bin**, and the
  variable `PATH` should contain this directory to use it.
- the man page is installed in **/usr/local/share/man/man1**, and the variable
  `MANPATH` should contain **/usr/local/share/man** to access it.
- the header files are installed in **/usr/local/include/voro++**, and code
  compilation should include the flag `-I/usr/local/include/voro++` to access
  them.
- the static library is installed in **/usr/local/lib**. To link to it, code
  compilation should include the flags `-L/usr/local/lib` to tell the linker
  where to look, and then `-lvoro++` to link to the library. If the library
  was compiled with OpenMP, then programs that use it should also be compiled
  with the same OpenMP flag, such as `-fopenmp`.
- a [pkg-config](https://www.freedesktop.org/wiki/Software/pkg-config/) file
  is installed in **/usr/local/lib/pkgconfig**. If the variable
  `PKG_CONFIG_PATH` contains this directory, then the command
  `pkg-config --cflags --libs voro++` prints all of the flags described above.

The library website contains additional notes on setting environment variables,
and many guides are available on the Internet.

The code can later be uninstalled with `sudo make uninstall`. It is also
possible to use the library and command-line utility without installation by
calling the files directly once they have been compiled. On systems where the
user does not have root privileges to install into **/usr/local**, the
**config.mk** file can be modified to install into the user's home directory by
setting `PREFIX=$(HOME)`. The installation also supports the `DESTDIR`
variable that is used when building packages, so that for example
`make install DESTDIR=/tmp/stage` installs the files into
**/tmp/stage/usr/local**.

### Notes for Mac OS
The default C++ compiler on Mac OS is Apple's version of clang, which does not
support the `-fopenmp` flag. The build detects this, and compiles the code
without multithreading. To enable multithreading, install the GCC compiler
using [Homebrew](https://brew.sh) or [MacPorts](https://www.macports.org), and
set `CXX` in **config.mk** to the GCC compiler, such as `g++-15` for Homebrew
or `g++-mp-15` for MacPorts (the version number may be different).
Alternatively, clang can be used with a separately installed OpenMP library,
by setting `OPENMP` in **config.mk** to the flags it needs, such as
`-Xpreprocessor -fopenmp -lomp` plus any include and library paths.

## Compilation with CMake
Voro++ can also be built using [CMake](https://cmake.org) version 3.10 or
later. CMake can build the library as a shared library, and it installs files
that let other CMake projects find Voro++. A typical build, test, and
installation is carried out using the following commands from within the
top-level directory:
```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/usr/local
cmake --build build -j 8
ctest --test-dir build
sudo cmake --install build
```
The command-line utility appears in **build/src**, and the examples appear in
**build/examples**. With versions of CMake before 3.20, the tests should be
run by typing `ctest` within the **build** directory. The installation prefix
should be set when CMake is first run, as above, since it is recorded in the
pkg-config file. The compiler can be
chosen by setting the `CXX` environment variable before CMake is first run.
The following options can be given to the first command in the form
`-D<option>=ON` or `-D<option>=OFF`:

- `BUILD_SHARED_LIBS` - build a shared library instead of a static one
  (default `OFF`).
- `VORO_ENABLE_OPENMP` - enable multithreading with OpenMP, if the compiler
  supports it (default `ON`).
- `VORO_BUILD_CMD_LINE` - build the command-line utility (default `ON`).
- `VORO_BUILD_EXAMPLES` and `VORO_BUILD_TESTS` - build the examples and the
  regression tests (default `ON`, unless Voro++ is included within another
  CMake project).

The installation puts the files in the same places as the GNU Make
installation, except that on some systems the libraries are placed in
**lib64** instead of **lib**. It also installs a CMake package file, so that
another CMake project can use Voro++ with the commands
```
find_package(VORO 1.0 REQUIRED)
target_link_libraries(myprogram PRIVATE VORO::voro++)
```
This adds the include directory and any OpenMP flags automatically.

## Compilation - Windows without WSL
On a Windows machine without a terminal environment like the WSL, it is
possible to import and compile the library in many standard C++ development
environments. Users have reported success in building the library with
Microsoft Visual C++ Express and Code::Blocks.

## Upgrading from version 0.4.6
Version 1.0 makes several changes that require programs written for version
0.4.6 to be updated. The main changes are listed below, and the library
website has more details.

- The three-dimensional classes have been renamed with a `_3d` suffix, so that
  for example `voronoicell`, `voronoicell_neighbor`, `container`,
  `container_poly`, and `wall` are now `voronoicell_3d`,
  `voronoicell_neighbor_3d`, `container_3d`, `container_poly_3d`, and
  `wall_3d`. The new two-dimensional classes use a `_2d` suffix.
- The `c_loop` classes have been replaced with C++ iterators. For example,
  a loop over all particles that was written as
  ```
  c_loop_all cl(con);
  if(cl.start()) do if(con.compute_cell(c,cl)) {
      cl.pos(x,y,z);id=cl.pid();
      ...
  } while(cl.inc());
  ```
  is now written as
  ```
  for(container_3d::iterator it=con.begin();it<con.end();it++)
      if(con.compute_cell(c,it)) {
          con.pos(it,x,y,z);id=con.pid(it);
          ...
      }
  ```
  Here, the iterator should match the type of the container, such as
  `container_poly_3d::iterator`. A loop over a `particle_order` called `po`
  uses an `iterator_order` that runs from `con.begin(po)` to `con.end(po)`. A
  loop over a subset of particles uses a `subset_info_3d` object, which has the
  `setup_sphere()` and `setup_box()` routines of the old `c_loop_subset` class:
  ```
  subset_info_3d si(con);
  si.setup_sphere(x,y,z,r,true);
  for(container_3d::iterator_subset it=con.begin(si);it<con.end(si);it++)
      ...
  ```
  The `con.pos()` routine does not return a particle's radius, which can be
  read from a `container_poly_3d` as `con.p[it->ijk][4*it->q+3]`. The container
  routines that took a loop class as an argument, such as the
  versions of `draw_cells_gnuplot()` and `print_custom()` for a subset of
  particles, have been removed.
- Voronoi cells should be created with a reference to the container, as in
  `voronoicell_3d c(con)`, since the numerical tolerances are now set relative
  to the size of the container.
- The `container_periodic` and `container_periodic_poly` classes have been
  replaced by `container_triclinic` and `container_triclinic_poly`.
- The `pre_container` and `pre_container_poly` classes have been replaced by
  `particle_list3` and `particle_list4`. Since these classes do not store the
  container geometry, `guess_optimal()` now takes the side lengths of the
  container as its first arguments.
- The container constructors take an optional final argument that sets the
  number of threads to use.
- The command-line utility now saves its output to `<input_file>.vor` by
  default, instead of `<input_file>.vol`.

## Related programs
No external dependencies are required to compile and run the code, but several
programs may be useful for analyzing the output:

- The freeware plotting program [Gnuplot](http://gnuplot.info) can be
  used for rapid 2D and 3D visualization of the program output.
- The freeware raytracer [POV-Ray](https://www.povray.org) can be used for
  high-quality renderings of the program output.
- The reference manual is generated from comments in the source code using
  [Doxygen](https://www.doxygen.nl), by typing `make help`. This package is
  only required if the library files are being developed and the reference
  manuals need to be regenerated. The complete reference manual to the current
  code is [available online](https://math.lbl.gov/voro++/doc/refman/).

## Contents
- **2d** - an earlier, separate prototype of the two-dimensional library,
  which also contains experimental code for non-convex domains. It is not
  built by the main Makefile, and the two-dimensional classes in **src**
  should be used instead for most purposes.
- **cmake** - files used by the CMake build
- **examples** - many documented examples making use of the library
- **html** - an HTML-based reference manual, which is created by typing
  `make help` (requires Doxygen)
- **man** - contains the man page that is installed with the program
- **scripts** - miscellaneous helper scripts
- **src** - source code files
- **tests** - regression tests, run by `make check`
- **zeo** - code for computing the network of Voronoi vertices and edges in
  porous materials, related to the Zeo++ software. It is not built by the main
  Makefile.

## Usage
Voro++ is released as free software through the Lawrence Berkeley National
Laboratory - a detailed copyright notice is provided below, and the complete
terms of the license can be found in the LICENSE file.

I am very interested to hear from users of the software, so if you find this
useful, please email me at chr@alum.mit.edu. Also, if you plan to publish an
academic paper using this software, please consider citing one of the following
publications:

1. Chris H. Rycroft, *Voro++: A three-dimensional Voronoi cell library in C++*,
   Chaos **19**, 041111 (2009).
   [doi:10.1063/1.3215722](https://doi.org/10.1063/1.3215722)
2. Chris H. Rycroft, Gary S. Grest, James W. Landry, and Martin Z. Bazant,
   *Analysis of Granular Flow in a Pebble-Bed Nuclear Reactor*,
   Phys. Rev. E **74**, 021306 (2006).
   [doi:10.1103/PhysRevE.74.021306](https://doi.org/10.1103/PhysRevE.74.021306)
3. Jiayin Lu, Emanuel A. Lazar, and Chris H. Rycroft, *An extension to Voro++
   for multithreaded computation of Voronoi cells*, Comput. Phys. Commun.
   **291**, 108832 (2023).
   [doi:10.1016/j.cpc.2023.108832](https://doi.org/10.1016/j.cpc.2023.108832)
4. Chris H. Rycroft, *Multiscale Modeling in Granular Flow*, PhD thesis
   submitted to the Massachusetts Institute of Technology, September 2007.
   [[complete text]](https://people.math.wisc.edu/~chr/publish/phd.html)

The first reference contains a one-page overview of the library. The second
reference contains some of the initial images that were made using an early
version of this code, to track small changes in packing fraction in a large
particle simulation. The third reference contains detailed information about
the multithreaded extension to the library. The fourth reference discusses the
use of 3D Voronoi cells, and describes the algorithms that were employed in the
early version of this code.

## Copyright Notice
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
This research was supported by a grant from the United States--Israel
Binational Science Foundation (BSF), Jerusalem, Israel through grant number
2018/170. C. H. Rycroft was supported by the Applied Mathematics Program of
the U.S. DOE Office of Science Advanced Scientific Computing Research under
contract number DE-AC02-05CH11231.
