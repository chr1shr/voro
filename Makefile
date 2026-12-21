# Voro++ makefile
# By Chris H. Rycroft and the Rycroft Group

# Tell GNU Make that these are phony targets
.PHONY: all help check clean install uninstall

include config.mk

# Defaults for settings that older copies of config.mk may not have
PREFIX?=/usr/local
MANDIR?=$(PREFIX)/share/man

# The header files that are installed
HEADERS=c_info.hh cell_2d.hh cell_3d.hh common.hh config.hh container_2d.hh \
	container_3d.hh container_tri.hh iter_2d.hh iter_3d.hh particle_list.hh \
	particle_order.hh rad_option.hh unitcell.hh v_base_2d.hh v_base_3d.hh \
	v_compute_2d.hh v_compute_3d.hh voro++.hh wall.hh wall_2d.hh wall_3d.hh \
	worklist_2d.hh worklist_3d.hh

# Build all of the executable files
all:
	$(MAKE) -C src
	$(MAKE) -C examples

# Create the configuration file from the template if it doesn't exist
config.mk:
	cp config.mk.template config.mk

# Build the library and run the regression tests
check:
	$(MAKE) -C src
	$(MAKE) -C tests check

# Build the help files (with Doxygen)
help:
	$(MAKE) -C src help

# Clean up the executable files
clean:
	$(MAKE) -C src clean
	$(MAKE) -C examples clean
	$(MAKE) -C tests clean

# Install the executable, man page, static library, headers, and pkg-config
# file
install:
	$(MAKE) -C src
	$(INSTALL) -d $(IFLAGS_EXEC) $(DESTDIR)$(PREFIX)/bin
	$(INSTALL) -d $(IFLAGS_EXEC) $(DESTDIR)$(PREFIX)/lib/pkgconfig
	$(INSTALL) -d $(IFLAGS_EXEC) $(DESTDIR)$(MANDIR)/man1
	$(INSTALL) -d $(IFLAGS_EXEC) $(DESTDIR)$(PREFIX)/include/voro++
	$(INSTALL) $(IFLAGS) man/voro++.1 $(DESTDIR)$(MANDIR)/man1
	$(INSTALL) $(IFLAGS) src/libvoro++.a $(DESTDIR)$(PREFIX)/lib
	$(INSTALL) $(IFLAGS_EXEC) src/voro++ $(DESTDIR)$(PREFIX)/bin
	$(INSTALL) $(IFLAGS) $(addprefix src/,$(HEADERS)) $(DESTDIR)$(PREFIX)/include/voro++
	sed -e 's|@PREFIX@|$(PREFIX)|' -e 's|@OPENMP@|$(OPENMP)|' \
		-e "s|@VERSION@|`sed -n 's/^#define VOROPP_VERSION \"\(.*\)\"/\1/p' src/config.hh`|" \
		src/voro++.pc.in >$(DESTDIR)$(PREFIX)/lib/pkgconfig/voro++.pc

# Uninstall the executable, man page, static library, headers, and pkg-config
# file
uninstall:
	rm -f $(DESTDIR)$(PREFIX)/bin/voro++
	rm -f $(DESTDIR)$(MANDIR)/man1/voro++.1
	rm -f $(DESTDIR)$(PREFIX)/lib/libvoro++.a
	rm -f $(DESTDIR)$(PREFIX)/lib/pkgconfig/voro++.pc
	rm -f $(addprefix $(DESTDIR)$(PREFIX)/include/voro++/,$(HEADERS))
	rmdir $(DESTDIR)$(PREFIX)/include/voro++
