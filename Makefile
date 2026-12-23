# ═══════════════════════════════════════════════════════════════════════════════
# Pecube Makefile — cross-platform (Linux, macOS, Windows)
# ═══════════════════════════════════════════════════════════════════════════════
#
# Usage:
#   make all          build all binaries (serial + MPI)
#   make Pecube       serial Pecube only
#   make MPI          MPI-enabled PecubeMPI only
#   make clean        remove object files and binaries
#
# For full information about build options, see the Makefile in the src/
# directory.


default: all

all:
	$(MAKE) --directory=src $@

Pecube:
	$(MAKE) --directory=src $@

MPI:
	$(MAKE) --directory=src $@

clean:
	$(MAKE) --directory=src $@
