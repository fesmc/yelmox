.SUFFIXES: .f .F .F90 .f90 .o .mod
.SHELL: /bin/sh

# PATH options
srcdir = src
objdir = libyelmox/include
bindir = libyelmox/bin
libdir = libs

# Command-line options at make call
debug  ?= 0
openmp ?= 1
lis    ?= 0     # 1: link LIS (yelmo.lin_solver = "lis"; needs fesm-utils make lis)

## COMPILER CONFIGURATION ##
# Loaded from a config/<host> fragment by `python config.py --file <host>`,
# or assembled by `python config.py <machine> <compiler>` (modern path).
# The fragment / pair defines the compiler (FC, FFLAGS, FFLAGS_OPENMP,
# DFLAGS_*), netCDF wiring (INC_NC, LIB_NC), and any host-specific
# overrides (e.g. LFLAGS_EXTRA).

<COMPILER_CONFIGURATION>

## SHARED DEPENDENCY WIRING ##
# Pulled in after the compiler/machine fragment so it can reference
# FFLAGS, FFLAGS_OPENMP, LIB_NC, and LFLAGS_EXTRA set there. Defines the
# yelmo, FastIsostasy, chion, insol, FESMUTILS, LIS, FastHydrology, FFTW, and rembo1
# paths, the openmp= build switch, and the final LFLAGS.

include config/common.mk

# Determine whether to use normal flags or debugging flags
DFLAGS   = $(DFLAGS_NODEBUG)
ifeq ($(debug), 1)
	DFLAGS   = $(DFLAGS_DEBUG)
endif

# Debugging flags with profiling output enabled
ifeq ($(debug), 2)
	DFLAGS   = $(DFLAGS_PROFILE)
endif

###############################################
##
## List of yelmox rules and source files
##
###############################################

include config/Makefile_yelmox.mk

###############################################
##
## Compilation of complete programs
##
###############################################

# Sanity check: fail early if fesm-utils' external deps (FFTW, and LIS with
# lis=1) aren't built yet. They are built one-time by `make libs` inside
# fesm-utils/, which is kept as a manual step because compiling them is slow
# (~10-30 min) and machine/compiler-specific.
fesmutils-deps-check:
	@_lis_ok=1; _fftw_ok=1; \
	[ "$(lis)" != "1" ] || [ -f $(LISROOT)/lib/liblis.a ] || _lis_ok=0; \
	[ -f $(FFTWROOT)/lib/libfftw3.a ] || _fftw_ok=0; \
	if [ $$_lis_ok -eq 0 ] || [ $$_fftw_ok -eq 0 ]; then \
	  echo ""; \
	  echo "*** ERROR: fesm-utils external deps not built:"; \
	  [ $$_lis_ok  -eq 0 ] && echo "      LIS  missing at $(LISROOT)/lib/liblis.a"; \
	  [ $$_fftw_ok -eq 0 ] && echo "      FFTW missing at $(FFTWROOT)/lib/libfftw3.a"; \
	  echo ""; \
	  echo "    Build them in fesm-utils with make (openmp=0 serial, openmp=1 omp):"; \
	  echo "      configme config fesm-utils -m <machine> -c <compiler>"; \
	  echo "      make -C fesm-utils libs openmp=0   # then openmp=1 for the omp variant"; \
	  echo "    e.g. -m dkrz_levante -c ifx  (see configme list for machines/compilers)"; \
	  echo ""; \
	  exit 1; \
	fi

# Compile static library in its own directory
fesmutils-static: fesmutils-deps-check
	$(MAKE) -C $(FESMUTILSROOT) fesmutils-static openmp=$(openmp)

# Compile static library in its own directory.
# yelmo's own Makefile builds FastHydrology (yelmo's dependency) as part of
# yelmo-static; fesmutils-static must run first so the fesm-utils/FFTW includes
# FastHydrology needs are in place before yelmo descends into it.
yelmo-static: fesmutils-static
	$(MAKE) -C $(YELMOROOT) yelmo-static openmp=$(openmp) lis=$(lis)
	cp $(YELMOROOT)/git_yelmo.txt ./

# Compile static library in its own directory
isostasy-static: fesmutils-static
	$(MAKE) -C $(ISOSTASYROOT) isostasy-static openmp=$(openmp)

# Compile static library in its own directory
chion-static: fesmutils-static
	$(MAKE) -C $(CHIONROOT) chion-static openmp=$(openmp)

# Compile static library in its own directory (serial: insol has no OpenMP)
insol-static:
	$(MAKE) -C $(INSOLROOT) static

# Compile the static library librembo,
# using Makefile located in $(REMBOROOT) directory.
# rembo1 builds against fesm-utils (which provides the coord/grid modules), so
# fesmutils-static must run first.
rembo-static: fesmutils-static
	$(MAKE) -C $(REMBOROOT) rembo-static openmp=$(openmp)

# ---------------------------------------------------------------------------
# Default programs: the multigrid drivers, one per program folder.
# ---------------------------------------------------------------------------

yelmox : fesmutils-static yelmo-static isostasy-static chion-static insol-static $(rembo_dep) $(yelmox_libs)
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_ISOSTASY) $(INC_CHION) $(INC_INSOL) $(INC_YELMO) -o $(bindir)/yelmox.x yelmox/yelmox.f90 \
		$(yelmox_libs) $(rembo_lib) $(LFLAGS)
	@echo " "
	@echo "    yelmox.x is ready."
	@echo " "

yelmox_bipolar : fesmutils-static yelmo-static isostasy-static chion-static insol-static $(rembo_dep) $(yelmox_libs) $(obm_libs)
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_ISOSTASY) $(INC_CHION) $(INC_INSOL) $(INC_YELMO) -o $(bindir)/yelmox_bipolar.x yelmox_bipolar/yelmox_bipolar.f90 \
		$(yelmox_libs) $(obm_libs) $(rembo_lib) $(LFLAGS)
	@echo " "
	@echo "    yelmox_bipolar.x is ready."
	@echo " "


test_timestepping : fesmutils-static yelmo-static
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) $(INC_YELMO) -o ./libyelmox/bin/test_timestepping.x tests/test_timestepping.f90 \
		$(LIB_YELMO) $(LFLAGS)
	@echo " "
	@echo "    ./libyelmox/bin/test_timestepping.x is ready."
	@echo " "


test_coefs : fesmutils-static $(objdir)/kryos_forcing.o $(objdir)/yelmox_nml.o
	$(FC) $(DFLAGS) $(FFLAGS) $(INC_FESMUTILS) -I$(objdir) -o ./libyelmox/bin/test_coefs.x tests/test_coefs.f90 \
		$(objdir)/kryos_forcing.o $(objdir)/yelmox_nml.o $(LIB_FESMUTILS) $(LIB_NC) $(LFLAGS_EXTRA)
	@echo " "
	@echo "    ./libyelmox/bin/test_coefs.x is ready."
	@echo " "


.PHONY : usage
usage:
	@echo ""
	@echo "    * USAGE * "
	@echo ""
	@echo " Default (multigrid) drivers, one per program folder:"
	@echo "   make yelmox | yelmox_bipolar"
	@echo "   rembo=1 links REMBO (climate = rembo)"
	@echo " Tests:"
	@echo "   make test_coefs | test_timestepping"
	@echo " make clean      : cleans object files"
	@echo " make cleanall   : also cleans the dependency libraries"
	@echo ""

clean:
	rm -f $(bindir)/*.x
	rm -f  *.x gmon.out $(objdir)/*.o $(objdir)/*.mod $(objdir)/*.a $(objdir)/*.so
	rm -rf *.x.dSYM

cleanall: clean
	$(MAKE) -C $(FESMUTILSROOT) clean
	$(MAKE) -C $(ISOSTASYROOT) clean
	$(MAKE) -C $(YELMOROOT) clean
	$(MAKE) -C $(REMBOROOT) clean
	$(MAKE) -C $(INSOLROOT) clean
	$(MAKE) -C $(CHIONROOT) clean
