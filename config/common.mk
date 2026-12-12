# Shared build configuration.
#
# Loaded *after* the compiler and machine fragments (config.py assembles them
# in the order: compiler -> machine -> common). This file references variables
# those fragments define: FFLAGS / FFLAGS_OPENMP (compiler) and LIB_NC (machine).
# It also provides the default LFLAGS_EXTRA, which a machine fragment may disable.

# Dependency paths (serial build by default).
FESMUTILSROOT = fesm-utils
FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-serial
INC_FESMUTILS = -I${FESMUTILSLIBDIR}
LIB_FESMUTILS = -L${FESMUTILSLIBDIR} -lfesmutils

FFTWROOT = fesm-utils/fftw/fftw-serial
INC_FFTW = -I${FFTWROOT}/include
LIB_FFTW = -L${FFTWROOT}/lib -lfftw3 -lm

# LIS: optional (make lis=1, for yelmo.lin_solver = "lis"); Yelmo's default
# linear solvers are fesm-utils' fesm_linsolve.
LISROOT = fesm-utils/lis/lis-serial
INC_LIS = -I${LISROOT}/include
LIB_LIS = -L${LISROOT}/lib -llis

ISOSTASYROOT = FastIsostasy
INC_ISOSTASY = -I${ISOSTASYROOT}/libisostasy/include
LIB_ISOSTASY = -L${ISOSTASYROOT}/libisostasy/include -lisostasy

YELMOROOT = yelmo
INC_YELMO = -I${YELMOROOT}/libyelmo/include
LIB_YELMO = -L${YELMOROOT}/libyelmo/include -lyelmo

# FastHydrology: dependency of yelmo. yelmo's static archive does not pull it
# in transitively, so the top-level link line must reference it explicitly.
FASTHYDROROOT = ${YELMOROOT}/FastHydrology
INC_FASTHYDRO = -I${FASTHYDROROOT}/include
LIB_FASTHYDRO = -L${FASTHYDROROOT}/include -lfasthydro

# elsa + tracer: dependencies of yelmo's ytrc (passive-tracer) subsystem, called
# from yelmo_tracers. As with FastHydrology, yelmo's static archive does not pull
# them in transitively, so reference them explicitly on the top-level link line.
ELSAROOT   = ${YELMOROOT}/elsa
INC_ELSA   = -I${ELSAROOT}/libelsa/include
LIB_ELSA   = -L${ELSAROOT}/libelsa/include -lelsa
TRACERROOT = ${YELMOROOT}/tracer
INC_TRACER = -I${TRACERROOT}/libtracer/include
LIB_TRACER = -L${TRACERROOT}/libtracer/include -ltracer

# chion: snowpack / surface mass balance library (surface_method = "chion").
CHIONROOT = chion
INC_CHION = -I${CHIONROOT}/libchion/include
LIB_CHION = -L${CHIONROOT}/libchion/include -lchion

# insol: top-of-atmosphere insolation (fesmc/insol), for the surface models
# that take insolation (chion's host, smbpal). Serial, no dependencies.
INSOLROOT = insol
INC_INSOL = -I${INSOLROOT}/libinsol/include
LIB_INSOL = -L${INSOLROOT}/libinsol/include -linsol

REMBOROOT = rembo1
INC_REMBO = -I${REMBOROOT}/librembo/include
LIB_REMBO = -L${REMBOROOT}/librembo/include -lrembo

# REMBO climate backend (make rembo=1): link rembo1; by default a stub that
# stops if climate = "rembo".
rembo ?= 0
ifeq ($(rembo), 1)
    climate_rembo_obj = $(objdir)/climate_rembo.o
    rembo_dep = rembo-static
    rembo_lib = $(LIB_REMBO)
else
    climate_rembo_obj = $(objdir)/climate_rembo_stub.o
    rembo_dep =
    rembo_lib =
endif

# OpenMP build (make openmp=1): swap the serial dependency builds for their
# OpenMP variants and append the compiler's OpenMP flag (set in the compiler
# fragment as FFLAGS_OPENMP).
ifeq ($(openmp), 1)
    FESMUTILSLIBDIR = ${FESMUTILSROOT}/include-omp

    FFTWROOT = fesm-utils/fftw/fftw-omp
    INC_FFTW = -I${FFTWROOT}/include
    LIB_FFTW = -L${FFTWROOT}/lib -lfftw3_omp -lfftw3 -lm

    LISROOT = fesm-utils/lis/lis-omp
    INC_LIS = -I${LISROOT}/include
    LIB_LIS = -L${LISROOT}/lib -llis

    FFLAGS += $(FFLAGS_OPENMP)
endif

# Extra link flags. -Wl,-zmuldefs works around duplicate symbols in the static
# deps; it is the default for the Linux targets. A machine fragment can disable
# it by setting `LFLAGS_EXTRA =` (macOS ld does not understand -zmuldefs, so
# macbook does this). ?= leaves any such earlier machine setting in force.
LFLAGS_EXTRA ?= -Wl,-zmuldefs

LIB_LINEAR =
ifeq ($(lis), 1)
    LIB_LINEAR = $(LIB_LIS)
endif

LFLAGS = $(LIB_YELMO) $(LIB_ISOSTASY) $(LIB_CHION) $(LIB_INSOL) $(LIB_FESMUTILS) $(LIB_FASTHYDRO) $(LIB_ELSA) $(LIB_TRACER) $(LIB_NC) $(LIB_LINEAR) $(LIB_FFTW) $(LFLAGS_EXTRA)
