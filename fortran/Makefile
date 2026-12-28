#CAMB Makefile

#Set FORUTILSPATH to the path where the libforutils.a file can be found.
#The OUTPUT_DIR will be appended.

ifneq "$(wildcard ../forutils)" ""
FORUTILSPATH ?= $(shell pwd)/../forutils
else
ifneq "$(wildcard ../../forutils)" ""
FORUTILSPATH ?= $(shell pwd)/../../forutils
else
ifneq "$(wildcard ../../../forutils)" ""
FORUTILSPATH ?= $(shell pwd)/../../../forutils
endif
endif
endif

ifeq ($(FORUTILSPATH),)
$(error Use  git clone --recurse-submodules, install forutils from https://github.com/cmbant/forutils, or set FORUTILSPATH variable)
endif

#native optimization does not work on Mac gfortran or heterogeneous clusters
CLUSTER_SAFE ?= 0
ifneq ($(CLUSTER_SAFE), 0)
NONNATIVE = 1
endif

#Uses ifort if found, then gfortran, then ifx, then flang, or set COMPILER to gfortran, ifx or flang
#(INTELF90 is ifort or ifx if using Intel, otherwise empty)
ifeq ($(COMPILER),ifx)
INTELF90 := ifx
else ifeq ($(filter gfortran flang,$(COMPILER)),)
INTELF90 := $(shell if which ifort >/dev/null 2>&1; then echo ifort; \
	elif ! which gfortran >/dev/null 2>&1 && which ifx >/dev/null 2>&1; then echo ifx; fi)
endif

ifneq ($(INTELF90),)

#Intel compiler
COMPILER = $(INTELF90)
#(-fpscomp logicals makes .true. equal to 1 and any non-zero value true, as in gfortran. The Python wrapper sets
# logicals to 1, which otherwise gives a value where both x and .not. x are true. Exported so forutils uses it too)
export F90C = $(INTELF90) -fpscomp logicals

#(recent versions of ifort also print a deprecation message)
compiler_ver := $(shell $(INTELF90) -v 2>&1 | grep version)
ifortVer_major := $(shell echo "$(compiler_ver)" | sed 's/.*version \([0-9]*\).*/\1/')
#(so that older builds without -fpscomp are rebuilt)
compiler_ver := $(compiler_ver) fpscomp-logicals
#other tests will be done by forutils
ifeq ($(shell test $(ifortVer_major) -lt 18; echo $$?),0)
$(warning ** ifort version lower than 18.0.1 may not work with the Python wrapper **)
endif


ifeq ($(shell test $(ifortVer_major) -gt 15; echo $$?),0)
COMMON_FFLAGS = -fpp -qopenmp
else
COMMON_FFLAGS = -fpp -openmp
endif
COMMON_FFLAGS += -gen-dep=$$*.d

ifeq ($(INTELF90),ifx)
#(-fp-model precise turns off fused multiply-add in ifx, which is much slower. These are similar to the gfortran rules:
# sums are not reordered and NaNs are handled)
FPFLAGS = -fp-model fast -fhonor-nans -fhonor-infinities -fno-associative-math -fno-reciprocal-math -assume protect_parens
else
FPFLAGS = -fp-model precise
endif
FFLAGS = $(FPFLAGS) -W0 -WB $(COMMON_FFLAGS)
DEBUGFLAGS =  -g -check all -check noarg_temp_created -traceback -fpe0 $(COMMON_FFLAGS)

ifeq ($(shell uname -s),Darwin)
SFFLAGS = -dynamiclib #-fpic
else
SFFLAGS = -shared -fpic
endif

ifeq ($(INTELF90),ifx)
#(no interprocedural optimization, as it needs a different archiver)
FFLAGS+=-O3 $(if $(NONNATIVE),-axCORE-AVX2,-xHost)
AR     = ar
else
ifdef NONNATIVE
FFLAGS+=-O3 -ipo -axCORE-AVX2
else
FFLAGS+=-fast
endif
AR     = xiar
endif

## This is flag is passed to the Fortran compiler allowing it to link C++ if required (not usually):
F90CRLINK = -cxxlib
ifneq "$(ifortVer_major)" "14"
F90CRLINK += -qopt-report=0 -qopt-report-phase=vec
else
F90CRLINK += -vec_report0
endif
MODOUT = -module $(OUTPUT_DIR)
SMODOUT = -module $(DLL_DIR)

else
gfortErr = $(shell which gfortran >/dev/null; echo $$?)
ifeq ($(COMPILER),flang)
gfortErr = 1
endif
ifeq "$(gfortErr)" "0"
#Gfortran compiler (version 6+):
compiler_ver = $(shell gfortran -dumpversion 2>&1)
COMPILER = gfortran
F90C     = gfortran
COMMON_FFLAGS = -MMD -cpp -ffree-line-length-none -fmax-errors=4 -fopenmp
# Using -ffast-math causes differences between Debug and Release configurations.
FFLAGS = -O3 $(COMMON_FFLAGS)
DEBUGFLAGS = -g -fbacktrace -ffpe-trap=invalid,overflow,zero -fbounds-check $(COMMON_FFLAGS)
ifeq ($(shell uname -s),Darwin)
SFFLAGS = -dynamiclib #-fpic
ifneq ($(shell echo $(compiler_ver) | awk '{print ($$1 >= 14.0)}'),0)
# Static runtimes help isolate the Python extension from differently compiled
# libraries loaded into the same process. Only request them when the complete
# static runtime needed by this OpenMP build is available.
LIBGFORTRAN_A := $(shell $(F90C) -print-file-name=libgfortran.a)
LIBQUADMATH_A := $(shell $(F90C) -print-file-name=libquadmath.a)
LIBGCC_A := $(shell $(F90C) -print-file-name=libgcc.a)
LIBGOMP_A := $(shell $(F90C) -print-file-name=libgomp.a)
ifneq ($(shell [ -f "$(LIBGFORTRAN_A)" ] && [ -f "$(LIBQUADMATH_A)" ] && [ -f "$(LIBGCC_A)" ] && [ -f "$(LIBGOMP_A)" ] && echo yes),)
SFFLAGS += -static-libgfortran -static-libquadmath -static-libgcc
endif
endif
else
SFFLAGS = -shared -fpic
endif



MODOUT =  -J$(OUTPUT_DIR)
SMODOUT = -J$(DLL_DIR)

ifeq ($(shell uname -s),Darwin)
NONNATIVE = 1
endif
ifeq ($(CAMB_AVX2),1)
#For any x86-64 CPU with AVX2 and FMA, as used by the PyPI wheels (checked on import by camb/baseconfig.py)
FFLAGS+=-march=x86-64-v3 -DCAMB_AVX2
#(compiler_ver is used to rebuild everything when it changes)
compiler_ver += avx2
else ifndef NONNATIVE
#Note this seems to make code slightly slower in some cases, use CLUSTER_SAFE=1 to test without
FFLAGS+=-march=native
compiler_ver += native
endif

else
#LLVM flang (experimental): used if explicitly requested with COMPILER=flang,
#or as a last-resort fallback when no other compiler is found.
#Set F90C to override which flang executable is used.
FLANGCC := $(shell command -v flang-new 2>/dev/null || command -v flang 2>/dev/null || \
	ls /usr/bin/flang-new-[0-9]* /usr/bin/flang-[0-9]* /usr/lib/llvm-*/bin/flang 2>/dev/null | sort -V | tail -n1)
ifeq ($(FLANGCC),)
$(error No supported Fortran compiler found (checked ifort, gfortran, ifx, flang). Install one, or set COMPILER/F90C)
endif

compiler_ver = flang-$(shell $(FLANGCC) --version 2>&1 | head -n1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -n1)
COMPILER = flang
F90C     ?= $(FLANGCC)
#SFFLAGS/MODOUT are only meaningful at link time, but (as with the other compilers) get passed to every
#per-file compile too; flang's clang-based driver warns about that, gfortran/ifort don't, hence -Qunused-arguments.
COMMON_FFLAGS = -cpp -ffree-form -fopenmp -fPIC -Qunused-arguments
FFLAGS = -O3 $(COMMON_FFLAGS)
DEBUGFLAGS = -g -O0 $(COMMON_FFLAGS)

ifeq ($(shell uname -s),Darwin)
SFFLAGS = -dynamiclib -fPIC
else
SFFLAGS = -shared -fPIC
endif

MODOUT  = -module-dir $(OUTPUT_DIR)
SMODOUT = -module-dir $(DLL_DIR)

ifeq ($(shell uname -s),Darwin)
NONNATIVE = 1
endif
ifndef NONNATIVE
FFLAGS+=-march=native
endif
endif
endif

IFLAG = -I

DEBUGFLAGS ?= $(FFLAGS)
Debug: FFLAGS = $(DEBUGFLAGS)

include ./Makefile_main
