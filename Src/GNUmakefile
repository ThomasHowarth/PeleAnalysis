PELE_ANALYSIS_HOME = ..

# AMReX
DEBUG	      = FALSE
DIM	      = 3
PRECISION     = DOUBLE

# Compilation
COMP          = gnu
USE_MPI       = FALSE
USE_OMP       = FALSE
USE_CUDA      = FALSE

# Executable: the tool to build, named after its .cpp file in this directory.
# Set it on the command line rather than editing this file:
#   make -j8 EBASE=grad DIM=3
# Tools/buildAllTools.sh builds every tool and lists the few that are skipped.
EBASE ?= template

CEXE_sources += $(EBASE).cpp

ifeq ($(EBASE),partStream)
  USE_PARTICLES = TRUE
  CEXE_headers += StreamData.H    StreamPC.H
  CEXE_sources += StreamData.cpp  StreamPC.cpp
endif

ifeq ($(EBASE),stream2plt)
  CEXE_headers += StreamData.H
  CEXE_sources += StreamData.cpp
endif

# Tools with a companion Fortran kernel
ifeq ($(EBASE),stream)
  f90EXE_sources += stream_nd.f90
  NEED_AMR = TRUE
endif

ifeq ($(EBASE),sampleStreamlines)
  f90EXE_sources += sampleStreamlines_nd.f90
endif

ifeq ($(EBASE),$(filter $(EBASE), isosurface buildDistance))
   NEED_DISTANCE = TRUE
endif

ifeq ($(EBASE),convert2hdf5)
   USE_HDF5 = TRUE
   USE_HDF5_ZFP = TRUE
   HDF5_HOME = /path/to/hdf5
   ZFP_HOME = /path/to/zfp
   H5Z_HOME = /path/to/h5z-zfp
endif

ifeq ($(EBASE),decimateMEF) #make qslim first!
   NEED_QSLIM = TRUE
endif

Blocs := .

include $(PELE_ANALYSIS_HOME)/Tools/GNUmake/Make.Analysis
