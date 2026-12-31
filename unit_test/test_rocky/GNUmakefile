AMREX_HOME ?= ../../../amrex
MICROPHYSICS_HOME := ../..
PRECISION = DOUBLE
COMP = gnu
DIM = 3
USE_MPI = FALSE
USE_OMP = FALSE
BL_NO_FORT = TRUE
DEBUG = FALSE
CXXSTD = c++20
EBASE = main

include $(AMREX_HOME)/Tools/GNUMake/Make.defs
EOS_PATH := $(MICROPHYSICS_HOME)/EOS/rocky
rocky_dir := $(EOS_PATH)/analytic
include ./Make.package
include $(EOS_PATH)/Make.package
util_dir := $(MICROPHYSICS_HOME)/util
INCLUDE_LOCATIONS += $(util_dir) $(util_dir)/autodiff $(util_dir)/approx_math $(util_dir)/gcem/include
INCLUDE_LOCATIONS += $(AMREX_HOME)/Src/Base $(rocky_dir) $(EOS_PATH) $(EOS_PATH)/tabular
VPATH_LOCATIONS += $(rocky_dir)
include $(AMREX_HOME)/Tools/GNUMake/Make.rules
