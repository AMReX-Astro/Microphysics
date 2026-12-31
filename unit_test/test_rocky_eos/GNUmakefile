PRECISION = DOUBLE
DIM = 3
COMP = gnu
DEBUG = FALSE
USE_MPI = FALSE
USE_OMP = FALSE
USE_REACT = FALSE
BL_NO_FORT = TRUE
EBASE = main

MICROPHYSICS_HOME := ../..
EOS_DIR := rocky
NETWORK_DIR := general_null
NETWORK_INPUTS := rocky.net
INTEGRATOR_DIR := VODE

Bpack := ./Make.package
Blocs := .
include $(MICROPHYSICS_HOME)/unit_test/Make.unit_test
