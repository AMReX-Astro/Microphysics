# Include after AMReX Make.rules so individual compilation targets are covered.
MICROPHYSICS_ACCESS_DIRS := $(sort $(abspath . $(PROBLEM_DIR) $(Blocs) $(EXTERN_CORE)))
MICROPHYSICS_ACCESS_INPUTS = *.H *.h *.hh *.hpp *.inl *.cuh $(CEXE_sources)

.PHONY: check_microphysics_access
check_microphysics_access:
	@python3 $(MICROPHYSICS_HOME)/util/build_scripts/check_microphysics_access.py \
	    $(foreach dir,$(MICROPHYSICS_ACCESS_DIRS),$(wildcard $(addprefix $(dir)/,$(MICROPHYSICS_ACCESS_INPUTS))))

$(AUTO_BUILD_SOURCES) $(objForExecs) $(executable) \
  $(srcTempDir)/AMReX_Config.H $(srcTempDir)/AMReX_Version.H: | check_microphysics_access
