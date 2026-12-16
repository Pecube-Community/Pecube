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
# Compiler selection (in order of priority):
#   1. Command-line:   make FC=ifort MPIFC=mpiifort all
#   2. Environment:    set automatically by conda-forge build environments
#                      and HPC environment modules (module load gcc openmpi)
#   3. Defaults below: used only when make's built-in defaults are in effect
# ═══════════════════════════════════════════════════════════════════════════════

# ── Compilers ──────────────────────────────────────────────────────────────────
# $(origin VAR) returns 'default' when make's built-in value is in effect
# (e.g. FC=f77, CC=cc). We replace these with sensible defaults while
# respecting any value set by the environment (conda-forge, module system)
# or on the command line.

ifeq ($(origin FC), default)
    FC := gfortran
endif
ifeq ($(origin F77), default)
    F77 := $(FC)
endif
ifeq ($(origin CC), default)
    CC := gcc
endif

MPIFC  ?= mpif90
MPIF77 ?= mpif77
MPICC  ?= mpicc

# Internal aliases (keep targets readable)
FF90     = $(FC)
FF77     = $(F77)
LINK     = $(FC)
FF90MPI  = $(MPIFC)
FF77MPI  = $(MPIF77)
CCMPI    = $(MPICC)

# ── Compiler flags ─────────────────────────────────────────────────────────────
# Flags are selected based on the compiler family, not the platform.
#
# F77FLAGS:    used for serial .f/.f77 compilation
#              -fd-lines-as-comments: treats lines starting with 'd' as comments,
#              which disables the MPI calls in the serial NA code (naScalar.f)
#
# F77MPIFLAGS: used for MPI .f compilation (naMPI.f only)
#              -fd-lines-as-code: treats 'd' lines as active code,
#              enabling the MPI calls in naMPI.f
#
# This 'd'-line mechanism is how the same source selectively includes/excludes
# MPI calls for serial vs parallel builds.

OPT     ?= -O
LDFLAGS ?=
CFLAGS  ?=

# FFLAGS is also passed at link time so that driver flags set by conda-forge
# activation scripts (e.g. -fuse-ld=lld, -fms-runtime-lib=dll on Windows)
# take effect during linking.

ifneq (,$(findstring gfortran, $(FC)))
    FFLAGS      ?= -fbounds-check -fallow-invalid-boz
    F77FLAGS    := $(FFLAGS) -fd-lines-as-comments
    F77MPIFLAGS := $(FFLAGS) -fd-lines-as-code
else ifneq (,$(findstring ifort, $(FC)))
    FFLAGS      ?= -check bounds
    F77FLAGS    := $(FFLAGS)
    F77MPIFLAGS := $(FFLAGS)
else
    # flang or unknown compiler: no special flags
    # (conda-forge sets FFLAGS via activation scripts, respected via ?=)
    FFLAGS      ?=
    F77FLAGS    := $(FFLAGS)
    F77MPIFLAGS := $(FFLAGS)
    # Use clang for C when using flang — same LLVM toolchain, MSVC-ABI compatible
    CC := clang
    # Locate and link the flang Fortran runtime (provides dtime_ and other intrinsics)
    FLANG_RT := $(firstword $(wildcard \
        $(subst \,/,$(CONDA_PREFIX))/Library/lib/clang/*/lib/x86_64-pc-windows-msvc/flang_rt.runtime.dynamic.lib))
    ifneq ($(FLANG_RT),)
        LDFLAGS += -Wl,-defaultlib:$(FLANG_RT)
    endif
endif

# ── Object lists ───────────────────────────────────────────────────────────────
# OBJECTS_MPI: same as OBJECTS but without naScalar.o — the MPI build
# replaces it with naMPI.o (compiled separately in the MPI target).

# Compiler-specific compatibility shims
ifneq (,$(findstring flang, $(FC)))
    EXTRA_OBJS = dtime_compat.o
else
    EXTRA_OBJS =
endif

# Split sources: one file per subroutine
# Modules comes before the files that use it

CalcAge_OBJS = \
    CalcAge/calculate_ages_specific.o \
    CalcAge/read_Pecube_file.o \
    CalcAge/read_observations.o \
    CalcAge/write_ages.o \
    CalcAge/get_number_43He.o \
    CalcAge/read_data_files_for_43He_age_specific.o \
    CalcAge/write_files_for_43He_age_specific.o

Diffusion1D_OBJS = \
    Diffusion1D/Diffusion1D.o \
    Diffusion1D/tridiagonal.o

He_diffusion_OBJS = \
    He_diffusion/Hediff.o \
    He_diffusion/Romberg_integration.o

Ketch07_OBJS = \
    Ketch07/FissionTrackAge.o \
    Ketch07/Compute_rmr0.o \
    Ketch07/RD09.o

Pecube_OBJS = \
    Pecube/Main.o \
    Pecube/user_init.o \
    Pecube/writemodels.o \
    Pecube/read_ifile.o \
    Pecube/forward.o 

Age_OBJS = \
	Age_calculation/calculate_ages.o \
    Age_calculation/predict_surface_ages.o \
    Age_calculation/predict_sample_ages.o \
    Age_calculation/predict_he43_ages.o \
    Age_calculation/predict_osl_ages.o \
    Age_calculation/predict_esr_ages.o \
    Age_calculation/predict_tl_signal.o \
	Age_calculation/calculate_TL.o \
    Age_calculation/calculate_OSL.o \
    Age_calculation/calculate_ESR.o 
	
Pecube_utils_OBJS = \
    Pecube_utils/GetOperatingSystem.o \
    Pecube_utils/CheckFileExistence.o \
    Pecube_utils/RemoveDirectory.o \
    Pecube_utils/sort_index.o \
    Pecube_utils/isinarray.o \
    Pecube_utils/interp_1D.o \
    Pecube_utils/interpolate_1D.o \
    Pecube_utils/interpolate2_1D.o \
    Pecube_utils/InterpolateTTPathKet.o \
	Pecube_utils/regression.o 

RD_Models_OBJS = \
    RD_Models/RD_model.o \
    RD_Models/ftdW15.o \
    RD_Models/RD17.o \
    RD_Models/Guenthner13.o

Topography_OBJS = \
    Topography/Synthetic_topography.o \
    Topography/Headward_propagation.o \
    Topography/get_initial_topo.o

Trapped_charge_OBJS = \
    Trapped_charge/GOK_FAD_model.o \
    Trapped_charge/GOK_Gauss_FAD_model.o \
    Trapped_charge/SSE_Gauss_FAD_model.o \
    Trapped_charge/SSE_BTS_FAD_model.o \
    Trapped_charge/SSE_Gauss_model.o \
    Trapped_charge/GOK_model.o

find_triangle_OBJS = \
    find_triangle/neighbours.o \
    find_triangle/find_triangle.o

module_Pecube_OBJS = \
    module_Pecube/Pecube.o \
    module_Pecube/DEM.o \
    module_Pecube/postprocessing_state.o \
    module_Pecube/thermal_history.o

read_data_files_OBJS = \
    read_data_files/read_data_module.o \
    read_data_files/read_string_module.o \
    read_data_files/read_data_folder.o \
    read_data_files/add_to_obs.o \
    read_data_files/check_obs.o \
    read_data_files/read_data_files.o \
    read_data_files/read_data_files_for_thermal_histories.o \
    read_data_files/read_data_files_for_43He.o \
    read_data_files/read_data_files_for_TSL.o \
    read_data_files/read_data_files_for_OSL.o \
    read_data_files/read_data_files_for_ESR.o \
    read_data_files/read_string.o \
    read_data_files/find_string.o \
    read_data_files/ucase.o

Misfit_OBJS = \
	misfit/calculate_sample_misfit.o \
    misfit/calculate_age_elevation_misfit.o \
    misfit/calculate_thermal_history_misfit.o \
    misfit/calculate_he43_misfit.o \
    misfit/calculate_tl_misfit.o \
    misfit/calculate_osl_misfit.o \
    misfit/calculate_esr_misfit.o \
	misfit/misfit_calculation.o \
    misfit/LL_calculation.o \
    misfit/misfit_calculation_DP.o \
    misfit/LL_calculation_DP.o 

read_input_file_OBJS = \
    read_input_file/read_input_file.o \
    read_input_file/rescale_parameter.o

scanfile_OBJS = \
    scanfile/iscanfile.o \
    scanfile/dscanfile.o \
    scanfile/cscanfile.o

testFault_OBJS = \
    testFault/testFault.o \
    testFault/vtk_fault_test.o
OBJECTS = \
    $(module_Pecube_OBJS) \
    $(Pecube_utils_OBJS) \
    $(Trapped_charge_OBJS) \
	$(Misfit_OBJS) \
	$(Age_OBJS) \
    Mad_He.o \
    Mad_Trax.o \
    Mad_Trax_Zircon.o \
    $(Pecube_OBJS) \
    calculate_fault_parameters.o \
    read_thermal_history.o \
    create_pecube_in.o \
    find_distance.o \
    find_dt.o \
    find_element.o \
    find_neighbours.o \
    find_temp.o \
    $(find_triangle_OBJS) \
    find_velo.o \
    find_velocity.o \
    four1.o \
    heat_production.o \
    hinterpolate.o \
    interpol3d.o \
    interpolate.o \
    isostatic_rebound.o \
    make_matrix.o \
    move_fault.o \
    naScalar.o \
    read_in_fault_parameters.o \
    realft.o \
    screen_counter.o \
    sinft.o \
    solve_iterative.o \
    thermal_diffusivity.o \
    tridag.o \
    KETCH.o \
    calculate_Ttpath.o \
    extract_Ttpath.o \
	postprocess.o \
    $(Diffusion1D_OBJS) \
    element_surface.o \
    $(read_input_file_OBJS) \
    $(He_diffusion_OBJS) \
    $(scanfile_OBJS) \
    $(read_data_files_OBJS) \
    read_table.o \
    $(Ketch07_OBJS) \
    $(RD_Models_OBJS) \
    ExtractDEM.o \
    initialize_random_seed.o \
    smooth_topo.o \
    $(Topography_OBJS)

OBJECTS_MPI = $(filter-out naScalar.o, $(OBJECTS))

OBJECTS_TEST = \
    $(testFault_OBJS) \
    calculate_fault_parameters.o \
    find_distance.o \
    find_velocity.o \
    move_fault.o \
    read_in_fault_parameters.o \
    $(read_input_file_OBJS) \
    $(read_data_files_OBJS) \
    read_table.o \
    $(scanfile_OBJS) \
    testTopo.o \
    ExtractDEM.o \
    $(Pecube_utils_OBJS) \
    smooth_topo.o \
    $(Topography_OBJS)

OBJECTS_VTK = \
    $(Pecube_utils_OBJS) \
    vtk.o

OBJECT_AGE = \
    read_data_files/read_data_module.o \
    read_data_files/read_string_module.o \
    $(CalcAge_OBJS) \
    read_data_files/read_string.o \
    read_data_files/find_string.o \
    read_data_files/ucase.o \
    $(He_diffusion_OBJS) \
    Mad_He.o \
    interpolate.o \
    $(Ketch07_OBJS) \
    KETCH.o \
    $(RD_Models_OBJS) \
    $(Pecube_utils_OBJS) \
    tridag.o

# ── Suffix rules ───────────────────────────────────────────────────────────────
.SUFFIXES: .o .f90 .F90 .f95 .f .f77 .c

.f90.o:
	$(FF90) -c $(OPT) $(FFLAGS) $*.f90 -o $@

.F90.o:
	$(FF90) -c $(OPT) $(FFLAGS) $*.F90 -o $@

.f95.o:
	$(FF90) -c $(OPT) $(FFLAGS) $*.f95 -o $@

.f.o:
	$(FF77) -c $(OPT) $(F77FLAGS) $*.f -o $@

.f77.o:
	$(FF77) -c $(OPT) $(F77FLAGS) $*.f77 -o $@

.c.o:
	$(CC) -c $(OPT) $(CFLAGS) $*.c -o $@

# ── Targets ────────────────────────────────────────────────────────────────────
.PHONY: all Pecube MPI Test Vtk Age_specific clean

# Build MPI target only if the MPI Fortran wrapper is available
HAS_MPI := $(shell which $(MPIF77) 2>/dev/null)
ifneq ($(HAS_MPI),)
all: Pecube Test Vtk Age_specific MPI
else
all: Pecube Test Vtk Age_specific
    $(info Note: $(MPIF77) not found — skipping MPI build. Run 'make MPI' explicitly when MPI is available.)
endif

module_Pecube/postprocessing_state.o: module_Pecube/Pecube.o
module_Pecube/thermal_history.o: module_Pecube/postprocessing_state.o
Pecube/Main.o Pecube/forward.o naScalar.o calculate_Ttpath.o postprocess.o: module_Pecube/thermal_history.o
Age_calculation/predict_surface_ages.o Age_calculation/predict_sample_ages.o Age_calculation/predict_he43_ages.o misfit/calculate_sample_misfit.o: module_Pecube/Pecube.o
Age_calculation/predict_sample_ages.o: module_Pecube/thermal_history.o Age_calculation/calculate_ages.o
Age_calculation/predict_surface_ages.o: module_Pecube/thermal_history.o Age_calculation/calculate_ages.o Age_calculation/calculate_TL.o Age_calculation/calculate_OSL.o Age_calculation/calculate_ESR.o
Pecube/forward.o: Age_calculation/predict_surface_ages.o Age_calculation/predict_sample_ages.o Age_calculation/predict_he43_ages.o Age_calculation/predict_osl_ages.o Age_calculation/predict_esr_ages.o Age_calculation/predict_tl_signal.o misfit/calculate_sample_misfit.o misfit/calculate_age_elevation_misfit.o misfit/calculate_thermal_history_misfit.o misfit/calculate_he43_misfit.o misfit/calculate_tl_misfit.o misfit/calculate_osl_misfit.o misfit/calculate_esr_misfit.o

Pecube: $(OBJECTS) $(EXTRA_OBJS)
	$(LINK) $(FFLAGS) -o ../bin/Pecube $(OBJECTS) $(EXTRA_OBJS) $(LDFLAGS)

# naMPI.f compiled with the MPI F77 wrapper using F77MPIFLAGS so that
# 'd'-prefixed lines are treated as active code (enabling MPI calls).
# All other objects are reused from the serial build.
MPI: $(OBJECTS_MPI) $(EXTRA_OBJS)
	$(FF77MPI) -c $(OPT) $(F77MPIFLAGS) naMPI.f
	$(FF90MPI) $(FFLAGS) -o ../bin/PecubeMPI $(OBJECTS_MPI) $(EXTRA_OBJS) naMPI.o $(LDFLAGS)

Test: $(OBJECTS_TEST) $(EXTRA_OBJS)
	$(LINK) $(FFLAGS) -o ../bin/Test $(OBJECTS_TEST) $(EXTRA_OBJS) $(LDFLAGS)

Vtk: $(OBJECTS_VTK) $(EXTRA_OBJS)
	$(LINK) $(FFLAGS) -o ../bin/Vtk $(OBJECTS_VTK) $(EXTRA_OBJS) $(LDFLAGS)

Age_specific: $(OBJECT_AGE) $(EXTRA_OBJS)
	$(LINK) $(FFLAGS) -o ../bin/CalcAge $(OBJECT_AGE) $(EXTRA_OBJS) $(LDFLAGS)

# ── Clean ──────────────────────────────────────────────────────────────────────
clean:
	-$(RM) *.o */*.o
	-$(RM) ../bin/Pecube ../bin/PecubeMPI ../bin/Test ../bin/Vtk \
	       ../bin/Pecube324 ../bin/CalcAge
