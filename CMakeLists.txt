# ==============================================================================
# SWAT+ CMakeLists.txt  with permafrost extension (PF-module v6.0)
#
# Executables produced:
#   swatplus_default   vanilla SWAT+, upstream flags, no permafrost files
#   swatplus_pf        permafrost-enabled (PERMAFROST defined), optimised Release
#
# Source layout expected:
#   src/        vanilla SWAT+ sources + permafrost_parms.f90, permafrost_heat.f90,
#               permafrost_output.f90, pf_parms_read.f90
#   patched/    PF versions of hru_module, proc_hru, hru_control, stmp_solt,
#               swr_percmain, main, cal_parmchg_read, cal_parm_select,
#               aqu_1d_control
#
# Build (Linux / macOS / MSYS2 shell on Windows):
#   cmake -B build -DCMAKE_BUILD_TYPE=Release
#   cmake --build build --target swatplus_pf --parallel
#
# Build (Windows cmd, Intel oneAPI ifx, after setvars.bat):
#   cmake -B build -G Ninja -DCMAKE_Fortran_COMPILER=ifx -DCMAKE_BUILD_TYPE=Release
#   cmake --build build --target swatplus_pf --parallel
#
# Debug build:
#   cmake -B build_dbg -DCMAKE_BUILD_TYPE=Debug
#   cmake --build build_dbg --target swatplus_pf --parallel
#
# Options:
#   -DPF_NATIVE=OFF   do not tune for the build machine's CPU (-march=native /
#                     /QxHost). Use OFF when the .exe will run on other PCs or
#                     cluster nodes with a different CPU.
#   -DPF_LTO=ON       enable link-time optimisation (needs gcc-ar; fails with Strawberry ar).
#
# v6.0 changes relative to the previous version of this file
#   1. No -ffast-math. It implies -ffinite-math-only, which removes the NaN
#      guards of the v6.0 Newton solver (ieee_is_nan always returns .false.).
#      Intel builds use -fp-model precise for the same reason.
#   2. PERMAFROST is a compile DEFINITION of swatplus_pf in every
#      configuration (target_compile_definitions). CMake's Fortran dependency
#      scanner evaluates #ifdef with compile definitions, so USE statements
#      inside #ifdef PERMAFROST are seen and the build order is correct with
#      any -j in one pass. This replaces the staged pf_parms_lib / pf_hru_lib /
#      pf_physics_obj workaround. (The old PF_DEFINE variable was set but never
#      used, so a Release build with empty pf_flags had no permafrost code.)
#   3. Each executable has its own module directory. Previously both targets
#      wrote .mod files to build/, so the patched hru_module.mod could overwrite
#      the vanilla one (and vice versa) during incremental rebuilds, producing
#      objects compiled against the wrong derived-type layout.
#   4. Windows + gfortran (MSYS2/MinGW-w64) gets the upstream dialect flags and
#      a static link, so the .exe runs outside the MSYS2 shell without
#      libgfortran DLLs.
#   5. /ftz (not a Windows option) replaced by /Qftz.
#   6. The old GNU "cancel" flags -fno-check and -ffpe-trap=none are not valid
#      gfortran options (Release swatplus_pf could not compile). Run-time
#      checks are now added per target instead (fchecks).
# ==============================================================================

if("${CMAKE_SOURCE_DIR}" STREQUAL "${CMAKE_BINARY_DIR}" OR
   "${CMAKE_SOURCE_DIR}/src" STREQUAL "${CMAKE_BINARY_DIR}")
   message(FATAL_ERROR "'in-source' builds not permitted, e.g. use 'cmake -B build' instead.")
endif()

cmake_minimum_required(VERSION 3.22)

cmake_host_system_information(RESULT os_id       QUERY DISTRIB_ID)
cmake_host_system_information(RESULT os_version  QUERY DISTRIB_RELEASE)
cmake_host_system_information(RESULT os_like     QUERY DISTRIB_ID_LIKE)
cmake_host_system_information(RESULT pretty_name QUERY DISTRIB_PRETTY_NAME)

project(swatplus VERSION 0.2 LANGUAGES Fortran)

include(CTest)

option(PF_NATIVE "Tune swatplus_pf for the CPU of the build machine" ON)
option(PF_LTO    "Link-time optimisation for swatplus_pf (Release; needs an LTO-capable ar, off by default)"  OFF)

# -- Git tag ------------------------------------------------------------------
if(NOT TAG)
    find_package(Git QUIET)
    if(GIT_FOUND)
        execute_process(
            COMMAND ${GIT_EXECUTABLE} describe --tags
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
            OUTPUT_VARIABLE TAG
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
        )
    endif()
    if(TAG STREQUAL "")
        set(TAG "unknown")
    endif()
endif()

# ==============================================================================
# Compiler flag sets
#
# fdialect   language flags applied to EVERY target (CMAKE_Fortran_FLAGS)
# fchecks    GNU only: upstream run-time checks (-fcheck=all, -ffpe-trap, ...).
#            Always applied to swatplus_default (identical to upstream flags).
#            Applied to swatplus_pf in Debug/other configurations, NOT in
#            Release. They are added per target instead of being "cancelled",
#            because gfortran has no -fno-check / -ffpe-trap=none options.
#            IEEE semantics are kept in Release (no -ffast-math): a NaN from a
#            failed Newton step is detected by ieee_is_nan and substepped.
# fdebug     extra warnings, Debug builds only
# frelease   optimisation for swatplus_default
# pf_opt     optimisation for swatplus_pf Release
# pf_native  CPU tuning, added when PF_NATIVE=ON
# ==============================================================================

set(pf_native "")
set(fchecks   "")
if(UNIX)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL Intel)
        set(fdialect  "-fpp -free -fpe0 -traceback -diag-disable=10448")
        set(fdebug    "-warn all")
        set(frelease  "-O2")
        set(FFC       "ifo")
        set(pf_opt    "-O3 -unroll -fp-model precise -ftz")
        set(pf_native "-xHost")
        link_libraries("-static")
    elseif(CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM)
        set(fdialect  "-fpp -free -fpe0 -traceback")
        set(fdebug    "-warn all -O0")
        set(frelease  "-O2")
        set(FFC       "ifx")
        set(pf_opt    "-O3 -unroll -fp-model precise -ftz")
        set(pf_native "-xHost")
        link_libraries("-static")
    elseif(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
        set(fdialect  "-cpp -fimplicit-none -ffree-line-length-none -fbacktrace -finit-local-zero -fno-unsafe-math-optimizations")
        set(fchecks   "-fcheck=all -ffpe-trap=invalid,zero,overflow,underflow -frounding-math -fsignaling-nans")
        set(fdebug    "-Wall")
        set(frelease  "-O2")
        set(FFC       "gnu")
        set(pf_opt    "-O3 -funroll-loops")
        set(pf_native "-march=native")
        if(NOT APPLE)
            if(NOT ("${os_id}" STREQUAL "Arch" OR
                    "${os_like}" MATCHES ".*arch.*" OR
                    "${os_id}" STREQUAL "fedora"))
                link_libraries("-static")
            endif()
        endif()
    endif()
elseif(WIN32)
    if(CMAKE_Fortran_COMPILER_ID STREQUAL Intel)
        set(fdialect  "/fpp /free /fpe0 /traceback /Qdiag-disable:all /Qdiag-disable:remarks")
        set(fdebug    "/warn:all")
        set(frelease  "/O2")
        set(FFC       "ifo")
        set(pf_opt    "/O3 /Qunroll /fp:precise /Qftz")
        set(pf_native "/QxHost")
        link_libraries("-static")
    elseif(CMAKE_Fortran_COMPILER_ID STREQUAL IntelLLVM)
        set(fdialect  "/fpp /free /fpe0 /traceback")
        set(fdebug    "/warn:all")
        set(frelease  "/O2")
        set(FFC       "ifx")
        set(pf_opt    "/O3 /Qunroll /fp:precise /Qftz")
        set(pf_native "/QxHost")
    elseif(CMAKE_Fortran_COMPILER_ID MATCHES GNU)
        # MinGW-w64 gfortran supports the full upstream dialect
        set(fdialect  "-cpp -fimplicit-none -ffree-line-length-none -fbacktrace -finit-local-zero -fno-unsafe-math-optimizations")
        set(fchecks   "-fcheck=all -ffpe-trap=invalid,zero,overflow,underflow -frounding-math -fsignaling-nans")
        set(fdebug    "-Wall")
        set(frelease  "-O2")
        set(FFC       "gnu")
        set(pf_opt    "-O3 -funroll-loops")
        set(pf_native "-march=native")
        link_libraries("-static")
    endif()
endif()

if(NOT DEFINED FFC)
    message(WARNING
        "Compiler '${CMAKE_Fortran_COMPILER_ID}' not recognised: no dialect or "
        "optimisation flags set. swatplus_pf still gets PERMAFROST defined.")
    set(FFC "unknown")
endif()

set(pf_rel "${pf_opt}")
if(PF_NATIVE)
    set(pf_rel "${pf_rel} ${pf_native}")
endif()
separate_arguments(pf_release_compile_flags UNIX_COMMAND "${pf_rel}")

get_property(CURRENT_LINK_LIBS DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY LINK_LIBRARIES)

# -- Platform/arch string -----------------------------------------------------
string(TOLOWER ${CMAKE_HOST_SYSTEM_PROCESSOR} ARCH)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    set(AR "lin_${ARCH}")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Windows")
    set(AR "win_${ARCH}")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    set(AR "mac_${ARCH}")
else()
    set(AR "unknown")
endif()

set(SWAT_VERSION ${TAG})
set(CMAKE_VERBOSE_MAKEFILE FALSE)

set(CMAKE_Fortran_FLAGS         "${CMAKE_Fortran_FLAGS} ${fdialect}")
set(CMAKE_Fortran_FLAGS_DEBUG   "${CMAKE_Fortran_FLAGS_DEBUG} ${fdebug}")
set(CMAKE_Fortran_FLAGS_RELEASE "${frelease}")

# ==============================================================================
# Generate main.f90 from .in templates
# ==============================================================================
if(EXISTS "${PROJECT_SOURCE_DIR}/src/main.f90.in")
    string(TIMESTAMP ISO   "%Y-%m-%d %H:%M:%S")
    string(TIMESTAMP TODAY "%Y-%m-%d")
    string(TIMESTAMP YEAR  "%Y")
    configure_file(
        "${PROJECT_SOURCE_DIR}/src/main.f90.in"
        "${PROJECT_SOURCE_DIR}/src/main.f90"
    )
endif()

if(EXISTS "${PROJECT_SOURCE_DIR}/patched/main.f90.in")
    configure_file(
        "${PROJECT_SOURCE_DIR}/patched/main.f90.in"
        "${PROJECT_SOURCE_DIR}/patched/main.f90"
    )
endif()

if(EXISTS "${PROJECT_SOURCE_DIR}/ford.md.in")
    configure_file(
        "${PROJECT_SOURCE_DIR}/ford.md.in"
        "${PROJECT_SOURCE_DIR}/ford.md"
    )
endif()

# ==============================================================================
# DEFAULT executable: vanilla SWAT+
# ==============================================================================
file(GLOB sources_default ${PROJECT_SOURCE_DIR}/src/*.f90)
list(FILTER sources_default EXCLUDE REGEX ".*/permafrost_.*\\.f90$")
list(FILTER sources_default EXCLUDE REGEX ".*/pf_.*\\.f90$")

add_executable(swatplus_default ${sources_default})
separate_arguments(fchecks_list UNIX_COMMAND "${fchecks}")
# v6.0.11b: run-time checks and FP traps only in non-Release builds, as for
# swatplus_pf. With -ffpe-trap=...underflow the default exe stopped on harmless
# underflows (exp(-surlag/tconc) in cal_parm_select, wq_semianalyt).
target_compile_options(swatplus_default PRIVATE $<$<NOT:$<CONFIG:Release>>:${fchecks_list}>)
set_target_properties(swatplus_default PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_default)

# ==============================================================================
# PERMAFROST executable: swatplus_pf (single target, own module directory)
# ==============================================================================
set(pf_patched
    hru_module proc_hru hru_control stmp_solt swr_percmain main
    cal_parmchg_read cal_parm_select aqu_1d_control swr_satexcess rls_routesoil)

file(GLOB sources_pf ${PROJECT_SOURCE_DIR}/src/*.f90)
foreach(f IN LISTS pf_patched)
    list(FILTER sources_pf EXCLUDE REGEX ".*/${f}\\.f90$")
    if(NOT EXISTS "${PROJECT_SOURCE_DIR}/patched/${f}.f90")
        message(FATAL_ERROR "Missing patched/${f}.f90")
    endif()
    list(APPEND sources_pf ${PROJECT_SOURCE_DIR}/patched/${f}.f90)
endforeach()
list(FILTER sources_pf EXCLUDE REGEX ".*/permafrost_coupling_patches\\.f90$")

foreach(f permafrost_parms permafrost_heat permafrost_output pf_parms_read)
    if(NOT EXISTS "${PROJECT_SOURCE_DIR}/src/${f}.f90")
        message(FATAL_ERROR "Missing src/${f}.f90")
    endif()
endforeach()

add_executable(swatplus_pf ${sources_pf})
set_target_properties(swatplus_pf PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod_pf)

# Defined in EVERY configuration, and visible to the dependency scanner.
target_compile_definitions(swatplus_pf PRIVATE PERMAFROST)

target_compile_options(swatplus_pf PRIVATE
    $<$<CONFIG:Release>:${pf_release_compile_flags}>
    $<$<NOT:$<CONFIG:Release>>:${fchecks_list}>)

# Link-time optimisation through CMake's portable mechanism
if(PF_LTO AND CMAKE_BUILD_TYPE STREQUAL "Release")
    include(CheckIPOSupported)
    check_ipo_supported(RESULT pf_ipo_ok OUTPUT pf_ipo_msg LANGUAGES Fortran)
    if(pf_ipo_ok)
        set_property(TARGET swatplus_pf PROPERTY INTERPROCEDURAL_OPTIMIZATION TRUE)
    else()
        message(STATUS "LTO not supported here, building swatplus_pf without it")
    endif()
endif()

# ==============================================================================
# Install both executables
# ==============================================================================
install(TARGETS swatplus_default swatplus_pf
    RUNTIME DESTINATION ${PROJECT_SOURCE_DIR})

# ==============================================================================
# Testing
# ==============================================================================
find_package(Python3 QUIET)

set(spcheck  "${PROJECT_SOURCE_DIR}/test/spcheck.py")
set(test_dir "${PROJECT_BINARY_DIR}/data")
set(ref_dir  "${PROJECT_SOURCE_DIR}/data")
set(rerr "0.01")
set(aerr "1e-8")

add_test(Ames_sub1 ${Python3_EXECUTABLE} ${spcheck} ctest
    ${PROJECT_BINARY_DIR}/swatplus_default
    ${ref_dir}/Ames_sub1 ${test_dir} --abserr ${aerr} --relerr ${rerr})

# ==============================================================================
# Build summary
# ==============================================================================
get_target_property(pf_ipo swatplus_pf INTERPROCEDURAL_OPTIMIZATION)
message("-- Detected OS ID:       ${os_id}")
message("-- Build Type            ${CMAKE_BUILD_TYPE}")
message("-- Compiler              ${CMAKE_Fortran_COMPILER} (${CMAKE_Fortran_COMPILER_ID} ${CMAKE_Fortran_COMPILER_VERSION})")
message("-- FFLAGS (global)       ${CMAKE_Fortran_FLAGS}")
message("--  checks (default exe; pf non-Release) ${fchecks}")
message("--  RELEASE (default)    ${CMAKE_Fortran_FLAGS_RELEASE}")
message("--  DEBUG                ${CMAKE_Fortran_FLAGS_DEBUG}")
message("--  pf Release extras    ${pf_release_compile_flags}")
message("--  pf definitions       PERMAFROST (all configurations)")
message("--  pf LTO               ${pf_ipo}")
message("-- Link_libraries        ${CURRENT_LINK_LIBS}")
message("-- PROJECT_DIR           ${PROJECT_SOURCE_DIR}")
message("-- BINARY_DIR            ${PROJECT_BINARY_DIR}")
message("-- SWAT version/tag      ${SWAT_VERSION}")
