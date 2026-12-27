#######################################################
##        Global configuration
#######################################################
cmake_minimum_required(VERSION 3.21)

option(vMMVII_BUILD "Build vMMVII application (require Qt)" OFF)

# Dependencies from the conda environment, shared with apib11
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/MMVIIDeps.cmake)

project(MMVII VERSION 1.0)

# strict C++17 required
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)
set(CMAKE_CXX_EXTENSIONS OFF)

# Use Position Independent Code for python binding
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# output MMVII binary in  (....)/micmac/MMVII/bin
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY $<1:${PROJECT_SOURCE_DIR}/bin>)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY $<1:${PROJECT_SOURCE_DIR}/bin>)

get_property(is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
# build type. Default: optimized with debug info
if(NOT is_multi_config)
  set(default_build_type "RelWithDebInfo")
  if(NOT CMAKE_BUILD_TYPE)
    message(NOTICE "-- Setting build type to '${default_build_type}' as none was specified.")
    set(CMAKE_BUILD_TYPE "${default_build_type}" CACHE
         STRING "Choose the type of build, options are: Release RelWithDebInfo Debug" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Release RelWithDebInfo Debug)
  endif()
else()
	set(CMAKE_CONFIGURATION_TYPES "Release;RelWithDebInfo;Debug" CACHE STRING "" FORCE)
endif()

#######################################################
##        COMPLETION
#######################################################

#option(USE_READLINE "Complétion par Tab avec GNU Readline (licence GPL)" OFF)

#if(USE_READLINE)
#    find_path(READLINE_INCLUDE_DIR readline/readline.h REQUIRED)
#    find_library(READLINE_LIB readline REQUIRED)
#
#    add_compile_definitions(HAVE_READLINE)
#    include_directories(${READLINE_INCLUDE_DIR})
#    link_libraries(${READLINE_LIB})
#endif()

#######################################################
##        MMV1 link
#######################################################

option(MMVII_KEEP_LIBRARY_MMV1 "If ON, MMVII will use legacy MMV1 code" OFF)
set(MMV1_PATH "" CACHE PATH "mm3d source directory. Only needed if MMVII_KEEP_LIBRARY_MMV1 is ON")

if (MMVII_KEEP_LIBRARY_MMV1 AND MMV1_PATH STREQUAL "" )
  message(FATAL_ERROR "MMV1_PATH must be set if MMVII_KEEP_LIBRARY_MMV1 is ON")
endif()

#######################################################
##        Dependencies
#######################################################

# PROJ
find_package(PROJ CONFIG REQUIRED)

if (PROJ_FOUND AND CMAKE_HOST_WIN32)
  find_file(PROJ_PROJ_DB_FILE proj.db PATHS ${PROJ_DIR} ${PROJ_BINARY_DIRS}/../share/proj NO_DEFAULT_PATH)
  file(COPY ${PROJ_PROJ_DB_FILE} DESTINATION ${MMVII_SOURCE_DIR}/share/proj)
endif()

# GDAL
find_package(GDAL 3.4 REQUIRED)

# PDAL (point clouds: LAS/LAZ)
find_package(PDAL REQUIRED)

# Threads
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads)

# OpenMP: Optional, included in GNU C++, separate package for CLANG.
find_package(OpenMP)
if((NOT OpenMP_CXX_FOUND) AND (CMAKE_CXX_COMPILER_ID STREQUAL "Clang"))
   message(STATUS "OpenMP not found: did you install libomp-dev ?")
endif()

# libE57Format, the one of PDAL (conda: libpdal-e57; it looks for Xerces-C); its target E57Format exports the include dir of E57SimpleReader.h
find_package(e57format CONFIG REQUIRED)

#######################################################
##        Compilation toolchain
#######################################################

# ccache
find_program(CCACHE_FOUND ccache)
if(CCACHE_FOUND)
  set_property(GLOBAL PROPERTY RULE_LAUNCH_COMPILE ccache)
endif(CCACHE_FOUND)

# Faster linker. MMVII_LINKER=auto: mold if found, else the default linker (the lld of conda-forge does not link the
# static libE57Format, tested 2026-12). Not on macOS/Windows.
set(MMVII_LINKER "auto" CACHE STRING "Linker: auto, default, mold, lld, gold")
set_property(CACHE MMVII_LINKER PROPERTY STRINGS auto default mold lld gold)
if (UNIX AND NOT APPLE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang" AND NOT MMVII_LINKER STREQUAL "default")
    include(CheckLinkerFlag)
    if (MMVII_LINKER STREQUAL "auto")
        set(mmvii_ld_list mold)
    else()
        set(mmvii_ld_list ${MMVII_LINKER})
    endif()
    set(mmvii_ld_found FALSE)
    foreach(mmvii_ld ${mmvii_ld_list})
        # mold is looked for in the conda environment too (the compiler may not search there)
        find_program(MMVII_LD_${mmvii_ld} ld.${mmvii_ld} HINTS "${MMVII_CONDA_PREFIX}/bin")
        set(mmvii_ld_opts "-fuse-ld=${mmvii_ld}")
        if (MMVII_LD_${mmvii_ld})
            get_filename_component(mmvii_ld_dir "${MMVII_LD_${mmvii_ld}}" DIRECTORY)
            set(mmvii_ld_opts "-fuse-ld=${mmvii_ld}" "-B${mmvii_ld_dir}")
        endif()
        check_linker_flag(CXX "${mmvii_ld_opts}" MMVII_HAS_LD_${mmvii_ld})
        if (MMVII_HAS_LD_${mmvii_ld})
            message(STATUS "Using ${mmvii_ld} linker")
            add_link_options(${mmvii_ld_opts})
            set(mmvii_ld_found TRUE)
            break()
        endif()
    endforeach()
    if (NOT mmvii_ld_found)
        if (NOT MMVII_LINKER STREQUAL "auto")
            message(FATAL_ERROR "MMVII_LINKER=${MMVII_LINKER}: linker not usable")
        endif()
        message(STATUS "Using default linker (conda install mold for a faster link)")
    endif()
endif()

# compilers specific options : warnings, MSVC specific defines
set(gcc_like_cxx "$<COMPILE_LANG_AND_ID:CXX,ARMClang,AppleClang,Clang,GNU,LCC>")
set(msvc_cxx "$<COMPILE_LANG_AND_ID:CXX,MSVC>")
set(gnu_cxx  "$<COMPILE_LANG_AND_ID:CXX,GNU>")

add_library(MMVII_compiler_flags INTERFACE)
target_compile_options(MMVII_compiler_flags INTERFACE
    "$<${gcc_like_cxx}:$<BUILD_INTERFACE:-Wall;-Werror>>"
    "$<$<AND:${gnu_cxx},$<VERSION_GREATER_EQUAL:$<CXX_COMPILER_VERSION>,14>>:$<BUILD_INTERFACE:-Wno-array-bounds>>"
    "$<${msvc_cxx}:$<BUILD_INTERFACE:/W3;/D_USE_MATH_DEFINES;/D_HAS_STD_BYTE=0;/wd4244;/wd4267;/wd4305;/wd4661;/D_CRT_SECURE_NO_WARNINGS>>"
    "$<$<CONFIG:Debug>:$<$<CXX_COMPILER_ID:MSVC>:/bigobj>>"
    $<$<AND:$<CONFIG:RelWithDebInfo>,$<CXX_COMPILER_ID:MSVC>>:/bigobj /Zi /Zo>
)

# we really want -O3 instead of -O2 when available (GNU, Clang) in RelWithDebInfo mode
string(REPLACE "-O2" "-O3" CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")

# Keep assert() in  RelDebWithInfo
string(REGEX REPLACE "[-/]D *NDEBUG" "" CMAKE_CXX_FLAGS_RELWITHDEBINFO "${CMAKE_CXX_FLAGS_RELWITHDEBINFO}")


#######################################################
##        Sources directories structure
#######################################################

# micmac v1 library and headers
if (MMVII_KEEP_LIBRARY_MMV1)
  set(mmv1_include_dir "${MMV1_PATH}/include")
  set(mmv1_lib_dir "${MMV1_PATH}/lib")
  find_library(elise_lib NAME elise PATHS "${mmv1_lib_dir}" REQUIRED NO_DEFAULT_PATH)
  find_library(ANN_lib NAME ANN PATHS "${mmv1_lib_dir}" REQUIRED NO_DEFAULT_PATH)
endif()

# MMVII dir
set(mmv2_include_dir "${MMVII_SOURCE_DIR}/include")
set(mmv2_external_include_dir "${MMVII_SOURCE_DIR}/ExternalInclude")
set(mmv2_src_dir "${MMVII_SOURCE_DIR}/src")
set(mmv2_gencode_dir "${mmv2_src_dir}/GeneratedCodes")
set(mmv2_gencode_main_src "${mmv2_gencode_dir}/cName2CalcRegisterAll.cpp")
set(EIGEN3_INCLUDE_PATH  "${mmv2_external_include_dir}/eigen-3.4.0")

# Here we initialize the generated code with en empty template if working dir is clean (first checkout or after make distclean)
if (NOT EXISTS "${mmv2_gencode_main_src}")
	execute_process(COMMAND ${CMAKE_COMMAND} -E copy ${mmv2_include_dir}/SymbDer/cName2CalcRegisterAll.cpp.tmpl "${mmv2_gencode_main_src}" )
endif()

# MMVII sources: Auto generate. Not recommended, but let's try it ...
file(GLOB mmv2_libsrcs CONFIGURE_DEPENDS "${mmv2_src_dir}/*/*.cpp")
file(GLOB mmv2_headers "${mmv2_include_dir}/*.h" "${mmv2_include_dir}/*/*.h" "${mmv2_src_dir}/*/*.h")


#######################################################
##        libP2007 buid (MMVII library)
#######################################################
add_library(P2007_object OBJECT "${mmv2_libsrcs}" "${mmv2_headers}")

target_include_directories(P2007_object PUBLIC "${mmv2_include_dir};${mmv1_include_dir};${EIGEN3_INCLUDE_PATH};${PROJ_INCLUDE_DIRS};${GDAL_INCLUDE_DIRS};${PDAL_INCLUDE_DIRS}")
target_link_libraries(P2007_object PUBLIC MMVII_compiler_flags Threads::Threads ${PROJ_LIBRARIES} ${GDAL_LIBRARIES} ${PDAL_LIBRARIES})

target_link_libraries(P2007_object PUBLIC E57Format)

# Optional archive target: built only if explicitly requested
add_library(P2007 STATIC EXCLUDE_FROM_ALL $<TARGET_OBJECTS:P2007_object>)
target_link_libraries(P2007 PUBLIC MMVII_compiler_flags Threads::Threads ${PROJ_LIBRARIES} ${GDAL_LIBRARIES} ${PDAL_LIBRARIES} E57Format)

# Force parallel compilation with MSVC
if(MSVC)
    target_compile_options(P2007_object PUBLIC "/MP")
endif()

if (MMVII_KEEP_LIBRARY_MMV1)
    target_compile_definitions(P2007_object PUBLIC MMVII_KEEP_LIBRARY_MMV1=true MMVII_KEEP_MMV1_IMAGE)
    target_compile_definitions(P2007 PUBLIC MMVII_KEEP_LIBRARY_MMV1=true MMVII_KEEP_MMV1_IMAGE)
else()
    target_compile_definitions(P2007_object PUBLIC MMVII_KEEP_LIBRARY_MMV1=false)
    target_compile_definitions(P2007 PUBLIC MMVII_KEEP_LIBRARY_MMV1=false)
endif()

#######################################################
##        MMVII build (executable)
#######################################################
add_executable(MMVII src/main.cpp)

set(mmv2_extlibs)
set(mmv1_libs "")
if(MMVII_KEEP_LIBRARY_MMV1)
   set(mmv1_libs "${elise_lib};${ANN_lib}")
  if(UNIX)
    set(mmv2_extlibs -lX11)
  endif()
endif()

target_link_options(MMVII PRIVATE
  $<$<CONFIG:RelWithDebInfo>:$<$<CXX_COMPILER_ID:MSVC>:/DEBUG>>
)

target_include_directories(MMVII PRIVATE "${MMVII_SOURCE_DIR}/include"  )
target_link_libraries(MMVII PRIVATE MMVII_compiler_flags Threads::Threads P2007_object ${mmv1_libs} ${mmv2_extlibs})
if(OpenMP_CXX_FOUND)
    target_link_libraries(MMVII PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(P2007_object PUBLIC OpenMP::OpenMP_CXX)
	target_link_libraries(P2007 PUBLIC OpenMP::OpenMP_CXX)
endif()

#######################################################
##        Compile vMMVII if Qt is found
#######################################################

if (vMMVII_BUILD)
  find_package(QT NAMES Qt5 Qt6 QUIET OPTIONAL_COMPONENTS Widgets)
  find_package(Qt${QT_VERSION_MAJOR} QUIET OPTIONAL_COMPONENTS Widgets)

  if(Qt${QT_VERSION_MAJOR}Widgets_FOUND)
    if (Qt${QT_VERSION_MAJOR}Widgets_VERSION VERSION_LESS 5.12.8)
      message(STATUS "QT version too old (<5.12.8), vMMVII will not be compiled")
    else()
      message(STATUS "Qt${QT_VERSION_MAJOR} found. Will compile vMMVII")
      add_subdirectory(vMMVII)
    endif()
  else()
    message(WARNING "Qt not found. vMMVII will not be compiled: conda install qt6-main, then reconfigure")
  endif()
else()
  message(STATUS "vMMVII will not be compiled (config option)")
endif()

#######################################################
##        Hide useless variable from ccmake cmake-gui
#######################################################

mark_as_advanced(FORCE ANN_lib elise_lib CMAKE_INSTALL_PREFIX tiff_DIR)

#######################################################
##        Custom targets
#######################################################
if (CMAKE_GENERATOR STREQUAL "Unix Makefiles")
  set(make_parallel_prefix "+")
else()
  unset(make_parallel_prefix)
endif()

set(rmdir_command rm -fr)

##  distclean : clean + remove generated source files for symbolic calculus
add_custom_target(distclean
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG> --target clean
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} -E ${rmdir_command} ${mmv2_gencode_dir}
  VERBATIM)

##  full : generate source files for symbolic calculus and recompile
add_custom_target(full
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} -E ${rmdir_command} ${mmv2_gencode_dir}
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG>
  COMMAND ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/MMVII GenCodeSymDer
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG>
  VERBATIM USES_TERMINAL
)

## full_P2007 : full + build libP2007.a
add_custom_target(full_P2007
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG> --target full
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG> --target P2007
  VERBATIM USES_TERMINAL
)


## rebuild : distclean + full
add_custom_target(rebuild
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target distclean
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG>
  COMMAND ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/MMVII GenCodeSymDer
  COMMAND ${make_parallel_prefix} ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --config $<CONFIG>
  VERBATIM USES_TERMINAL
)

## apib11 : Python API, targets apib11 and apib11_deps (never built by default, tools looked for without failing)
add_subdirectory(apib11)  # its targets are EXCLUDE_FROM_ALL (Visual Studio has no project for an excluded directory)

## HelpByCmd : help of the commands, .md -> .tex (pandoc) -> .pdf (pdflatex, else tectonic of conda-forge). All OS.
## Every build of MMVII tries to update it (target HelpByCmd_opt, never an error) ; the PDF are not versioned.
## Without pdflatex nor tectonic nothing is done, without pandoc only the .tex -> .pdf step is.
find_program(HELP_PDFLATEX pdflatex)
find_program(HELP_TECTONIC tectonic)
find_program(HELP_PANDOC pandoc)
if(NOT HELP_PDFLATEX AND NOT HELP_TECTONIC)
  message(WARNING "neither pdflatex nor tectonic found : the help PDF of the commands (MMVII-RessourceDir/HelpByCmd) will not be generated")
elseif(NOT HELP_PANDOC)
  message(WARNING "pandoc not found : the .tex of the help of the commands will not be regenerated from the .md")
endif()
add_subdirectory(MMVII-RessourceDir/HelpByCmd)
add_dependencies(MMVII HelpByCmd_opt)
add_subdirectory(Doc)   # target Doc : main documentation (not built by default)

## target, targets : list of the targets ("help" is reserved by CMake) ; keep cmake/targets.txt up to date
foreach(name target targets)
  add_custom_target(${name} COMMAND "${CMAKE_COMMAND}" -E cat "${CMAKE_SOURCE_DIR}/cmake/targets.txt" VERBATIM USES_TERMINAL)
endforeach()


