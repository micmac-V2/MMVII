# Provider of the external dependencies (listed in environment.yml for conda), shared by MMVII and apib11.
# Include it before project().

set(MMVII_DEPS "conda" CACHE STRING "Provider of the dependencies: conda or system")
set_property(CACHE MMVII_DEPS PROPERTY STRINGS conda system)

if(MMVII_DEPS STREQUAL "conda")
  # environment made from environment.yml, active at the first configure (compilers, PROJ_DATA, GDAL_DATA set by the activation)
  # its prefix is cached, so that a later reconfigure (run by ninja) works outside the environment
  if(NOT MMVII_CONDA_PREFIX)
    if(NOT DEFINED ENV{CONDA_PREFIX})
      message(FATAL_ERROR "MMVII_DEPS=conda but no active conda environment (CONDA_PREFIX is not set): conda env create -f environment.yml, then conda activate mmvii")
    endif()
    set(MMVII_CONDA_PREFIX "$ENV{CONDA_PREFIX}" CACHE PATH "conda environment of this build directory (a new environment needs a new build directory)")
  elseif(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL MMVII_CONDA_PREFIX)
    message(WARNING "Active conda environment $ENV{CONDA_PREFIX} ignored: this build directory uses ${MMVII_CONDA_PREFIX}")
  endif()
  if(WIN32)
    list(APPEND CMAKE_PREFIX_PATH "${MMVII_CONDA_PREFIX}/Library")
  else()
    list(APPEND CMAKE_PREFIX_PATH "${MMVII_CONDA_PREFIX}")
  endif()
elseif(NOT MMVII_DEPS STREQUAL "system")
  message(FATAL_ERROR "MMVII_DEPS must be conda or system, not '${MMVII_DEPS}'")
endif()
