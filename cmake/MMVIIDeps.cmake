# External dependencies: the conda environment made from environment.yml (environment-macos.yml), shared by MMVII and apib11.
# Include it before project().

# environment active at the first configure (compilers, PROJ_DATA, GDAL_DATA set by the activation)
# its prefix is cached, so that a later reconfigure (run by ninja) works outside the environment
if(NOT MMVII_CONDA_PREFIX)
  if(NOT DEFINED ENV{CONDA_PREFIX})
    message(FATAL_ERROR "No active conda environment (CONDA_PREFIX is not set): conda env create -f environment.yml, then conda activate mmvii")
  endif()
  set(MMVII_CONDA_PREFIX "$ENV{CONDA_PREFIX}" CACHE PATH "conda environment of this build directory (a new environment needs a new build directory)" FORCE)  # FORCE: Qt Creator passes it empty
elseif(DEFINED ENV{CONDA_PREFIX})
  file(TO_CMAKE_PATH "$ENV{CONDA_PREFIX}" mmvii_active_conda)  # same spelling as the cache on Windows
endif()
if(mmvii_active_conda AND NOT mmvii_active_conda STREQUAL MMVII_CONDA_PREFIX)
  message(WARNING "Active conda environment $ENV{CONDA_PREFIX} ignored: this build directory uses ${MMVII_CONDA_PREFIX}")
endif()
if(WIN32)
  list(APPEND CMAKE_PREFIX_PATH "${MMVII_CONDA_PREFIX}/Library")
else()
  list(APPEND CMAKE_PREFIX_PATH "${MMVII_CONDA_PREFIX}")
endif()
