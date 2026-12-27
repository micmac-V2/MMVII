# Run by "cmake -P" when a tool of apib11 is missing (python, pybind11, doxygen, patchelf), by the targets apib11,
# apib11_install, apib11_wheel (-DTARGET=<that target>: after the installation, reconfigure and build it) and
# apib11_deps (no TARGET: installation only). Needs CMake >= 3.19 (string(JSON)).
# Arguments: -DCONDA= -DPREFIX= -DPACKAGES= (conda), -DMISSING= (text), -DBUILD_DIR= -DTARGET= -DCONFIG=
string(REPLACE "," ";" PACKAGES "${PACKAGES}")
if(NOT CONDA)
  message(FATAL_ERROR "apib11: missing ${MISSING}. Install them (${PACKAGES}) for the Python of this build, then reconfigure. "
          "Automatic installation needs the conda command, not found.")
endif()
if("$ENV{APIB11_NESTED}")
  message(FATAL_ERROR "apib11: still missing (${MISSING}) after the installation in ${PREFIX}: see the output of CMake above.")
endif()

# A dry run comes first: if conda would change a package already installed (gdal, proj, pdal... would make the
# objects of the library inconsistent with the libraries) nothing is installed.
execute_process(COMMAND "${CONDA}" install -p "${PREFIX}" --dry-run --json -y ${PACKAGES}
                OUTPUT_VARIABLE out RESULT_VARIABLE res ERROR_VARIABLE err)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "conda cannot solve the installation of ${PACKAGES} in ${PREFIX}:\n${out}\n${err}")
endif()

string(JSON nb_unlink ERROR_VARIABLE e LENGTH "${out}" actions UNLINK)
if(e)
  set(nb_unlink 0)
endif()
if(nb_unlink GREATER 0)
  set(changed "")
  math(EXPR last "${nb_unlink}-1")
  foreach(k RANGE ${last})
    string(JSON name GET "${out}" actions UNLINK ${k} name)
    string(JSON ver GET "${out}" actions UNLINK ${k} version)
    list(APPEND changed "${name} ${ver}")
  endforeach()
  string(REPLACE ";" "\n  " changed "${changed}")
  message(FATAL_ERROR "Not installed: it would change packages already present in ${PREFIX}:\n  ${changed}\n"
          "Decide by hand (conda install -p ${PREFIX} ${PACKAGES}); libP2007 would have to be rebuilt.")
endif()

string(JSON nb_link ERROR_VARIABLE e LENGTH "${out}" actions LINK)
if(NOT e AND nb_link GREATER 0)
  message(STATUS "apib11: installing ${MISSING} (${PACKAGES}) in ${PREFIX}")
  execute_process(COMMAND "${CONDA}" install -p "${PREFIX}" -y ${PACKAGES} RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "conda install failed (${res})")
  endif()
else()
  message(STATUS "Nothing to install in ${PREFIX}")
endif()

# New tools are seen by a new configure only: reconfigure, then build the target for real (APIB11_NESTED stops a loop)
execute_process(COMMAND "${CMAKE_COMMAND}" "${BUILD_DIR}" RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  message(FATAL_ERROR "reconfigure failed (${res})")
endif()
if(NOT "${TARGET}" STREQUAL "")
  execute_process(COMMAND "${CMAKE_COMMAND}" -E env APIB11_NESTED=1
                  "${CMAKE_COMMAND}" --build "${BUILD_DIR}" --target ${TARGET} --config "${CONFIG}" RESULT_VARIABLE res)
  if(NOT res EQUAL 0)
    message(FATAL_ERROR "build of ${TARGET} failed (${res})")
  endif()
endif()
