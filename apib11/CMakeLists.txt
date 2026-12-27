# Python API of MMVII (pybind11). Subdirectory of the main build, never configured alone. Targets (never built by default):
#   apib11          the module _MMVII in apib11/; PYTHONPATH=<repo>/apib11 then runs it
#   apib11_install  + a local wheel (module, path of this checkout) installed with pip in the Python of the build
#                   (APIB11_INSTALL_PYTHON: another python of the same version, e.g. a venv)
#   apib11_wheel    + a standalone wheel, usable without the checkout in a conda environment (make_wheel.py)
#   apib11_deps     only the installation of the missing tools (conda), see below
# The tools are looked for here without failing: the configure of MMVII does not need them. If one is missing the
# three targets install it first (conda, refused if an installed package would change: apib11_auto.cmake).
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  message(FATAL_ERROR "apib11 is built from the main CMakeLists.txt: cmake -S .. then ninja apib11")
endif()

set(APIB11_WHEEL_DIR "${CMAKE_CURRENT_BINARY_DIR}/dist" CACHE PATH "directory of the standalone wheel (apib11_wheel)")
set(APIB11_INSTALL_PYTHON "" CACHE FILEPATH "python in which apib11_install installs (same version as the build); default: the python of the build")
set(APIB11_VERSION "0.0.3" CACHE STRING "version of the wheels of the Python API")
set(APIB11_PACKAGES python pip doxygen pybind11 numpy)
if(UNIX AND NOT APPLE)
  list(APPEND APIB11_PACKAGES patchelf)  # standalone wheel: relative rpath
endif()
string(REPLACE ";" " " apib11_pkg_text "${APIB11_PACKAGES}")

# ---- Python: the one of the conda environment (cached prefix, works outside the activated environment), never the one of
# the system (none in the environment = missing, installed by the targets below). -DPython_EXECUTABLE= chooses another one.
if(NOT Python_EXECUTABLE)
  find_program(APIB11_CONDA_PYTHON NAMES python3 python python.exe
               PATHS "${MMVII_CONDA_PREFIX}" "${MMVII_CONDA_PREFIX}/bin" NO_DEFAULT_PATH)
  if(APIB11_CONDA_PYTHON)
    set(Python_EXECUTABLE "${APIB11_CONDA_PYTHON}")
  endif()
endif()

# ---- pybind11 of that Python (conda or pip package), never one of the system, which would stay cached
set(PYBIND11_FINDPYTHON ON)
set(apib11_pybind11_res 1)
if(Python_EXECUTABLE)
  find_package(Python COMPONENTS Interpreter Development.Module QUIET)
  execute_process(COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
                  OUTPUT_VARIABLE apib11_pybind11_dir OUTPUT_STRIP_TRAILING_WHITESPACE
                  RESULT_VARIABLE apib11_pybind11_res ERROR_QUIET)
endif()
if(apib11_pybind11_res EQUAL 0)
  set(pybind11_DIR "${apib11_pybind11_dir}" CACHE PATH "pybind11 cmake directory" FORCE)
  find_package(pybind11 CONFIG QUIET)
else()
  unset(pybind11_DIR CACHE)
endif()

# ---- doxygen (docstrings of the module), patchelf (standalone wheel, Linux)
find_package(Doxygen QUIET)
if(UNIX AND NOT APPLE)
  find_program(APIB11_PATCHELF patchelf HINTS "${MMVII_CONDA_PREFIX}/bin")
endif()

set(apib11_missing "")
if(NOT Python_Interpreter_FOUND)
  list(APPEND apib11_missing "python")
elseif(NOT Python_Development.Module_FOUND)
  list(APPEND apib11_missing "python (development files)")
endif()
if(NOT pybind11_FOUND)
  list(APPEND apib11_missing "pybind11")
endif()
if(NOT DOXYGEN_FOUND)
  list(APPEND apib11_missing "doxygen")
endif()
if(UNIX AND NOT APPLE AND NOT APIB11_PATCHELF)
  list(APPEND apib11_missing "patchelf")
endif()
string(REPLACE ";" ", " apib11_missing_text "${apib11_missing}")

if(NOT EXAMPLE_VERSION_INFO)
  set(EXAMPLE_VERSION_INFO "${APIB11_VERSION}")
endif()

# ---- installation of the missing tools (conda only), run by apib11_auto.cmake
set(apib11_conda_hints "${MMVII_CONDA_PREFIX}/../../bin" "${MMVII_CONDA_PREFIX}/../../condabin"
                       "${MMVII_CONDA_PREFIX}/../../Scripts" "${MMVII_CONDA_PREFIX}/bin")
if(DEFINED ENV{CONDA_EXE})
  get_filename_component(apib11_conda_exe_dir "$ENV{CONDA_EXE}" DIRECTORY)
  list(INSERT apib11_conda_hints 0 "${apib11_conda_exe_dir}")
endif()
find_program(APIB11_CONDA NAMES conda conda.exe conda.bat HINTS ${apib11_conda_hints})
string(REPLACE ";" "," apib11_pkg_csv "${APIB11_PACKAGES}")  # a ; would split the argument
set(apib11_auto_args -DCONDA=${APIB11_CONDA} -DPREFIX=${MMVII_CONDA_PREFIX} "-DPACKAGES=${apib11_pkg_csv}"
    "-DMISSING=${apib11_missing_text}" -DBUILD_DIR=${CMAKE_BINARY_DIR} -DCONFIG=$<CONFIG>)
function(apib11_install_tools name)
  add_custom_target(${name}
    COMMAND ${CMAKE_COMMAND} ${apib11_auto_args} -DTARGET=${ARGN} -P ${CMAKE_CURRENT_SOURCE_DIR}/apib11_auto.cmake
    COMMENT "apib11: tools missing (${apib11_missing_text}), installing them first"
    USES_TERMINAL VERBATIM)
endfunction()
apib11_install_tools(apib11_deps)   # no target after the installation: install and reconfigure only

# ---- missing tool: the targets install them, reconfigure and build themselves; the configure stays successful
if(apib11_missing)
  message(STATUS "apib11: missing ${apib11_missing_text}, installed by ninja apib11 (conda) when needed")
  foreach(t apib11 apib11_install apib11_wheel apib11_wheel_portable)
    apib11_install_tools(${t} ${t})
  endforeach()
  return()
endif()

# ---- docstrings.h from the doxygen comments of include/*.h, regenerated only when they change
file(GLOB apib11_public_headers CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/include/*.h")
set(apib11_docstrings "${CMAKE_CURRENT_SOURCE_DIR}/docstrings.h")
add_custom_command(OUTPUT "${apib11_docstrings}"
  COMMAND ${CMAKE_COMMAND} -E ${rmdir_command} xml
  COMMAND ${DOXYGEN_EXECUTABLE}
  COMMAND ${CMAKE_COMMAND} -DPYTHON=${Python_EXECUTABLE} -DDIR=${CMAKE_CURRENT_SOURCE_DIR}
          -P ${CMAKE_CURRENT_SOURCE_DIR}/apib11_docstrings.cmake
  DEPENDS ${apib11_public_headers} Doxyfile makedoc.py
  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
  COMMENT "Generating docstrings.h" VERBATIM)

# ---- the module, built from the objects of the library (same flags and definitions as MMVII)
file(GLOB apib11_srcs CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")
# pybind11 turns LTO on: MSVC then refuses E57Format.lib (/GL objects of an older compiler, error C1047)
if(MSVC)
  set(CMAKE_INTERPROCEDURAL_OPTIMIZATION OFF)
endif()
pybind11_add_module(_MMVII EXCLUDE_FROM_ALL ${apib11_srcs} "${apib11_docstrings}")
target_include_directories(_MMVII PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_SOURCE_DIR}")
target_link_libraries(_MMVII PRIVATE P2007_object)
target_compile_definitions(_MMVII PRIVATE VERSION_INFO=${EXAMPLE_VERSION_INFO})
set_target_properties(_MMVII PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY $<1:${CMAKE_CURRENT_SOURCE_DIR}>
  RUNTIME_OUTPUT_DIRECTORY $<1:${CMAKE_CURRENT_SOURCE_DIR}>)

add_custom_target(apib11 DEPENDS _MMVII MMVII COMMENT "Python module of MMVII in ${CMAKE_CURRENT_SOURCE_DIR}")

# ---- wheels, made by make_wheel.py with the python of the build (its tags are the ones of the wheel)
set(apib11_wheel_args ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/make_wheel.py --version ${APIB11_VERSION}
    --module $<TARGET_FILE:_MMVII> --pyfile ${CMAKE_CURRENT_SOURCE_DIR}/MMVII.py --root ${CMAKE_SOURCE_DIR}
    --binary $<TARGET_FILE:MMVII>)
set(apib11_install_python "${APIB11_INSTALL_PYTHON}")
if(NOT apib11_install_python)
  set(apib11_install_python "${Python_EXECUTABLE}")
endif()
add_custom_target(apib11_install
  COMMAND ${apib11_wheel_args} --kind local --out ${CMAKE_CURRENT_BINARY_DIR}/local --install ${apib11_install_python}
  COMMENT "Local wheel of apib11 installed with ${apib11_install_python}" VERBATIM)
add_dependencies(apib11_install apib11)

set(apib11_standalone_args "")
if(CMAKE_STRIP AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  list(APPEND apib11_standalone_args --strip ${CMAKE_STRIP})
endif()
if(APIB11_PATCHELF)
  list(APPEND apib11_standalone_args --patchelf ${APIB11_PATCHELF})
endif()
list(APPEND apib11_standalone_args --conda-prefix ${MMVII_CONDA_PREFIX})
add_custom_target(apib11_wheel
  COMMAND ${apib11_wheel_args} --kind standalone --out ${APIB11_WHEEL_DIR} ${apib11_standalone_args}
  COMMENT "Standalone wheel of apib11 in ${APIB11_WHEEL_DIR}" VERBATIM)
add_dependencies(apib11_wheel apib11)

# portable wheel (Linux, macOS, Windows): libraries bundled afterwards by auditwheel / delocate / delvewheel (CI)
set(apib11_portable_args "")
if(CMAKE_STRIP AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  list(APPEND apib11_portable_args --strip ${CMAKE_STRIP})
endif()
list(APPEND apib11_portable_args --conda-prefix ${MMVII_CONDA_PREFIX})
add_custom_target(apib11_wheel_portable
  COMMAND ${apib11_wheel_args} --kind portable --out ${CMAKE_CURRENT_BINARY_DIR}/portable ${apib11_portable_args}
  COMMENT "Portable wheel of apib11 (libraries not bundled yet) in ${CMAKE_CURRENT_BINARY_DIR}/portable" VERBATIM)
add_dependencies(apib11_wheel_portable apib11)
