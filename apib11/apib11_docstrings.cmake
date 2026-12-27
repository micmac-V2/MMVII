# Run by "cmake -P" from apib11/ after doxygen: docstrings.h from the xml of doxygen (-DPYTHON=, -DDIR=)
execute_process(
  COMMAND "${PYTHON}" "${DIR}/makedoc.py" "${DIR}/xml"
  OUTPUT_FILE "${DIR}/docstrings.h"
  RESULT_VARIABLE res)
if(NOT res EQUAL 0)
  file(REMOVE "${DIR}/docstrings.h")
  message(FATAL_ERROR "makedoc.py failed (${res})")
endif()
