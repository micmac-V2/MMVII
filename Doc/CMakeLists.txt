# Target Doc : main documentation Doc2007_a4.pdf, in <build>/Doc. Not part of the default build (~2 minutes).
# Tools found by the main CMakeLists (HELP_PDFLATEX, HELP_TECTONIC) and here (makeindex, Python for make_index.py).
find_program(DOC_MAKEINDEX makeindex)
find_package(Python3 COMPONENTS Interpreter QUIET)   # validated interpreter (not the Windows Store stub)
add_custom_target(Doc
    COMMAND "${CMAKE_COMMAND}" "-DSRC_DIR=${CMAKE_CURRENT_SOURCE_DIR}" "-DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/tmp"
            "-DOUT_PDF=${CMAKE_CURRENT_BINARY_DIR}/Doc2007_a4.pdf" "-DPDFLATEX=${HELP_PDFLATEX}" "-DTECTONIC=${HELP_TECTONIC}"
            "-DMAKEINDEX=${DOC_MAKEINDEX}" "-DPYTHON=${Python3_EXECUTABLE}" -P "${CMAKE_CURRENT_SOURCE_DIR}/BuildDoc.cmake"
    COMMENT "Main documentation : Doc2007_a4.tex -> pdf"
    VERBATIM USES_TERMINAL)
