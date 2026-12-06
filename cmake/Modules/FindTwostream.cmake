# Locate Twostream library


FIND_LIBRARY(_TWOSTREAM_LIBRARY
  NAMES twostream
  HINTS $ENV{TWOSTREAM_DIR} ${TWOSTREAM_DIR}
  PATH_SUFFIXES lib64 lib
)

# The Fortran module the interface code uses must be next to the library
# (a library without its modules is no use). Existence only: a version mismatch
# between library and modules can't be detected here.
FIND_PATH(_TWOSTREAM_MODULE_DIR
  NAMES twostream_lps_master_m.mod
  HINTS $ENV{TWOSTREAM_DIR} ${TWOSTREAM_DIR}
  PATH_SUFFIXES include
)

IF(_TWOSTREAM_LIBRARY AND _TWOSTREAM_MODULE_DIR)
    SET(TWOSTREAM_LIBRARIES
        "${_TWOSTREAM_LIBRARY}" CACHE STRING "Twostream Libraries")
ENDIF(_TWOSTREAM_LIBRARY AND _TWOSTREAM_MODULE_DIR)

INCLUDE(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(Twostream DEFAULT_MSG TWOSTREAM_LIBRARIES)
