# Locate Lidort library


FIND_LIBRARY(_LIDORT_LIBRARY
  NAMES lidort
  HINTS $ENV{LIDORT_DIR} ${LIDORT_DIR}
  PATH_SUFFIXES lib64 lib
)

# The Fortran module the interface code uses must be next to the library
# (a library without its modules is no use). Existence only: a version mismatch
# between library and modules can't be detected here.
FIND_PATH(_LIDORT_MODULE_DIR
  NAMES lidort_pars_m.mod
  HINTS $ENV{LIDORT_DIR} ${LIDORT_DIR}
  PATH_SUFFIXES include
)

IF(_LIDORT_LIBRARY AND _LIDORT_MODULE_DIR)
    SET(LIDORT_LIBRARIES
        "${_LIDORT_LIBRARY}" CACHE STRING "Lidort Libraries")
ENDIF(_LIDORT_LIBRARY AND _LIDORT_MODULE_DIR)

INCLUDE(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(Lidort DEFAULT_MSG LIDORT_LIBRARIES)
