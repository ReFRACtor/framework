# Locate Vlidort library


FIND_LIBRARY(_VLIDORT_LIBRARY
  NAMES vlidort
  HINTS $ENV{VLIDORT_DIR} ${VLIDORT_DIR}
  PATH_SUFFIXES lib64 lib
)

# The Fortran module the interface code uses must be next to the library
# (a library without its modules is no use). Existence only: a version mismatch
# between library and modules can't be detected here.
FIND_PATH(_VLIDORT_MODULE_DIR
  NAMES vlidort_pars_m.mod
  HINTS $ENV{VLIDORT_DIR} ${VLIDORT_DIR}
  PATH_SUFFIXES include
)

IF(_VLIDORT_LIBRARY AND _VLIDORT_MODULE_DIR)
    SET(VLIDORT_LIBRARIES
        "${_VLIDORT_LIBRARY}" CACHE STRING "Vlidort Libraries")
ENDIF(_VLIDORT_LIBRARY AND _VLIDORT_MODULE_DIR)

INCLUDE(FindPackageHandleStandardArgs)
FIND_PACKAGE_HANDLE_STANDARD_ARGS(Vlidort DEFAULT_MSG VLIDORT_LIBRARIES)
