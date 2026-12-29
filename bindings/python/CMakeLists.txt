# Find Python. Note for conda on the Mac you need to find the interpreter
# before the libs (i.e., the order is important). Otherwise this finds
# the system python for libraries but uses conda for the interpreter, which
# of course causes problems. This goes away if you do this in the other order.
find_package(Python3 3.13 REQUIRED COMPONENTS Interpreter Development NumPy)

# Find SWIG, need at least 4.0.2 because of bugs in
# 3.0.12 related to shared pointers
find_package(SWIG 4.0.2 REQUIRED)

# Check for Doxygen for adding documentation to SWIG files
find_package(Doxygen)

# Generate swig output into the binary directory
set(CMAKE_SWIG_OUTDIR ${CMAKE_CURRENT_BINARY_DIR}/swig)

# The .i files to wrap, set by the CMakeLists.txt files in the lib/ directory
get_property(SWIG_INTERFACE_FILES GLOBAL PROPERTY REFRACTOR_SWIG_INTERFACE_FILES)

# Use SWIG to update generated SWIG files if necessary and to build the library
message(STATUS "Using SWIG directly to build Python bindings")

## Save and reset this after SWIG macros operate so that it does not clean up our SWIG generated files
get_directory_property(orig_addl_make_clean_files ADDITIONAL_MAKE_CLEAN_FILES)

# New policy is to pass SWIG_MODULE_NAME as -module. We don't actually need
# this, but no reason not to turn it on. Without this, you get a warning
# message from CMaker version 3.14 and later
if(POLICY CMP0086)
  cmake_policy(SET CMP0086 NEW)
endif()

# CMP0078 NEW makes swig_add_library() create a target literally named
# "swig_wrap" (the name passed in) instead of the legacy "_swig_wrap".
# The installed/importable module filename is unaffected either way:
# UseSWIG still gives the Python target a "_" PREFIX so it links to
# "_swig_wrap.so" as SWIG's generated wrapper code expects. All target
# references below use the "swig_wrap" (NEW) name accordingly.
if(POLICY CMP0078)
  cmake_policy(SET CMP0078 NEW)
endif()

# Include SWIG macros
include(UseSWIG)

# Process each interface to include documentation if DOXYGEN is available
set(BUILD_USED_SWIG_FILES "")

# Add the -module option to each *.i file based on it's base name without extention
foreach(input_swig_file ${SWIG_INTERFACE_FILES})
    get_filename_component(module_name ${input_swig_file} NAME_WE)
    list(APPEND SWIG_MODULE_NAMES ${module_name})

    if(DOXYGEN_FOUND)
        set(module_out_dir "${CMAKE_CURRENT_BINARY_DIR}/doc/${module_name}")
        set(build_swig_file "${module_out_dir}/${module_name}.i")

        # Create a file that includes both the Doxygen SWIG information and source SWIG interface file
        add_custom_command(OUTPUT "${build_swig_file}"
            COMMAND ${CMAKE_SOURCE_DIR}/swig_rules/interface_file_with_doc.sh ${DOXYGEN_EXECUTABLE} ${module_out_dir} ${input_swig_file} ${build_swig_file}
            COMMENT "Generating documentation for ${module_name}"
            DEPENDS ${input_swig_file})
    else()
        # No Doxygen so use the input_swig_file as the one used in the build
        set(build_swig_file ${input_swig_file})
    endif()

    list(APPEND BUILD_USED_SWIG_FILES ${build_swig_file})
    # Note for debugging, can be useful to use -Wall. There is a lot of
    # noise this this, so we don't have this turned on normally
    #set_source_files_properties(${build_swig_file} PROPERTIES SWIG_FLAGS "-interface;_${module_name};-module;${module_name};-cpperraswarn;-Wall")
    set_source_files_properties(${build_swig_file} PROPERTIES SWIG_FLAGS "-Wall;-interface;_${module_name};-module;${module_name};-cpperraswarn")
endforeach()

# Delete what a .i file that is gone left in this build directory. ninja
# (its clean too) only knows today's files, and an old module installed
# again makes "import refractor.framework" fail.
file(GLOB _swig_generated RELATIVE ${CMAKE_SWIG_OUTDIR}
     ${CMAKE_SWIG_OUTDIR}/*.py ${CMAKE_SWIG_OUTDIR}/*PYTHON_wrap.*)
foreach(f ${_swig_generated})
  string(REGEX REPLACE "(PYTHON_wrap\\..*|\\.py)$" "" m ${f})
  if(NOT m IN_LIST SWIG_MODULE_NAMES)
    message(STATUS "Removing ${f}, generated from a .i file that is gone")
    file(REMOVE ${CMAKE_SWIG_OUTDIR}/${f})
  endif()
endforeach()
file(GLOB _swig_generated RELATIVE ${CMAKE_CURRENT_BINARY_DIR}/doc ${CMAKE_CURRENT_BINARY_DIR}/doc/*)
foreach(m ${_swig_generated})
  if(NOT m IN_LIST SWIG_MODULE_NAMES)
    file(REMOVE_RECURSE ${CMAKE_CURRENT_BINARY_DIR}/doc/${m})
  endif()
endforeach()

# Use C++ mode for SWIG
set_source_files_properties(${BUILD_USED_SWIG_FILES} PROPERTIES CPLUSPLUS ON)

# Create swig_wrap.cc
file(MAKE_DIRECTORY ${CMAKE_SWIG_OUTDIR})
execute_process(COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/swig_rules/create_python_init.py ${CMAKE_SOURCE_DIR}/swig_rules/swig_wrap.tmpl ${CMAKE_SWIG_OUTDIR}/swig_wrap.cc swig refractor ${SWIG_MODULE_NAMES})

# Without this a wrapper depends only on its own .i file, so a change to a
# file it includes (the swig_rules typemaps, fp_common.i, another module's
# .i) leaves the old wrappers in place. SWIG then writes the list of files
# each wrapper read, as it does for C++ headers.
set(SWIG_USE_SWIG_DEPENDENCIES TRUE)

# Create refractor SWIG library
swig_add_library(swig_wrap TYPE SHARED LANGUAGE python SOURCES ${BUILD_USED_SWIG_FILES} ${CMAKE_SWIG_OUTDIR}/swig_wrap.cc)

# Where SWIG looks for .i files: beside the code, in lib/ itself and in SWIG's
# own library (SWIG_DIR alone is not enough)
get_property(_swig_dirs GLOBAL PROPERTY REFRACTOR_SWIG_INCLUDE_DIRS)
set_property(TARGET swig_wrap PROPERTY SWIG_INCLUDE_DIRECTORIES ${_swig_dirs} ${SWIG_DIR}/python)
target_include_directories(swig_wrap PRIVATE ${PROJECT_SOURCE_DIR}/lib ${SWIG_DIR}/python)

target_link_libraries(swig_wrap PRIVATE refractor refractor_build_options
  refractor_wrapper_sanitizers refractor_lua Python3::NumPy)
if(APPLE)
  # Compiling with python causes a problem on the Mac using conda.
  # See https://github.com/pytorch/pytorch/commit/73f6715f4725a0723d8171d3131e09ac7abf0666
  # The symbols get resolved when loaded into python, so this doesn't cause
  # a problem.
  target_link_libraries(swig_wrap PRIVATE Python3::Module)
  target_link_options(swig_wrap PRIVATE -undefined dynamic_lookup)
else()
  target_link_libraries(swig_wrap PRIVATE Python3::Python)
endif()

# Generated code, so its unused parameters aren't ours to fix
target_compile_options(swig_wrap PRIVATE -Wno-unused-parameter)
# clang's false positives in SWIG's directors, and the overloads a director hides
target_compile_options(swig_wrap PRIVATE
  "$<$<CXX_COMPILER_ID:Clang>:-Wno-sometimes-uninitialized;-Wno-overloaded-virtual>")
# The casts of function pointers in SWIG's Python runtime (gone with SWIG)
target_compile_options(swig_wrap PRIVATE -Wno-cast-function-type
  "$<$<CXX_COMPILER_ID:Clang>:-Wno-cast-function-type-mismatch>")

# Ensure that only this module has access to the SWIG type information
target_compile_definitions(swig_wrap PRIVATE SWIG_TYPE_TABLE=refractor)

# Need to tell swig code if we are using cmake, because the wrapper files
# generated use a different name convention than the standard swig file naming
# convention
target_compile_definitions(swig_wrap PRIVATE CMAKE_SWIG_FILE_NAMES)


# Ensure module has .so extension (required by python) on all platforms including OS X (where dylib would otherwise be the case)
set_target_properties(swig_wrap PROPERTIES SUFFIX ".so")

# Find where Python distribution libaries should be located (relative to the prefix)
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import sysconfig; print(sysconfig.get_path('platlib', vars={'base': '', 'platbase': ''}).lstrip('/'))" OUTPUT_VARIABLE PYTHON_INSTALL_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
set(PYTHON_SWIG_DIR "${CMAKE_CURRENT_BINARY_DIR}/refractor/framework_swig")

if(PIP_DEVELOP_MODE)
  set(_pip_args "--editable")
else()
  set(_pip_args)
endif()
# Install in the supplied prefix, rather than into the system version
# of the libraries
set(_pip_args "--prefix ${CMAKE_INSTALL_PREFIX} ${_pip_args}")

# Install non SWIG Python code into refractor/
# pip builds in place, which would leave build/ and an egg-info in the source tree,
# shared by every build directory (a deleted module then stays in build/lib and is
# installed again). So the install is made from a directory of this build, with the
# pyproject.toml, the licence and a fresh copy of python/. For an editable install
# python/ is a link to the source tree's.
# --no-deps --no-build-isolation: never go to the network, use the environment's setuptools.
set(_pip_args "--no-deps --no-build-isolation ${_pip_args}")
set(_pip_src_dir ${CMAKE_CURRENT_BINARY_DIR}/pip_src)
set(_pyproject ${CMAKE_CURRENT_BINARY_DIR}/framework_pyproject/pyproject.toml)
configure_file(${CMAKE_SOURCE_DIR}/pyproject.toml.in ${_pyproject} @ONLY)
install(CODE "
  file(REMOVE_RECURSE \"${_pip_src_dir}\")
  file(COPY \"${_pyproject}\" \"${CMAKE_SOURCE_DIR}/LICENSE.txt\" DESTINATION \"${_pip_src_dir}\")
")
# The data of input/ is refractor/framework/data in the package, found by
# refractor.framework.input.paths
file(GLOB _data CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/input/common/input/*
  ${CMAKE_SOURCE_DIR}/input/cross_sections)
if(PIP_DEVELOP_MODE)
  # Links in the source tree (.gitignore has them), where the package then is
  set(_data_dir ${CMAKE_SOURCE_DIR}/python/refractor/framework/data)
  install(CODE "
    file(MAKE_DIRECTORY \"${_data_dir}\")
    foreach(f IN ITEMS ${_data})
      cmake_path(GET f FILENAME name)
      file(CREATE_LINK \"\${f}\" \"${_data_dir}/\${name}\" SYMBOLIC)
    endforeach()
  ")
  install(CODE "file(CREATE_LINK \"${CMAKE_SOURCE_DIR}/python\" \"${_pip_src_dir}/python\" SYMBOLIC)")
else()
  install(CODE "
    file(COPY \"${CMAKE_SOURCE_DIR}/python\" DESTINATION \"${_pip_src_dir}\"
         PATTERN \"__pycache__\" EXCLUDE PATTERN \"*.egg-info\" EXCLUDE
         REGEX \"/framework/data$\" EXCLUDE)
    file(COPY ${_data} DESTINATION \"${_pip_src_dir}/python/refractor/framework/data\")
  ")
endif()
install(CODE "execute_process(COMMAND ${Python3_EXECUTABLE} -m pip install ${_pip_args} ${_pip_src_dir} COMMAND_ERROR_IS_FATAL ANY)")

# Create version.py file by evaluating cmake variables
configure_file (
    "${CMAKE_CURRENT_SOURCE_DIR}/version.py.in"
    "${CMAKE_CURRENT_BINARY_DIR}/version.py"
)
configure_file(pyproject.toml.in ${CMAKE_CURRENT_BINARY_DIR}/pyproject.toml @ONLY)
configure_file(${CMAKE_SOURCE_DIR}/LICENSE.txt ${CMAKE_CURRENT_BINARY_DIR}/LICENSE.txt COPYONLY)

# The Python files are copied afresh, so a deleted module isn't installed
# again from here or from pip's build/lib.
# setup.py: a build directory made before pyproject.toml.in still has one, and
# setuptools would run it.
install(CODE "
  file(GLOB _old \"${PYTHON_SWIG_DIR}/*.py\")
  file(REMOVE_RECURSE \${_old} \"${CMAKE_CURRENT_BINARY_DIR}/build\" \"${CMAKE_CURRENT_BINARY_DIR}/setup.py\")
")

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/version.py" DESTINATION ${PYTHON_SWIG_DIR})

# Install SWIG Python code into refractor/framework_swig/
install(TARGETS swig_wrap DESTINATION ${PYTHON_SWIG_DIR})
install(DIRECTORY ${CMAKE_SWIG_OUTDIR}/ DESTINATION ${PYTHON_SWIG_DIR}
    FILES_MATCHING PATTERN "*.py")
install(DIRECTORY "${CMAKE_SOURCE_DIR}/swig_rules/python/" DESTINATION ${PYTHON_SWIG_DIR}
    FILES_MATCHING PATTERN "*.py")

install(FILES "${CMAKE_SOURCE_DIR}/swig_rules/__init__.py" DESTINATION ${PYTHON_SWIG_DIR})
install(FILES "${CMAKE_SOURCE_DIR}/swig_rules/all.py" DESTINATION ${PYTHON_SWIG_DIR})

# On systems with older cmake, it may try to link against lib_swig_wrap.so
#  Add lib_swig_wrap.so as a symlink to _swig_wrap.so to support this
install(CODE "execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink _swig_wrap.so lib_swig_wrap.so
                              WORKING_DIRECTORY ${PYTHON_SWIG_DIR})")

# Install swig python
install(CODE "execute_process(COMMAND ${Python3_EXECUTABLE} -m pip install ${_pip_args} ${CMAKE_CURRENT_BINARY_DIR} COMMAND_ERROR_IS_FATAL ANY)")

# Expose Python install path and interpreter to parent scope
set(PYTHON_INSTALL_DIR ${PYTHON_INSTALL_DIR} PARENT_SCOPE)
set(Python3_EXECUTABLE ${Python3_EXECUTABLE} PARENT_SCOPE)

# Make a custom target to allow doing: make python
# Make sure it gets called during the all target
add_custom_target(python ALL DEPENDS swig_wrap)
