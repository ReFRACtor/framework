# Checks that every lib/**/*_test.cc on disk is compiled into test_all or
# listed in test/unit/tests_not_built.txt. The ctest test
# unit_test_files_built runs it:
#
#   cmake -DSOURCE_DIR=<top of source> -DBUILT_LIST=<file>
#         -DCONDITIONS_ON=<list> -P check_test_files.cmake
#
# BUILT_LIST is the file test/CMakeLists.txt writes at configure time with
# the test sources it compiles (target refractor_test_objects), one per line. CONDITIONS_ON
# lists the conditions of tests_not_built.txt that are on in this
# configuration, separated by commas. Fails on:
#   - a test file on disk that is neither built nor listed;
#   - a listed file that no longer exists;
#   - a listed file that is built though its condition is off ("never" is
#     always off): take it off the list;
#   - a listed file whose condition is on but that isn't built.

# CONDITIONS_ON comes comma separated (a ";" on the command line is awkward)
string(REPLACE "," ";" CONDITIONS_ON "${CONDITIONS_ON}")
set(exceptions_file "${SOURCE_DIR}/test/unit/tests_not_built.txt")
file(STRINGS "${BUILT_LIST}" built)
file(STRINGS "${exceptions_file}" exception_lines)
file(GLOB_RECURSE on_disk RELATIVE "${SOURCE_DIR}" "${SOURCE_DIR}/lib/*_test.cc")
list(SORT on_disk)

set(bad 0)
set(listed "")
foreach(line IN LISTS exception_lines)
  if(line MATCHES "^#" OR line MATCHES "^[ \t]*$")
    continue()
  endif()
  if(NOT line MATCHES "^([^ ]+) +([A-Za-z0-9_]+) +(.+)$")
    message("tests_not_built.txt: can't read the line \"${line}\" (want: <file> <condition> <reason>)")
    math(EXPR bad "${bad} + 1")
    continue()
  endif()
  set(f "${CMAKE_MATCH_1}")
  set(cond "${CMAKE_MATCH_2}")
  list(APPEND listed "${f}")
  list(FIND built "${SOURCE_DIR}/${f}" i)
  list(FIND CONDITIONS_ON "${cond}" c)
  if(NOT EXISTS "${SOURCE_DIR}/${f}")
    message("tests_not_built.txt lists ${f}, which no longer exists: take it off the list")
    math(EXPR bad "${bad} + 1")
  elseif(c EQUAL -1 AND NOT i EQUAL -1)
    message("tests_not_built.txt lists ${f} as not built (${cond} off), but it is built: take it off the list")
    math(EXPR bad "${bad} + 1")
  elseif(NOT c EQUAL -1 AND i EQUAL -1)
    message("${f} should be built with ${cond} on, but it isn't in the test sources")
    math(EXPR bad "${bad} + 1")
  endif()
endforeach()

set(n_built 0)
foreach(f IN LISTS on_disk)
  list(FIND built "${SOURCE_DIR}/${f}" i)
  if(NOT i EQUAL -1)
    math(EXPR n_built "${n_built} + 1")
    continue()
  endif()
  list(FIND listed "${f}" j)
  if(j EQUAL -1)
    message("${f} is in no target_sources(refractor_test_objects ...) (not compiled into test_all) and not in test/unit/tests_not_built.txt")
    math(EXPR bad "${bad} + 1")
  endif()
endforeach()

list(LENGTH on_disk n)
if(bad GREATER 0)
  message(FATAL_ERROR "${bad} problems with the test files (${n} lib/**/*_test.cc on disk, ${n_built} built)")
endif()
message("All ${n} lib/**/*_test.cc files are built (${n_built}) or listed in test/unit/tests_not_built.txt")
