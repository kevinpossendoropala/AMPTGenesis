###############################################################
# Tests of AMPT-Genesis, built with -DAMPTGENESIS_TESTING=ON.
#
#   cmake -S . -B build -DAMPTGENESIS_TESTING=ON
#   cmake --build build -j
#   ctest --test-dir build -LE quarantine        # everything that must pass
#   ctest --test-dir build -L quarantine         # known issues (expected to fail)
#
# Labels: unit (GoogleTest), quarantine (the KnownIssue suite: problems that are
# reported and not fixed yet), python (pytest on tests/python).
#
# The code is one translation unit (src/main.cpp includes the other .cpp files),
# so each test program includes src/AMPTGenesis.cpp the same way and is compiled
# on its own. Nothing in src/ is changed or turned into a library.

if(CMAKE_VERSION VERSION_LESS 3.22)
  message(FATAL_ERROR "AMPTGENESIS_TESTING needs CMake >= 3.22 (gtest_discover_tests TEST_FILTER)")
endif()

# ---------------------------------------------------------------
# GoogleTest: an installed one if CMake finds it, otherwise the pinned version
# below (the same as CCAKE uses) is downloaded at configure time.
# ---------------------------------------------------------------
find_package(GTest CONFIG QUIET)
if(GTest_FOUND)
  message(STATUS "Tests: using installed GoogleTest ${GTest_VERSION}")
else()
  message(STATUS "Tests: downloading GoogleTest")
  include(FetchContent)
  FetchContent_Declare(
    googletest
    URL https://github.com/google/googletest/archive/b796f7d44681514f58a683a3a71ff17c94edb0c1.zip
    URL_HASH SHA256=983a7f2f4cc2a4d75d94ee06300c46a657291fba965e355d11ab3b6965a7b0e5
  )
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(googletest)
endif()
include(GoogleTest)

# amptgenesis_add_test(<name>)
#   Builds unit/<name>.cpp with GoogleTest's main() and the same ROOT and Boost
#   libraries as AMPT-Genesis.exe, and registers every TEST with CTest under the
#   label "unit". Each test program runs in its own directory (unit/work/<name>).
#
#   Known issues: a TEST in the suite "KnownIssue" states the behaviour we expect
#   where the code does something else. It is reported, not fixed; it gets the
#   label "quarantine" instead of "unit", so CI shows it without blocking on it.
#   When the problem is fixed, rename the suite and the test joins the others.
function(amptgenesis_add_test name)
  add_executable(${name} unit/${name}.cpp)
  target_include_directories(${name} PRIVATE ${PROJECT_SOURCE_DIR}/src ${CMAKE_CURRENT_SOURCE_DIR}/unit)
  target_include_directories(${name} SYSTEM PRIVATE ${Boost_INCLUDE_DIRS} ${ROOT_INCLUDE_DIRS})
  target_link_libraries(${name} PRIVATE GTest::gtest_main ROOT::Eve Boost::program_options ${ROOT_LIBRARIES})
  target_compile_definitions(${name} PRIVATE
    AG_SOURCE_DIR="${PROJECT_SOURCE_DIR}"
    AG_EXE="$<TARGET_FILE:AMPT-Genesis.exe>")
  add_dependencies(${name} AMPT-Genesis.exe)
  set(_workdir ${CMAKE_CURRENT_BINARY_DIR}/unit/work/${name})
  file(MAKE_DIRECTORY ${_workdir})
  set(_common DISCOVERY_TIMEOUT 120 WORKING_DIRECTORY ${_workdir} DISCOVERY_MODE PRE_TEST)
  set(_properties RESOURCE_LOCK ${name}_workdir TIMEOUT 600)
  gtest_discover_tests(${name} ${_common} TEST_FILTER "-KnownIssue.*"
                       PROPERTIES LABELS unit ${_properties})
  gtest_discover_tests(${name} ${_common} TEST_FILTER "KnownIssue.*"
                       PROPERTIES LABELS quarantine ${_properties})
endfunction()

amptgenesis_add_test(parton_test)
amptgenesis_add_test(streaming_test)
amptgenesis_add_test(deposit_test)
amptgenesis_add_test(landau_test)
amptgenesis_add_test(output_test)
amptgenesis_add_test(cli_test)

# ---------------------------------------------------------------
# pytest on tests/python (skipped, with a message, without Python or pytest).
# The Python that comes first on the PATH is used; override with
# -DPython3_EXECUTABLE=/path/to/python.
# ---------------------------------------------------------------
set(Python3_FIND_STRATEGY LOCATION)
set(Python3_FIND_VIRTUALENV STANDARD)
set(Python3_FIND_UNVERSIONED_NAMES FIRST)
find_package(Python3 COMPONENTS Interpreter)
if(NOT Python3_FOUND)
  message(STATUS "Python 3 not found: the Python tests are not registered")
  return()
endif()
execute_process(
  COMMAND ${Python3_EXECUTABLE} -c "import pytest"
  RESULT_VARIABLE _pytest_missing OUTPUT_QUIET ERROR_QUIET
)
if(_pytest_missing)
  message(STATUS "pytest not found for ${Python3_EXECUTABLE}: the Python tests are not registered")
else()
  add_test(
    NAME python_tests
    COMMAND ${Python3_EXECUTABLE} -m pytest ${CMAKE_CURRENT_SOURCE_DIR}/python -q -p no:cacheprovider
    WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  )
  set_tests_properties(python_tests PROPERTIES LABELS python TIMEOUT 600
                       ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;AG_EXE=$<TARGET_FILE:AMPT-Genesis.exe>")
endif()
