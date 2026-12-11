add_executable (test_mass_spring mass_spring.cpp)


find_package(Python 3.8 COMPONENTS Interpreter Development REQUIRED)

execute_process(
  COMMAND "${Python_EXECUTABLE}" -m pybind11 --cmakedir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE PYBIND11_DIR)
list(APPEND CMAKE_PREFIX_PATH "${PYBIND11_DIR}")
find_package(pybind11 CONFIG REQUIRED)

pybind11_add_module(mass_spring bind_mass_spring.cpp)

if (BUILD_TESTING)
  add_executable(check_mechanics check_mechanics.cpp)
  add_test(NAME check_mechanics COMMAND check_mechanics)
  add_test(NAME mass_spring_python COMMAND "${Python_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/test_mass_spring.py")
  set_tests_properties(mass_spring_python PROPERTIES
    ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:mass_spring>")
endif()

add_executable(mechanics_experiments mechanics_experiments.cpp)
