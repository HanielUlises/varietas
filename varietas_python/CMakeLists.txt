cmake_minimum_required(VERSION 3.16)
project(varietas_python)

find_package(ament_cmake REQUIRED)
find_package(ament_cmake_python REQUIRED)
# pybind11's tools take Python3 as found here, development headers and all.
find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
find_package(pybind11_vendor REQUIRED)
find_package(pybind11 REQUIRED)
find_package(varietas_urdf REQUIRED)
find_package(urdf REQUIRED)

# The module, _varietas, beside the package's own Python, varietas.
pybind11_add_module(_varietas src/module.cpp)
target_compile_features(_varietas PRIVATE cxx_std_17)
target_link_libraries(_varietas PRIVATE varietas_urdf::varietas_urdf urdf::urdf)

ament_python_install_package(varietas PACKAGE_DIR python/varietas)
install(TARGETS _varietas DESTINATION "${PYTHON_INSTALL_DIR}/varietas")

if(BUILD_TESTING)
  find_package(ament_cmake_pytest REQUIRED)
  ament_add_pytest_test(test_varietas test/test_varietas.py
    ENV VARIETAS_TEST_DATA=${CMAKE_CURRENT_SOURCE_DIR}/../varietas_urdf/test/data
    TIMEOUT 600)
endif()

ament_package()
