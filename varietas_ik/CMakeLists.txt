cmake_minimum_required(VERSION 3.16)
project(varietas_ik)

find_package(ament_cmake REQUIRED)
find_package(varietas_core REQUIRED)
find_package(varietas_codegen REQUIRED)
find_package(varietas_kinematics REQUIRED)

add_library(${PROJECT_NAME} INTERFACE)
target_compile_features(${PROJECT_NAME} INTERFACE cxx_std_17)
target_include_directories(${PROJECT_NAME} INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_link_libraries(${PROJECT_NAME} INTERFACE
  varietas_core::varietas_core
  varietas_codegen::varietas_codegen
  varietas_kinematics::varietas_kinematics)

install(DIRECTORY include/ DESTINATION include)
install(TARGETS ${PROJECT_NAME} EXPORT ${PROJECT_NAME}_export)

ament_export_targets(${PROJECT_NAME}_export HAS_LIBRARY_TARGET)
ament_export_dependencies(varietas_core varietas_codegen varietas_kinematics)

if(BUILD_TESTING)
  find_package(ament_cmake_gtest REQUIRED)

  ament_add_gtest(test_parametric_ik test/test_parametric_ik.cpp TIMEOUT 300)
  target_link_libraries(test_parametric_ik ${PROJECT_NAME})
  target_include_directories(test_parametric_ik PRIVATE test)

  ament_add_gtest(test_reconstructed_ik test/test_reconstructed_ik.cpp TIMEOUT 300)
  target_link_libraries(test_reconstructed_ik ${PROJECT_NAME})
  target_include_directories(test_reconstructed_ik PRIVATE test)

  # A six-joint arm at a full pose, lifted from Z/p: seconds here, longer on a
  # runner with fewer cores and the assertions on.
  ament_add_gtest(test_lifted_ideal test/test_lifted_ideal.cpp TIMEOUT 600)
  target_link_libraries(test_lifted_ideal ${PROJECT_NAME})
  target_include_directories(test_lifted_ideal PRIVATE test)

  # Six joints by elimination: one F4 image modulo a prime for each arm, to
  # count its configurations.
  ament_add_gtest(test_general_6r test/test_general_6r.cpp TIMEOUT 600)
  target_link_libraries(test_general_6r ${PROJECT_NAME})
  target_include_directories(test_general_6r PRIVATE test)

  # The same arms solved in doubles at thousands of poses, and one pose solved
  # exactly to compare with.
  ament_add_gtest(test_general_6r_solver test/test_general_6r_solver.cpp TIMEOUT 600)
  target_link_libraries(test_general_6r_solver ${PROJECT_NAME})
  target_include_directories(test_general_6r_solver PRIVATE test)

  ament_add_gtest(test_decoupled_ik test/test_decoupled_ik.cpp TIMEOUT 600)
  target_link_libraries(test_decoupled_ik ${PROJECT_NAME})
  target_include_directories(test_decoupled_ik PRIVATE test)

  # The same discipline varietas_codegen applies to its own emitter, applied to
  # the whole pipeline: a program that links the bridge solves a real arm over
  # Q(x, y) during the build and leaves a header behind, and the test below
  # includes that header as ordinary source. Text that does not parse is a build
  # failure, and the numbers are checked against the closed form of the arm.
  add_executable(generate_planar_2r test/generate_planar_2r.cpp)
  target_link_libraries(generate_planar_2r ${PROJECT_NAME})
  target_include_directories(generate_planar_2r PRIVATE test)

  set(generated_dir ${CMAKE_CURRENT_BINARY_DIR}/generated)
  set(generated_header ${generated_dir}/planar_2r_ik.hpp)
  add_custom_command(
    OUTPUT ${generated_header}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${generated_dir}
    COMMAND generate_planar_2r ${generated_header}
    DEPENDS generate_planar_2r
    COMMENT "Solving the planar 2R arm over Q(x, y) and emitting ${generated_header}")
  add_custom_target(planar_2r_header DEPENDS ${generated_header})

  ament_add_gtest(test_generated_ik test/test_generated_ik.cpp TIMEOUT 300)
  target_link_libraries(test_generated_ik ${PROJECT_NAME})
  target_include_directories(test_generated_ik PRIVATE ${generated_dir} test)
  add_dependencies(test_generated_ik planar_2r_header)
  # The decoupled pipeline, generated and compiled the same way.
  add_executable(generate_spatial_3r test/generate_spatial_3r.cpp)
  target_link_libraries(generate_spatial_3r ${PROJECT_NAME})
  target_include_directories(generate_spatial_3r PRIVATE test)

  set(reduced_header ${generated_dir}/anthropomorphic_ik.hpp)
  set(reversed_header ${generated_dir}/anthropomorphic_reversed_ik.hpp)
  add_custom_command(
    OUTPUT ${reduced_header} ${reversed_header}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${generated_dir}
    COMMAND generate_spatial_3r ${reduced_header} ${reversed_header}
    DEPENDS generate_spatial_3r
    COMMENT "Sweeping the base joint and emitting ${reduced_header}")
  add_custom_target(reduced_header_target DEPENDS ${reduced_header} ${reversed_header})

  ament_add_gtest(test_generated_decoupled test/test_generated_decoupled.cpp TIMEOUT 600)
  target_link_libraries(test_generated_decoupled ${PROJECT_NAME})
  target_include_directories(test_generated_decoupled PRIVATE ${generated_dir} test)
  add_dependencies(test_generated_decoupled reduced_header_target)

  # Six joints with a spherical wrist: one arm whose position problem
  # decouples and one whose does not, so both arm solvers the wrist emitter can
  # sit on are compiled and run.
  add_executable(generate_wrist_6r test/generate_wrist_6r.cpp)
  target_link_libraries(generate_wrist_6r ${PROJECT_NAME})
  target_include_directories(generate_wrist_6r PRIVATE test)

  set(industrial_header ${generated_dir}/industrial_ik.hpp)
  set(skewed_header ${generated_dir}/skewed_ik.hpp)
  add_custom_command(
    OUTPUT ${industrial_header} ${skewed_header}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${generated_dir}
    COMMAND generate_wrist_6r ${industrial_header} ${skewed_header}
    DEPENDS generate_wrist_6r
    COMMENT "Splitting two six-joint arms at the wrist and emitting their solvers")
  add_custom_target(wrist_header_target DEPENDS ${industrial_header} ${skewed_header})

  ament_add_gtest(test_spherical_wrist test/test_spherical_wrist.cpp TIMEOUT 300)
  target_link_libraries(test_spherical_wrist ${PROJECT_NAME})
  target_include_directories(test_spherical_wrist PRIVATE ${generated_dir} test)
  add_dependencies(test_spherical_wrist wrist_header_target)
endif()

ament_package()
