cmake_minimum_required(VERSION 3.20)
project(ASC_ode)

set (CMAKE_CXX_STANDARD 20)


include_directories(src nanoblas/src)

add_subdirectory (nanoblas)

add_subdirectory (mechsystem)

add_executable (test_ode demos/test_ode.cpp)
target_link_libraries (test_ode PUBLIC nanoblas)

add_executable (test_rc demos/test_rc.cpp)
target_link_libraries (test_rc PUBLIC nanoblas)

add_executable (test_ad demos/test_ad.cpp)
target_link_libraries (test_ad PUBLIC nanoblas)

add_executable (test_ad_ops demos/test_ad_ops.cpp)
target_link_libraries (test_ad_ops PUBLIC nanoblas)

add_executable (test_ad_edges demos/test_ad_edges.cpp)
target_link_libraries (test_ad_edges PUBLIC nanoblas)

add_executable (test_legendre demos/test_legendre.cpp)
target_link_libraries (test_legendre PUBLIC nanoblas)

add_executable (test_pendulum demos/test_pendulum.cpp)
target_link_libraries (test_pendulum PUBLIC nanoblas)

add_executable (test_rk demos/test_rk.cpp)
target_link_libraries (test_rk PUBLIC nanoblas)

add_executable (test_erk demos/test_erk.cpp)
target_link_libraries (test_erk PUBLIC nanoblas)

add_executable (test_gauss demos/test_gauss.cpp)
target_link_libraries (test_gauss PUBLIC nanoblas)

add_executable (test_embedded demos/test_embedded.cpp)
target_link_libraries (test_embedded PUBLIC nanoblas)

add_executable (test_adaptive demos/test_adaptive.cpp)
target_link_libraries (test_adaptive PUBLIC nanoblas)

add_executable (test_arenstorf demos/test_arenstorf.cpp)
target_link_libraries (test_arenstorf PUBLIC nanoblas)

add_executable (test_pair demos/test_pair.cpp)
target_link_libraries (test_pair PUBLIC nanoblas)

add_executable (test_newton_fail demos/test_newton_fail.cpp)
target_link_libraries (test_newton_fail PUBLIC nanoblas)

add_executable (test_oregonator demos/test_oregonator.cpp)
target_link_libraries (test_oregonator PUBLIC nanoblas)

add_executable (test_newmark demos/test_newmark.cpp)
target_link_libraries (test_newmark PUBLIC nanoblas)

add_executable (test_verlet demos/test_verlet.cpp)
target_link_libraries (test_verlet PUBLIC nanoblas)

add_executable (test_pendulum_dae demos/test_pendulum_dae.cpp)
target_link_libraries (test_pendulum_dae PUBLIC nanoblas)

add_executable (demo_autodiff demos/demo_autodiff.cpp)
target_link_libraries (demo_autodiff PUBLIC nanoblas)

add_executable(ch17 exercises/ch17.cpp)

add_executable(ch17_implicit exercises/ch17_implicit.cpp)

add_executable(ch17_steps exercises/ch17_steps.cpp)

option(ASC_EXERCISE_TESTS "Build Catch2 v2 exercise tests" OFF)
if(ASC_EXERCISE_TESTS)
  enable_testing()
  find_package(Catch2 2 REQUIRED)
  add_executable(ode_orders tests/orders.cpp)
  target_link_libraries(ode_orders PRIVATE Catch2::Catch2)
  add_test(NAME ode_orders COMMAND ode_orders)
endif()

add_executable(ch17_convergence exercises/ch17_convergence.cpp)

add_executable(ch17_circuit exercises/ch17_circuit.cpp)

add_executable(ch18 exercises/ch18.cpp)

add_executable(ch18_pendulum exercises/ch18_pendulum.cpp)

add_executable(ch19 exercises/ch19.cpp)

add_executable(ch20 exercises/ch20.cpp)

add_executable(ch20_orbit exercises/ch20_orbit.cpp)

add_executable(ch20_oregonator exercises/ch20_oregonator.cpp)

add_executable(ch21 exercises/ch21.cpp)

add_executable(ch21_energy exercises/ch21_energy.cpp)

add_executable(ch21_verlet exercises/ch21_verlet.cpp)

add_executable(ch21_dae exercises/ch21_dae.cpp)
