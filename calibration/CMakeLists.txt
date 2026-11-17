# The measurement programs, against an OpenCV 5.x build with the patch:
#   cmake -S . -B build -DOpenCV_DIR=<opencv build directory>
#   cmake --build build
# ransac_stages and ransac_factor need a build that also has measurement_hooks.diff (README.md).
# refine_steps and est_to_ver call internal functions and are built by hand (README.md).
cmake_minimum_required(VERSION 3.10)
project(lop4p_calibration CXX)
set(CMAKE_CXX_STANDARD 11)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
find_package(OpenCV REQUIRED COMPONENTS opencv_core opencv_geometry)
foreach(p ransac_final ransac_stages ransac_factor accuracy_4points sample_stats timing_4points)
  add_executable(${p} ${p}.cpp)
  target_link_libraries(${p} ${OpenCV_LIBS})
endforeach()
