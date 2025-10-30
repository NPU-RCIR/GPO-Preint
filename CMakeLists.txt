cmake_minimum_required(VERSION 3.0.0)
project(GPO-Preint VERSION 1.0.0)

set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake_modules/" ${CMAKE_MODULE_PATH})

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -pthread -O3")

set(CMAKE_BUILD_TYPE "Release")
set(CMAKE_CXX_FLAGS_DEBUG "$ENV{CXXFLAGS} -O0 -Wall -g2 -ggdb")
set(CMAKE_CXX_FLAGS_RELEASE "$ENV{CXXFLAGS} -O3 -Wall")
add_definitions(-std=c++17)

# Configure CCache if available
if (NOT CMAKE_C_COMPILER_LAUNCHER AND NOT CMAKE_CXX_COMPILER_LAUNCHER)
  find_program(CCACHE_PROGRAM ccache)
  if(CCACHE_PROGRAM)
    message(STATUS "Found ccache: ${CCACHE_PROGRAM}")
    set(CMAKE_C_COMPILER_LAUNCHER   ${CCACHE_PROGRAM})
    set(CMAKE_CXX_COMPILER_LAUNCHER ${CCACHE_PROGRAM})
  else()
    message(STATUS "Dind't find ccache")
  endif()
else()
  message(STATUS "Compiler launcher already set. Not configuring ccache.")
  message(STATUS "CMAKE_C_COMPILER_LAUNCHER: ${CMAKE_C_COMPILER_LAUNCHER}")
  message(STATUS "CMAKE_CXX_COMPILER_LAUNCHER: ${CMAKE_CXX_COMPILER_LAUNCHER}")
endif()

# opencv
find_package(OpenCV REQUIRED)
include_directories(${OpenCV_INCLUDE_DIRS})

# gflags
find_package(gflags REQUIRED)
find_package(glog REQUIRED)
include_directories(${GLOG_INCLUDE_DIRS})

if(glog_FOUND)
    message(STATUS "Found glog: ${glog_VERSION}")
    
    # check glog version
    if(glog_VERSION VERSION_EQUAL "2.0.0")
        message(STATUS "glog version is 2.0.0 or higher.")
    else()
        message(WARNING "glog version is below 2.0.0. Some features may not be available.")
    endif()
else()
    message(FATAL_ERROR "glog not found. Please install it.")
endif()

# eigen
set(EIGEN3_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/thirdparty/eigen)
find_package(Eigen3 3.3.4 EXACT MODULE)
include_directories(${EIGEN3_INCLUDE_DIR})


message(STATUS "Found Eigen headers in: ${EIGEN3_INCLUDE_DIR}")
if(NOT EIGEN3_INCLUDE_DIR MATCHES "^${EIGEN_ROOT}")
  message(WARNING "Found Eigen headers are outside of specified EIGEN_ROOT '${EIGEN_ROOT}' \n Instead: '${EIGEN3_INCLUDE_DIR}'")
endif()
# find_package(Eigen3 REQUIRED)
# include_directories(${EIGEN3_INCLUDE_DIR})


# gtsam
find_package(GTSAM REQUIRED)
find_package(GTSAMCMakeTools REQUIRED)
message(STATUS ${GTSAM_INCLUDE_DIR})
message(STATUS ${GTSAM_LIBRARIES})
include_directories(${GTSAM_INCLUDE_DIR})
set(GTSAM_LIBS gtsam)

# Boost
find_package(Boost REQUIRED)
find_package(Boost COMPONENTS filesystem REQUIRED)
find_package(Boost COMPONENTS system REQUIRED)
find_package(Boost COMPONENTS thread REQUIRED)
find_package(Boost COMPONENTS serialization REQUIRED)
include_directories(${Boost_INCLUDE_DIR})

# FIND BOOST
find_package(Boost COMPONENTS program_options REQUIRED)

set(Ceres_DIR /usr/local/Ceres-1.14.0/lib/cmake/Ceres)
find_package(Ceres REQUIRED)
include_directories(
    ${CERES_INCLUDE_DIRS}
)

find_package(TBB REQUIRED)
include_directories(${TBB_INCLUDE_DIR})
message(STATUS "TBB_INTERFACE_VERSION: ${TBB_INTERFACE_VERSION}")
if (TBB_INTERFACE_VERSION LESS 11004)
  # enable global_control header for earlier TBB versions (Ubuntu 16.04, 18.04)
  add_definitions(-DTBB_PREVIEW_GLOBAL_CONTROL)
endif()

include_directories(include)

## google test
add_subdirectory(thirdparty/googletest)


## ugpm_lib
add_library(ugpm_lib SHARED)
target_sources(ugpm_lib PRIVATE
  src/ugpm/cost_functions.cpp
  src/ugpm/iter_integrator.cpp
  src/ugpm/imu_preint.cpp
  src/ugpm/preintegrationbase.cpp
  src/ugpm/se3_integrator.cpp
  src/ugpm/ugpm_factor.cpp
  src/ugpm/ugpm_interpolator.cpp
  src/ugpm/stop_watch.cpp
  src/ugpm/simulation.cpp
)
target_link_libraries(ugpm_lib PUBLIC ${GTSAM_LIBS} ${CERES_LIBRARIES})

# gtsam imu factor
add_library(own_imu_factor_ln_lib SHARED)
target_sources(own_imu_factor_ln_lib PRIVATE
  src/gtsam_ext/combined_IMU_factor_n.cpp
)
target_link_libraries(own_imu_factor_ln_lib PUBLIC ${GTSAM_LIBS})

# ## gp_utils_lib
add_library(gp_utils_lib SHARED)
target_sources(gp_utils_lib PRIVATE
  src/gp/wnoa/gp_wnoa_interp_rot3.cpp
  src/gp/wnoa/gp_wnoa_prior_rot3.cpp
  src/gp/utils/pose3_utils.cpp
  src/gp/wnoj/gp_wnoj_prior_r3.cpp
  src/gp/wnoj/gp_wnoj_interp_r3.cpp
)
target_link_libraries(gp_utils_lib PUBLIC ${GTSAM_LIBS} ${Boost_LIBRARIES} own_imu_factor_ln_lib)

## preopti
add_library(gp_pre_opt_lib SHARED)
target_sources(gp_pre_opt_lib PRIVATE
  src/preopti/imu_pseudo_meas.cpp
  src/preopti/pre_opt_interp_acc_factor.cpp
  src/preopti/pre_opt_interp_gyr_factor.cpp
  src/preopti/pre_opt_interp_pose3.cpp
  src/preopti/pre_opt_imu_factor.cpp
)
target_link_libraries(gp_pre_opt_lib PUBLIC ${GTSAM_LIBS} ${Boost_LIBRARIES} own_imu_factor_ln_lib gp_utils_lib)

# ## io_utils_lib
add_library(io_utils_lib SHARED)
target_sources(io_utils_lib PRIVATE
  src/io_utils/record_to_file.cpp
)
target_link_libraries(io_utils_lib PUBLIC ${GTSAM_LIBS} ${OpenCV_LIBS})


enable_testing()

# test exec
add_executable(test_gp_preopti_imu test/test_gp_preopti_imu.cpp)
target_link_libraries(test_gp_preopti_imu PUBLIC
  ugpm_lib
  io_utils_lib
  gp_pre_opt_lib
  ${GTSAM_LIBS}
  gflags glog
  gtest
)

add_executable(test_gpo_imu_factor test/test_gp_preopti_imu_factor.cpp)
target_link_libraries(test_gpo_imu_factor PUBLIC
  ugpm_lib
  gp_pre_opt_lib  
  ${GTSAM_LIBS}
  gflags glog
  gtest 
)



