cmake_minimum_required(VERSION 3.21)

project(BHraytracer LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

find_package(OpenMP REQUIRED)

add_library(bh_core STATIC
  src/Ray.cpp
  src/Vec3.cpp
)

target_include_directories(bh_core
  PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
  target_compile_options(bh_core PRIVATE -Wall -Wextra)
endif()

add_executable(BHraytracer
  src/main.cpp
)

target_link_libraries(BHraytracer
  PRIVATE
    bh_core
    OpenMP::OpenMP_CXX
)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
  target_compile_options(BHraytracer PRIVATE -Wall -Wextra)
endif()

include(CTest)

if(BUILD_TESTING)
  add_executable(test_geodesic
    tests/test_geodesic.cpp
  )

  target_link_libraries(test_geodesic
    PRIVATE
      bh_core
  )

  if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(test_geodesic PRIVATE -Wall -Wextra)
  endif()

  add_test(NAME geodesic COMMAND test_geodesic)
endif()
