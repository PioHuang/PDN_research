cmake_minimum_required(VERSION 3.15)
project(three_dblox_feature_extraction LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_executable(feature_extract main.cpp)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(feature_extract PRIVATE -Wall -Wextra)
endif()
