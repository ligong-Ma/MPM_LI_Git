cmake_minimum_required(VERSION 3.20)
project(MPM_Couple_Git1.0 )

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenMP REQUIRED)
if (OPENMP_FOUND)
    message("OPENMP FOUND")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif ()
include_directories(${PROJECT_SOURCE_DIR}/include)
include_directories(${PROJECT_SOURCE_DIR}/test)
add_executable(MPM_Couple_Git1.0 
    main.cpp
    src/Node.cpp
        src/Particle.cpp
)
target_link_libraries(MPM_Couple_Git1.0 PRIVATE OpenMP::OpenMP_CXX)
target_link_options(MPM_Couple_Git1.0  PRIVATE -static)
target_link_libraries(MPM_Couple_Git1.0  PRIVATE stdc++exp)