cmake_minimum_required(VERSION 3.10)

project(sem10)


set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories(include)

add_executable(run 
    main.cpp 
    
    include/gauss.cpp 
    include/gauss_z.cpp 
    include/utils.cpp 
    include/yakobi.cpp
)

add_executable(bench 
    benchmark.cpp 

    include/gauss.cpp 
    include/gauss_z.cpp 
    include/utils.cpp 
    include/yakobi.cpp
)