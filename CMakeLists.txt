cmake_minimum_required(VERSION 3.15)
project(skyscraper VERSION 0.2.1 LANGUAGES CXX)
add_compile_definitions(SKYSCRAPER_VERSION="${PROJECT_VERSION}")

# Set C++ standard (overridable on the command line for testing newer standards)
if(NOT DEFINED CMAKE_CXX_STANDARD)
    set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Change these paths to wherever AIDA and Persistence-Algebra are.
# Must be set before the find_library below, which searches ${AIDA_DIR}/build.
set(AIDA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../AIDA" CACHE PATH "Path to AIDA directory")
set(PERSISTENCE_ALGEBRA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../Persistence-Algebra" CACHE PATH "Path to Persistence-Algebra directory")
option(SKYSCRAPER_BUILD_CLI "Build legacy CGAL/AIDA command-line tools" ON)
option(SKYSCRAPER_BUILD_TESTS "Build reusable core tests" OFF)

add_library(skyscraper_core src/skyscraper_core.cpp src/uni_b1.cpp src/hnf_at.cpp)
target_include_directories(skyscraper_core PUBLIC include ${PERSISTENCE_ALGEBRA_DIR}/include)
set_target_properties(skyscraper_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

if(SKYSCRAPER_BUILD_TESTS)
    enable_testing()
    add_executable(skyscraper_core_test tests/core_test.cpp)
    target_link_libraries(skyscraper_core_test PRIVATE skyscraper_core)
    add_test(NAME skyscraper_core_test COMMAND skyscraper_core_test)
endif()

if(NOT SKYSCRAPER_BUILD_CLI)
    return()
endif()

# Need AIDA installed as a library
find_library(AIDA_LIBRARY NAMES aida
    PATHS ${AIDA_DIR}/build /usr/local/lib
    NO_DEFAULT_PATH
)
find_library(AIDA_LIBRARY NAMES aida)
if(NOT AIDA_LIBRARY)
    message(FATAL_ERROR "AIDA library not found. Build and install AIDA first.")
endif()
# Find Boost. Boost.System is header-only since 1.69 and newer distributions
# (Boost >= 1.90) no longer ship a boost_system CMake config, so do not request it.
find_package(Boost REQUIRED COMPONENTS timer chrono)

# OpenMP is optional: used when available, ignored otherwise.
# Apple clang ships no OpenMP runtime, so point CMake at Homebrew's libomp if present.
if(APPLE AND NOT DEFINED OpenMP_ROOT)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE _brew_libomp
                    OUTPUT_STRIP_TRAILING_WHITESPACE
                    ERROR_QUIET)
    if(_brew_libomp AND EXISTS "${_brew_libomp}")
        set(OpenMP_ROOT "${_brew_libomp}")
    endif()
endif()
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    link_libraries(OpenMP::OpenMP_CXX)
endif()
#Find hdf5 (for new version)
# find_package(HDF5 REQUIRED COMPONENTS CXX)
# Find CGAL
find_package(CGAL REQUIRED)

# Set build type to Release if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Set optimization flags for Release
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")

# Set debug flags
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")
# Optimize file_reader.cpp even in Debug mode
# if(CMAKE_BUILD_TYPE STREQUAL "Debug")
#    if(MSVC)
#        set_source_files_properties(src/file_reader.cpp PROPERTIES 
#            COMPILE_FLAGS "/O2")
#    else()
#        set_source_files_properties(src/file_reader.cpp PROPERTIES 
#            COMPILE_FLAGS "-O2")
#    endif()
# endif()
# Add _debug suffix to executables in Debug mode
set(CMAKE_DEBUG_POSTFIX "_debug")

# Verify that external dependencies exist
if(NOT EXISTS "${AIDA_DIR}/include/aida_interface.hpp")
    message(WARNING "AIDA not found at ${AIDA_DIR}. Set AIDA_DIR to correct path.")
endif()

if(NOT EXISTS "${PERSISTENCE_ALGEBRA_DIR}/include/grlina/graded_linalg.hpp")
    message(WARNING "Persistence-Algebra not found at ${PERSISTENCE_ALGEBRA_DIR}. Set PERSISTENCE_ALGEBRA_DIR to correct path.")
endif()

# Include directories
include_directories(include)
include_directories(${PERSISTENCE_ALGEBRA_DIR}/include)
include_directories(${Boost_INCLUDE_DIRS})
# include_directories(${HDF5_INCLUDE_DIRS})
include_directories(${CGAL_INCLUDE_DIRS})
include_directories(${AIDA_DIR}/include)
include_directories(${AIDA_DIR}/src)

# After project() declaration
option(BUILD_EXP "Build only hnf_at_origin, random_uni_B1, and large_induced_indecomposables" OFF)

if(NOT BUILD_EXP)

    # Main HNF executable
    add_executable(hnf_main
        src/hnf.cpp
        hnf_main.cpp
    )

    target_link_libraries(hnf_main ${AIDA_LIBRARY} ${Boost_TIMER_LIBRARY}
        ${Boost_CHRONO_LIBRARY}
        CGAL::CGAL skyscraper_core)
    set_target_properties(hnf_main PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")

    # Makes filtered landscapes from .sky files
    add_executable(filt_landscape_from_sky
        src/filt_landscape.cpp
        src/file_reader.cpp
        filt_landscape_from_sky.cpp
    )
    set_target_properties(filt_landscape_from_sky PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")
    target_link_libraries(filt_landscape_from_sky ${Boost_LIBRARIES})

    # Makes the module to quiver representation conversion
    add_executable(pres_to_quiver
        pres_to_quiver.cpp
    )
    set_target_properties(pres_to_quiver PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")

    # Make the arrangement test
    add_executable(arrangement_test
        src/subdivision.cpp
        arrangement_test.cpp
    )
    target_link_libraries(arrangement_test ${AIDA_LIBRARY} ${Boost_LIBRARIES} CGAL::CGAL skyscraper_core)
    set_target_properties(arrangement_test PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")
endif()

add_executable(large_induced_indecomposables
    large_induced_indecomposables.cpp
)

target_link_libraries(large_induced_indecomposables ${AIDA_LIBRARY} ${Boost_TIMER_LIBRARY}
    ${Boost_CHRONO_LIBRARY})
set_target_properties(large_induced_indecomposables PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")

add_executable(hnf_at_origin
    hnf_at_origin.cpp
)
target_link_libraries(hnf_at_origin  ${Boost_TIMER_LIBRARY}
    ${Boost_CHRONO_LIBRARY} skyscraper_core)
set_target_properties(hnf_at_origin PROPERTIES DEBUG_POSTFIX "${CMAKE_DEBUG_POSTFIX}")

add_executable(random_uni_B1
    random_uni_B1.cpp
)

include(CTest)
if(BUILD_TESTING)
    add_executable(module_adapter_test tests/module_adapter_test.cpp src/hnf.cpp)
    target_link_libraries(module_adapter_test ${AIDA_LIBRARY} ${Boost_TIMER_LIBRARY} ${Boost_CHRONO_LIBRARY} skyscraper_core)
    if(MSVC)
        target_compile_options(module_adapter_test PRIVATE /UNDEBUG)
    else()
        target_compile_options(module_adapter_test PRIVATE -UNDEBUG)
    endif()
    add_test(NAME module_adapter_test COMMAND module_adapter_test)
    foreach(_cli arrangement_test large_induced_indecomposables filt_landscape_from_sky)
        if(TARGET ${_cli})
            add_test(NAME ${_cli}_requires_input COMMAND $<TARGET_FILE:${_cli}>)
            set_tests_properties(${_cli}_requires_input PROPERTIES WILL_FAIL TRUE)
        endif()
    endforeach()
    if(TARGET hnf_main)
        add_test(NAME hnf_main_requires_input COMMAND $<TARGET_FILE:hnf_main> --)
        set_tests_properties(hnf_main_requires_input PROPERTIES WILL_FAIL TRUE)
    endif()
endif()

if(BUILD_EXP)
    install(TARGETS large_induced_indecomposables hnf_at_origin
        RUNTIME DESTINATION bin
    )
else()
    install(TARGETS hnf_main filt_landscape_from_sky pres_to_quiver arrangement_test large_induced_indecomposables hnf_at_origin
        RUNTIME DESTINATION bin
    )
endif()
