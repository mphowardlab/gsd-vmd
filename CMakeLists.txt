cmake_minimum_required(VERSION 3.10)

project(gsd-vmd)
set(CMAKE_C_STANDARD 99)

# find the vmd directory, and configure installation prefix
set(CMAKE_MODULE_PATH ${CMAKE_SOURCE_DIR}/CMake)
find_package(VMD REQUIRED)
if (CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX ${VMD_PLUGIN_MOLFILE_PATH} CACHE PATH "Install path prefix, prepended onto install directories." FORCE)
endif (CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)

# optionally check memory accesses at run time, for testing only
option(GSDVMD_SANITIZE "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
if (GSDVMD_SANITIZE)
    # undefined behavior stops the program, so that it fails the test that ran into it
    set(SANITIZE_FLAGS "-fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer")
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${SANITIZE_FLAGS}")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${SANITIZE_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${SANITIZE_FLAGS}")
    set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} ${SANITIZE_FLAGS}")
endif (GSDVMD_SANITIZE)

# configure library target
include_directories(${VMD_PLUGIN_INCLUDE_PATH})
add_library(gsdplugin SHARED gsdplugin.c gsd.c)
set_target_properties(gsdplugin PROPERTIES PREFIX "" SUFFIX ".so")
install(TARGETS gsdplugin DESTINATION ${VMD_PLUGIN_MOLFILE_PATH})

# add the testing tree
option(BUILD_TESTING "Build the testing tree." OFF)
enable_testing()
include(CTest)
if (BUILD_TESTING)
    add_subdirectory(tests)
endif (BUILD_TESTING)
