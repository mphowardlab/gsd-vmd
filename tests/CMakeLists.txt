set(CMAKE_SKIP_BUILD_RPATH FALSE)
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)

# Catch 1.6 passes its random number generator to std::shuffle, which current C++ libraries
# reject at compile time; use its pre-C++11 shuffle and a standard that still provides it.
set(CMAKE_CXX_STANDARD 11)
add_library(catch framework/catch.cc)
target_include_directories(catch PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/framework)
target_compile_definitions(catch PUBLIC CATCH_CONFIG_CPP11_NO_SHUFFLE)

# Tests read tests/data in place and write their own files into the build tree, so they do not
# depend on the working directory.
set(GSDVMD_TEST_SCRATCH_DIR ${CMAKE_CURRENT_BINARY_DIR}/scratch)
file(MAKE_DIRECTORY ${GSDVMD_TEST_SCRATCH_DIR})

add_library(test_paths INTERFACE)
target_include_directories(test_paths INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/harness)
target_compile_definitions(test_paths INTERFACE
                           GSDVMD_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
                           GSDVMD_TEST_SCRATCH_DIR="${GSDVMD_TEST_SCRATCH_DIR}")

# loads gsdplugin.so the way VMD does
add_library(gsdplugin_loader harness/DynamicLibrary.cc harness/GSDPlugin.cc)
target_link_libraries(gsdplugin_loader PUBLIC test_paths ${CMAKE_DL_LIBS})

# writes the GSD files the tests read, with its own copy of the GSD library
add_library(gsd_writer harness/GsdWriter.cc ${PROJECT_SOURCE_DIR}/gsd.c)
target_include_directories(gsd_writer PUBLIC ${PROJECT_SOURCE_DIR})
target_link_libraries(gsd_writer PUBLIC test_paths)

add_executable(test_gsdplugin
               plugin/test_registration.cc
               plugin/test_open.cc
               plugin/test_structure.cc
               plugin/test_bonds.cc
               plugin/test_timestep.cc)
target_link_libraries(test_gsdplugin gsdplugin gsdplugin_loader gsd_writer catch)
# Every test but the hidden ones and the corrupt files GSD leaks memory on (see test_open.cc),
# which run in their own entry with LeakSanitizer off.
add_test(NAME gsdplugin COMMAND test_gsdplugin "~[.]~[gsd-open-leaks]")
add_test(NAME gsdplugin-gsd-open-leaks COMMAND test_gsdplugin "[gsd-open-leaks]")
set_tests_properties(gsdplugin-gsd-open-leaks PROPERTIES ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0")

# A file the GSD library rejects must have its descriptor closed once. close_logger counts closes
# of descriptors that are not open; it is preloaded for this test only.
if (UNIX)
    add_library(close_logger SHARED harness/close_logger.c)
    target_link_libraries(close_logger ${CMAKE_DL_LIBS})
    if (GSDVMD_SANITIZE)
        # it is loaded before the sanitizer runtime has started, so it must not be instrumented
        target_compile_options(close_logger PRIVATE -fno-sanitize=all)
        set_target_properties(close_logger PROPERTIES LINK_FLAGS -fno-sanitize=all)
    endif ()
    add_dependencies(test_gsdplugin close_logger)
    if (APPLE)
        set(GSDVMD_PRELOAD DYLD_INSERT_LIBRARIES)
    else ()
        set(GSDVMD_PRELOAD LD_PRELOAD)
    endif ()
    add_test(NAME gsdplugin-close-once COMMAND test_gsdplugin "[.close]")
    set_tests_properties(gsdplugin-close-once PROPERTIES ENVIRONMENT
        "${GSDVMD_PRELOAD}=$<TARGET_FILE:close_logger>;ASAN_OPTIONS=verify_asan_link_order=0:detect_leaks=0")
endif ()

find_program(VALGRIND valgrind)
# valgrind cannot run a program built with AddressSanitizer
if(VALGRIND AND NOT GSDVMD_SANITIZE)
    add_executable(memcheck_gsdplugin memcheck/memcheck_gsdplugin.cc)
    target_link_libraries(memcheck_gsdplugin gsdplugin gsdplugin_loader)
    add_test(NAME memcheck-gsdplugin COMMAND ${VALGRIND} --leak-check=full --error-exitcode=123 ${CMAKE_CURRENT_BINARY_DIR}/memcheck_gsdplugin)
endif()
