// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#ifndef GSDVMD_TESTS_PATHS_H_
#define GSDVMD_TESTS_PATHS_H_

#include <string>

// CMake defines both directories, so tests do not depend on the working directory
#if !defined(GSDVMD_TEST_DATA_DIR) || !defined(GSDVMD_TEST_SCRATCH_DIR)
#error "GSDVMD_TEST_DATA_DIR and GSDVMD_TEST_SCRATCH_DIR must be defined"
#endif

//! Path of a file kept in tests/data
inline std::string data_path(const std::string& name)
    {
    return std::string(GSDVMD_TEST_DATA_DIR) + "/" + name;
    }

//! Path of a file the tests write, in the build tree's scratch directory
inline std::string scratch_path(const std::string& name)
    {
    return std::string(GSDVMD_TEST_SCRATCH_DIR) + "/" + name;
    }

#endif // GSDVMD_TESTS_PATHS_H_
