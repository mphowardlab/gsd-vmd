// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#ifndef GSDVMD_TESTS_GSD_WRITER_H_
#define GSDVMD_TESTS_GSD_WRITER_H_

#include "gsd.h"

#include <stdint.h>
#include <string>

//! Writes a small GSD file for one test, into the scratch directory
/*!
 * Each test writes exactly the chunks it needs, so the file a test reads is visible next to the
 * assertions about it. Chunks may have any element type, which is how malformed files are made.
 * Errors from the GSD library throw std::runtime_error.
 */
class GsdWriter
    {
    public:
    //! Create scratch_path(name + ".gsd"), replacing any earlier file of that name
    GsdWriter(const std::string& name, const char* schema = "hoomd", unsigned int schema_major = 1);

    //! Close the file if close() was not called
    ~GsdWriter();

    //! Write a chunk of N x M elements; the GSD element type follows from T
    template<typename T>
    void chunk(const char* name, uint64_t N, uint32_t M, const T* data)
        {
        write(name, type_of(data), N, M, data);
        }

    //! End the current frame
    void end_frame();

    //! Close the file and return its path
    std::string close();

    private:
    struct gsd_handle handle_; //!< GSD file handle
    std::string path_;         //!< Path of the file
    bool open_;                //!< True until the file is closed

    void write(const char* name, enum gsd_type type, uint64_t N, uint32_t M, const void* data);

    static enum gsd_type type_of(const uint8_t*)
        {
        return GSD_TYPE_UINT8;
        }
    static enum gsd_type type_of(const int8_t*)
        {
        return GSD_TYPE_INT8;
        }
    static enum gsd_type type_of(const int16_t*)
        {
        return GSD_TYPE_INT16;
        }
    static enum gsd_type type_of(const uint32_t*)
        {
        return GSD_TYPE_UINT32;
        }
    static enum gsd_type type_of(const int32_t*)
        {
        return GSD_TYPE_INT32;
        }
    static enum gsd_type type_of(const uint64_t*)
        {
        return GSD_TYPE_UINT64;
        }
    static enum gsd_type type_of(const float*)
        {
        return GSD_TYPE_FLOAT;
        }
    static enum gsd_type type_of(const double*)
        {
        return GSD_TYPE_DOUBLE;
        }

    // not copyable: the handle owns an open file
    GsdWriter(const GsdWriter&);
    GsdWriter& operator=(const GsdWriter&);
    };

//! Write a valid frame's worth of particles: a 10x10x10 box and 2 particles at (1,2,3), (4,5,6)
/*!
 * Tests add the chunks they are about, and end the frame themselves.
 */
void write_two_particles(GsdWriter& writer);

//! Make frame 0's chunk \a name, in the closed file at \a path, claim \a N rows
/*!
 * Only the chunk's index entry changes, so a larger \a N claims more data than the file holds.
 * GSD checks some index entries when it opens a file: the chunk must be the 2nd, 3rd or 4th one
 * written, in a file of 5 or more chunks. Throws std::runtime_error if the file or the chunk
 * cannot be found, or GSD no longer opens the file.
 */
void claim_rows(const std::string& path, const char* name, uint64_t N);

//! Move the frame index of the closed file at \a path to the end of the file, one byte past a
//! multiple of 8
/*!
 * GSD 4.2 moved a growing index to wherever the file ended, which chunks of odd size leave
 * unaligned; files it wrote that way are still read. Returns the new location of the index.
 * Throws std::runtime_error if the file cannot be read or written.
 */
uint64_t move_index_to_odd_offset(const std::string& path);

#endif // GSDVMD_TESTS_GSD_WRITER_H_
