// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// open_file_read: which files are accepted, and how the particle count is reported.

#include "GSDPlugin.h"
#include "GsdWriter.h"
#include "OpenFile.h"
#include "catch.hpp"
#include "molfile_plugin.h"
#include "paths.h"

#include <cstddef>
#include <dlfcn.h>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
    {
//! Replace \a n bytes of the file at \a path, starting at \a offset
void overwrite(const std::string& path, uint64_t offset, const void* bytes, size_t n)
    {
    std::fstream file(path.c_str(), std::ios::in | std::ios::out | std::ios::binary);
    file.seekp(static_cast<std::streamoff>(offset));
    file.write(static_cast<const char*>(bytes), static_cast<std::streamsize>(n));
    if (!file)
        throw std::runtime_error("cannot patch " + path);
    }

//! Read the header of the GSD file at \a path
gsd_header read_header(const std::string& path)
    {
    gsd_header header;
    std::ifstream file(path.c_str(), std::ios::binary);
    file.read(reinterpret_cast<char*>(&header), sizeof(header));
    if (!file)
        throw std::runtime_error("cannot read the header of " + path);
    return header;
    }

//! Copy the first \a n bytes of \a source to scratch_path(\a name), or all of it if \a n is 0
std::string copy_of(const std::string& source, const std::string& name, size_t n = 0)
    {
    std::ifstream in(source.c_str(), std::ios::binary);
    if (!in)
        throw std::runtime_error("cannot open " + source);
    std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (bytes.empty() || bytes.size() < n)
        throw std::runtime_error(source + " is shorter than expected");
    if (n > 0)
        bytes.resize(n);
    const std::string path = scratch_path(name);
    std::ofstream out(path.c_str(), std::ios::binary | std::ios::trunc);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (!out)
        throw std::runtime_error("cannot write " + path);
    return path;
    }

//! Write a valid file of one frame with two particles
std::string
two_particles(const std::string& name, const char* schema = "hoomd", unsigned int schema_major = 1)
    {
    GsdWriter w(name, schema, schema_major);
    write_two_particles(w);
    w.end_frame();
    return w.close();
    }

//! Write a valid file, then point its first index entry past the end of the file
std::string with_corrupt_index(const std::string& name)
    {
    const std::string path = two_particles(name);
    const gsd_header header = read_header(path);
    std::ifstream in(path.c_str(), std::ios::binary | std::ios::ate);
    const int64_t past_end = static_cast<int64_t>(in.tellg()) + 4096;
    overwrite(path,
              header.index_location + offsetof(gsd_index_entry, location),
              &past_end,
              sizeof(past_end));
    return path;
    }
    } // namespace

TEST_CASE("Files GSD cannot open are rejected", "[open][malformed]")
    {
    GSDPlugin p;

    SECTION("not a GSD file")
        {
        const std::string path = scratch_path("open_not_gsd.gsd");
        std::ofstream(path.c_str()) << "particles: 2\n";
        OpenFile f(p(), path);
        CHECK_FALSE(f.is_open());
        }

    SECTION("truncated")
        {
        OpenFile f(p(), copy_of(data_path("test.gsd"), "open_truncated.gsd", 300));
        CHECK_FALSE(f.is_open());
        }
    }

// GSD 4.2's gsd_open did not free its name maps when it found a file corrupt, so each of these
// files leaked about 1.4 MB, which LeakSanitizer reports.
TEST_CASE("Corrupt GSD files are rejected", "[open][malformed]")
    {
    GSDPlugin p;

    SECTION("namelist not NUL-terminated")
        {
        const std::string path = two_particles("open_corrupt_namelist");
        const gsd_header header = read_header(path);
        const char x = 'x';
        overwrite(path,
                  header.namelist_location + GSD_NAME_SIZE * header.namelist_allocated_entries - 1,
                  &x,
                  1);
        OpenFile f(p(), path);
        CHECK_FALSE(f.is_open());
        }

    SECTION("index entry past the end")
        {
        OpenFile f(p(), with_corrupt_index("open_corrupt_index"));
        CHECK_FALSE(f.is_open());
        }

    SECTION("index larger than the file")
        {
        // 2^59 more entries of 32 bytes each is 2^64 bytes more, which wraps around to nothing
        // when the size is computed in 64 bits; GSD 4.2.0 checked that size, then read the
        // index far past its end
        const std::string path = two_particles("open_index_overflow");
        const gsd_header header = read_header(path);
        const uint64_t entries = (uint64_t(1) << 59) + header.index_allocated_entries;
        overwrite(path, offsetof(gsd_header, index_allocated_entries), &entries, sizeof(entries));
        OpenFile f(p(), path);
        CHECK_FALSE(f.is_open());
        }
    }

// Hidden, and without an area tag so that "[open]" does not select it: it needs close_logger
// preloaded, so ctest runs it as its own entry, gsdplugin-close-once.
TEST_CASE("A file GSD rejects has its descriptor closed once", "[.close]")
    {
    // gsd_open closes the file itself when it fails; closing it again could close a descriptor
    // that another thread has opened in the meantime
    typedef int (*counter_t)(void);
    counter_t bad_closes
        = reinterpret_cast<counter_t>(dlsym(RTLD_DEFAULT, "close_logger_bad_closes"));
    if (!bad_closes)
        FAIL("close() is not being counted: run this test with ctest -R gsdplugin-close-once");

    const std::string path = with_corrupt_index("close_once_corrupt_index");
    const int before = bad_closes();
        {
        GSDPlugin p;
        OpenFile f(p(), path);
        CHECK_FALSE(f.is_open());
        }
    CHECK(bad_closes() == before);
    }

TEST_CASE("Only the HOOMD schema before version 3 is read", "[open][malformed]")
    {
    GSDPlugin p;

    SECTION("other schema")
        {
        OpenFile f(p(), two_particles("open_other_schema", "other"));
        CHECK_FALSE(f.is_open());
        }

    SECTION("schema 3.0")
        {
        OpenFile f(p(), two_particles("open_schema_3", "hoomd", 3));
        CHECK_FALSE(f.is_open());
        }
    }

TEST_CASE("A file without frames or particles is rejected", "[open][malformed]")
    {
    GSDPlugin p;

    SECTION("no frames")
        {
        GsdWriter w("open_no_frames");
        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }

    SECTION("a frame with a box but no particles")
        {
        const float box[6] = {10, 10, 10, 0, 0, 0};
        GsdWriter w("open_no_particles");
        w.chunk("configuration/box", 6, 1, box);
        w.end_frame();
        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }
    }

TEST_CASE("Particle counts VMD cannot hold are rejected when the file is opened",
          "[open][malformed]")
    {
    const float box[6] = {10, 10, 10, 0, 0, 0};
    const float position[6] = {1, 2, 3, 4, 5, 6};
    GSDPlugin p;

    SECTION("count stored as a float")
        {
        // 2.0f has the bit pattern of 2^30, which was read as the particle count
        const float N = 2.0f;
        GsdWriter w("open_count_float");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.chunk("particles/position", 2, 3, position);
        w.end_frame();

        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }

    SECTION("count above INT_MAX")
        {
        // reported to VMD as a negative number of atoms
        const uint32_t N = 0x80000000u;
        GsdWriter w("open_count_too_large");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.end_frame();

        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }
    }

TEST_CASE("A file name longer than VMD's message buffer is reported safely", "[open][malformed]")
    {
    // The error message names the file, and vmdcon_printf formats into a 4096-byte buffer. A plain
    // build passes either way: only a -DGSDVMD_SANITIZE=ON build sees the overflow.
    GSDPlugin p;
    OpenFile f(p(), std::string(5000, 'x') + ".gsd");
    CHECK_FALSE(f.is_open());
    }

TEST_CASE("Frame 0 must hold a position for every particle", "[open][malformed]")
    {
    // VMD allocates for every particle as soon as the file opens, so a particle count that nothing
    // in the file backs made a 5 KB file ask for gigabytes
    const float box[6] = {10, 10, 10, 0, 0, 0};
    GSDPlugin p;

    SECTION("fewer positions than particles")
        {
        const uint32_t N = 1000000;
        const float position[6] = {1, 2, 3, 4, 5, 6};
        GsdWriter w("open_count_unbacked");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.chunk("particles/position", 2, 3, position);
        w.end_frame();

        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }

    SECTION("no positions")
        {
        const uint32_t N = 2;
        GsdWriter w("open_no_positions");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.end_frame();

        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }

    SECTION("positions that are not floating point")
        {
        const uint32_t N = 2;
        const int32_t position[6] = {1, 2, 3, 4, 5, 6};
        GsdWriter w("open_position_int32");
        w.chunk("configuration/box", 6, 1, box);
        w.chunk("particles/N", 1, 1, &N);
        w.chunk("particles/position", 2, 3, position);
        w.end_frame();

        OpenFile f(p(), w.close());
        CHECK_FALSE(f.is_open());
        }
    }

TEST_CASE("A file whose index is at an odd offset is read", "[open][valid]")
    {
    // GSD 4.2 moved a growing index to wherever the file ended, and then read every entry of it
    // misaligned, which the sanitizer build stops on
    const uint64_t step1 = 100;
    const float position1[6] = {1.5f, 2.5f, 3.5f, 4.5f, 5.5f, 6.5f};
    GsdWriter w("open_index_odd");
    write_two_particles(w);
    w.end_frame();
    w.chunk("configuration/step", 1, 1, &step1);
    w.chunk("particles/position", 2, 3, position1);
    w.end_frame();
    const std::string path = w.close();
    REQUIRE(move_index_to_odd_offset(path) % 8 == 1);

    GSDPlugin p;
    OpenFile f(p(), path);
    REQUIRE(f.is_open());
    REQUIRE(f.read_structure() == MOLFILE_SUCCESS);

    REQUIRE(p()->read_next_timestep(f.handle(), f.natoms(), NULL) == MOLFILE_SUCCESS);
    molfile_timestep_t ts;
    std::vector<float> coords, velocities;
    REQUIRE(f.read_frame(ts, coords, velocities, false) == MOLFILE_SUCCESS);
    CHECK(ts.physical_time == Approx(100.0));
    CHECK(coords[5] == Approx(6.5));
    }
