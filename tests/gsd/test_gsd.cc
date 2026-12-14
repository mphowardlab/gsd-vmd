// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// The bundled GSD library's local changes, marked gsd-vmd: in gsd.c, where the plugin's tests do
// not reach them: where a growing index is written, and how an index at an odd offset is read.

#include "GsdWriter.h"
#include "catch.hpp"
#include "gsd.h"

#include <stdint.h>
#include <string>

TEST_CASE("A growing index is moved to an 8-byte boundary", "[gsd]")
    {
    // the index outgrows its first 128 entries and moves to the end of the file, which the
    // 3-byte type names leave unaligned
    const int8_t types[3] = {'A', 'b', 0};
    GsdWriter w("gsd_index_moved");
    write_two_particles(w);
    w.chunk("particles/types", 1, 3, types);
    w.end_frame();
    for (uint64_t step = 1; step <= 200; ++step)
        {
        w.chunk("configuration/step", 1, 1, &step);
        w.end_frame();
        }
    const std::string path = w.close();

    gsd_handle handle;
    REQUIRE(gsd_open(&handle, path.c_str(), GSD_OPEN_READONLY) == GSD_SUCCESS);
    const uint64_t location = handle.header.index_location;
    const uint64_t nframes = gsd_get_nframes(&handle);
    gsd_close(&handle);
    REQUIRE(location != sizeof(gsd_header));
    CHECK(location % 8 == 0);
    CHECK(nframes == 201);
    }

TEST_CASE("An index at an odd offset is read into aligned memory", "[gsd]")
    {
    // GSD 4.2 wrote files like this, then read their index in place, misaligned
    GsdWriter w("gsd_index_odd");
    write_two_particles(w);
    w.end_frame();
    const std::string path = w.close();
    REQUIRE(move_index_to_odd_offset(path) % 8 == 1);

    gsd_handle handle;
    REQUIRE(gsd_open(&handle, path.c_str(), GSD_OPEN_READONLY) == GSD_SUCCESS);
    const uintptr_t address = reinterpret_cast<uintptr_t>(handle.file_index.data);
    const bool found = gsd_find_chunk(&handle, 0, "particles/N") != NULL;
    gsd_close(&handle);
    CHECK(address % alignof(gsd_index_entry) == 0);
    CHECK(found);
    }

TEST_CASE("A frame appended to a file with an index at an odd offset is found", "[gsd]")
    {
    // an index read into memory, rather than mapped from the file, must also receive the entries
    // the handle writes
    GsdWriter w("gsd_index_odd_append");
    write_two_particles(w);
    w.end_frame();
    const std::string path = w.close();
    REQUIRE(move_index_to_odd_offset(path) % 8 == 1);

    gsd_handle handle;
    REQUIRE(gsd_open(&handle, path.c_str(), GSD_OPEN_READWRITE) == GSD_SUCCESS);
    const uint64_t step = 100;
    REQUIRE(gsd_write_chunk(&handle, "configuration/step", GSD_TYPE_UINT64, 1, 1, 0, &step)
            == GSD_SUCCESS);
    REQUIRE(gsd_end_frame(&handle) == GSD_SUCCESS);
    REQUIRE(gsd_flush(&handle) == GSD_SUCCESS);

    const gsd_index_entry* entry = gsd_find_chunk(&handle, 1, "configuration/step");
    uint64_t read = 0;
    const int retval = entry ? gsd_read_chunk(&handle, &read, entry) : GSD_ERROR_INVALID_ARGUMENT;
    const uint64_t nframes = gsd_get_nframes(&handle);
    gsd_close(&handle);
    CHECK(nframes == 2);
    REQUIRE(entry != NULL);
    CHECK(retval == GSD_SUCCESS);
    CHECK(read == 100);
    }
