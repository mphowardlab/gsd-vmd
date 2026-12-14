// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#include "GsdWriter.h"

#include "paths.h"

#include <stdexcept>

namespace
    {
void check(int retval, const std::string& what)
    {
    if (retval != GSD_SUCCESS)
        throw std::runtime_error("GsdWriter: " + what + " failed");
    }
    } // namespace

GsdWriter::GsdWriter(const std::string& name, const char* schema, unsigned int schema_major)
    : path_(scratch_path(name + ".gsd")), open_(false)
    {
    check(gsd_create_and_open(&handle_,
                              path_.c_str(),
                              "gsd-vmd tests",
                              schema,
                              gsd_make_version(schema_major, 0),
                              GSD_OPEN_APPEND,
                              0),
          "creating " + path_);
    open_ = true;
    }

GsdWriter::~GsdWriter()
    {
    if (open_)
        gsd_close(&handle_);
    }

void GsdWriter::write(const char* name,
                      enum gsd_type type,
                      uint64_t N,
                      uint32_t M,
                      const void* data)
    {
    check(gsd_write_chunk(&handle_, name, type, N, M, 0, data), std::string("writing ") + name);
    }

void GsdWriter::end_frame()
    {
    check(gsd_end_frame(&handle_), "ending a frame");
    }

std::string GsdWriter::close()
    {
    if (open_)
        {
        open_ = false;
        check(gsd_close(&handle_), "closing " + path_);
        }
    return path_;
    }

void write_two_particles(GsdWriter& writer)
    {
    const float box[6] = {10, 10, 10, 0, 0, 0};
    const uint32_t N = 2;
    const float position[6] = {1, 2, 3, 4, 5, 6};
    writer.chunk("configuration/box", 6, 1, box);
    writer.chunk("particles/N", 1, 1, &N);
    writer.chunk("particles/position", 2, 3, position);
    }
