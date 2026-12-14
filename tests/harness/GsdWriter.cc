// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

#include "GsdWriter.h"

#include "paths.h"

#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <vector>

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

void claim_rows(const std::string& path, const char* name, uint64_t N)
    {
    gsd_handle handle;
    check(gsd_open(&handle, path.c_str(), GSD_OPEN_READONLY), "opening " + path);
    const gsd_index_entry* entry = gsd_find_chunk(&handle, 0, name);
    const uint64_t offset = entry ? handle.header.index_location
                                        + (entry - handle.file_index.data) * sizeof(gsd_index_entry)
                                        + offsetof(gsd_index_entry, N)
                                  : 0;
    check(gsd_close(&handle), "closing " + path);
    if (!entry)
        throw std::runtime_error("claim_rows: " + path + " has no chunk " + name);

    std::fstream file(path.c_str(), std::ios::in | std::ios::out | std::ios::binary);
    file.seekp(static_cast<std::streamoff>(offset));
    file.write(reinterpret_cast<const char*>(&N), sizeof(N));
    file.close();
    if (!file)
        throw std::runtime_error("claim_rows: cannot patch " + path);

    // gsd_open checks the index entries its binary search visits, which with 5 entries or more
    // skips entries 1 to 3
    if (gsd_open(&handle, path.c_str(), GSD_OPEN_READONLY) != GSD_SUCCESS)
        throw std::runtime_error(std::string("claim_rows: GSD checked the entry of ") + name
                                 + " when opening " + path
                                 + "; write it as chunk 1, 2 or 3 of 5 or more");
    check(gsd_close(&handle), "closing " + path);
    }

uint64_t move_index_to_odd_offset(const std::string& path)
    {
    std::fstream file(path.c_str(), std::ios::in | std::ios::out | std::ios::binary);
    gsd_header header;
    file.read(reinterpret_cast<char*>(&header), sizeof(header));
    std::vector<char> index(header.index_allocated_entries * sizeof(gsd_index_entry));
    file.seekg(static_cast<std::streamoff>(header.index_location));
    file.read(&index[0], static_cast<std::streamsize>(index.size()));

    // pad the end of the file to one byte past a multiple of 8, then copy the index there
    file.seekp(0, std::ios::end);
    const uint64_t end = static_cast<uint64_t>(file.tellp());
    const uint64_t location = end + (9 - end % 8) % 8;
    const std::vector<char> padding(location - end, 0);
    if (!padding.empty())
        file.write(&padding[0], static_cast<std::streamsize>(padding.size()));
    file.write(&index[0], static_cast<std::streamsize>(index.size()));

    header.index_location = location;
    file.seekp(0);
    file.write(reinterpret_cast<const char*>(&header), sizeof(header));
    file.close();
    if (!file)
        throw std::runtime_error("move_index_to_odd_offset: cannot move the index of " + path);
    return location;
    }
