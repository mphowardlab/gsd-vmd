// Copyright (c) 2017-2020, Michael P. Howard
// Copyright (c) 2021-2026, Auburn University
// Part of gsd-vmd, released under the BSD 3-Clause License.

// read_structure: particle type names, type ids, mass, charge and diameter.
//
// Some malformed files overflowed a heap buffer before they were rejected. Build with
// -DGSDVMD_SANITIZE=ON to also catch reads and writes outside the plugin's buffers.

#include "ConsoleCapture.h"
#include "GSDPlugin.h"
#include "GsdWriter.h"
#include "OpenFile.h"
#include "catch.hpp"
#include "molfile_plugin.h"
#include "paths.h"

#include <string>
#include <vector>

TEST_CASE("A HOOMD-written file has the expected particles", "[structure][valid]")
    {
    GSDPlugin p;
    molfile_plugin_t* plugin = p();
    REQUIRE(plugin);

    int natoms = 0;
    void* v = plugin->open_file_read(data_path("test.gsd").c_str(), "gsd", &natoms);
    REQUIRE(v != NULL);
    REQUIRE(natoms == 2);

    molfile_atom_t* atoms = new molfile_atom_t[natoms];
    REQUIRE(atoms);

    // cannot use any REQUIRE statements until atoms has been freed
    int optflags = 0;
    int retval = plugin->read_structure(v, &optflags, atoms);
    CHECK(retval == MOLFILE_SUCCESS);
    CHECK((optflags & MOLFILE_MASS));
    CHECK((optflags & MOLFILE_CHARGE));
    CHECK((optflags & MOLFILE_RADIUS));

    // mass, charge, radius of particle 1
    CHECK(std::string(atoms[0].type) == "A");
    CHECK(std::string(atoms[0].name) == "A");
    CHECK(atoms[0].mass == Approx(6.));
    CHECK(atoms[0].charge == Approx(-1.));
    CHECK(atoms[0].radius == Approx(1.));
    // resname, resid, segid, and chain should all be unset
    CHECK(std::string(atoms[0].resname) == std::string());
    CHECK(atoms[0].resid == 0);
    CHECK(std::string(atoms[0].segid) == std::string());
    CHECK(std::string(atoms[0].chain) == std::string());

    // mass, charge, radius of particle 2
    CHECK(std::string(atoms[1].type) == "B");
    CHECK(std::string(atoms[1].name) == "B");
    CHECK(atoms[1].mass == Approx(8.));
    CHECK(atoms[1].charge == Approx(1.));
    CHECK(atoms[1].radius == Approx(2.));
    // resname, resid, segid, and chain should all be unset
    CHECK(std::string(atoms[1].resname) == std::string());
    CHECK(atoms[1].resid == 0);
    CHECK(std::string(atoms[1].segid) == std::string());
    CHECK(std::string(atoms[1].chain) == std::string());

    delete[] atoms;
    plugin->close_file_read(v);
    }

TEST_CASE("Particle properties in 64-bit floating point are read", "[structure][valid]")
    {
    // HOOMD schema 2 allows float64 for every floating point chunk
    const double mass[2] = {6, 8};
    const double charge[2] = {-1, 1};
    const double diameter[2] = {2, 4};
    GsdWriter w("structure_double", "hoomd", 2);
    write_two_particles(w);
    w.chunk("particles/mass", 2, 1, mass);
    w.chunk("particles/charge", 2, 1, charge);
    w.chunk("particles/diameter", 2, 1, diameter);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.natoms() == 2);

    std::vector<molfile_atom_t> atoms;
    REQUIRE(f.read_structure(atoms) == MOLFILE_SUCCESS);
    CHECK(atoms[0].mass == Approx(6.0));
    CHECK(atoms[1].mass == Approx(8.0));
    CHECK(atoms[0].charge == Approx(-1.0));
    CHECK(atoms[1].charge == Approx(1.0));
    CHECK(atoms[0].radius == Approx(1.0));
    CHECK(atoms[1].radius == Approx(2.0));
    }

TEST_CASE("Particle types stored as signed integers are accepted", "[structure][valid]")
    {
    // gsd.hoomd writes names as int8 and counts and ids as int32, where HOOMD writes unsigned types
    const float box[6] = {10, 10, 10, 0, 0, 0};
    const int32_t N = 3;
    const int8_t types[2 * 2] = {'A', 0, 'B', 0};
    const int32_t typeid_[3] = {0, 1, 1};
    const float position[9] = {0, 0, 0, 1, 0, 0, 2, 0, 0};
    GsdWriter w("structure_signed_types");
    w.chunk("configuration/box", 6, 1, box);
    w.chunk("particles/N", 1, 1, &N);
    w.chunk("particles/types", 2, 2, types);
    w.chunk("particles/typeid", 3, 1, typeid_);
    w.chunk("particles/position", 3, 3, position);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    REQUIRE(f.natoms() == 3);

    std::vector<molfile_atom_t> atoms;
    REQUIRE(f.read_structure(atoms) == MOLFILE_SUCCESS);
    CHECK(std::string(atoms[0].type) == "A");
    CHECK(std::string(atoms[1].type) == "B");
    CHECK(std::string(atoms[2].type) == "B");
    }

TEST_CASE("Particle type names that are not stored as bytes are rejected", "[structure][malformed]")
    {
    // read as bytes, 2 names of 8 four-byte integers overflowed the name buffer
    const uint32_t types[2 * 8] = {0};
    GsdWriter w("structure_types_uint32");
    write_two_particles(w);
    w.chunk("particles/types", 2, 8, types);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    CHECK(f.read_structure() == MOLFILE_ERROR);
    }

TEST_CASE("Particle properties that are not floating point are rejected", "[structure][malformed]")
    {
    // read as floats, these were read past the end of their buffer
    GSDPlugin p;

    SECTION("mass stored as uint8")
        {
        const uint8_t mass[2] = {1, 2};
        GsdWriter w("structure_mass_uint8");
        write_two_particles(w);
        w.chunk("particles/mass", 2, 1, mass);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        CHECK(f.read_structure() == MOLFILE_ERROR);
        }

    SECTION("charge stored as int16")
        {
        const int16_t charge[2] = {1, -1};
        GsdWriter w("structure_charge_int16");
        write_two_particles(w);
        w.chunk("particles/charge", 2, 1, charge);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        CHECK(f.read_structure() == MOLFILE_ERROR);
        }

    SECTION("diameter stored as int32")
        {
        const int32_t diameter[2] = {1, 2};
        GsdWriter w("structure_diameter_int32");
        write_two_particles(w);
        w.chunk("particles/diameter", 2, 1, diameter);
        w.end_frame();

        OpenFile f(p(), w.close());
        REQUIRE(f.is_open());
        CHECK(f.read_structure() == MOLFILE_ERROR);
        }
    }

TEST_CASE("Type ids stored as floats are rejected", "[structure][malformed]")
    {
    // 0.0f has the bit pattern of 0, so the ids would look valid if read as integers
    const uint8_t types[2 * 2] = {'A', 0, 'B', 0};
    const float typeid_[2] = {0.0f, 0.0f};
    GsdWriter w("structure_typeid_float");
    write_two_particles(w);
    w.chunk("particles/types", 2, 2, types);
    w.chunk("particles/typeid", 2, 1, typeid_);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());
    CHECK(f.read_structure() == MOLFILE_ERROR);
    }

TEST_CASE("Type names longer than VMD's 15 characters are cut to 15", "[structure][valid]")
    {
    // molfile_atom_t holds a name and a type of 16 bytes, including the terminating NUL
    const char name[] = "ABCDEFGHIJKLMNOP";
    GsdWriter w("structure_long_type_name");
    write_two_particles(w);
    w.chunk("particles/types", 1, sizeof(name), reinterpret_cast<const uint8_t*>(name));
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());

    std::vector<molfile_atom_t> atoms;
    REQUIRE(f.read_structure(atoms) == MOLFILE_SUCCESS);
    CHECK(std::string(atoms[0].type) == "ABCDEFGHIJKLMNO");
    CHECK(std::string(atoms[0].name) == "ABCDEFGHIJKLMNO");
    }

TEST_CASE("Without type names every particle is type A", "[structure][valid]")
    {
    // the HOOMD schema's default for particles/types is ["A"]
    GsdWriter w("structure_no_types");
    write_two_particles(w);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());

    std::vector<molfile_atom_t> atoms;
    REQUIRE(f.read_structure(atoms) == MOLFILE_SUCCESS);
    CHECK(std::string(atoms[0].type) == "A");
    CHECK(std::string(atoms[1].type) == "A");
    }

TEST_CASE("Without type ids every particle has the first type", "[structure][valid]")
    {
    // the HOOMD schema's default for particles/typeid is 0
    const uint8_t types[2 * 2] = {'X', 0, 'Y', 0};
    GsdWriter w("structure_no_typeid");
    write_two_particles(w);
    w.chunk("particles/types", 2, 2, types);
    w.end_frame();

    GSDPlugin p;
    OpenFile f(p(), w.close());
    REQUIRE(f.is_open());

    std::vector<molfile_atom_t> atoms;
    REQUIRE(f.read_structure(atoms) == MOLFILE_SUCCESS);
    CHECK(std::string(atoms[0].type) == "X");
    CHECK(std::string(atoms[1].type) == "X");
    }

TEST_CASE("Type names that claim more data than the file holds are rejected",
          "[structure][malformed]")
    {
    // the plugin allocated what the chunk claimed before GSD found that the file is too short
    const uint8_t types[4] = {'A', 0, 'B', 0};
    const uint32_t typeid_[2] = {0, 1};
    GsdWriter w("structure_types_past_end");
    write_two_particles(w);
    w.chunk("particles/types", 2, 2, types);
    w.chunk("particles/typeid", 2, 1, typeid_);
    w.end_frame();
    const std::string path = w.close();
    claim_rows(path, "particles/types", 1 << 20);

    GSDPlugin p;
    OpenFile f(p(), path);
    REQUIRE(f.is_open());
    ConsoleCapture console(p());
    CHECK(f.read_structure() == MOLFILE_ERROR);
    CHECK_THAT(console.messages(),
               Catch::Contains("'particles/types' in frame 0 runs past the end of the file"));
    }
